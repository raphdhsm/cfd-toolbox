#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Etape 4 : des coefficients CFD au comportement sur l'eau.

    python3 outils/analyse/equilibre.py             (lit donnees/efforts_foil.csv, ecrit donnees/equilibre.json)

Pour chaque configuration calculee :
  - polaire CL(alpha), CD(CL), CM(alpha) ;
  - a chaque vitesse : assiette, trainee, finesse, puissance, et l'endroit de la
    planche ou doit pousser le milieu des appuis pour que le foil soit equilibre ;
  - marge statique du foil. La cavitation est traitee dans outils/etude/synthese.py.

Conventions : x vers l'aval depuis le quart de corde de l'aile, moment cabreur > 0.
"""
import csv
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))        # dossier de l'etude
TRAVAIL, DONNEES = os.path.join(RACINE, "calculs"), os.path.join(RACINE, "donnees")
RHO, G = 1000.0, 9.81
PIECES = ("aile", "stab", "fuselage", "mat")
PLANCHE = 0.10          # epaisseur de la planche [m] : les pieds poussent sur le pont
PATM, PVAP = 101325.0, 1820.0          # eau a 16 degres


def lire():
    """{config: {'P': parametres, 'V': {vitesse: [lignes triees par incidence]}}}"""
    d = {}
    f = os.path.join(DONNEES, "efforts_foil.csv")
    if not os.path.exists(f):
        sys.exit("Pas de résultats : lancer d'abord ./foilforge.sh calcul")
    for l in csv.DictReader(open(f)):
        n = l["config"]
        if n not in d:
            d[n] = {"P": json.load(open(os.path.join(TRAVAIL, n, "cao", "parametres.json"))), "V": defaultdict(list)}
        d[n]["V"][float(l["vitesse"])].append({k: (float(v) if k != "config" else v) for k, v in l.items()})
    for c in d.values():
        for v in c["V"].values():
            v.sort(key=lambda x: x["alpha"])
    return d


class Foil:
    """Modele d'une configuration : polynomes en incidence ajustes sur les points CFD"""

    def __init__(self, P, lignes):
        self.P = P
        self.S, self.cma = P["aile_S"] * 1e-4, P["aile_cma"] / 1000
        self.pont = (P["fus_dessous"] + P["fus_haut"] + P["mat_long"]) / 1000 + PLANCHE     # hauteur du pont au-dessus de l'aile
        self.Vref = lignes[0]["vitesse"]
        self.a = np.array([l["alpha"] for l in lignes])
        self.CL, self.CD, self.CM = [np.array([l[k] for l in lignes]) for k in ("CL", "CD", "CM")]
        n = len(self.a) - 1
        q = 0.5 * RHO * self.Vref ** 2 * self.S
        self.pL, self.pM = np.polyfit(self.a, self.CL, min(2, n)), np.polyfit(self.a, self.CM, min(2, n))
        x = np.linspace(self.a.min(), self.a.max(), 400)
        # trainee piece par piece ; le minimum de chacune sert de trainee visqueuse de reference
        self.pDp = {p: np.polyfit(self.a, [l["D_" + p] / q for l in lignes], min(3, n)) for p in PIECES}
        self.mini = {p: float(np.polyval(self.pDp[p], x).min()) for p in PIECES}
        self.pD, self.CDmin = sum(self.pDp.values()), sum(self.mini.values())
        self.pente = float(np.polyval(np.polyder(self.pL), 2.0))         # par degre, vers 2 degres
        self.x_neutre = -float(np.polyval(np.polyder(self.pM), 2.0)) / self.pente * self.cma

    def incidence(self, CL):
        x = np.linspace(self.a.min() - 2, self.a.max() + 1, 1301)
        return float(np.interp(CL, np.polyval(self.pL, x), x))

    def vol(self, V, masse):
        W = masse * G
        q = 0.5 * RHO * V * V * self.S
        CL = W / q
        a = self.incidence(CL)
        # la trainee visqueuse suit le Reynolds (Cf ~ Re^-0,155), l'induite n'en depend pas
        CD = float(np.polyval(self.pD, a)) + self.CDmin * ((self.Vref / V) ** 0.155 - 1)
        My = float(np.polyval(self.pM, a)) * q * self.cma
        D = CD * q
        # Le rider appuie avec son poids W et transmet la traction de la wing (= D, vers l'avant).
        # Cette force doit etre exactement opposee a celle de l'eau : meme droite, sens contraire.
        # Le point ou cette droite perce le pont, dans le repere de la planche inclinee de a :
        c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
        x_pieds = (self.pont * (D * c - W * s) - My) / (W * c + D * s)
        re = (self.Vref / V) ** 0.155 - 1
        part = {p: q * (float(np.polyval(self.pDp[p], a)) + self.mini[p] * re) for p in PIECES}
        return dict(V=V, CL=CL, alpha=a, CD=CD, D=D, pieces=part, finesse=W / D, puissance=D * V, My=My,
                    x_portance=-My / W, x_pieds=x_pieds, extrapole=bool(a > self.a.max() + 0.3 or a < self.a.min() - 0.5))


def main():
    donnees = lire()
    sortie = {}
    for nom, c in donnees.items():
        V0 = max(c["V"], key=lambda v: len(c["V"][v]))
        L = c["V"][V0]
        if len(L) < 3:
            print("%s : il faut au moins 3 incidences pour une polaire (%d trouvees)" % (nom, len(L))); continue
        P, f = c["P"], Foil(c["P"], L)
        masse = P["masse"]
        print("\n=== %s  (stab calé à %+.2f°, CFD à %g m/s)" % (nom, P["stab_calage"], V0))
        print("   incidence     CL       CD       CM    finesse   aile/stab/fus/mat : portance [N]      traînée [N]")
        for l in L:
            print("   %+6.2f    %7.4f  %7.5f  %+7.4f   %5.1f     %6.0f %6.0f %5.0f %5.0f     %5.1f %5.1f %5.1f %5.1f" % (
                l["alpha"], l["CL"], l["CD"], l["CM"], l["finesse"], l["L_aile"], l["L_stab"], l["L_fuselage"], l["L_mat"],
                l["D_aile"], l["D_stab"], l["D_fuselage"], l["D_mat"]))
        for v, ll in c["V"].items():
            if v != V0:
                for l in ll:
                    m = f.vol(v, l["L"] / G)
                    print("   contrôle à %g m/s, %+.2f° : CFD L = %.0f N, D = %.1f N | modèle au même L : D = %.1f N, incidence %+.2f"
                          % (v, l["alpha"], l["L"], l["D"], m["D"], m["alpha"]))
        print("   pente de portance %.4f /° | foyer à %.0f mm derrière le quart de corde de l'aile" % (f.pente, 1000 * f.x_neutre))
        vit = np.arange(4.0, 14.01, 0.5)
        tab = [f.vol(v, masse) for v in vit]
        mat = P["mat_x"] / 1000
        print("   vol à %g kg :  V [m/s] (nœuds)   assiette   traînée   finesse   puissance   appuis / bord d'attaque du mât   marge statique" % masse)
        for t in tab:
            t["marge"] = (f.x_neutre - t["x_portance"]) / f.cma
            if t["extrapole"]:
                continue
            print("                 %5.1f  (%4.1f)     %+6.2f    %6.1f N   %5.1f     %5.0f W       %+6.0f mm                        %5.0f %%" % (
                t["V"], t["V"] * 1.944, t["alpha"], t["D"], t["finesse"], t["puissance"], 1000 * (t["x_pieds"] - mat), 100 * t["marge"]))
        vmin = math.sqrt(2 * masse * G / (RHO * f.S * float(np.polyval(f.pL, f.a.max()))))
        print("   vitesse mini dans le domaine calculé (%.0f° d'incidence) : %.2f m/s" % (f.a.max(), vmin))
        sortie[nom] = dict(calage=P["stab_calage"], Vref=V0, S=f.S, cma=f.cma, mat_x=mat, masse=masse, points=L, vol=tab,
                           pente=f.pente, x_neutre=f.x_neutre, v_mini=vmin, CDmin=f.CDmin)
    with open(os.path.join(DONNEES, "equilibre.json"), "w") as g:
        json.dump(sortie, g, indent=1)
    try:
        figure(donnees, sortie)
    except ImportError:
        print("\n(matplotlib absent : pas de figure)")


def figure(donnees, sortie):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    for i, (nom, s) in enumerate(sortie.items()):
        f = Foil(donnees[nom]["P"], s["points"]); c = "C%d" % i
        a = np.linspace(f.a.min(), f.a.max(), 100); cl = np.polyval(f.pL, a)
        ax[0, 0].plot(a, cl, c); ax[0, 0].plot(f.a, f.CL, "o", color=c, label="%s (stab %+.1f°)" % (nom, s["calage"]))
        ax[0, 1].plot(np.polyval(f.pD, a), cl, c); ax[0, 1].plot(f.CD, f.CL, "o", color=c)
        v = [t for t in s["vol"] if not t["extrapole"]]
        ax[1, 0].plot([t["V"] for t in v], [t["D"] for t in v], c)
        ax[1, 1].plot([t["V"] for t in v], [100 * (s["mat_x"] - t["x_pieds"]) for t in v], c)
    for x, t, l, m in ((ax[0, 0], "Portance", "incidence [°]", "CL"), (ax[0, 1], "Polaire", "CD", "CL"),
                       (ax[1, 0], "Traînée en vol", "vitesse [m/s]", "traînée [N]"),
                       (ax[1, 1], "Où doit pousser le milieu des appuis", "vitesse [m/s]", "cm devant le bord d'attaque du mât")):
        x.set_title(t); x.set_xlabel(l); x.set_ylabel(m); x.grid(alpha=0.3)
    ax[0, 0].legend(fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(TRAVAIL, "_equilibre.png"), dpi=130)
    print("\nFigure : " + os.path.join(TRAVAIL, "_equilibre.png"))


if __name__ == "__main__":
    main()
