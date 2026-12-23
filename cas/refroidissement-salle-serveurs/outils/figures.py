#!/usr/bin/env python3
"""
figures.py -- toutes les figures du rapport.

    python3 figures.py [--png] [nom ...]        (sans nom : toutes ; --png : figures/<nom>.png au lieu du PDF)
"""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import fig_cas as FS                                    # noqa: E402
import fig_champs as FC                                 # noqa: E402
import fig_valid as FV                                  # noqa: E402
import maillage as M                                    # noqa: E402
import plan as PL                                       # noqa: E402
import salle as S                                       # noqa: E402
import style as Y                                       # noqa: E402
import validation as V                                  # noqa: E402

RES = os.path.join(Y.RACINE, "resultats")
_D = {}


def D():
    if not _D:
        _D.update(json.load(open(os.path.join(RES, "synthese.json"))))
    return _D


CONFS = ("ouvert", "porte", "rideaux", "complet")
DT = float(sum(S.P_BAIE.values()))/(sum(S.debits_baies(1.0, True).values())*S.CP)     # échauffement moyen dans les baies


def cloisons(ax, config, lw=1.1):
    """Parois minces de confinement dans une coupe y-z."""
    if config in ("rideaux", "complet"):
        z = M.ZRIDEAU if config == "rideaux" else S.LZ
        for y in (S.YA[1], S.YB[0]):
            ax.plot([y, y], [S.HBAIE, z], color=Y.TXT, lw=lw, solid_capstyle="butt", zorder=6)


def barre(fig, h, axs, label, ticks=None, **k):
    cb = fig.colorbar(h, **(k if "cax" in k else {**dict(ax=axs, pad=0.012, aspect=28, fraction=0.03), **k}))
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    cb.ax.set_title(label, fontsize=6.5, pad=3)
    if ticks is not None:
        cb.set_ticks(ticks)
        cb.ax.set_yticklabels([Y.fr(t, 0 if float(t).is_integer() else 1) for t in ticks])
    return cb


# ------------------------------------------------------------------ écoulement de référence
def ecoulement(nom="C_porte_179"):
    """Température et vitesse dans la salle aux conditions de référence."""
    s = champs.Solution(nom)
    fig = plt.figure(figsize=(Y.PLEIN, 4.35))
    gs = fig.add_gridspec(2, 5, height_ratios=[S.LZ, S.LX], width_ratios=[1, 0.022, 0.175, 1, 0.022], hspace=0.17, wspace=0.05)
    ax = np.array([[fig.add_subplot(gs[i, j]) for j in (0, 3)] for i in range(2)])
    X, Z = 3.62, 1.30
    hT = FC.temperature(ax[0, 0], s, 0, X)
    hU = FC.vitesse(ax[0, 1], s, 0, X, 1.5)
    FC.vecteurs(ax[0, 1], s, 0, X, 0.19, 0.20)
    for a, q in ((ax[1, 0], "T"), (ax[1, 1], "U")):
        u, v, F = FC.lisse(s, q, 2, Z)
        a.pcolormesh(v, u, F, rasterized=True, **(dict(cmap=Y.DIV, norm=Y.TNORM) if q == "T" else dict(cmap=Y.SEQ, vmin=0, vmax=1.5)))
        a.set_facecolor(Y.BATI)
        Y.carte(a, (0, S.LY, S.LX, 0))
        for b, (n, r) in S.RANG.items():
            y = S.YA if r == "A" else S.YB
            a.text(0.5*sum(y), S.LX - 0.6*n - 0.3, f"R{b}", ha="center", va="center", fontsize=6)
        for c, (x0, x1) in S.XCLIM.items():
            a.text(0.3 if S.MUR[c] == "y0" else S.LY - 0.3, 0.5*(x0 + x1), f"C{c}", ha="center", va="center", fontsize=6)
        a.set_ylabel("$x$ (m)" if q == "T" else None)
        a.set_xlabel("$y$ (m)")
    FC.fleches_plan(ax[1, 1], s, Z, 0.19, 0.20)
    ax[0, 0].set_ylabel("$z$ (m)")
    for a in ax[0]:
        for y, t in ((0.3, "C2"), (S.LY - 0.3, "C4"), (2.29, "R8"), (4.19, "R3")):
            a.text(y, 1.0, t, ha="center", va="center", fontsize=6)
    for a, t in zip(ax.ravel(), (f"(a) température, coupe à $x$ = {Y.fr(X)} m", f"(b) vitesse, coupe à $x$ = {Y.fr(X)} m",
                                 f"(c) température, plan à $z$ = {Y.fr(Z, 1)} m", f"(d) vitesse, plan à $z$ = {Y.fr(Z, 1)} m")):
        a.set_title(t, loc="left", pad=3)
    for j, h, u, tk in ((1, hT, "°C", [20, 22, 24, 27, 30, 33, 36]), (4, hU, "m/s", [0, 0.5, 1, 1.5])):
        for i in range(2):
            barre(fig, h, None, u, tk, cax=fig.add_subplot(gs[i, j]))
    Y.sauver(fig, "ecoulement")


def confinements(r=1.0):
    """Température dans les quatre configurations au même débit : coupe verticale et plan horizontal."""
    fig, ax = plt.subplots(2, 4, figsize=(Y.PLEIN, 2.32), gridspec_kw=dict(height_ratios=[S.LZ, S.LX], hspace=0.06, wspace=0.05))
    X, Z = 3.06, 1.60
    for j, c in enumerate(CONFS):
        s = champs.Solution(PL.nom_final(c, r))
        h = FC.temperature(ax[0, j], s, 0, X)
        cloisons(ax[0, j], c)
        u, v, F = FC.lisse(s, "T", 2, Z)
        ax[1, j].pcolormesh(v, u, F, cmap=Y.DIV, norm=Y.TNORM, rasterized=True)
        ax[1, j].set_facecolor(Y.BATI)
        Y.carte(ax[1, j], (0, S.LY, S.LX, 0))
        if c != "ouvert":
            ax[1, j].plot([S.YA[1], S.YB[0]], [S.XBAIES]*2, color=Y.TXT, lw=1.3, solid_capstyle="butt")
        ax[0, j].set_title(f"({'abcd'[j]}) {Y.NCONF[c].replace('confinement complet', 'complet')}", loc="left", pad=3)
        for a in ax[:, j]:
            a.set_xticks([])
            a.set_yticks([])
    ax[0, 0].set_ylabel(f"coupe\n$x$ = {Y.fr(X)} m")
    ax[1, 0].set_ylabel(f"plan\n$z$ = {Y.fr(Z, 1)} m")
    barre(fig, h, list(ax.ravel()), "°C", [20, 22, 24, 27, 30, 33, 36], fraction=0.02, aspect=30)
    Y.sauver(fig, "confinements")


# ------------------------------------------------------------------ validation
def temperatures(nom="T_kEpsilon_75"):
    """Écart calcul - mesure aux capteurs de température, baie par baie."""
    t = [q for q in D()["essais"][nom]["T"] if q["mesure"] == q["mesure"]]
    baies = sorted({q["baie"] for q in t}, key=lambda b: int(b[1:]))
    fig, ax = plt.subplots(1, 2, figsize=(Y.COL, 2.0), sharey=True, gridspec_kw=dict(wspace=0.08))
    for a, f, titre in zip(ax, ("avant", "arriere"), ("(a) devant les baies", "(b) derrière les baies")):
        q = [r for r in t if r["face"] == f]
        y = np.array([baies.index(r["baie"]) for r in q])
        a.axvspan(-1, 1, color="#ececec", lw=0, zorder=0)
        a.axvline(0, color=Y.TXT2, lw=0.6)
        a.plot([r["cfx"] - r["mesure"] for r in q], y + 0.13, "o", ms=3.6, mfc="white", mec=Y.TXT2, mew=0.8)
        a.plot([r["capteur"] - r["mesure"] for r in q], y - 0.13, "o", ms=4.0, color=Y.C[0], mec="white", mew=0.4)
        a.set_yticks(range(len(baies)), baies)
        a.set_title(titre, loc="left")
        a.set_xlabel("calcul − mesure (K)")
        a.set_xlim(-3, 3)
        a.grid(axis="y", visible=False)
    ax[0].invert_yaxis()
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=Y.C[0], mec="white", ms=4.4, label="cette étude"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec=Y.TXT2, ms=4, label="CFX publié"),
                        Patch(color="#ececec", label="capteur, ±1 K")], loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.10), columnspacing=1.2)
    Y.sauver(fig, "temperatures")


def profils():
    FV.figure_profils("T_kEpsilon_75", titres=["cette étude, k-ε"])


NOMS_MODELES = {"kEpsilon": "k-ε standard", "RNGkEpsilon": "k-ε RNG", "realizableKE": "k-ε réalisable", "buoyantKEpsilon": "k-ε avec flottabilité",
                "kOmegaSST": "k-ω SST", "kOmegaSSTSAS": "k-ω SST-SAS"}


def modeles():
    """Erreur quadratique moyenne par modèle : couloir chaud et reste de la salle."""
    E, P = D()["essais"], D()["publie"]
    L = [(n, E[f"T_{m}_75"]) for m, n in NOMS_MODELES.items() if f"T_{m}_75" in E]
    L += [("CFX " + {"k-epsilon": "k-ε", "RSM": "RSM", "DES": "DES"}[m], P[m]) for m in P]
    fig, ax = plt.subplots(figsize=(Y.COL, 0.24*len(L) + 0.55))
    y = np.arange(len(L))
    for cle, c, mk, lab in (("couloir", Y.C[1], "s", "couloir chaud (9 points)"), ("hors", Y.C[0], "o", "ailleurs (8 points)")):
        ax.plot([r[cle]["eqm"] for _, r in L], y, mk, color=c, ms=4.6, mec="white", mew=0.5, label=lab, zorder=4)
    for i, (_, r) in enumerate(L):
        ax.plot([r["hors"]["eqm"], r["couloir"]["eqm"]], [i, i], color="#cfcfcf", lw=1.2, zorder=1)
    k = sum(not n.startswith("CFX") for n, _ in L)
    ax.axhline(k - 0.5, color="#b8b8b8", lw=0.6)
    ax.set_yticks(y, [n for n, _ in L])
    ax.set_ylim(len(L) - 0.5, -0.5)
    ax.set_xlim(0, None)
    ax.set_xticks([0, 0.05, 0.10, 0.15], ["0", "0,05", "0,10", "0,15"])
    ax.set_xlabel("écart quadratique moyen à la mesure (m/s)")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower center", ncol=2, bbox_to_anchor=(0.4, 1.0))
    Y.sauver(fig, "modeles")


# ------------------------------------------------------------------ débit et confinement
def serie(conf):
    """Calculs de la famille C_ d'une configuration, par débit croissant."""
    q = [D()["salle"].get(PL.nom_final(conf, r)) for r in PL.RAPPORTS]
    return sorted((v for v in q if v), key=lambda v: v["rapport"])


def limite(r):
    """Échauffement de l'air aspiré avec un confinement parfait : nul au-dessus de 1, mélange obligé en dessous."""
    r = np.asarray(r, float)
    return np.where(r < 1, (1/np.minimum(r, 1) - 1)*DT, 0.0)


def indicateurs():
    fig, ax = plt.subplots(1, 3, figsize=(Y.PLEIN, 2.25), gridspec_kw=dict(wspace=0.27))
    x = np.linspace(0.72, 1.9, 300)
    for c in CONFS:
        q = serie(c)
        r = [v["rapport"] for v in q]
        k = dict(color=Y.CONF[c], marker=Y.MCONF[c], ms=4.2, mec="white", mew=0.5, label=Y.NCONF[c])
        ax[0].plot(r, [v["dT_max"] for v in q], **k)
        ax[1].plot(r, [100*v["derivation"] for v in q], **k)
        ax[2].plot(r, [v["T_adm"] for v in q], **k)
    ax[0].plot(x, limite(x), color=Y.TXT2, lw=0.8, ls=(0, (4, 2)), zorder=1, label="confinement parfait")
    ax[1].plot(x, 100*np.maximum(0, 1 - 1/x), color=Y.TXT2, lw=0.8, ls=(0, (4, 2)), zorder=1)
    ax[2].plot(x, 27 - limite(x), color=Y.TXT2, lw=0.8, ls=(0, (4, 2)), zorder=1)
    for a, t in zip(ax, ("(a) échauffement maximal (K)", "(b) air soufflé pour rien (%)", "(c) soufflage admissible (°C)")):
        a.set_title(t, loc="left")
        a.set_xlabel("rapport de débit $r$")
        a.set_xlim(0.72, 1.9)
        a.set_xticks([0.8, 1.0, 1.2, 1.4, 1.6, 1.8])
    ax[0].set_ylim(0, None)
    ax[1].set_ylim(0, 60)
    ax[2].axhline(20, color=Y.ALERTE, lw=0.8)
    ax[2].text(1.88, 20.15, "soufflage actuel", ha="right", va="bottom", fontsize=6, color=Y.TXT2)
    fig.legend(*ax[0].get_legend_handles_labels(), loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.08))
    Y.sauver(fig, "indicateurs")


def tableau_baies(noms, titres, fichier, vmax=None, larg=None):
    """Carte baies x cas : échauffement du point le plus chaud de chaque façade au-dessus du soufflage."""
    B = [b for b in S.RANG if S.P_BAIE[b] > 0]
    B = sorted((b for b in B if S.RANG[b][1] == "A"), key=lambda b: S.RANG[b][0]) + sorted((b for b in B if S.RANG[b][1] == "B"), key=lambda b: S.RANG[b][0])
    A = np.array([[D()["salle"][n]["baies"][str(b)]["Tmax"] - D()["salle"][n]["Tsup"] for b in B] for n in noms])
    fig, ax = plt.subplots(figsize=(larg or Y.COL, 0.26*len(noms) + 0.55))
    vmax = vmax or max(np.ceil(A.max()), 1)
    ax.pcolormesh(np.arange(len(B) + 1), np.arange(len(noms) + 1), A, cmap=Y.ROUGE, vmin=0, vmax=vmax, edgecolors="white", lw=1.2)
    for i in range(len(noms)):
        for j in range(len(B)):
            ax.text(j + 0.5, i + 0.5, Y.fr(A[i, j], 1 if A[i, j] < 9.95 else 0), ha="center", va="center", fontsize=6.2,
                    color="white" if A[i, j] > 0.6*vmax else Y.TXT)
    ax.set_xticks(np.arange(len(B)) + 0.5, [f"R{b}" for b in B])
    ax.set_yticks(np.arange(len(noms)) + 0.5, titres)
    ax.invert_yaxis()
    ax.xaxis.tick_top()
    ax.grid(False)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    Y.sauver(fig, fichier)


def baies(r=1.0):
    tableau_baies([PL.nom_final(c, r) for c in CONFS], [Y.NCONF[c] for c in CONFS], "baies")


def arret():
    N = [("C_porte_179", "porte, 4 climatiseurs"), ("A_porte_C1", "porte, C1 arrêté"), ("A_porte_C2", "porte, C2 arrêté"), ("A_porte_C3", "porte, C3 arrêté"),
         ("A_porte_C4", "porte, C4 arrêté"), ("A_complet_C2", "complet, C2 arrêté"), ("A_porte_C2_comp", "porte, C2 arrêté, compensé"), ("A_complet_C2_comp", "complet, C2 arrêté, compensé")]
    N = [(n, t) for n, t in N if n in D()["salle"]]
    tableau_baies([n for n, _ in N], [t for _, t in N], "arret")


def arret_plan(z=1.60):
    """Plan à hauteur des serveurs du haut : C1 ou C2 arrêté avec la porte seule, C2 arrêté en confinement complet."""
    cas = (("A_porte_C1", 1, "(a) porte seule, C1 arrêté"), ("A_porte_C2", 2, "(b) porte seule, C2 arrêté"), ("A_complet_C2", 2, "(c) complet, C2 arrêté"))
    fig, ax = plt.subplots(1, 3, figsize=(Y.PLEIN, 1.95), gridspec_kw=dict(wspace=0.05))
    for a, (n, arr, titre) in zip(ax, cas):
        s = champs.Solution(n)
        u, v, F = FC.lisse(s, "T", 2, z)
        h = a.pcolormesh(v, u, F, cmap=Y.DIV, norm=Y.TNORM, rasterized=True)
        a.set_facecolor(Y.BATI)
        Y.carte(a, (0, S.LY, S.LX, 0))
        FC.fleches_plan(a, s, z, 0.24, 0.32)
        a.plot([S.YA[1], S.YB[0]], [S.XBAIES]*2, color=Y.TXT, lw=1.3, solid_capstyle="butt")
        for b, (i, r) in S.RANG.items():
            a.text(0.5*sum(S.YA if r == "A" else S.YB), S.LX - 0.6*i - 0.3, f"R{b}", ha="center", va="center", fontsize=5.6)
        for c, (x0, x1) in S.XCLIM.items():
            y = 0.3 if S.MUR[c] == "y0" else S.LY - 0.3
            a.text(y, 0.5*(x0 + x1), f"C{c}", ha="center", va="center", fontsize=5.6, color="white" if c == arr else Y.TXT, zorder=6)
            if c == arr:
                a.add_patch(plt.Rectangle((y - 0.3, x0), 0.6, x1 - x0, fc="#5a5a5a", ec="none", zorder=5))
        a.set_xticks([])
        a.set_yticks([])
        a.set_title(titre, loc="left", pad=3)
    barre(fig, h, list(ax), "°C", [20, 22, 24, 27, 30, 33, 36], fraction=0.02, aspect=24)
    Y.sauver(fig, "arret_plan")


# ------------------------------------------------------------------ perte de l'eau glacée
def perte():
    import panne as PA
    P = D()["pannes"]
    fig, ax = plt.subplots(1, 2, figsize=(Y.PLEIN, 2.3), gridspec_kw=dict(wspace=0.08), sharey=True)
    for n, t, c, ls in (("P_porte_120", "porte, $r$ = 1,2", Y.CONF["porte"], (0, (4, 1.5))), ("P_complet_120", "complet, $r$ = 1,2", Y.CONF["complet"], "-"),
                        ("P_porte_179", "porte, $r$ = 1,8", Y.CONF["porte"], "-")):
        ax[0].plot(P[n]["t"], P[n]["Tmax"], color=c, ls=ls, label=t)
    # nom, étiquette, couleur, place de l'étiquette (t, décalage en K, alignement)
    for n, t, c, (x, dy, ha) in (("P_porte_179_sans_inertie", "serveurs\nsans inertie", Y.C[1], (40, 1.0, "right")),
                                 ("P_porte_179", "serveurs, 400 kJ/K par baie", Y.CONF["porte"], (178, 1.0, "right")),
                                 ("P_porte_179_batterie", "et batteries d'eau,\n80 kJ/K chacune", Y.C[2], (84, -5.2, "left"))):
        t0, T0, _ = PA.modele(duree=185, **PA.MODELE[n])
        ax[1].plot(t0[::50], T0[::50], color=c, lw=0.9, ls=(0, (1.5, 1.5)))
        if n in P:
            ax[1].plot(P[n]["t"], P[n]["T"], color=c)
        ax[1].text(x, np.interp(x, t0, T0) + dy, t, ha=ha, va="bottom", fontsize=6.3, color=Y.TXT, linespacing=1.05)
    ax[1].plot([], [], color=Y.TXT2, lw=1.2, label="calcul CFD")
    ax[1].plot([], [], color=Y.TXT2, lw=0.9, ls=(0, (1.5, 1.5)), label="modèle à deux zones")
    for a, x in zip(ax, (120, 180)):
        for s, t in ((27, "recommandé"), (32, "toléré")):
            a.axhline(s, color=Y.ALERTE, lw=0.7, zorder=1)
        a.set_xlim(0, x)
        a.set_ylim(19, 47)
        a.set_xlabel("temps après la perte de l'eau glacée (s)")
    ax[0].legend(loc="lower right", bbox_to_anchor=(1.0, 0.0), ncol=1)
    ax[1].legend(loc="center right", bbox_to_anchor=(1.0, 0.63), ncol=1)
    for s, t in ((27, "recommandé"), (32, "toléré")):
        ax[0].text(119, s + 0.25, t + f" : {s} °C", ha="right", va="bottom", fontsize=6, color=Y.TXT2)
    ax[0].set_ylabel("air aspiré par les baies (°C)")
    ax[0].set_title("(a) point le plus chaud des façades", loc="left")
    ax[1].set_title("(b) moyenne des baies, porte, $r$ = 1,8", loc="left")
    Y.sauver(fig, "perte")


# ------------------------------------------------------------------ énergie
def energie(ville="Paris"):
    import energie as E
    fig, ax = plt.subplots(1, 2, figsize=(Y.PLEIN, 2.35), gridspec_kw=dict(wspace=0.18, width_ratios=[1, 1.15]))
    En = D()["energie"]
    for c in CONFS:
        n = [PL.nom_final(c, r) for r in PL.RAPPORTS[::-1] if PL.nom_final(c, r) in En]
        ax[0].plot([D()["salle"][k]["rapport"] for k in n], [En[k][ville]["total"] for k in n], color=Y.CONF[c], marker=Y.MCONF[c], ms=4.2, mec="white", mew=0.5,
                   label=Y.NCONF[c])
    act = {v: E.annuel(1.0, 20.0, E.climat(v)) for v in E.CLIMATS}
    ax[0].plot([PL.R_REF], [act[ville]["total"]], "X", color=Y.ALERTE, ms=6, mec="white", mew=0.6, label="réglage actuel")
    ax[0].set_xlabel("rapport de débit $r$")
    ax[0].set_ylabel("énergie du froid (MWh/an)")
    ax[0].set_ylim(0, None)
    ax[0].set_title(f"(a) {ville}, soufflage au maximum admissible", loc="left")
    ax[0].legend(loc="lower left", ncol=2, columnspacing=1.2)
    x, lab = 0, []
    best = {c: min((PL.nom_final(c, r) for r in PL.RAPPORTS if PL.nom_final(c, r) in En), key=lambda n: En[n]["Paris"]["total"]) for c in CONFS}
    for v in E.CLIMATS:                                     # le même réglage dans les trois climats : celui du tableau
        barres = [("actuel", act[v])] + [(Y.NCONF[c], En[n][v]) for c, n in best.items()]
        for nom, e in barres:
            b = 0
            for cle, col in (("compresseurs", Y.C[0]), ("ventilateurs", Y.C[3]), ("auxiliaires", "#9a9a9a")):
                ax[1].bar(x, e[cle], 0.78, bottom=b, color=col, edgecolor="white", lw=0.7)
                b += e[cle]
            ax[1].text(x, b + 1, Y.fr(b, 0), ha="center", va="bottom", fontsize=6)
            lab.append((x, nom))
            x += 1
        ax[1].text(x - len(barres)/2 - 0.5, 1.02, v, ha="center", va="bottom", fontsize=7, transform=ax[1].get_xaxis_transform())
        x += 0.8
    ax[1].set_xticks([a for a, _ in lab], [b for _, b in lab], rotation=55, ha="right", rotation_mode="anchor", fontsize=5.8)
    ax[1].grid(axis="x", visible=False)
    ax[1].legend(handles=[Patch(color=c, label=n) for n, c in (("compresseurs", Y.C[0]), ("ventilateurs", Y.C[3]), ("pompes et auxiliaires", "#9a9a9a"))],
                 loc="upper right")
    ax[1].set_title("(b) meilleur réglage à Paris, dans trois climats (MWh/an)", loc="left", pad=14)
    Y.sauver(fig, "energie")


FIGS = dict(salle=FS.figure_salle, configurations=FS.figure_configurations, profils=profils, indicateurs=indicateurs, baies=baies, arret=arret, arret_plan=arret_plan, perte=perte, energie=energie, ecoulement=ecoulement, confinements=confinements, temperatures=temperatures, modeles=modeles)

if __name__ == "__main__":
    Y.PNG = "--png" in sys.argv
    for n in [a for a in sys.argv[1:] if not a.startswith("--")] or FIGS:
        FIGS[n]()
