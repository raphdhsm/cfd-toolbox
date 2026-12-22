#!/usr/bin/env python3
"""
synthese.py -- tous les chiffres de l'etude, dans donnees/synthese.json.

    python3 outils/etude/synthese.py

Lit les efforts (donnees/efforts_naca.csv et efforts_foil.csv), la peau des calculs et les mesures ; les figures,
le rapport et la page GitHub ne citent que des nombres qui sortent d'ici.
"""
import csv
import json
import math
import os
import sys

import numpy as np

import peau as pe
import tourbillons as tv
from style import PIECES, RACINE

sys.path.insert(0, os.path.join(RACINE, "outils", "analyse"))
import equilibre as eq                                                  # noqa: E402
import estimation as es                                                 # noqa: E402

G, RHO = 9.81, 1000.0
HH = (3.09, 0.59)


def lire_csv(nom):
    with open(os.path.join(RACINE, "donnees", nom)) as f:
        return [{k: (float(v) if k != "config" and v else v) for k, v in l.items()} for l in csv.DictReader(f)]


# ---------------------------------------------------------------------------------- mesures de 1955
def mesures(grandeur, h, v=30):
    """(alpha, coefficient) mesures, tries"""
    r = []
    with open(os.path.join(RACINE, "donnees", "essais_naca", "mesures_AR4.csv")) as f:
        for l in csv.reader(x for x in f if not x.startswith("#")):
            if l[0] == grandeur and float(l[1]) == h and float(l[2]) == v:
                r.append((float(l[3]), float(l[5])))
    return np.array(sorted(r))


def droite(m, mini=-2.5):
    """pente [1/degre], incidence de portance nulle, ecart type autour de la droite ; points a alpha >= mini"""
    k = m[:, 0] >= mini
    p = np.polyfit(m[k, 0], m[k, 1], 1)
    return dict(pente=p[0], alpha0=-p[1] / p[0], CL0=p[1], ecart_type=float((m[k, 1] - np.polyval(p, m[k, 0])).std()))


def polaire_mesuree(h, v=30):
    """(CL, CD) mesures : le CL vient de la droite de portance, l'incidence etant commune aux deux figures"""
    d, m = droite(mesures("CL", h, v)), mesures("CD", h, v)
    return np.c_[d["pente"] * (m[:, 0] - d["alpha0"]), m[:, 1], m[:, 0]]


def profil2d(nom, Re, regime, CL):
    """trainee du profil seul (donnees/profils.json)"""
    q = json.load(open(os.path.join(RACINE, "donnees", "profils.json")))[nom]["%g" % Re][regime]
    k = np.argsort(q["CL"])
    return np.interp(CL, np.array(q["CL"])[k], np.array(q["CD"])[k])


# ---------------------------------------------------------------------------------- validation
def point_naca(config, alpha=0.0, suffixe="", dossier="calcul"):
    """coefficients d'un calcul de l'aile d'essai ; pression et frottement separes"""
    P = pe.parametres(config)
    U, S = P["vitesse"], P["aile_S"] * 1e-4
    d = pe.peau(pe.cas(config, alpha, suffixe, dossier), "aile")
    (Fp, Fv), q = pe.efforts(d), 0.5 * RHO * U * U * S / 2
    (Lp, Dp), (Lv, Dv) = pe.repere(Fp.sum(0), alpha), pe.repere(Fv.sum(0), alpha)
    return dict(CL=(Lp + Lv) / q, CD=(Dp + Dv) / q, CDp=Dp / q, CDf=Dv / q, yplus=float((d["yplus"] * d["A"]).sum() / d["A"].sum()))


def mailles(config):
    s = open(os.path.join(RACINE, "calculs", config, "maillage", "log.checkMesh")).read()
    return int(s.split("cells:")[1].split()[0])


def maillages(f, n):
    """convergence en maillage : f et n du plus grossier au plus fin. Incertitude relative du maillage moyen, celui de production :
    GCI de Celik et al. (2008) si la convergence est monotone et l'ordre observe compris entre 1 et 3 ; sinon trois fois l'etendue
    des trois valeurs (Eca et Hoekstra, 2014, pour les convergences irregulieres)"""
    h = np.array(n, float) ** (-1 / 3)
    r32, r21 = h[0] / h[1], h[1] / h[2]
    e32, e21 = f[0] - f[1], f[1] - f[2]
    p = None
    if e32 * e21 > 0 and abs(e32) > abs(e21):
        p = 2.0
        for _ in range(200):
            p = min(max(abs(np.log(e32 / e21) + np.log((r21 ** p - 1) / (r32 ** p - 1))) / np.log(r21), 0.05), 20)
    regulier = p is not None and 1.0 <= p <= 3.0
    U = 1.25 * abs(e21) * r21 ** p / (r21 ** p - 1) if regulier else 3 * (max(f) - min(f))
    return dict(valeurs=list(map(float, f)), mailles=list(map(int, n)), ordre=p, regulier=bool(regulier), etendue=float((max(f) - min(f)) / abs(f[1])), incertitude=float(U / abs(f[1])))


def validation():
    r = dict(points=[], pentes={}, theorie={}, mesures={})
    un = lambda y: np.ones_like(y)
    for h in HH:
        p, k, _, _ = tv.aile(4.0, un, lambda y: 0 * y, h)
        s, c = 2.0, 1.0
        W5 = (2 / (s * c) * math.hypot(c / 2, s) + 1 / s) / (2 * math.pi)
        d = (2 * h) ** 2; R = math.sqrt(c * c / 4 + d + s * s)
        W6 = (c / (c * c / 4 + d) * s / R + 2 * s / (d + s * s) * (1 + c / (2 * R))) / (4 * math.pi)
        r["theorie"]["%.2f" % h] = dict(pente=p, k=k, rapport_naca=1 / (1 + W6 / W5))
        r["mesures"]["%.2f" % h] = {str(v): droite(mesures("CL", h, v)) for v in (15, 20, 25, 30, 35)}
        for a in (-2.0, 1.0, 4.0):
            c_ = "naca_h%.2f_a%+.1f" % (h, a)
            if not os.path.isdir(pe.cas(c_)) or not os.path.exists(os.path.join(pe.cas(c_), "log.reconstructPar")):
                continue
            q = point_naca(c_)
            m = droite(mesures("CL", h))
            cl = m["pente"] * (a - m["alpha0"])
            pm = polaire_mesuree(h)
            o = np.argsort(pm[:, 2])
            q.update(h=h, alpha=a, CL_mesure=cl, CD_mesure=float(np.interp(a, pm[o, 2], pm[o, 1])), CD_mesure_CL=float(np.interp(q["CL"], pm[o, 0], pm[o, 1])),
                     induite=k * q["CL"] ** 2, mailles=mailles(c_))
            q["profil_turbulent"], q["profil_naturel"] = [float(profil2d("essai", 1.74e6, g, q["CL"])) for g in ("turbulent", "bassin")]
            q["CD_corrige"] = q["CD"] - q["profil_turbulent"] + q["profil_naturel"]          # meme correction que pour le foil
            r["points"].append(q)
        pts = np.array([(q["alpha"], q["CL"]) for q in r["points"] if q["h"] == h])
        if len(pts) > 1:
            r["pentes"]["%.2f" % h] = droite(pts)
    return r


# ---------------------------------------------------------------------------------- foil complet
VITESSES = [5, 6, 7, 8, 9, 10, 12]
CAVITE = lambda U, h: (eq.PATM - eq.PVAP + RHO * G * h) / (0.5 * RHO * U * U)          # nombre de cavitation


def voilure(c, piece, U):
    """repartition en envergure d'une voilure : y, bord d'attaque, corde, portance lineique [N/m], repere de l'eau"""
    d = pe.peau(c, piece)
    a = float(os.path.basename(c)[1:6])
    b = d["faces"].bounds[3]
    y = np.r_[np.linspace(0, 0.9 * b, 28), np.linspace(0.9 * b, b, 9)[1:]]      # tranches serrees au bout
    y[-1] = b + 1e-6
    ba, co = pe.plan(d, y)
    Fp, Fv = pe.efforts(d)
    L, D = pe.repere(pe.par_tranches(d, Fp + Fv, y), a)
    r = dict(y=0.5 * (y[1:] + y[:-1]), bornes=y, ba=ba, corde=co, L=L / np.diff(y), D=D / np.diff(y))
    dedans = int((y[:-1] < d["faces"].bounds[2] - 1e-4).sum())                  # tranches cachees par le fuselage
    for k in ("ba", "corde", "L", "D"):                                         # la circulation y est prolongee
        r[k][:dedans] = r[k][dedans]
    r["dedans"], r["y0"] = dedans, d["faces"].bounds[2]                          # la piece commence au flanc du fuselage
    return r


def charge_theorique(P, v, alpha, U):
    """portance lineique [N/m] de l'aile seule selon la theorie potentielle : corde et fleche mesurees sur le maillage, vrillage, surface"""
    b = 2 * v["bornes"][-1]
    co, xq = (lambda y: np.interp(abs(y), v["y"], v["corde"])), (lambda y: np.interp(abs(y), v["y"], v["ba"] + 0.25 * v["corde"]))
    a0, vr = np.radians(-2.08), np.radians(P["aile_vrillage"])                  # portance nulle du NACA 2412 en theorie des profils minces
    _, _, g, y = tv.aile(b, co, xq, P["immersion"] / 1000, 8, 40, incidence=lambda y: np.radians(alpha) - a0 + vr * abs(y) / (b / 2))
    return y[y > 0], RHO * U * U * g[y > 0]


def decolle(c, piece="aile"):
    """part de l'extrados, au-dela de 30 % de corde, ou le frottement est dirige vers l'amont"""
    d = pe.peau(c, piece)
    b = np.linspace(0, d["faces"].bounds[3] + 1e-6, 41)
    ba, co = pe.plan(d, b)
    k = np.clip(np.digitize(d["x"][:, 1], b) - 1, 0, 39)
    dessus = (d["S"][:, 2] > 0.5 * d["A"]) & ((d["x"][:, 0] - ba[k]) / co[k] > 0.3)
    return float(d["A"][dessus & (d["tau"][:, 0] < 0)].sum() / d["A"][dessus].sum())


def induite(v, U, f):
    """trainee induite [N] d'une repartition de portance (demi-voilure), sillage et image compris"""
    y = np.r_[-v["bornes"][::-1], v["bornes"][1:]]
    ym = np.r_[-v["y"][::-1], v["y"]]
    Gam = np.r_[v["L"][::-1], v["L"]] / (RHO * U)
    yy = np.linspace(-1, 1, 161); yy = y[-1] * np.sin(0.5 * np.pi * yy)         # maillage regulier en angle pour l'integrale
    yym = y[-1] * np.sin(0.5 * np.pi * (np.linspace(-1, 1, 161)[1:] - 1 / 160))
    k = np.sqrt(np.clip(1 - (ym / y[-1]) ** 2, 1e-6, None))                    # on interpole Gamma / ellipse, plus doux
    g = np.interp(yym, ym, Gam / k) * np.sqrt(np.clip(1 - (yym / y[-1]) ** 2, 0, None))
    return RHO * tv.trefftz(g, yy, yym, f)[0]


def convergence(alpha, cle, configs=("foil_grossier", "foil_moyen", "foil_fin")):
    L = lire_csv("efforts_foil.csv")
    v = [[l[cle] for l in L if l["config"] == c and l["alpha"] == alpha and l["vitesse"] == 8] for c in configs]
    return maillages([x[0] for x in v], [mailles(c) for c in configs]) if all(v) else None


def foil():
    r = dict(configs={}, convergence={})
    donnees = eq.lire()
    for nom, c in donnees.items():
        V0 = max(c["V"], key=lambda v: len(c["V"][v]))
        L = c["V"][V0]
        if len(L) < 3:
            continue
        P, F = c["P"], eq.Foil(c["P"], L)
        q = 0.5 * RHO * V0 ** 2
        s = dict(calage=P["stab_calage"], masse=P["masse"], points=[], vol=[], pente=F.pente, foyer=F.x_neutre)
        for l in L:
            cas = pe.cas(nom, l["alpha"])
            d = {p: pe.peau(cas, p) for p in PIECES}
            e = {k: l[k] for k in ("alpha", "CL", "CD", "CM", "L", "D", "My", "finesse")}
            for p in PIECES:
                Fp, Fv = pe.efforts(d[p])
                e["D_" + p], e["L_" + p] = l["D_" + p], l["L_" + p]
                e["Dfrott_" + p] = 2 * float(pe.repere(Fv.sum(0), l["alpha"])[1])
                e["cp_" + p] = pe.cp_mini(d[p], V0)[0]
            e["decolle_aile"], e["decolle_stab"] = decolle(cas, "aile"), decolle(cas, "stab")
            for p in ("aile", "stab"):
                v = voilure(cas, p, V0)
                e["Dind_" + p] = induite(v, V0, P["immersion"] / 1000)
                if p == "aile" and "aile_vrillage" in P:
                    y, g = charge_theorique(P, v, l["alpha"], V0); o = np.argsort(y)
                    e["L_theorie_aile"] = 2 * float(np.interp(np.linspace(v["y0"], v["bornes"][-1], 400), y[o], g[o]).mean() * (v["bornes"][-1] - v["y0"]))
                    m = v["y"] > 0.5 * v["bornes"][-1]                          # moitie exterieure
                    e["theorie_bout"] = float((v["L"][m] * np.diff(v["bornes"])[m]).sum() / (np.interp(v["y"][m], y[o], g[o]) * np.diff(v["bornes"])[m]).sum() - 1)
            s["points"].append(e)
        a = np.array([e["alpha"] for e in s["points"]])
        interp = lambda cle, x: float(np.polyval(np.polyfit(a, [e[cle] for e in s["points"]], min(3, len(a) - 1)), x))
        for V in VITESSES:
            t = F.vol(V, P["masse"])
            if t["extrapole"]:
                continue
            t["appuis_cm"] = 100 * (P["mat_x"] / 1000 - t["x_pieds"])
            k = (V / V0) ** 2
            t["induite_aile"] = interp("Dind_aile", t["alpha"]) * k
            Rm, Rs, Ra = [min(x, key=lambda R: abs(R - V * y / 1.1e-6)) for x, y in (((5.5e5, 8.7e5, 1.09e6), 0.12), ((2.2e5, 3.5e5, 4.4e5), 0.0486), ((5.3e5, 8.5e5, 1.06e6), 0.1162))]
            surf = dict(aile=P["aile_S"] * 1e-4, stab=P["stab_S"] * 1e-4, mat=0.12 * (P["immersion"] - P["fus_dessous"] - P["fus_haut"]) / 1000)
            cl = dict(aile=interp("L_aile", t["alpha"]) / (q * surf["aile"]), stab=interp("L_stab", t["alpha"]) / (q * surf["stab"]), mat=0.0)
            for g in ("eau agitee", "bassin", "eau calme"):
                t["gain " + g] = float(sum(0.5 * RHO * V * V * surf[p] * (profil2d(p, R, "turbulent", cl[p]) - profil2d(p, R, g, cl[p]))
                                           for p, R in (("aile", Ra), ("stab", Rs), ("mat", Rm))))
            s["vol"].append(t)
        s["v_mini"] = math.sqrt(2 * P["masse"] * G / (RHO * F.S * float(np.polyval(F.pL, F.a.max()))))
        s["alpha_max"] = float(F.a.max())
        cav = {}
        for p in PIECES:                                                    # premiere vitesse ou -Cp depasse sigma, en vol
            for V in np.arange(5, 25, 0.05):
                al = F.incidence(P["masse"] * G / (0.5 * RHO * V * V * F.S))
                z = P["immersion"] / 1000 if p != "mat" else 0.05
                if a.min() <= al <= a.max() and -np.interp(al, a, [e["cp_" + p] for e in s["points"]]) > CAVITE(V, z):
                    cav[p] = float(V); break
        s["cavitation"] = cav
        s["autres"] = [dict(vitesse=v, alpha=l["alpha"], L=l["L"], D=l["D"], D_modele=F.vol(v, l["L"] / G)["D"]) for v, ll in c["V"].items() if v != V0 for l in ll]
        r["configs"][nom] = s
    for al in (2.0, 8.0):
        r["convergence"]["%g" % al] = {k: convergence(al, k) for k in ("L", "D", "My", "D_aile", "D_mat")}
    return r


# ---------------------------------------------------------------------------------- criteres
def criteres(v):
    """les sept criteres de donnees/essais_naca/criteres.md : (nom, grandeur, calcul, mesure ou seuil, ecart, tenu)"""
    pc, pm = [{h: x["%.2f" % h]["pente"] for h in HH} for x in (v["pentes"], {k: m["30"] for k, m in v["mesures"].items()})]
    e = {h: pc[h] / pm[h] - 1 for h in HH}
    perte = [1 - x[0.59] / x[3.09] for x in (pc, pm)]
    rms = math.sqrt(np.mean([(q["CL"] - q["CL_mesure"]) ** 2 for q in v["points"]]))
    haut = [q["CD"] / q["CD_mesure_CL"] - 1 for q in v["points"] if q["CL"] >= 0.3]
    mini = []
    for h in HH:                                                            # minimum d'une parabole ajustee sur les trois points
        c = np.polyfit(*zip(*[(q["CL"], q["CD"]) for q in v["points"] if q["h"] == h]), 2)
        x = min(max(-c[1] / (2 * c[0]), min(q["CL"] for q in v["points"] if q["h"] == h)), 0.6)
        mini.append(np.polyval(c, x) / polaire_mesuree(h)[:, 1].min() - 1)
    r = [dict(nom="V1", valeur=e[3.09], tenu=abs(e[3.09]) <= 0.05), dict(nom="V2", valeur=e[0.59], tenu=abs(e[0.59]) <= 0.10),
         dict(nom="V3", valeur=perte[0], mesure=perte[1], tenu=abs(perte[0] - perte[1]) <= 0.05), dict(nom="V4", valeur=rms, tenu=rms <= 0.02),
         dict(nom="V5", valeur=max(haut, key=abs), tous=haut, tenu=max(map(abs, haut)) <= 0.10), dict(nom="V6", valeur=max(mini, key=abs), tous=mini, tenu=max(map(abs, mini)) <= 0.10)]
    f = os.path.join(pe.cas("naca_h3.09_a+1.0", 3.0, "_eau"), "log.reconstructPar")
    if os.path.exists(f):
        a, b = point_naca("naca_h3.09_a+1.0", 3.0, "_eau"), point_naca("naca_h3.09_a+4.0")
        x = [a["CL"] / b["CL"] - 1, a["CD"] / b["CD"] - 1]
        r.append(dict(nom="V7", valeur=x[0], tous=x, tenu=max(map(abs, x)) <= 0.03))
    return r


# ---------------------------------------------------------------------------------- rapport : nombres et tableaux
def tex(x, n=1, signe=False):
    """nombre au format francais pour LaTeX"""
    t = ("%" + ("+" if signe else "") + ".%df" % n) % x
    if float(t) == 0:
        t = t.replace("-", "").replace("+", "")
    return "$%s$" % t.replace(".", "{,}") if t[0] in "+-" else t.replace(".", ",")


def pct(x, n=1, signe=True):
    return tex(100 * x, n, signe) + "\\,\\%"


def ecrire_tex(nom, lignes):
    d = os.path.join(RACINE, "rapport_latex", "tableaux")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, nom + ".tex"), "w") as f:
        f.write("% ecrit par outils/etude/synthese.py\n" + "\n".join(lignes) + "\n")


def tableaux(S):
    v = S["validation"]
    ecrire_tex("points", ["%s & %s & %s & %s & %s & %s & %s & %s \\\\" % (tex(q["h"], 2), tex(q["alpha"], 0), tex(q["CL"], 3), tex(q["CL_mesure"], 3), pct(q["CL"] / q["CL_mesure"] - 1) if abs(q["CL_mesure"]) > 0.1 else "--",
                                                                              tex(q["CD"], 4), tex(q["CD_mesure_CL"], 4), pct(q["CD"] / q["CD_mesure_CL"] - 1, 0)) for q in v["points"]])
    texte = {"V1": ("pente de portance à 3,09 cordes", "$\\leq$ 5\\,\\%"), "V2": ("pente de portance à 0,59 corde", "$\\leq$ 10\\,\\%"),
             "V3": ("perte de pente entre les deux", "à 5 points près"), "V4": ("écart quadratique moyen sur $C_L$", "$\\leq$ 0,02"),
             "V5": ("traînée aux points $C_L \\geq$ 0,3", "$\\leq$ 10\\,\\%"), "V6": ("traînée minimale", "$\\leq$ 10\\,\\%"), "V7": ("eau inclinée au lieu de l'aile", "$\\leq$ 3\\,\\%")}
    L = []
    for c in S["criteres"]:
        n, x = c["nom"], c["valeur"]
        val = {"V3": "%s\\,\\%% (essai : %s\\,\\%%)" % (tex(100 * x, 1), tex(100 * c.get("mesure", 0), 1)), "V4": tex(x, 3),
               "V7": " et ".join(pct(t) for t in c.get("tous", []))}.get(n) or (" et ".join(pct(t, 0) for t in c["tous"]) if "tous" in c else pct(x))
        L.append("%s & %s & %s & %s & %s \\\\" % (n, texte[n][0], texte[n][1], val, "oui" if c["tenu"] else "\\textbf{non}"))
    ecrire_tex("criteres", L)
    L = []
    for cle, nom, g, u in (("naca", "Aile d'essai, 4°", ("L", "D"), 1), ("foil2", "Foil, 2°", ("L", "D"), 1), ("foil8", "Foil, 8°", ("L", "D"), 1)):
        C = S["convergence"].get(cle) or {}
        for k in g:
            if C.get(k):
                q = C[k]
                L.append("%s & %s & %s & %s & %s \\\\" % (nom if k == g[0] else "", {"L": "portance (N)", "D": "traînée (N)"}[k], " & ".join(tex(x, 0 if k == "L" else 1) for x in q["valeurs"]),
                                                         pct(q["valeurs"][1] / q["valeurs"][2] - 1), pct(q["incertitude"], 1, False)))
    ecrire_tex("convergence", L)
    K = S["foil"]["configs"].get("foil_moyen")
    if K and K["vol"]:
        ecrire_tex("vol", ["%d (%d) & %s & %s & %s & %s & %s & %s \\\\" % (t["V"], round(t["V"] * 1.944), tex(t["alpha"], 1), tex(t["D"], 0), tex(t["D"] - t["gain bassin"], 0), tex(t["finesse"], 1),
                                                                    tex(t["puissance"], 0), tex(t["appuis_cm"], 0)) for t in K["vol"]])


def perte_dessus(dossier):
    """perte de pression totale moyenne au-dessus de l'aile d'essai, hors de la couche limite, en % de la pression dynamique"""
    s = pe.champ(pe.cas("naca_h3.09_a+4.0", dossier=dossier)).slice(normal="y", origin=(0, 0.10, 0))
    U = pe.parametres("naca_h3.09_a+4.0")["vitesse"]
    H = (np.asarray(s.cell_data["p"]) + 0.5 * (np.asarray(s.cell_data["U"]) ** 2).sum(1)) / (0.5 * U * U)
    x, z, A = 100 * np.asarray(s.cell_centers().points)[:, 0], 100 * np.asarray(s.cell_centers().points)[:, 2], np.asarray(s.compute_cell_sizes()["Area"])
    ref = np.median(H[(x > -40) & (x < -15) & (abs(z) < 20)])
    k = (x > -5) & (x < 15) & (z > 2.2) & (z < 6.5)
    return 100 * float(((ref - H[k]) * A[k]).sum() / A[k].sum())


def rms_alpha(S):
    """l'ecart quadratique sur CL, traduit en degres d'incidence"""
    return [c["valeur"] for c in S["criteres"] if c["nom"] == "V4"][0] / S["validation"]["pentes"]["3.09"]["pente"]


def nombres(S):
    """les nombres cites dans le texte : {nom: chaine au format francais}"""
    n, v = {}, S["validation"]
    f = lambda x, d=1, signe=False: (("%" + ("+" if signe else "") + ".%df" % d) % x).replace(".", ",")
    B = S["bande"]
    for nom, cle in (("bandeVieux", "V_1.2"), ("bandeLimite", "L_1.2"), ("bandeNeuf", "lu_1.2"), ("bandeFinVieux", "V_0.3"), ("bandeFin", "lu_0.3"), ("bandeRef", "2d")):
        if cle in B:
            n[nom], n[nom + "Pression"] = f(B[cle]["CD"], 4), f(B[cle]["CDp"], 4)
    n["bandeGainSchema"] = f(100 * (1 - B["lu_1.2"]["CD"] / B["V_1.2"]["CD"]), 0)
    n["bandeGainV"] = f(100 * (1 - B["L_1.2"]["CD"] / B["V_1.2"]["CD"]), 0)
    n["bandeGainBord"] = f(100 * (1 - B["lu_0.3"]["CD"] / B["lu_1.2"]["CD"]), 0)
    n["bandeExces"] = f(100 * (B["lu_0.3"]["CD"] / B["2d"]["CD"] - 1), 0) if "2d" in B else "?"
    n["bandeTheorie"] = f(float(profil2d("mat", 8.7e5, "turbulent", 0.0)), 4)
    n["bandeHoerner"], n["bandeHoernerEpais"] = f(es.profil(8.0 * 0.12 / 1.1e-6, 0.13, 0.0025), 4), f(es.profil(8.0 * 0.12 / 1.1e-6, 0.13, 0.010), 4)
    # essais
    m = v["mesures"]
    n["dispersionCL"] = f(m["3.09"]["30"]["ecart_type"], 3)
    n["dispersionPente"] = f(100 * max((max(x) - min(x)) / 2 / np.mean(x) for x in ([q["pente"] for q in m[h].values()] for h in m)), 0) + "\\,\\%"
    if len(v["points"]) == 6:
        for l, h in (("A", "3.09"), ("B", "0.59")):
            n["pente" + l], n["penteEssai" + l], n["penteTheorie" + l] = f(v["pentes"][h]["pente"], 4), f(m[h]["30"]["pente"], 4), f(v["theorie"][h]["pente"], 4)
            n["ecartPente" + l] = f(100 * (v["pentes"][h]["pente"] / m[h]["30"]["pente"] - 1), 1, True)
            n["ecartPenteAbs" + l] = n["ecartPente" + l].lstrip("+-")
            n["equivalentAlpha"] = f(rms_alpha(S), 1)
            n["ecartPenteTheorie" + l] = f(100 * (v["theorie"][h]["pente"] / m[h]["30"]["pente"] - 1), 1, True)
            n["ecartTheorieCalcul" + l] = f(100 * (1 - v["theorie"][h]["pente"] / v["pentes"][h]["pente"]), 0)
        c = {x["nom"]: x for x in S["criteres"]}
        n["perte"], n["perteEssai"] = f(100 * c["V3"]["valeur"], 1), f(100 * c["V3"]["mesure"], 1)
        n["perteTheorie"] = f(100 * (1 - v["theorie"]["0.59"]["pente"] / v["theorie"]["3.09"]["pente"]), 1); n["perteNACA"] = f(100 * (1 - v["theorie"]["0.59"]["rapport_naca"] / v["theorie"]["3.09"]["rapport_naca"]), 1)
        n["rmsCL"] = f(c["V4"]["valeur"], 3)
        e = [q["CD"] / q["CD_mesure_CL"] - 1 for q in v["points"]]
        n["excesMin"], n["excesMax"] = f(100 * min(e), 0), f(100 * max(e), 0)
        ec = [q["CD_corrige"] / q["CD_mesure_CL"] - 1 for q in v["points"]]
        n["corrigeMoyenAbs"] = f(100 * np.mean(ec), 0)
        n["corrigeMin"], n["corrigeMax"], n["corrigeMoyen"] = f(100 * min(ec), 0, True), f(100 * max(ec), 0, True), f(100 * np.mean(ec), 0, True)
        et = [q["CD"] - q["induite"] - q["profil_turbulent"] for q in v["points"]]; en = [q["profil_turbulent"] - q["profil_naturel"] for q in v["points"]]
        n["resteNumerique"], n["resteNumeriqueMin"], n["resteNumeriqueMax"], n["partTransition"] = f(np.mean(et), 4), f(min(et), 4), f(max(et), 4), f(np.mean(en), 4)
        n["partTransitionPct"] = f(100 * sum(en) / sum(q["CD"] - q["CD_mesure_CL"] for q in v["points"]), 0)
        em = [q["CD_mesure_CL"] - q["induite"] - q["profil_naturel"] for q in v["points"]]
        n["ecartMesureTheorieMax"] = f(max(map(abs, em)), 4)
        q = [x for x in v["points"] if x["h"] == 3.09 and x["alpha"] == 4][0]
        n.update(quatreCD=f(q["CD"], 4), quatreCDessai=f(q["CD_mesure_CL"], 4), quatreInduite=f(q["induite"], 4), quatreProfil=f(q["CD"] - q["induite"], 4), quatreTurbulent=f(q["profil_turbulent"], 4),
                 quatreNaturel=f(q["profil_naturel"], 4), quatreProfilEssai=f(q["CD_mesure_CL"] - q["induite"], 4), yplusEssai=f(q["yplus"], 0), maillesEssai=f(q["mailles"] / 1e6, 2))
        q = [x for x in v["points"] if x["h"] == 3.09 and x["alpha"] == -2][0]                          # portance presque nulle
        a, b, e = q["CD"] - q["induite"], q["profil_turbulent"], es.profil(1.74e6, 0.12, 0.0022)
        n.update(basCalcul=f(a, 4), basNeuralfoil=f(b, 4), basHoerner=f(e, 4), excesNeuralfoil=f(100 * (a / b - 1), 0), excesHoerner=f(100 * (a / e - 1), 0))
        if "V7" in c:
            n["eauCL"], n["eauCD"] = f(100 * c["V7"]["tous"][0], 1, True), f(100 * c["V7"]["tous"][1], 1, True)
        n["perteVieux"], n["perteNeuf"] = f(perte_dessus("calcul_V"), 2), f(perte_dessus("calcul"), 2)
    # convergence en maillage
    C = [q for q in S["convergence"].values() if q and q.get("L")]
    if C:
        x = lambda k, g: f(100 * max(g(q[k]) for q in C), 1)
        ecart = lambda q: abs(q["valeurs"][1] / q["valeurs"][2] - 1)
        n.update(ecartFinPortance=x("L", ecart), ecartFinTrainee=x("D", ecart), incertPortance=x("L", lambda q: q["incertitude"]), incertTrainee=x("D", lambda q: q["incertitude"]))
    m = [(max(q["My"]["valeurs"]) - min(q["My"]["valeurs"])) / q["L"]["valeurs"][1] for q in S["foil"]["convergence"].values() if q and q.get("My")]
    if m:                                                                       # ecart de moment entre maillages, en deplacement des appuis
        n["appuisMaillage"] = f(math.ceil(1000 * max(m)), 0)
    tous = lire_csv("efforts_naca.csv") + lire_csv("efforts_foil.csv")
    n.update(nbCalculs=str(len(tous)), heuresCalcul=f(sum(l["duree_s"] for l in tous) / 3600, 0), iterMin=f(min(l["iterations"] for l in tous), 0), iterMax=f(max(l["iterations"] for l in tous), 0))
    for l, c in (("maillesGrossier", "foil_grossier"), ("maillesMoyen", "foil_moyen"), ("maillesFin", "foil_fin")):
        n[l] = f(mailles(c) / 1e6, 2 if c != "foil_fin" else 1)
    # foil
    K, A = S["foil"]["configs"].get("foil_moyen"), S["foil"]["configs"].get("foil_stab-3.5")
    if K and K["vol"]:
        for l, c in (("yplusGrossier", "foil_grossier"), ("yplusFoil", "foil_moyen"), ("yplusFin", "foil_fin")):
            if os.path.exists(os.path.join(pe.cas(c, 2.0), "log.reconstructPar")):
                d = pe.peau(pe.cas(c, 2.0), "aile"); n[l] = f(float((d["yplus"] * d["A"]).sum() / d["A"].sum()), 0)
        P = K["points"]; c8 = eq.lire()["foil_moyen"]; F = eq.Foil(c8["P"], c8["V"][8.0])
        x = np.linspace(4, 10, 121); y = np.polyval(F.pL, x) / np.polyval(F.pD, x)                       # sur la polaire ajustee
        n.update(finesseMax=f(y.max(), 1), finesseMaxAlpha=f(x[y.argmax()], 0), CLdix=f(P[-1]["CL"], 2), penteFoil=f(K["pente"], 3), vMini=f(K["v_mini"], 1), vMiniNoeuds=f(K["v_mini"] * 1.944, 0))
        lettres = {5: "Cinq", 6: "Six", 7: "Sept", 8: "Huit", 9: "Neuf", 10: "Dix", 12: "Douze"}
        for t in K["vol"]:
            l = lettres[t["V"]]
            n.update({"alpha" + l: f(t["alpha"], 1), "D" + l: f(t["D"], 0), "Dbas" + l: f(t["D"] - t["gain bassin"], 0), "finesse" + l: f(t["finesse"], 1), "finesseHaut" + l: f(K["masse"] * G / (t["D"] - t["gain bassin"]), 1),
                      "appuis" + l: f(t["appuis_cm"], 0), "puissance" + l: f(t["puissance"], 0)})
            for p in PIECES:
                n["part" + p.capitalize() + l] = f(100 * t["pieces"][p] / t["D"], 0)
            n["partInduite" + l] = f(100 * t["induite_aile"] / t["D"], 0)
        for t in (A or {}).get("vol", []):
            n["appuisAlt" + lettres[t["V"]]] = f(t["appuis_cm"], 0); n["DAlt" + lettres[t["V"]]] = f(t["D"], 0)
        for p in P:
            if "L_theorie_aile" in p and p["alpha"] in (2, 4, 8):
                l = {2: "Deux", 4: "Quatre", 8: "Huit"}[p["alpha"]]
                n["chargeTheorie" + l], n["chargeBout" + l] = f(100 * (p["L_aile"] / p["L_theorie_aile"] - 1), 0, True), f(100 * p["theorie_bout"], 0, True)
        q8, d2 = pe.parametres("foil_moyen"), [p for p in P if p["alpha"] == 2]
        if d2 and "mat_bf" in q8:
            m, d2 = es.parasite(q8, 8.0), d2[0]
            t = sum(m.values()) + d2["Dind_aile"] + d2["Dind_stab"]
            n.update(mainDeux=f(t, 0), calculDeux=f(d2["D"], 0), mainMat=f(m["mat"], 0), calculMat=f(d2["D_mat"], 0), mainAile=f(m["aile"] + d2["Dind_aile"], 0), calculAile=f(d2["D_aile"], 0))
        b = [abs(p["theorie_bout"]) for p in P if "theorie_bout" in p and p["alpha"] in (2, 4, 8)]
        if b:
            n["chargeBoutMax"] = f(100 * max(b), 0)
        a, ls = [p["alpha"] for p in P], [p["L_stab"] for p in P]
        n["alphaStabNul"] = f(float(np.interp(0, ls, a)), 0)
        x = {t["V"]: t for t in K["vol"]}
        n.update(reculAppuis=f(x[5]["appuis_cm"] - x[12]["appuis_cm"], 0), baisseLisseHuit=f(x[8]["gain bassin"], 0), baisseLisseHuitPct=f(100 * x[8]["gain bassin"] / x[8]["D"], 0), CLvolHuit=f(x[8]["CL"], 2))
        if A and A["vol"]:
            y = {t["V"]: t for t in A["vol"]}; z = [t["appuis_cm"] for t in A["vol"]]
            n.update(appuisAltMin=f(min(z), 0), appuisAltMax=f(max(z), 0), reculAppuisAlt=f(max(z) - min(z), 0), surcoutStab=f(y[8]["D"] - x[8]["D"], 0))
        for l, c in (("", K), ("Alt", A)):
            for p in PIECES:
                if c and p in c["cavitation"]:
                    n["cavite" + l + p.capitalize()] = f(c["cavitation"][p], 1); n["caviteNoeuds" + l + p.capitalize()] = f(c["cavitation"][p] * 1.944, 0)
        p8 = pe.parametres("foil_moyen"); Lm = (p8["immersion"] - p8["fus_dessous"] - p8["fus_haut"]) / 1000
        n["gainBordNewton"] = f((B["lu_1.2"]["CD"] - B["lu_0.3"]["CD"]) * 32000 * 0.12 * Lm, 0)
        for x in K["autres"]:
            n["controleCinq"], n["controleCinqModele"] = f(x["D"], 1), f(x["D_modele"], 1)
    return n


def ecrire_nombres(n):
    with open(os.path.join(RACINE, "rapport_latex", "chiffres.tex"), "w") as g:
        g.write("% ecrit par outils/etude/synthese.py : chaque nombre du texte vient des calculs\n")
        for k in sorted(n):
            x = n[k]
            g.write("\\newcommand{\\%s}{%s}\n" % (k, "$%s$" % x.replace(",", "{,}") if x[0] in "+-" else x))


def main():
    v = validation()
    S = dict(validation=v, criteres=criteres(v) if len(v["points"]) == 6 else [], bande=json.load(open(os.path.join(RACINE, "donnees", "bande.json"))), convergence={}, foil=foil())
    N3 = ["naca_h3.09_a+4.0" + x for x in ("_grossier", "", "_fin")]
    if all(os.path.exists(os.path.join(pe.cas(c), "log.reconstructPar")) for c in N3):
        P = [point_naca(c) for c in N3]; q = pe.parametres(N3[0]); k = 0.5 * RHO * q["vitesse"] ** 2 * q["aile_S"] * 1e-4; n = [mailles(c) for c in N3]
        S["convergence"]["naca"] = {g: maillages([p[c] * k for p in P], n) for g, c in (("L", "CL"), ("D", "CD"))}
        S["convergence"]["naca"]["profil"] = [p["CD"] - 0.0837 * p["CL"] ** 2 for p in P]
    for a in ("2", "8"):
        S["convergence"]["foil" + a] = S["foil"]["convergence"][a]
    if "foil_moyen" in S["foil"]["configs"]:
        d = eq.lire()["foil_moyen"]; F = eq.Foil(d["P"], d["V"][8.0])
        S["foil"]["vol_fin"] = [dict(V=float(x), alpha=F.incidence(d["P"]["masse"] * G / (0.5 * RHO * x * x * F.S))) for x in np.arange(5, 19.01, 0.25)]
    S["nombres"] = nombres(S)
    ecrire_nombres(S["nombres"])
    with open(os.path.join(RACINE, "donnees", "synthese.json"), "w") as f:
        json.dump(S, f, indent=1, default=lambda x: x.item() if hasattr(x, "item") else x.tolist())
    tableaux(S)
    return S


if __name__ == "__main__":
    S = main()
    for q in S["validation"]["points"]:
        print({k: round(x, 5) for k, x in q.items()})
    for c in S["criteres"]:
        print(c["nom"], "tenu" if c["tenu"] else "NON TENU", round(c["valeur"], 4), [round(x, 4) for x in c.get("tous", [])], round(c.get("mesure", 0), 4))
    for k, q in S["convergence"].items():
        for g, x in (q or {}).items():
            if isinstance(x, dict):
                print(k, g, x)
