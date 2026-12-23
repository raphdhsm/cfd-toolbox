#!/usr/bin/env python3
"""
nombres.py -- écrit rapport_latex/nombres.tex : chaque nombre du rapport vient de resultats/synthese.json.

    python3 nombres.py            échoue si un nombre manque
    python3 nombres.py --partiel  met « ?? » à la place des nombres pas encore calculés
"""
import json
import os
import re
import sys

import numpy as np

import analyse as A
import gci
import reference as R

ICI = os.path.dirname(os.path.abspath(__file__)); RACINE = os.path.dirname(ICI); TEX = os.path.join(RACINE, "rapport_latex")
S = json.load(open(os.path.join(RACINE, "resultats", "synthese.json"))); N = {}; PLAN = json.load(open(os.path.join(A.CALC, "plan.json")))
ABANDONS = json.load(open(os.path.join(A.CALC, "abandons.json"))) if os.path.exists(os.path.join(A.CALC, "abandons.json")) else {}   # lancés, divergés
BR, PL = A.BR, A.PLAQUES
D, (RHO, MU) = R.D_NIST, (float(v) for v in R.eau(20.0)); NU = MU/RHO


def fr(x, n=2):
    """Nombre à la française : virgule décimale, espace fine entre les milliers."""
    s = f"{abs(x):.{n}f}"; e, _, d = s.partition("."); e = re.sub(r"(?<=\d)(?=(\d{3})+$)", r"\\,", e) if len(e) > 3 else e
    return ("$-$" if x < 0 and float(s) else "") + e + ("," + d if d else "")


def sg(x, n=2):
    """Nombre avec son signe."""
    s = fr(abs(x), n); return ("$-$" if x < 0 else "$+$") + s if float(f"{abs(x):.{n}f}") else s


pc = lambda x, n=2: sg(100*x, n)                                       # écart relatif en %, avec signe
pa = lambda x, n=2: fr(100*abs(x), n)                                  # écart relatif en %, en valeur absolue
sig = lambda x, k=3: fr(x, max(0, k - 1 - int(np.floor(np.log10(abs(x))))))   # k chiffres significatifs


def puis(x, k=0):
    """Notation 1,2.10^5."""
    e = int(np.floor(np.log10(x))); m = x/10**e; return (f"${fr(m, k)}\\cdot10^{{{e}}}$" if round(m, k) != 1 else f"$10^{{{e}}}$").replace("$-$", "-")


def ligne(*c):
    return " & ".join(c) + r" \\"


def bloc(f):
    try:
        N.update({k: v for k, v in f().items()})
    except Exception as ex:                                            # calculs pas encore faits
        MANQUE.append(f"{f.__name__} : {type(ex).__name__} {ex}")


MANQUE = []
r = gci.resultat
C = lambda n, c="C_DD2": r(n)[c]


def cas():
    n = R.nist(); L = []
    for pl, b in PL.items():
        k = n["plaque"] == pl; Re = n["Re"][k]; m = float(R.re_min_iso(b)); L.append(ligne(pl, fr(b, 4), str(int(k.sum())), f"{fr(round(Re.min(), -2), 0)} à {fr(round(Re.max(), -2), 0)}", fr(m, 0)))
    pr = lambda f, Re: 1/np.sqrt(f) - (2*np.log10(Re*np.sqrt(f)) - 0.8); d = {}
    from scipy.optimize import brentq
    for Re, cle in ((1e5, "f-1e5"), (1e6, "f-1e6"), (3e3, "f-3e3"), (1e4, "f-1e4")):
        q = json.load(open(os.path.join(A.CALC, "_conduites", f"kOmegaSST_Re{Re:.6g}", "profil.json"))); f0 = brentq(pr, 0.004, 0.1, args=(Re,)); d[cle] = pc(q["f"]/f0 - 1, 1)
    d["f-1e4-abs"] = d["f-1e4"].replace("$+$", "")
    return {"table-plaques": "\n".join(L), "n-essais": str(len(n["C"])), "mailles-ref": fr(r("R3B_1e5_m")["ncell"], 0), "n-calculs": str(len(PLAN) + len(ABANDONS)), **d}


def verification():
    F = [r(f"R3B_1e5_{s}") for s in "gimhf"]; c = [q["C_DD2"] for q in F]; k = [q["K"] for q in F]; m = r("R3B_1e5_m"); s = S["sensibilites"]
    T = [("maille d'arête $\\times 2$", "de4"), ("maille d'arête $/\\,2$", "de1"), ("maille de paroi $\\times 2$ ($y^+ \\approx 1$)", "yp1"), ("maille de paroi $/\\,2$ ($y^+ \\approx 0,25$)", "yp025"), ("amont porté à $8\\,D$", "Lam8"),
         ("aval porté à $40\\,D$", "Lav40"), ("secteur de 2° au lieu de 5°", "ang2"), ("convection \\code{limitedLinear}", "limlin"), ("k, $\\omega$ en amont du 1\\ier{} ordre", "turbup")]
    L = [ligne(t, pc(s[n]["C_DD2"]), pc(s[n]["K"])) for t, n in T]
    U = [(d["U_C_DD2"], d["base"]) for q in S["plaques"].values() for d in q["sst"] if d.get("U_C_DD2") is not None and d.get("converge")]; V = [(d["U_C_DD2"], d["base"]) for q in S["plaques"].values() for d in q["laminaire"] if d.get("U_C_DD2") is not None]
    return {"mailles-g": fr(F[0]["ncell"], 0), "mailles-f": fr(F[-1]["ncell"], 0), "C-min5": fr(min(c), 4), "C-max5": fr(max(c), 4), "C-etendue5": pa(max(c)/min(c) - 1), "K-etendue5": pa(max(k)/min(k) - 1), "U-eca": fr(100*gci.famille("R3B_1e5", "C_DD2")["U_rel"]["m"], 2), "vive-ctrl": pa(gci.resultat("U3B_vive_m")["C_DD2"]/gci.resultat("T3B_2p2e5_m")["C_DD2"] - 1), "C-ref": fr(m["C_DD2"], 4), "K-ref": fr(m["K"], 2),
            "de-extra": fr(100*(s["de1"]["C_DD2"] + s["de1"]["C_DD2"]/(-s["de4"]["C_DD2"]/s["de1"]["C_DD2"] - 1)), 1), "de4-C": pa(s["de4"]["C_DD2"]), "de1-C": pa(s["de1"]["C_DD2"]), "table-reglages": "\n".join(L), "U-sst-max": fr(100*max(U)[0]/1.25, 2), "U-lam-max": fr(100*max(V)[0]/1.25, 2)}


def controle_f2():
    d = {}
    for b in ("T3B_1e4", "T3B_1e6", "T1B_4p06e4", "T6B_3p17e5", "L3B_10", "L3B_200"):
        d[b] = r(b + "_f")["C_DD2"]/r(b + "_m")["C_DD2"] - 1
    m = max(d.values(), key=abs); return {"f2-max": pa(m), **{"f2-" + b: pc(v) for b, v in d.items()}}


def rampant():
    """Écart à la solution exacte de l'orifice en paroi infinie (Dagan), aux deux niveaux de maillage pour beta = 0,05."""
    e = lambda n: r(n)["K"]*r(n)["Re"]*r(n)["beta"]**3/(12*np.pi)/(1 + 16*A.params(n)["e"]/(3*np.pi*r(n)["beta"])) - 1; d = {round(q["beta"], 3): q["K_reduit"]/q["dagan"] - 1 for q in S["rampant"]}
    return {"ramp-g": pa(e("S_0p05_g")), "ramp-m": pa(e("S_0p05_m")), "ramp-0p5": pa(d[0.5], 0), "ramp-0p7": pa(d[0.7], 0), "ramp-0p2": pa(d[0.2], 0)}


def validation():
    v = S["validation"]; L = []; E = []
    for pl, q in S["plaques"].items():
        T = [d for d in q["sst"] if "ecart_nist" in d]; a = [d["ecart_nist"] for d in T]; b = [d["iso_nist"] for d in T]; E += a
        L.append(ligne(pl, fr(q["beta"], 3), str(len(T)), pc(np.mean(a)), f"{pc(min(a))} à {pc(max(a))}", pc(np.mean(b)), fr(float(R.u_iso(q["beta"], 1e5)), 2)))
    q3 = {round(d["Re"]): d for d in S["plaques"]["3B"]["sst"]}; w = [d["ecart_iso_DD2"] for d in q3.values() if d["Re"] >= 5e3]
    b6 = {round(d["Re"]): d for d in S["plaques"]["6B"]["sst"]}
    return {"n-valid": str(v["n"]), "n-valid-iso": str(v["dans_incertitude_iso"]), "ecart-moyen": pc(v["moyen"]), "ecart-moyen-abs": pa(v["moyen"]), "ecart-rms": pa(v["rms"]), "ecart-max": pc(v["max"]), "iso-rms": pa(v["iso_rms"]), "table-validation": "\n".join(L),
            "3B-iso-min": pc(min(w)), "3B-iso-max": pc(max(w)), "3B-iso-3000": pc(q3[3000]["ecart_iso_DD2"]), "6B-iso-1e4": pc(b6[10000]["ecart_iso_DD2"], 1), "5B-iso-1e4": pc({round(d["Re"]): d for d in S["plaques"]["5B"]["sst"]}[10000]["ecart_iso_DD2"], 1),
            "xrecol-3B": fr(r("R3B_1e5_m")["x_recol"], 2)}


def prises():
    """Effet de la position des prises : part amont (angle -> D) et part aval (angle -> D/2), calcul et norme."""
    import depouille as Dp
    n, b = "R3B_1e5_m", BR; c = Dp.Champs(n); P, x = c.lire("p")[:, -1], c.x[:, -1]; i0, i1 = c.tr["i0"], c.tr["i1"]
    am = lambda X: np.interp(X, x[:i0], P[:i0]); av = lambda X: np.interp(X, x[i1:], P[i1:]); f = lambda dp: 1/np.sqrt(dp); d0 = f(am(0.0) - av(0.0)); C0 = float(R.rhg(b, 1e5, "coin"))
    return {"prise-am": pc(f(am(-1.0) - av(0.0))/d0 - 1), "prise-av": pc(f(am(0.0) - av(0.5))/d0 - 1), "prise-am-iso": pc(float(R.rhg(b, 1e5, (1.0, 0.0)))/C0 - 1), "prise-av-iso": pc(float(R.rhg(b, 1e5, (0.0, 0.47)))/C0 - 1)}


def perte():
    d = {}; L = []
    for pl, q in S["plaques"].items():
        T = [e for e in q["sst"] if e["Re"] >= 5e4]; a = [e["K_iso"]/e["K_iso_norme"] - 1 for e in T]; s = [e["K"]/e["K_iso_norme"] - 1 for e in T]; m = min(T, key=lambda e: abs(np.log(e["Re"]/1e5)))
        d[f"part-{pl}"] = fr(100*m["K_iso"]/(2*m["dp_DD2"]), 0); d[f"double-{pl}"] = pa(m["K"]/m["K_iso"] - 1, 0)
        d[f"perte-{pl}-min"], d[f"perte-{pl}-max"] = pc(min(a), 1), pc(max(a), 1); dw, _ = R.perte_iso(q["beta"], m["iso_DD2"])
        L.append(ligne(pl, fr(q["beta"], 3), sig(m["K_iso"]), sig(m["K_iso_norme"]), pc(m["K_iso"]/m["K_iso_norme"] - 1, 1), sig(m["K"]), fr(100*m["K_iso"]/(2*m["dp_DD2"]), 0)))
    x = np.linspace(0.2, 0.75, 50); i = R.idelchik(x)/R.perte_iso(x, R.rhg(x, 1e5))[1] - 1
    t = [e["K_iso"]/e["K_iso_norme"] - 1 for pl, q in S["plaques"].items() if pl != "6B" for e in q["sst"] if e["Re"] >= 5e4]
    return {**d, "table-perte": "\n".join(L), "perte-max-065": pa(max(t, key=abs), 1), "idelcik-min": pc(i.min(), 1), "idelcik-max": pc(i.max(), 1)}


def bas():
    P = S["orifice_laminaire"]["points"]; e = [q["ecart"] for q in P]; f = sorted(abs(q["profil_plat"]) for q in P if q["profil_plat"] is not None); L = {round(d["Re"]): d for d in S["plaques"]["3B"]["laminaire"]}
    if any(q["profil_plat"] > 0 for q in P if q["profil_plat"] is not None):
        raise ValueError("le profil plat augmente C : revoir le texte")
    T = []
    for Re in (1, 3, 10, 30, 100, 300):
        c = []
        for pl, q in S["plaques"].items():
            d = next((d for d in q["laminaire"] if round(d["Re"]) == Re), None); v = "--" if d is None else fr(d["C_DD2"], 3); c.append(f"{v}$^*$" if d and d.get("instationnaire") else f"({v})" if d and not d["converge"] else v)
        T.append(ligne(str(Re), *c))
    m = max(L.values(), key=lambda d: d["C_DD2"]); x = np.geomspace(1, 1e4, 4000); w = A.wu(x/BR)*np.sqrt(1 - BR**4); iso = lambda Re: float(R.rhg(BR, Re)); ref = r("R3B_1e5_m"); sst = {round(d["Re"]): d for d in S["plaques"]["3B"]["sst"]}
    cm = {f"Cmax-{pl}": fr(max(d["C_DD2"] for d in q["laminaire"] if d["converge"]), 2) for pl, q in S["plaques"].items()}
    ei = {f"iso-prol-{k}": pc(iso(k)/(L.get(k) or sst.get(k))["C_DD2"] - 1, 0 if k < 1000 else 1) for k in (200, 500, 1000, 2000, 3000)}
    ei |= {f"iso-sur-{k}": fr(100*(iso(k)/L[k]["C_DD2"] - 1), 0) for k in (200, 500)}           # surestimation, sans signe
    return {"lam-min": pc(min(e), 1), "lam-max": pc(max(e), 1), "lam-disp": pa(S["orifice_laminaire"]["dispersion"], 1), "plat-min": fr(100*f[0], 1), "plat-max": fr(100*f[-1], 1), "table-bas": "\n".join(T), "dagan-1": pa(L[1]["C_DD2"]/float(A.rampant(BR, 0.02)(1.0)) - 1, 0),
            "Cc-200": fr(L[200]["Cc"], 2), "Cc-1e5": fr(ref["Cc"], 2), "C-max-3B": fr(m["C_DD2"], 3), "C-max-gain": pa(m["C_DD2"]/ref["C_DD2"] - 1, 0), "wu-max": fr(w.max(), 2), "wu-Re": fr(x[np.argmax(w)], 0), "C-2000": fr(L[2000]["C_DD2"], 3), "C-3000": fr(sst[3000]["C_DD2"], 3), **cm, **ei}


def usage():
    import debit
    nu, rho, dp = 380e-6, 970.0, 8000.0; q = debit.resoudre(BR, D, rho, nu, dp=dp); v = lambda C: 3600*np.pi/4*D**2*C*BR**2/np.sqrt(1 - BR**4)*np.sqrt(2*dp/rho); V = 0.8
    for _ in range(100):
        V = v(float(R.rhg(BR, V*D/nu)))/3600/(np.pi/4*D**2)
    Ce = float(R.rhg(BR, 1e5)); return {"ex-nu": "380", "ex-rho": "970", "ex-dp": "8", "ex-Ceau": fr(Ce, 3), "ex-qeau": fr(v(Ce), 1), "ex-Re": fr(q["Re"], 0), "ex-Rd": fr(q["Re"]/q["C"], 0), "ex-C": fr(q["C"], 3), "ex-q": fr(3600*q["q"], 1), "ex-ecart": pa(3600*q["q"]/v(Ce) - 1, 0), "ex-ecart-iso": pa(V*np.pi/4*D**2/q["q"] - 1, 0)}


def usure():
    d = {}; T = []
    for pl, q in S["usure"].items():
        for p in q["points"]:
            d[f"usure-{pl}-{p['r_d']:g}".replace(".", "p")] = pc(p["dC"], 2 if p["r_d"] < 4e-3 else 1); d[f"usureK-{pl}-{p['r_d']:g}".replace(".", "p")] = pc(p["dK"], 1)
    P = {p["r_d"]: p for p in S["usure"]["3B"]["points"]}; d["usure-0p0004"] = pc(P[4e-4]["dC"], 2); d["usure-0p001"] = pc(P[1e-3]["dC"], 2)
    u = [p["dC"] for q in S["usure"].values() for p in q["points"] if p["r_d"] == 0.01]; d["usure-min-0p01"], d["usure-max-0p01"] = fr(100*min(u), 1), fr(100*max(u), 1)
    d["Cc-vive"] = fr(gci.resultat("U3B_vive_m")["Cc"], 3); d["Cc-r-max"] = fr(P[max(P)]["Cc"], 3); d["r-max"] = fr(max(P), 3)
    return d


def geometrie():
    """Longueur de l'alésage : écarts calculés (rapportés à e = 0,02 D), essais de l'ISO/TR 12767 interpolés aux mêmes longueurs, effet sur la validation NIST."""
    k = lambda e, ch=False: f"{e:g}".replace(".", "p") + ("-ch" if ch else "")
    d = {"ep-" + k(q["e"], bool(q["E"])): pc(q["dC"], 2) for q in S["epaisseur"]} | {"epK-" + k(q["e"], bool(q["E"])): pc(q["dK"], 1) for q in S["epaisseur"]}
    d |= {"ep1B-" + k(q["e"]): pc(q["dC"], 2) for q in S["epaisseur_1B"]}
    I = A.lire_csv("isotr12767_epaisseur.csv")
    for e in (0.031, 0.05, 0.1):
        d["ep-iso-" + k(e)] = pc(float(np.interp(e, I["Ee_D"], I["variation_C_pourcent"]))/100, 2)
    x = {q["e"]: q["dC"] for q in S["epaisseur"] if not q["E"]}; c = next((q["dC"] for q in S["epaisseur"] if q["E"]), None)
    if 0.031 in x and c is not None:
        d["e-effet-nist"] = (f"Alésage de 0,031\\,$D$, toute l'épaisseur : $C$ change de {pc(x[0.031], 2)}\\,\\% ; alésage de 0,01\\,$D$ et chanfrein : "
                             f"de {pc(c, 2)}\\,\\%, par rapport à l'alésage de 0,02\\,$D$ retenu")
    return d


MOTS = dict(enumerate(("zéro", "un", "deux", "trois", "quatre", "cinq", "six", "sept", "huit", "neuf", "dix")))   # petits nombres en toutes lettres


def modeles():
    d = {}
    for q in S["modeles"]:
        if q.get("diverge"):
            continue
        d[f"mod-{q['nom']}"] = pc(q["ecart_nist"], 1); d[f"modK-{q['nom']}"] = pc(q["ecart_K"], 1); d[f"modx-{q['nom']}"] = fr(q["x_recol"], 1) if q["x_recol"] else "--"
        d[f"modnut-{q['nom']}"] = fr(float(f"{q['nut_amont']:.2g}"), 0)       # deux chiffres significatifs
    M = [q for q in S["modeles"] if q["nom"] != "R3B_1e5"]
    if len(M) < 11:
        MANQUE.append(f"modèles de turbulence : {len(M)} sur 11"); return d
    c = [q for q in M if q["converge"]]
    d.update({"mod-n": str(len(M)), "mod-conv": MOTS.get(len(c), str(len(c))), "mod-min": pc(min(q["ecart_nist"] for q in c), 1), "mod-max": pc(max(q["ecart_nist"] for q in c), 1),
              "modK-min": pc(min(q["ecart_K"] for q in c), 0), "modK-max": pc(max(q["ecart_K"] for q in c), 0)})
    pr = [q for q in c if abs(q["ecart_nist"]) < 0.01]                  # modèles qui restent près des essais
    d.update({"mod-proches": fr(100*max(abs(q["ecart_nist"]) for q in pr), 1), "mod-n-proches": MOTS.get(len(pr), str(len(pr)))})
    return d


def air():
    """Facteur de détente : écarts à la formule de la norme, dans son domaine (dp/p1 <= 0,25) et au-delà, contrôle de maillage."""
    d = {}; e = lambda q: q["eps_DD2"]/q["eps_iso_DD2"] - 1; G = [q for q in S["detente"] if q["niveau"] == "g"]
    for q in G:
        d[f"eps-{q['plaque']}-{q['dpp1_DD2']:.2f}-g".replace(".", "p")] = f"{fr(q['eps_DD2'], 3)} / {fr(q['eps_iso_DD2'], 3)}"
    T = [q for q in G if q["plaque"] == "3B"]; T.sort(key=lambda q: q["dpp1_DD2"]); dans = [q for q in T if q["dpp1_DD2"] <= 0.255]
    m = min(dans, key=e); d.update({"air-max": pc(e(m), 2), "air-U": fr(3.5*m["dpp1_DD2"]/1.4, 2), "air-dpmax": fr(m["dpp1_DD2"], 2), "air-Ma": fr(max(q["Mach"] for q in dans), 2),
              "air-0p1": pc(e(min(T, key=lambda q: abs(q["dpp1_DD2"] - 0.1))), 2), "air-Re-min": fr(round(min(q["Re"] for q in T), -3), 0), "air-Re-max": fr(round(max(q["Re"] for q in T), -3), 0)})
    h = [q for q in T if q["dpp1_DD2"] > 0.3]
    if h:
        d.update({"air-hors": pc(e(h[0]), 1), "air-hors-dp": fr(h[0]["dpp1_DD2"], 2), "air-hors-Ma": fr(h[0]["Mach"], 2)})
    for q in G:
        if q["plaque"] == "1B":
            d[f"air-1B-{round(q['dpp1_DD2'], 2):g}".replace(".", "p")] = pc(e(q), 2)
    d["air-ecartes"] = str(len(S.get("detente_ecartes", [])))
    g = next((q for q in T if abs(q["dpp1_DD2"] - 0.2) < 0.01), None); f = next((q for q in S["detente"] if q["plaque"] == "3B" and q["niveau"] == "m"), None)
    if g and f:
        d["air-maillage"] = f"Entre $f = 1/2$ et $f = 1$, $\\varepsilon$ change de {pc(f['eps_DD2']/g['eps_DD2'] - 1, 2)}\\,\\% à $\\dpr/p_1 = 0,2$" + \
            (f" ; à $f = 1$, le calcul oscille de $\\pm${fr(50*f['cycle'], 1)}\\,\\% sur $\\dpr$ et l'on en prend la moyenne" if f.get("moyenne_sondes") else "")
    return d


def instationnaire():
    """Jets laminaires repris en instationnaire : écrit seulement si tous sont devenus stationnaires (sinon le texte est à revoir)."""
    I = [d for d in S["instationnaire"] if "_L" in d["nom"]]
    if len(I) < 4 or any(d["ecart_type"] > 2e-3 or abs(d["moities"][1]/d["moities"][0] - 1) > 5e-4 for d in I):
        MANQUE.append("jets instationnaires : pas tous finis, ou l'un n'est pas stationnaire"); return {}
    e = [abs(d["C_stat"]/d["C"] - 1) for d in I]; L = {round(d["Re"]): d for d in S["plaques"]["3B"]["laminaire"]}
    sst = {round(d["Re"]): d for d in S["plaques"]["3B"]["sst"]}; x = np.geomspace(50, 1000, 4000); c = np.array([float(R.rhg(BR, v)) for v in x])
    return {"inst-Re-max": fr(max(d["Re"] for d in I), 0), "inst-ecart-min": fr(100*min(e), 2), "inst-ecart-max": fr(100*max(e), 1),
            "raccord-ecart": fr(100*(L[2000]["C_DD2"]/sst[3000]["C_DD2"] - 1), 0), "iso-un": fr(10*round(float(x[np.argmin(abs(c - 1))])/10), 0)}


def divers():
    h = 0.0
    for n in os.listdir(A.CALC):
        f = os.path.join(A.CALC, n, "resultats.json")
        if os.path.exists(f):
            h += (json.load(open(f)).get("cpu_s") or 0)/3600
    return {"heures-cpu": fr(h, 0)}


for f in (cas, verification, controle_f2, rampant, validation, prises, perte, bas, usage, usure, geometrie, modeles, air, instationnaire, divers):
    bloc(f)

if __name__ == "__main__":
    texte = "".join(open(os.path.join(d, f)).read() for d, _, F in os.walk(TEX) for f in F if f.endswith(".tex") and f not in ("nombres.tex", "preambule.tex")); utiles = set(re.findall(r"\\nb\{([^}]*)\}", texte))
    absents = sorted(utiles - set(N)); inutiles = sorted(set(N) - utiles)
    for m in MANQUE:
        print("pas encore :", m)
    if "--partiel" in sys.argv:
        N.update({k: "??" for k in absents})
    open(os.path.join(TEX, "nombres.tex"), "w").write("% Écrit par outils/nombres.py : ne pas modifier à la main.\n" + "".join(f"\\defnb{{{k}}}{{{v}}}\n" for k, v in sorted(N.items())))
    print(len(N), "nombres écrits ;", len(absents), "absents :", " ".join(absents)[:600]); print("non utilisés :", " ".join(inutiles)[:900])
    if absents and "--partiel" not in sys.argv:
        raise SystemExit("nombres manquants")
