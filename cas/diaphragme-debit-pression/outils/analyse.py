#!/usr/bin/env python3
"""
analyse.py -- rassemble tous les calculs et les compare aux références ; écrit resultats/synthese.json.

Convention : ecart = calcul/référence - 1. L'incertitude numérique d'un point de la campagne vaut
1,25 |C(f = 1) - C(f = 1/2)| (ordre 1, le plus prudent des ordres observés) ; elle est comparée, au point
de référence, à celle que donnent cinq maillages (gci.py).
"""
import json
import os
import re

import numpy as np

import gci
import reference as R

ICI = os.path.dirname(os.path.abspath(__file__)); RACINE = os.path.dirname(ICI); CALC = os.path.join(RACINE, "calculs")
PLAQUES = {"1B": 0.21653, "2C": 0.37140, "3B": 0.49468, "4B": 0.55656, "5B": 0.64941, "6B": 0.74221}
BR = PLAQUES["3B"]


def params(nom):
    return json.load(open(os.path.join(CALC, nom, "parametres.json")))


def presque(nom):
    """Calcul arrêté au nombre maximal d'itérations, mais dont dp(D, D/2) ne dérive plus que de 0,1 % au plus d'une fenêtre de
    500 itérations à la suivante, sans battement de plus de 0,5 % : utilisable pour comparer des modèles."""
    import cas
    h = cas.suivi(os.path.join(CALC, nom)); i = h[:, 0]; q = h[:, 1] - h[:, 2]; a, b = q[i > i[-1] - 500], q[(i > i[-1] - 1000) & (i <= i[-1] - 500)]
    return bool(len(a) > 5 and len(b) > 5 and abs(a.mean()/b.mean() - 1) < 1e-3 and np.ptp(np.r_[a, b]) < 5e-3*a.mean())


def nut_amont(nom):
    """Viscosité turbulente moyenne, rapportée à la viscosité moléculaire, là où le courant accélère vers l'arête :
    0,25 D en amont de la plaque, de r = 0,15 D au rayon de l'orifice."""
    import cas, maillage as M
    q = os.path.join(CALC, nom); p = {**cas.DEFAUT, **params(nom)}; tr = M.treillis(p); P = tr["P"]; fl = tr["fluide"]
    c = 0.25*(P[:-1, :-1] + P[1:, :-1] + P[:-1, 1:] + P[1:, 1:]); x, r = c[..., 0][fl], c[..., 1][fl]
    nut = cas.lire_interne(os.path.join(q, cas.dernier(q), "nut"), int(fl.sum()))*p["Re"]
    return float(nut[(x > -0.25) & (x < 0) & (r > 0.15) & (r < 0.5*p["beta"])].mean())


def moyenne_air(nom, r):
    """
    Calcul d'air qui oscille sans converger : C.eps et dp/p1 tirés de la moyenne des sondes sur la seconde moitié des
    itérations, si l'oscillation reste petite (moins de 3 % crête à crête sur dp) et que sa moyenne ne dérive plus (0,3 %
    d'un quart à l'autre). Sinon None : le calcul est écarté.
    La vitesse d'entrée est imposée : le débit massique suit la masse volumique d'entrée, donc la pression amont (G/p1
    est le même à 0,02 % près à f = 1/2 et à f = 1). Il est ramené à la pression amont moyenne, comme la masse
    volumique à chaque prise. Avec un débit imposé, compressible.py a déjà pris la moyenne des sondes.
    """
    import cas
    h = cas.suivi(os.path.join(CALC, nom))
    if len(h) < 100:
        return None
    w = h[h[:, 0] > 0.5*h[-1, 0]]; v = w[:, 1] - w[:, 2]; m = len(v)//2
    if np.ptp(v) > 0.03*v.mean() or abs(v[:m].mean()/v[m:].mean() - 1) > 3e-3:
        return None
    s = dict(r, moyenne_sondes=True, cycle_DD2=float(np.ptp(v)/v.mean()))
    if params(nom).get("debit_impose"):
        return s
    P = float(w[:, 1].mean())/r["p1"]                                 # débit moyen / débit du champ final
    s.update(Re=r["Re"]*P, G=r["G"]*P, p1=float(w[:, 1].mean()))
    for k, (i, j) in dict(DD2=(1, 2), bride=(3, 4)).items():
        d = float((w[:, i] - w[:, j]).mean()); q = d/r["dp_" + k]; Pk = float(w[:, i].mean())/(r["dp_" + k]/r["dpp1_" + k])
        c = P/np.sqrt(q*Pk)                                            # C.eps = G/sqrt(2 rho1 dp), rho1 suit la prise amont
        s["Ceps_" + k] = r["Ceps_" + k]*c; s["dp_" + k] = d; s["dpp1_" + k] = r["dpp1_" + k]*q/Pk
        if k == "bride":                                               # l'angle suit la bride
            s["Ceps_coin"] = r["Ceps_coin"]*c; s["dp_coin"] = r["dp_coin"]*q; s["dpp1_coin"] = r["dpp1_coin"]*q/Pk
    return s


def noms(motif):
    return sorted(n for n in os.listdir(CALC) if re.fullmatch(motif, n) and os.path.exists(os.path.join(CALC, n, "resultats.json")))


def point(base):
    """Résultat au meilleur niveau de la campagne (m, sinon g) avec son incertitude numérique relative."""
    m, g = gci.resultat(base + "_m"), gci.resultat(base + "_g"); r = m or g
    if not r:
        return None
    r = dict(r, niveau="m" if m else "g", base=base)
    for c in ("C_DD2", "C_bride", "C_coin", "K"):
        r["U_" + c] = 1.25*abs(m[c]/g[c] - 1) if m and g else None
    return r


def rampant(beta, e):
    """C aux prises D-D/2 dans la limite rampante : Dagan et al. (1982), orifice de longueur e en paroi infinie."""
    a = 0.5*beta; k = np.pi/4/a**3*(3 + 8*e/(np.pi*a))                  # dp/(rho V^2) = k/Re
    return lambda Re: np.sqrt(1 - beta**4)/(beta**2*np.sqrt(2*k/np.asarray(Re, float)))


def wu(Red):
    """Corrélation empirique de Wu et al. (2002), Re sur le diamètre et la vitesse de l'orifice."""
    s = np.sqrt(Red); return 0.61*(1 + 1.07*np.exp(-0.126*s) - 2.07*np.exp(-0.246*s))


def groupes(plaque):
    """Essais NIST d'une plaque regroupés par palier de débit : Re moyen, C moyen, dispersion."""
    n = R.nist(); k = n["plaque"] == plaque; Re, C = n["Re"][k], n["C"][k]; o = np.argsort(Re); Re, C = Re[o], C[o]
    s = np.r_[0, np.flatnonzero(np.diff(np.log(Re)) > 0.2) + 1, len(Re)]
    return [dict(Re=float(Re[a:b].mean()), C=float(C[a:b].mean()), n=int(b - a), s=float(C[a:b].std(ddof=1)) if b - a > 1 else None) for a, b in zip(s[:-1], s[1:])]


def courbe(pl, tag):
    """Points d'une branche (T : k-omega SST, L : laminaire) d'une plaque, triés par Reynolds."""
    P = [point(n[:-2]) for n in noms(f"{tag}{pl}_.*_g")]; P = [p for p in P if p]
    if pl == "3B" and tag == "T":
        r = point("R3B_1e5"); P += [r] if r else []
    return sorted(P, key=lambda p: p["Re"])


def lire_csv(nom):
    """Fichier de donnees/ : lignes « # » sautées, première ligne restante = noms des colonnes ; dict de tableaux."""
    L = [l.strip().split(",") for l in open(os.path.join(RACINE, "donnees", nom)) if l.strip() and l[0] != "#"]
    return {c: np.array([float(l[i]) for l in L[1:]]) for i, c in enumerate(L[0])}


def essai_laminaire():
    """Essai à l'huile de 2023 (orifice cylindrique, prises d'angle) : Re et C des 36 points, et lissage C(ln Re) du troisième degré."""
    m = np.array([[float(x) for x in l.split(",")] for l in open(os.path.join(RACINE, "donnees", "orifice_laminaire_2023.csv")) if l[0] != "#"])
    q = np.polyfit(np.log(m[:, 4]), m[:, 5], 3); return m[:, 4], m[:, 5], lambda Re: np.polyval(q, np.log(Re))


def exporter(S):
    """Coefficients calculés, un point par ligne : resultats/coefficients.csv (lu aussi par debit.py)."""
    L = ["# Coefficients calculés, diaphragme à arête vive, alésage de longueur 0,02 D ; prises D et D/2, bride (D = 102,67 mm), angle", "# modele : lam = laminaire stationnaire, lam_inst = laminaire instationnaire moyenné, sst = k-omega SST",
         "plaque,beta,Re_D,Re_d,modele,C_DD2,C_bride,C_coin,K,K_iso"]
    for pl, q in S["plaques"].items():
        for d in q["laminaire"] + q["sst"]:
            tag = "sst" if d in q["sst"] else "lam_inst" if d.get("instationnaire") else "lam"
            if tag == "lam" and not d["converge"]:                     # calcul stationnaire qui oscille, sans reprise instationnaire
                continue
            L.append(f"{pl},{q['beta']},{d['Re']:.6g},{d['Re']/q['beta']:.6g},{tag}," + ",".join("" if d.get(k) is None else f"{d[k]:.6g}" for k in ("C_DD2", "C_bride", "C_coin", "K", "K_iso")))
    open(os.path.join(RACINE, "resultats", "coefficients.csv"), "w").write("\n".join(L) + "\n")


def main():
    S = {}
    # --- vérification
    S["gci"] = {b: {c: g for c in ("C_DD2", "C_bride", "C_coin", "K", "Cc", "x_recol") if (g := gci.famille(b, c))}
                for b in ("R3B_1e5", "V_limlin", "T3B_1e4", "T3B_1e6", "T1B_4p06e4", "T6B_3p17e5", "L3B_10", "L3B_200")}
    ref = gci.resultat("R3B_1e5_m"); S["reference"] = ref
    if ref:
        S["sensibilites"] = {n[2:-2]: {c: gci.resultat(n)[c]/ref[c] - 1 for c in ("C_DD2", "C_bride", "C_coin", "K")} for n in noms(r"V_.*_m")}
    # --- courbes
    S["plaques"] = {}
    for pl, b in PLAQUES.items():
        q = dict(beta=b, essais=groupes(pl)); S["plaques"][pl] = q
        for tag, cle in (("T", "sst"), ("L", "laminaire")):
            L = []
            for r in courbe(pl, tag):
                d = {k: r[k] for k in ("base", "niveau", "Re", "C_DD2", "C_bride", "C_coin", "K", "K_iso", "Cc", "x_recol", "dp_DD2", "dp_bride", "U_C_DD2", "U_C_bride", "U_K", "converge") if k in r}
                if tag == "T":
                    for k in ("DD2", "bride", "coin"):
                        d["iso_" + k] = float(R.rhg(b, r["Re"], k)); d["ecart_iso_" + k] = r["C_" + k]/d["iso_" + k] - 1
                    t, Ki = R.perte_iso(b, d["iso_DD2"]); d["K_iso_norme"] = float(Ki)
                    e = [g for g in q["essais"] if abs(np.log(g["Re"]/r["Re"])) < 0.04]
                    if e:                                              # essai ramené au Reynolds du calcul par la pente ISO
                        c = e[0]["C"]*float(R.rhg(b, r["Re"], "bride")/R.rhg(b, e[0]["Re"], "bride"))
                        d["nist"], d["ecart_nist"], d["iso_nist"] = c, r["C_bride"]/c - 1, d["iso_bride"]/c - 1
                L.append(d)
            q[cle] = L
    v = [d for q in S["plaques"].values() for d in q["sst"] if "ecart_nist" in d]
    if v:
        x = np.array([d["ecart_nist"] for d in v]); y = np.array([d["iso_nist"] for d in v])
        S["validation"] = dict(n=len(v), moyen=float(x.mean()), rms=float(np.sqrt((x**2).mean())), max=float(x[np.argmax(np.abs(x))]),
                               iso_moyen=float(y.mean()), iso_rms=float(np.sqrt((y**2).mean())), dans_incertitude_iso=int(sum(abs(d["ecart_nist"]) <= 0.01*float(R.u_iso(S["plaques"][p]["beta"], d["Re"])) for p, q in S["plaques"].items() for d in q["sst"] if "ecart_nist" in d)))
    # --- validation du laminaire : orifice cylindrique L = d
    Re, Cm, lisse = essai_laminaire(); S["orifice_laminaire"] = dict(dispersion=float(np.std(Cm/lisse(Re) - 1)), points=[])
    for n in noms(r"G_\d+_g"):
        q = point(n[:-2]); x = gci.resultat(n[:-2] + "_plat_g"); g = gci.resultat(n); i = gci.resultat("I" + n)
        if i:                                                          # stationnaire non convergé : calcul instationnaire, devenu stationnaire
            q = dict(q, C_coin=i["C_coin"], niveau="g", U_C_coin=None)
        S["orifice_laminaire"]["points"].append(dict(Re=q["Re"], C=q["C_coin"], niveau=q["niveau"], U=q["U_C_coin"], essai=float(lisse(q["Re"])), ecart=q["C_coin"]/float(lisse(q["Re"])) - 1, converge=q["converge"], instationnaire=bool(i),
                                                     profil_plat=x["C_coin"]/g["C_coin"] - 1 if x else None))
    S["orifice_laminaire"]["points"].sort(key=lambda d: d["Re"])
    # --- limite rampante
    S["rampant"] = []
    for n in noms(r"S_.*_g"):
        r = point(n[:-2]); p = params(n); b, e = r["beta"], p["e"]
        S["rampant"].append(dict(beta=b, niveau=r["niveau"], K_reduit=r["K"]*r["Re"]*b**3/(12*np.pi), dagan=1 + 16*e/(3*np.pi*b), U=r["U_K"]))
    S["rampant"].sort(key=lambda d: d["beta"])
    # --- arête usée, épaisseur, modèles
    S["usure"] = {}
    for pl, viv in (("3B", "U3B_vive_m"), ("1B", "U1B_vive_m"), ("6B", "U6B_vive_m")):
        r0 = gci.resultat(viv)
        if r0:
            S["usure"][pl] = dict(C0=r0["C_DD2"], Re=r0["Re"], points=sorted([dict(r_d=params(n)["rayon"], dC=gci.resultat(n)["C_DD2"]/r0["C_DD2"] - 1, dK=gci.resultat(n)["K"]/r0["K"] - 1, Cc=gci.resultat(n)["Cc"])
                                                                              for n in noms(rf"U{pl}_r.*_m")], key=lambda d: d["r_d"]))
    if ref:
        S["epaisseur"] = [dict(e=params(n)["e"], E=params(n).get("E"), dC=gci.resultat(n)["C_DD2"]/ref["C_DD2"] - 1, dK=gci.resultat(n)["K"]/ref["K"] - 1, C=gci.resultat(n)["C_DD2"], K=gci.resultat(n)["K"]) for n in noms(r"E3B_.*_m")]
        r1 = gci.resultat("T1B_6p82e4_m")
        S["epaisseur_1B"] = [dict(e=params(n)["e"], dC=gci.resultat(n)["C_DD2"]/r1["C_DD2"] - 1, dK=gci.resultat(n)["K"]/r1["K"] - 1) for n in noms(r"E1B_.*_m")]
        iso, essai = {k: float(R.rhg(BR, 1e5, k)) for k in ("DD2", "bride", "coin")}, None
        g = groupes("3B"); essai = float(np.interp(np.log(1e5), np.log([a["Re"] for a in g]), [a["C"] for a in g])); Ki = float(R.perte_iso(BR, iso["DD2"])[1])
        S["modeles"] = [dict(nom=re.sub(r"^M3B_|_m$", "", n), C=r["C_DD2"], C_bride=r["C_bride"], K=r["K"], x_recol=r.get("x_recol"), Cc=r["Cc"], ecart_nist=r["C_bride"]/essai - 1,
                             ecart_iso=r["C_DD2"]/iso["DD2"] - 1, ecart_K=r["K"]/Ki - 1, converge=r["converge"] or presque(n), converge_strict=r["converge"], nut_amont=nut_amont(n),
                             iterations=r["iterations"]) for n in ["R3B_1e5_m"] + noms(r"M3B_.*_m") for r in [gci.resultat(n)]]
        ab = json.load(open(os.path.join(CALC, "abandons.json"))) if os.path.exists(os.path.join(CALC, "abandons.json")) else {}
        S["modeles"] += [dict(nom=re.sub(r"^M3B_|_m$", "", n), converge=False, diverge=True, motif=m) for n, m in ab.items() if n.startswith("M3B_")]
        S["point_reference"] = dict(iso=iso, essai=essai, K_iso=Ki, K_idelchik=float(R.idelchik(BR)))
    # --- air : facteur de détente, rapporté au calcul incompressible du même maillage au même Reynolds
    S["detente"], S["detente_ecartes"] = [], []
    for n in noms(r"C(3B|1B|6B)_.*_[gm]"):
        pl, niv = n[1:3], n[-1]; r = gci.resultat(n)
        if not r["converge"]:
            r = moyenne_air(n, r)
        if not r:                                                      # beta = 0,742 : la marche en pas de temps local oscille sans converger
            r = gci.resultat(n); S["detente_ecartes"].append(dict(nom=n, cycle=r.get("cycle_DD2"), iterations=r["iterations"])); continue
        T = [(gci.resultat(m)["Re"], gci.resultat(m)) for m in noms(rf"(T{pl}_.*|R{pl}_1e5)_{niv}")]; T.sort(key=lambda t: t[0]); x = np.log([t[0] for t in T])
        d = dict(plaque=pl, niveau=niv, beta=r["beta"], Re=r["Re"], Mach=r["Mach_max"], converge=r["converge"], ecart_debit=r["ecart_debit"],
                 moyenne_sondes=bool(r.get("moyenne_sondes")), cycle=r.get("cycle_DD2"))
        for k in ("DD2", "bride", "coin"):
            c = float(np.interp(np.log(r["Re"]), x, [t[1]["C_" + k] for t in T])); d["dpp1_" + k] = r["dpp1_" + k]
            d["eps_" + k] = r["Ceps_" + k]/c; d["eps_iso_" + k] = float(R.detente(r["beta"], r["dpp1_" + k]))
        S["detente"].append(d)
    # --- instationnaire
    S["instationnaire"] = []
    for n in noms(r"I3B_.*_g"):
        r = gci.resultat(n); s = gci.resultat(params(n)["init"])
        S["instationnaire"].append(dict(nom=n, Re=r["Re"], C=r["C_DD2"], C_stat=s["C_DD2"], K=r["K"], K_stat=s["K"], ecart_type=r["ecart_type_dp_DD2"], ecart_type_K=r["ecart_type_K"], moyenne={k: r[k] for k in ("C_DD2", "C_bride", "C_coin", "K", "K_iso") if k in r}, frequence=r["frequence"], moities=r["moities_DD2"], moities_K=r["moities_K"]))
    inst = {round(d["Re"]): d["moyenne"] for d in S["instationnaire"] if "_L" in d["nom"]}
    for d in S["plaques"]["3B"]["laminaire"]:                          # le calcul instationnaire, devenu stationnaire, remplace celui qui oscille
        if not d["converge"] and round(d["Re"]) in inst:
            m = inst[round(d["Re"])]; d.update(m, instationnaire=True, U_C_DD2=None, dp_DD2=(1 - BR**4)/(2*m["C_DD2"]**2*BR**4))
    os.makedirs(os.path.join(RACINE, "resultats"), exist_ok=True)
    json.dump(S, open(os.path.join(RACINE, "resultats", "synthese.json"), "w"), indent=1, ensure_ascii=False); exporter(S)
    return S


if __name__ == "__main__":
    S = main()
    for b, g in S["gci"].items():
        for c in g:
            print("%-11s %-8s ordre %.2f%s  limite %.5f  U(m) %.2f %%" % (b, c, g[c]["p"], "" if g[c]["fiable"] else "*", g[c]["phi0"], 100*g[c]["U_rel"].get("m", np.nan)))
    for k, d in S.get("sensibilites", {}).items():
        print("  %-8s" % k, " ".join("%s %+.3f %%" % (c, 100*x) for c, x in d.items()))
    for pl, q in S["plaques"].items():
        for d in q["laminaire"] + q["sst"]:
            print("%s Re %9.0f %s C %.5f ±%s K %.3f  iso %s  nist %s" % (pl, d["Re"], d["niveau"], d["C_DD2"], "%.2f %%" % (100*d["U_C_DD2"]) if d["U_C_DD2"] is not None else "-", d["K"],
                  "%+.2f %%" % (100*d["ecart_iso_DD2"]) if "ecart_iso_DD2" in d else "-", "%+.2f %%" % (100*d["ecart_nist"]) if "ecart_nist" in d else "-"))
    for k in ("validation", "rampant", "usure", "epaisseur", "modeles", "detente", "instationnaire"):
        if S.get(k):
            print(k, json.dumps(S[k], ensure_ascii=False)[:1500])
