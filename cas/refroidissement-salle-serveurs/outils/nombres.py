#!/usr/bin/env python3
"""
nombres.py -- écrit rapport_latex/nombres.tex : chaque nombre calculé du rapport vient d'ici, sans recopie.

    python3 nombres.py            échoue si un nombre manque
    python3 nombres.py --partiel  met « ?? » à la place des nombres pas encore calculés
"""
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cas as K                                         # noqa: E402
import champs                                           # noqa: E402
import energie as E                                     # noqa: E402
import figures as F                                     # noqa: E402
import panne as PA                                      # noqa: E402
import plan as PL                                       # noqa: E402
import salle as S                                       # noqa: E402
import style as Y                                       # noqa: E402
import validation as V                                  # noqa: E402

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEX = os.path.join(RACINE, "rapport_latex")
N, MANQUE = {}, []


def fr(x, n=2):
    """Nombre à la française : virgule décimale, espace fine entre les milliers, vrai signe moins."""
    s = f"{abs(x):.{n}f}"
    e, _, d = s.partition(".")
    e = re.sub(r"(?<=\d)(?=(\d{3})+$)", r"\\,", e) if len(e) > 3 else e
    return ("$-$" if x < 0 and float(s) else "") + e + ("," + d if d else "")


def sg(x, n=2):
    """Nombre avec son signe."""
    s = fr(abs(x), n)
    return ("$-$" if x < 0 else "$+$") + s if float(f"{abs(x):.{n}f}") else s


def ligne(*c):
    return " & ".join(c) + r" \\"


def D():
    return F.D()


def salle():
    mc, mb = S.debits_clims(), S.debits_baies()
    L = [ligne(f"C{c}", fr(S.V_CLIM[c]), fr(mc[c], 3), "", fr(S.T_CLIM[c], 1)) for c in S.V_CLIM]
    L += [r"\addlinespace"] + [ligne(f"R{b}", fr(S.V_BAIE[b]), fr(mb[b], 3), fr(S.P_BAIE[b], 0), "") for b in sorted(S.V_BAIE)]
    L += [r"\addlinespace", ligne("Total C", "", fr(sum(mc.values()), 2), "", ""), ligne("Total R", "", fr(sum(mb.values()), 2), fr(sum(S.P_BAIE.values()), 0), "")]
    q = sum(v*S.AIRE_CLIM for v in S.V_CLIM.values())
    return {"table-conditions": "\n".join(L), "debit-clim": fr(round(q*3600, -2), 0), "rapport-ref": fr(sum(mc.values())/sum(mb.values()), 1),
            "rapport-ref2": fr(sum(mc.values())/sum(mb.values()), 2), "charge": fr(sum(S.P_BAIE.values())/1e3, 1), "charge-ent": fr(sum(S.P_BAIE.values())/1e3, 0), "dT-baies": fr(F.DT, 1),
            "tau-ref": fr(81.08*S.rho(28)/sum(mc.values()), 0)}


def methode():
    p = [j for j in PL.plan()]
    n = json.load(open(os.path.join(champs.CALCULS, "T_kEpsilon_75", "parametres.json")))["ncell"]
    m = sum(j["nom"].startswith("T_") for j in p)
    t0 = [j["params"].get("t_init", 90) for j in p if not j["nom"].startswith("P_")]
    return {"mailles-ref": fr(n, 0), "n-modeles": {5: "Cinq", 6: "Six", 7: "Sept", 8: "Huit"}[m],
            "n-modeles-moins-un": {5: "quatre", 6: "cinq", 7: "six", 8: "sept"}[m], "n-calculs": str(len(p)),
            "capacite": fr(400, 0), "t-init": f"{min(t0):.0f} à {max(t0):.0f}"}


def validation():
    d, base = D()["essais"], "T_kEpsilon_75"
    q, P = d[base], D()["publie"]
    L, z, vm, inc = V.vitesses()
    v = np.array(q["v"])
    k12 = [i for i in range(17) if L[i] in ("L1", "L2") and z[i] >= 1.0]
    k1, k2 = [i for i in k12 if L[i] == "L1"], [i for i in k12 if L[i] == "L2"]
    dec = {c: np.array(w) for c, w in q["decale"].items()}
    ar = [r for r in q["T"] if r["face"] == "arriere" and r["mesure"] == r["mesure"]]
    pire = max(ar, key=lambda r: abs(r["capteur"] - r["mesure"]))
    assert pire["baie"] == "R3", pire
    m1, m0 = S.debits_baies(1, True), S.debits_baies(1, False)
    r = {"T-av-moy": fr(abs(q["T_avant"]["moyen"]), 1), "T-av-max": fr(q["T_avant"]["max"], 1), "T-ar-moy": sg(q["T_arriere"]["moyen"], 1),
         "T-ar-max": fr(q["T_arriere"]["max"], 1), "T-ar-cfx": fr(-np.mean([a["cfx"] - a["mesure"] for a in ar]), 1),
         "debit-verif": fr(100*abs(q["T_arriere"]["moyen"])/F.DT, 0), "baisse-debit": fr(100*(1 - sum(m1.values())/sum(m0.values())), 0),
         "eqm": fr(q["tous"]["eqm"]), "biais": sg(q["tous"]["biais"]), "eqm-cfx-min": fr(min(p["tous"]["eqm"] for p in P.values())),
         "eqm-cfx-max": fr(max(p["tous"]["eqm"] for p in P.values())), "eqm-couloir": fr(q["couloir"]["eqm"]), "eqm-hors": fr(q["hors"]["eqm"]),
         "L12-min": fr(min(vm[i] - v[i] for i in k12)), "L12-max": fr(max(vm[i] - v[i] for i in k12)),
         "grad-L1": fr(dec["10"][k1[-1]] - v[k1[-1]]), "L1-dec10": fr(max(abs(dec["10"][i] - vm[i]) for i in k1)), "L2-dec15": fr(max(abs(dec["15"][i] - vm[i]) for i in k2)),
         "L5-calc": fr(v[16]), "L5-mes": fr(vm[16]), "L5-cfx": "{} à {}".format(*(fr(g(p["v"][16] for p in P.values())) for g in (min, max))), "L5-jet": "{} à {}".format(*(fr(g(v[i] - vm[i] for i in (13, 14, 15))) for g in (min, max)))}
    if "V_retrait20_75" in d:
        g = np.array([d["V_retrait20_75"]["v"][i] - v[i] for i in k12])
        e = np.array([vm[i] - v[i] for i in k12])
        r.update({"retrait-gain": f"{fr(g.min())} à {fr(g.max())}", "retrait-part": fr(100*g.sum()/e.sum(), 0), "retrait-eqm": fr(d["V_retrait20_75"]["tous"]["eqm"])})
    if "S_turb_haute_100" in d:                         # turbulence forte aux entrées : part comblée de l'écart aux quatre mêmes points
        g = sum(d["S_turb_haute_100"]["v"][i] - d["S_reference_100"]["v"][i] for i in k12)
        r["turb-part"] = fr(100*g/sum(vm[i] - d["S_reference_100"]["v"][i] for i in k12), 0)
    M = [n for n in d if n.startswith("T_")]
    r["eqm-min"], r["eqm-max"] = fr(min(d[n]["tous"]["eqm"] for n in M), 3), fr(max(d[n]["tous"]["eqm"] for n in M), 3)
    c = [d[n]["couloir"]["eqm"] for n in M] + [p["couloir"]["eqm"] for p in P.values()]
    assert max(c) - min(c) < 0.02, c                        # sinon la phrase est fausse
    r["phrase-modeles"] = (f"Leur écart aux mesures va de {r['eqm-min']} à {r['eqm-max']}~m/s : ils se valent. Dans le couloir chaud, tous font la même erreur, de {fr(min(c))} à "
                           f"{fr(max(c))}~m/s, les trois calculs publiés compris. Elle ne vient donc sans doute pas du modèle de turbulence.")
    return r


def incertitudes():
    import gci
    b = gci.bilan_vitesses(D())
    r = {"n-dedans": str(sum(b["dedans"])), "u-baies": fr(100*b["rel_baies"], 0), "u-clim": fr(100*b["rel_clim"], 0)}
    h = [b["ligne"][i] for i in range(17) if not b["dedans"][i]]
    mots = {1: "un", 2: "deux", 3: "trois", 4: "quatre", 5: "cinq", 6: "six", 7: "sept", 8: "huit", 9: "neuf", 10: "dix"}
    n = {c: mots[sum(l in g for l in h)] for c, g in (("couloir", ("L1", "L2", "L3")), ("jet", ("L5",)), ("porte", ("L4",)))}
    r["phrase-hors"] = (f"Les {mots[len(h)]} autres révèlent une erreur du modèle : {n['couloir']} sont dans le couloir chaud, {n['jet']} devant le climatiseur C2, {n['porte']} devant la porte, "
                        "où l'air bouge peu. Le calcul est donc validé pour les températures et la forme de l'écoulement, moins pour la vitesse en un point.")
    return r


def ecoulement():
    r = D()["salle"]["C_porte_179"]
    s = champs.Solution("C_porte_179")
    i = (s.xc > S.XBAIES + 0.2)
    j = (s.yc > S.YA[1]) & (s.yc < S.YB[0])
    k = (s.zc > 1.6) & (s.zc < S.HBAIE)
    w = s["U"][np.ix_(i, j, k)][..., 2]
    q = r["baies"]
    m = {b: v["m"] for b, v in q.items() if v["P"] > 0}
    return {"v-couloir": fr(float(np.nanmax(np.nanmean(w, axis=(0, 2)))), 1), "c-min-ref": fr(np.floor(1000*min(v["c"] for v in q.values()))/1000, 3), "dTmax-ref": fr(r["dT_max"], 1),
            "part-perdue": fr(100*r["derivation"], 0), "part-utile": fr(100*(1 - r["derivation"]), 0), "T-reprise-ref": fr(r["T_reprise"], 0),
            "T-rejet": fr(sum(m[b]*q[b]["Ts"] for b in m)/sum(m.values()), 0)}


def confinement():
    d = D()["salle"]
    L = []
    for r in PL.RAPPORTS:
        L.append(ligne(fr(r, 1), *(fr(d[PL.nom_final(c, r)]["dT_max"], 1) if PL.nom_final(c, r) in d else r"\textbf{??}" for c in F.CONFS), fr(F.limite(r), 1)))
    q = {"table-dtmax": "\n".join(L)}
    for c in F.CONFS:
        for r in PL.RAPPORTS:
            n = PL.nom_final(c, r)
            if n in d:
                q[f"dT-{c}-{round(100*r)}"] = fr(d[n]["dT_max"], 1)
                q[f"dTm-{c}-{round(100*r)}"] = fr(d[n]["dT_moy"], 1)
                q[f"der-{c}-{round(100*r)}"] = fr(100*d[n]["derivation"], 0)
                q[f"Tadm-{c}-{round(100*r)}"] = fr(min(d[n]["T_adm"], 27.0), 1)
    v = [d[PL.nom_final(c, 0.8)]["dT_max"] for c in F.CONFS]
    q["parfait-80"], q["dT-min-80"], q["dT-max-80"] = fr(F.limite(0.8), 1), fr(min(v), 0), fr(max(v), 0)
    q["dTmax-179"] = fr(np.ceil(10*max(d[PL.nom_final(c, PL.R_REF)]["dT_max"] for c in F.CONFS))/10, 1)
    for c in ("porte", "rideaux"):                      # où descend l'air chaud (27 °C) le long des murs, entre deux climatiseurs
        s = champs.Solution(PL.nom_final(c, 1.2))
        T, bord = s["T"][np.argmin(np.abs(s.xc - 3.06))] - 273.15, (s.yc < 0.6, s.yc > S.LY - 0.6)
        q[f"z-plonge-{c}"] = fr(np.mean([s.zc[np.nanmax(np.where(np.isfinite(T[j]), T[j], 0), axis=0) > 27].min() for j in bord]), 1)
    x = {c: d[f"X_{c}"]["dT_max"] for c in ("porte_120", "rideaux_120", "complet_100")}       # mêmes cas avec le modèle SST
    assert x["rideaux_120"] > x["porte_120"] and x["complet_100"] < 2
    q["phrase-sst-rideaux"] = rf"Le modèle \sst{{}} confirme cet ordre : {fr(x['rideaux_120'], 1)}~K avec les rideaux, {fr(x['porte_120'], 1)}~K avec la porte."
    q["phrase-sst-complet"] = (rf"Avec le modèle \sst{{}}, l'échauffement maximal en confinement complet et à $r = 1$ est de {fr(x['complet_100'], 1)}~K, "
                               rf"contre {q['dT-complet-100']}~K avec \ke{{}} : le débit juste reste suffisant.")
    s = champs.Solution("C_porte_100")                  # ce que lirait le capteur de la salle réelle, à mi-hauteur
    P = [(0.5*sum(S.ouverture(b)[:2]), S.YA[0] - 0.04 if S.RANG[b][1] == "A" else S.YB[1] + 0.04, 1.15) for b in S.RANG if S.P_BAIE[b] > 0]
    q["capt-porte-100"] = fr(float(np.max(s.interpoler("T", P))) - 273.15 - d["C_porte_100"]["Tsup"], 1)
    return q


def energie():
    T = {v: E.climat(v) for v in E.CLIMATS}
    act = {v: E.annuel(1.0, 20.0, T[v]) for v in T}
    L = [ligne("Réglage actuel", fr(PL.R_REF, 1), "20,0", *(fr(act[v]["total"], 0) for v in T), "", fr(round(act["Paris"]["heures_gratuites"], -1), 0))]
    q = {"eta": fr(E.ETA), "eta-err": fr(100*max(abs(E.ETA*float(E.carnot(7.2, t))/e - 1) for t, e in E.TABLE), 0), "P-vent": fr(E.ventilateurs(1), 1)}
    d, best = D()["salle"], {}
    for c in F.CONFS:
        n = min((PL.nom_final(c, r) for r in PL.RAPPORTS if PL.nom_final(c, r) in D()["energie"]), key=lambda k: D()["energie"][k]["Paris"]["total"])
        e, best[c] = D()["energie"][n], n
        g = 1 - e["Paris"]["total"]/act["Paris"]["total"]
        q[f"E-{c}"], q[f"gain-{c}"], q[f"r-{c}"] = fr(e["Paris"]["total"], 0), fr(100*g, 0), fr(d[n]["rapport"], 1)
        L.append(ligne(Y.NCONF[c].capitalize(), fr(d[n]["rapport"], 1), fr(min(d[n]["T_adm"], 27.0), 1), *(fr(e[v]["total"], 0) for v in T), f"$-${fr(100*g, 0)}\\,\\%",
                       fr(round(e["Paris"]["heures_gratuites"], -1), 0)))
    q["table-energie"], q["E-act"] = "\n".join(L), fr(act["Paris"]["total"], 0)
    q["part-it"] = fr(100*act["Paris"]["total"]/(E.P_IT*8.766), 0)
    g = lambda f, ts: fr(100*(1 - E.annuel(f, ts, T["Paris"])["total"]/act["Paris"]["total"]), 0)
    q["gain-debit"], q["gain-temp"], q["gain-complet-120"] = g(1.2/PL.R_REF, 20.0), g(1.0, 26.9), g(1.2/PL.R_REF, 27.0)
    for c in ("porte", "complet"):                      # même réglage, soufflage 1 K sous la limite
        q[f"gain-marge-{c}"] = g(d[best[c]]["rapport"]/PL.R_REF, min(d[best[c]]["T_adm"], 27.0) - 1.0)
    cas = {(c, r): (d[PL.nom_final(c, r)]["rapport"]/PL.R_REF, min(d[PL.nom_final(c, r)]["T_adm"], 27.0)) for c in F.CONFS for r in PL.RAPPORTS}
    S_, G = E.sensibilite(cas, villes=tuple(T)), {c: [] for c in F.CONFS}
    for ref, x in S_.values():                          # le meilleur débit est choisi à nouveau pour chaque hypothèse
        m = {c: min(x[c, r] for r in PL.RAPPORTS) for c in F.CONFS}
        assert sorted(m, key=m.get)[:2] == ["complet", "porte"], m
        for c in m:
            G[c].append(100*(1 - m[c]/ref))
    q["n-combi"] = str(len(S_))
    for c in F.CONFS:
        q[f"sens-{c}-min"], q[f"sens-{c}-max"] = fr(min(G[c]), 0), fr(max(G[c]), 0)
    return q


def bilans():
    R = [r for n, r in D()["salle"].items() if n[:2] != "S_" and n not in ("C_complet_100", "C_complet_80")]     # ces deux-là sont prolongés
    q = {"bilan-max": fr(np.ceil(1000*max(abs(r["bilan"]) for r in R))/10, 1), "derive-max": fr(np.ceil(100*max(r["derive"] for r in R))/100, 2)}
    f = lambda n: json.load(open(os.path.join(champs.CALCULS, n, "parametres.json")))["ncell"]
    q["mailles-100"] = fr(f("M_kEpsilon_100"), 0)
    q["mailles-50"] = fr(f("M_kEpsilon_50"), 0)
    return q


def duree_calculs():
    """Heures de coeur de la campagne : temps d'exécution de chaque calcul fois son nombre de coeurs."""
    h = 0.0
    for j in PL.plan():
        d = os.path.join(champs.CALCULS, j["nom"])
        for f in os.listdir(d):
            if f.startswith("log.foamRun"):
                h += j.get("np", 1)*float(re.findall(r"ExecutionTime = ([\d.]+) s", open(os.path.join(d, f), errors="ignore").read())[-1])/3600
    return {"heures-cpu": fr(h, 0), "u-pos-max": fr(float(np.max(V.position("T_kEpsilon_75", 0.05))))}


def verification():
    import gci
    d, s = D()["essais"], D()["salle"]
    L = []

    def rang(nom, noms, val, n):
        v = [val(k) for k in noms]                      # du plus fin au plus grossier
        g = gci.gci(*v)
        L.append(ligne(nom, fr(v[2], n), fr(v[1], n), fr(v[0], n), fr(g["gci2"], n)))
        return v, g

    M = ("M_kEpsilon_50", "T_kEpsilon_75", "M_kEpsilon_100")
    rang("Écart aux mesures (m/s)", M, lambda n: d[n]["tous"]["eqm"], 3)
    rang("Vitesse moyenne (m/s)", M, lambda n: float(np.mean(d[n]["v"])), 3)
    g17 = [gci.gci(*w)["gci2"] for w in zip(*(d[n]["v"] for n in M))]
    q = {"gci17-moy": fr(float(np.mean(g17))), "gci17-max": fr(max(g17))}
    e = [d[n]["tous"]["eqm"] for n in M]
    q.update({f"eqm-{h}": fr(x, 3) for h, x in zip((50, 75, 100), e)})
    q["phrase-maillage"] = (f"L'écart aux mesures ne change presque pas : {fr(min(e))} à {fr(max(e))}~m/s. Point par point, l'incertitude des vitesses vaut "
                            f"{q['gci17-moy']}~m/s en moyenne et {q['gci17-max']}~m/s au plus.")
    x = {c: [s[n]["dT_max"] for n in (f"M_{c}_120_100", f"C_{c}_120", f"M_{c}_120_50")] for c in ("porte", "rideaux")}
    assert min(x["rideaux"]) > max(x["porte"]), x           # sinon la phrase est fausse
    q["phrase-maillage-confinement"] = (f"L'ordre des confinements ne dépend pas du maillage. À $r = 1{{,}}2$, sur les mailles de 10, 7,5 et 5~cm, l'échauffement maximal vaut "
                                        f"{fr(x['porte'][0], 1)}, {fr(x['porte'][1], 1)} et {fr(x['porte'][2], 1)}~K avec la porte seule, {fr(x['rideaux'][0], 1)}, "
                                        f"{fr(x['rideaux'][1], 1)} et {fr(x['rideaux'][2], 1)}~K avec les rideaux. Sur le maillage le plus fin, le soufflage admissible avec la porte "
                                        f"passe de {fr(s['C_porte_120']['T_adm'], 1)} à {fr(s['M_porte_120_50']['T_adm'], 1)}~°C.")
    for c, nom in (("porte", r"$\Delta T_{\max}$, porte (K)"), ("rideaux", r"$\Delta T_{\max}$, rideaux (K)")):
        v, g = rang(nom, (f"M_{c}_120_50", f"C_{c}_120", f"M_{c}_120_100"), lambda n: s[n]["dT_max"], 1)
        q[f"gci-{c}"], q[f"dT-{c}-120-fin"], q[f"dT-{c}-120-gros"] = fr(g["gci2"], 1), fr(v[0], 1), fr(v[2], 1)
    q["table-maillage"] = "\n".join(L)
    ref, L = d["S_reference_100"], []
    for n, nom in (("dt_moitie", "Pas de temps divisé par deux"), ("nouter2", "Deux itérations PIMPLE par pas"), ("prandtl", "Prandtl turbulent de 0,7"),
                   ("turb_basse", "Turbulence des entrées, basse"), ("turb_haute", "Turbulence des entrées, haute"), ("uniforme", "Rejet des baies uniforme"),
                   ("froid", "Débit des baies, air à 20~°C"), ("aspiration", "Aspiration à vitesse imposée"), ("relaxation", "Sans relaxation"), ("baies_110", r"Débit des baies, $+$10\,\%"),
                   ("clim_110", r"Débit des climatiseurs, $+$10\,\%")):
        r = d[f"S_{n}_100"]
        dv = np.array(r["v"]) - np.array(ref["v"])
        dt = [a["capteur"] - b["capteur"] for a, b in zip(r["T"], ref["T"]) if a["mesure"] == a["mesure"]]
        q[f"sv-{n}"], q[f"st-{n}"] = fr(float(np.sqrt(np.mean(dv**2))), 3), fr(max(map(abs, dt)), 1)
        L.append(ligne(nom, q[f"sv-{n}"], q[f"st-{n}"]))
    q["table-sensibilite"] = "\n".join(L)
    num = max(float(q[f"sv-{n}"].replace(",", ".")) for n in ("dt_moitie", "nouter2", "prandtl", "relaxation"))
    cl = [float(q[f"sv-{n}"].replace(",", ".")) for n in ("turb_haute", "froid", "baies_110", "clim_110")]
    assert num < 0.005 < 0.015 < min(cl), (num, cl)         # sinon la phrase est fausse
    q["sens-num"], q["sens-lim"] = fr(num, 3), fr(max(cl))
    q["phrase-sensibilite"] = (f"Les réglages numériques ne pèsent pas : pas de temps, itérations, relaxation et nombre de Prandtl turbulent changent les vitesses de {fr(num, 3)}~m/s au plus. "
                               f"Les conditions aux limites comptent davantage, de {fr(min(cl))} à {fr(max(cl))}~m/s : les débits, connus à quelques pour cent, et la turbulence de l'air rejeté par "
                               "les baies, qui n'est pas mesurée.")
    return q


def arret():
    d = D()["salle"]
    q = {f"arret-C{c}": fr(d[f"A_porte_C{c}"]["dT_max"], 1) for c in (1, 2, 3, 4)}
    q.update({f"Tmax-C{c}": fr(20 + d[f"A_porte_C{c}"]["dT_max"], 0) for c in (2, 4)})
    q["r-arret"] = fr(np.mean([d[f"A_porte_C{c}"]["rapport"] for c in (1, 2, 3, 4)]), 2)
    q["arret-complet"] = fr(np.ceil(10*d["A_complet_C2"]["dT_max"])/10, 1)
    q["arret-comp-porte"] = fr(d["A_porte_C2_comp"]["dT_max"], 0)
    q["arret-comp-complet"] = fr(np.ceil(10*d["A_complet_C2_comp"]["dT_max"])/10, 1)
    return q


def soufflage():
    """Contrôle du raisonnement par décalage : un calcul refait en soufflant à 25 °C."""
    a, b = (D()["salle"][n]["dT_max"] for n in ("C_porte_120", "C_porte_120_25C"))
    return {"phrase-superposition": f"Un calcul refait à 25~°C le vérifie, avec la porte seule et $r = 1{{,}}2$ : l'échauffement maximal y vaut {fr(b, 1)}~K, contre {fr(a, 1)}~K à 20~°C.",
            "dT-25C": fr(b, 1)}


def perte():
    P, d = D()["pannes"], D()["salle"]
    s = lambda n: n[2:].replace("_", "-")
    q = {"C-srv": fr(400e3*PA.P/5200/1e6, 1), "C-air": fr(PA.RHO*PA.V_AIR*S.CP/1e6, 1), "marche-179": fr(PA.P/(PA.M_CLIM*S.CP), 0),
         "marche-120": fr(PA.P/(1.2*PA.M_BAIE*S.CP), 0)}
    for n in ("P_porte_179", "P_porte_120", "P_complet_120"):
        q[f"d27-{s(n)}"], q[f"d32-{s(n)}"] = (fr(P[n]["delais_max"][x], 0) for x in ("27", "32"))
        q[f"dm32-{s(n)}"] = fr(P[n]["delais"]["32"], 0)
    q["dm32-batterie"] = fr(P["P_porte_179_batterie"]["delais"]["32"], 0)
    for n, c in (("P_porte_179", "T60-179"), ("P_porte_179_sans_inertie", "T60-sans")):
        q[c] = fr(np.interp(60, P[n]["t"], P[n]["T"]), 0)
    e = {}
    for n, kw in PA.MODELE.items():                     # écart quadratique du modèle à deux zones, une fois la marche passée
        t, T = np.array(P[n]["t"]), np.array(P[n]["T"])
        tm, Tm, _ = PA.modele(duree=t[-1] + 1, **kw)
        e[n] = float(np.sqrt(np.mean((np.interp(t, tm, Tm) - T)[t > 20]**2)))
    q["V-porte"], q["V-complet"] = (fr(100*PA.V_FROID[c], 0) for c in ("porte", "complet"))
    q["ecart-modele"] = fr(np.ceil(10*max(e.values()))/10, 1)
    q["fermeture-air"] = fr(np.ceil(10*max(abs(p["fermeture"][1]) for p in P.values()))/10, 1)
    q["fermeture-srv"] = fr(np.ceil(10*max(abs(p["fermeture"][0]) for p in P.values()))/10, 1)
    r32 = P["P_porte_179"]["delais_max"]["32"]
    q["d32-dt"], q["d32-h100"] = (fr(np.ceil(10*abs(P[f"P_porte_179_{v}"]["delais_max"]["32"] - r32))/10, 1) for v in ("dt_moitie", "h100"))
    n = "P_porte_179_batterie"                          # calcul fait après l'ajustement du modèle : c'est une prévision
    assert abs(PA.delai(*PA.modele(duree=200, **PA.MODELE[n])[:2], 32) - P[n]["delais"]["32"]) < 1.0
    L, eau = [], []
    for nom, n, r in (("Actuel", None, PL.R_REF), ("Porte seule", "C_porte_120", 1.2), ("Complet", "C_complet_120", 1.2), ("Complet", "C_complet_100_long", 1.0)):
        Ts = 20.0 if n is None else min(d[n]["T_adm"], 27.0)
        kw = dict(V_froid=PA.V_FROID["complet" if nom == "Complet" else "porte"])
        v = [PA.delai(*PA.modele(r, Ts, C_bat=c, duree=400, dt=0.05, **kw)[:2], 32) for c in (0.0, 320e3)]
        V = [1000*PA.reserve(60*m, r, Ts, **kw) for m in (5, 12)]
        if n:
            eau.append(V[0])
        L.append(ligne(f"{nom}, $r = {fr(r, 1).replace(',', '{,}')}$, {fr(Ts, 0)}~°C", *(fr(x, 0) for x in v), *(fr(round(x, -1), 0) for x in V)))
    q["table-perte"] = "\n".join(L)
    q["eau-5-min"], q["eau-5-max"] = fr(round(min(eau), -1), 0), fr(round(max(eau), -1), 0)
    q["eau-kW-min"], q["eau-kW-max"] = fr(min(eau)/PA.P*1e3, 0), fr(max(eau)/PA.P*1e3, 0)
    return q


SECTIONS = [salle, methode, validation, incertitudes, ecoulement, confinement, arret, soufflage, perte, energie, bilans, duree_calculs, verification]


def main():
    for f in SECTIONS:
        try:
            N.update(f())
        except Exception as ex:                         # calculs pas encore faits
            MANQUE.append(f"{f.__name__} : {type(ex).__name__} {ex}")
    texte = "".join(open(os.path.join(TEX, "parties", p)).read() for p in sorted(os.listdir(os.path.join(TEX, "parties"))) if p.endswith(".tex"))
    cles = set(re.findall(r"\\nb\{([^}]+)\}", texte))
    absents = sorted(cles - set(N))
    if absents and "--partiel" in sys.argv:
        N.update({c: r"\textbf{??}" + (r" \\" if c.startswith("table-") else "") for c in absents})
    with open(os.path.join(TEX, "nombres.tex"), "w") as f:
        f.write("% Écrit par outils/nombres.py : ne pas modifier à la main.\n")
        for c in sorted(N):
            f.write(f"\\defnb{{{c}}}{{{N[c]}}}\n")
    print(len(N), "nombres ;", "inutilisés :", sorted(set(N) - cles) or "aucun")
    if MANQUE or absents:
        print("manquants :", absents, MANQUE)
        sys.exit("--partiel" not in sys.argv)


if __name__ == "__main__":
    main()
