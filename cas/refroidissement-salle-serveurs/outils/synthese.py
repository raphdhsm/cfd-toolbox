#!/usr/bin/env python3
"""
synthese.py -- dépouille tous les calculs terminés : resultats/synthese.json et tableaux CSV.

    python3 synthese.py            tout ; les calculs déjà dépouillés sont relus dans resultats/_cache
"""
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyse as A                                     # noqa: E402
import champs                                           # noqa: E402
import energie as E                                     # noqa: E402
import panne as PA                                      # noqa: E402
import plan as PL                                       # noqa: E402
import salle as S                                       # noqa: E402
import validation as V                                  # noqa: E402
from ordonnanceur import termine                        # noqa: E402

RES = os.path.join(champs.CALCULS, "..", "resultats")


def cache(nom, cle, f):
    """Résultat de f() gardé dans resultats/_cache, refait si le calcul ou le dépouillement a changé."""
    fc = os.path.join(RES, "_cache", f"{nom}.{cle}.json")
    ref = max(os.path.getmtime(p) for p in [os.path.join(champs.CALCULS, nom, "log.foamRun")] +
              [os.path.join(os.path.dirname(os.path.abspath(__file__)), m + ".py") for m in ("analyse", "champs", "validation", "panne")])
    if os.path.exists(fc) and os.path.getmtime(fc) > ref:
        return json.load(open(fc))
    v = json.loads(json.dumps(f(), default=float))
    os.makedirs(os.path.dirname(fc), exist_ok=True)
    json.dump(v, open(fc, "w"))
    return v


def essais(nom):
    """Écarts aux mesures d'un calcul aux conditions mesurées."""
    s = champs.Solution(nom)
    U, v = V.simulees(s)
    L, z, vm, inc = V.vitesses()
    ch = np.array([l in ("L1", "L2", "L3") for l in L])
    r = dict(U=list(U), v=list(v), tous=V.scores(v), couloir=V.scores(v, ch), hors=V.scores(v, ~ch))
    d = {l: [None]*4 for l in "L1 L2 L3 L4 L5".split()}
    for l, zz, a in zip(L, z, v):
        d[l][int(round(zz/0.5)) - 1] = float(a)
    r["lignes"] = d
    r["decale"] = {f"{100*q:.0f}": list(V.simulees(s, vers_axe=q)[1]) for q in (0.05, 0.10, 0.15)}
    t = V.temperatures(s)
    r["T"] = [dict(baie=a, face=f, mesure=m, cfx=c, capteur=k, moyenne=q) for a, f, m, c, k, q in t]
    for f in ("avant", "arriere"):
        e = np.array([q["capteur"] - q["mesure"] for q in r["T"] if q["face"] == f and q["mesure"] == q["mesure"]])
        r["T_" + f] = dict(moyen=e.mean(), eqm=np.sqrt((e**2).mean()), max=np.abs(e).max(), n=len(e))
    return r


def energie(r):
    """Énergie annuelle au débit d'un calcul, en soufflant le plus chaud possible (borné à 27 °C) ; Paris, Marseille, Luleå."""
    f = r["m_clim"]/PA.M_CLIM
    Ts = min(r["T_adm"], 27.0)
    return dict(facteur=f, T_souf=Ts, **{v: E.annuel(f, Ts, E.climat(v)) for v in E.CLIMATS})


def pannes(nom):
    t, T, X, R = PA.cfd(nom)
    return dict(t=list(t[::5]), T=list(T[::5]), Tmax=list(X[::5]), reprise=list(R[::5]),
                delais={str(s): PA.delai(t, T, s) for s in (27, 32, 35)}, delais_max={str(s): PA.delai(t, X, s) for s in (27, 32, 35)},
                fermeture=PA.fermeture(nom))


def synthese():
    D = {}
    faits = [j["nom"] for j in PL.plan() if termine(j["nom"], j["params"])]
    D["faits"], D["n_plan"] = faits, len(PL.plan())
    D["essais"] = {n: cache(n, "essais", lambda: essais(n)) for n in faits if n[:2] in ("T_", "V_", "S_") or n.startswith("M_kEps")}
    D["salle"] = {n: cache(n, "salle", lambda: A.analyser(n)) for n in faits if not n.startswith("P_")}
    D["pannes"] = {n: cache(n, "pannes", lambda: pannes(n)) for n in faits if n.startswith("P_")}
    D["energie"] = {n: energie(r) for n, r in D["salle"].items() if n.startswith("C_") and not n.endswith("25C")}
    D["publie"] = {}
    for m in ("k-epsilon", "RSM", "DES"):
        v = V.publiees(m)
        L, *_ = V.vitesses()
        ch = np.array([l in ("L1", "L2", "L3") for l in L])
        D["publie"][m] = dict(v=list(v), tous=V.scores(v), couloir=V.scores(v, ch), hors=V.scores(v, ~ch))
    return json.loads(json.dumps(D, default=float))


def tableaux(D):
    with open(os.path.join(RES, "configurations.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow("calcul,confinement,rapport_debit,echauffement_moyen_K,echauffement_max_K,baie_la_plus_chaude,SHI,part_air_non_utilise,"
                   "reprise_C,soufflage_admissible_C,bilan_thermique_pct,derive_K".split(","))
        for n, r in D["salle"].items():
            if n[:2] in ("C_", "A_", "X_"):
                w.writerow([n, r["config"], f"{r['rapport']:.3f}", f"{r['dT_moy']:.2f}", f"{r['dT_max']:.2f}", f"R{r['pire']}", f"{r['SHI']:.4f}",
                            f"{r['derivation']:.3f}", f"{r['T_reprise']:.2f}", f"{r['T_adm']:.2f}", f"{100*r['bilan']:.2f}", f"{r['derive']:.3f}"])
    with open(os.path.join(RES, "vitesses.csv"), "w", newline="") as f:
        w = csv.writer(f)
        L, z, vm, inc = V.vitesses()
        w.writerow(["calcul"] + [f"{l}_{a:g}m" for l, a in zip(L, z)] + ["biais", "eqm"])
        w.writerow(["mesure"] + [f"{a:.3f}" for a in vm] + ["", ""])
        for n, r in [("CFX " + k, q) for k, q in D["publie"].items()] + list(D["essais"].items()):
            w.writerow([n] + [f"{a:.3f}" for a in r["v"]] + [f"{r['tous']['biais']:.3f}", f"{r['tous']['eqm']:.3f}"])


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    D = synthese()
    json.dump(D, open(os.path.join(RES, "synthese.json"), "w"), indent=1, ensure_ascii=False)
    tableaux(D)
    print(f"{len(D['faits'])} calculs dépouillés sur {D['n_plan']}")
    for n, r in D["essais"].items():
        print(f"  {n:22s} biais {r['tous']['biais']:+.3f} eqm {r['tous']['eqm']:.3f} r {r['tous']['r']:.2f} couloir {r['couloir']['biais']:+.3f}/{r['couloir']['eqm']:.3f} "
              f"T avant {r['T_avant']['moyen']:+.2f} arrière {r['T_arriere']['moyen']:+.2f}")
    for n, r in D["salle"].items():
        if n[:2] in ("C_", "A_", "X_") or n.startswith(("M_porte", "M_rideaux")):
            e = D["energie"].get(n, {}).get("Paris", {}).get("total")
            print(f"  {n:22s} r {r['rapport']:.2f} dT moy {r['dT_moy']:5.2f} max {r['dT_max']:5.2f} (R{r['pire']}) dériv. {r['derivation']:.2f} T_adm {r['T_adm']:.1f} "
                  f"bilan {100*r['bilan']:+.1f} % dérive {r['derive']:.2f}" + (f" Paris {e:.0f} MWh" if e else ""))
