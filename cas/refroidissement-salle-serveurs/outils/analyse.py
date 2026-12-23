#!/usr/bin/env python3
"""
analyse.py -- indicateurs de refroidissement d'un calcul.

    python3 analyse.py <nom> [<nom> ...]

Pour chaque baie : température d'aspiration (moyenne pondérée par le débit et maille la plus chaude de la
façade) et part de l'air aspiré qui vient directement des climatiseurs (scalaire passif c).
Indicateurs de salle :
    SHI  part de l'échauffement subie avant d'entrer dans les baies (Sharma, Bash et Patel, 2002)
    derivation  part de l'air soufflé qui revient aux climatiseurs sans passer par une baie
    T_adm  température de soufflage la plus haute qui garde toutes les façades sous 27 °C (ASHRAE, 2021)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import cas as K                                         # noqa: E402
import salle as S                                       # noqa: E402

RECOMMANDE, ADMISSIBLE = 27.0, 32.0


def facade(s, b, champ="T", cote="avant"):
    """Champ moyen dans les mailles qui touchent la façade d'une baie : (x, z, tableau)."""
    g = np.load(os.path.join(s.case, "constant", "grille.npz"))
    c = g[f"c_R{b}_{cote}"]
    r = S.RANG[b][1]
    ret = K.complets(s.p).get("retrait", 0.0) if cote == "arriere" else 0.0
    j = int(np.argmin(np.abs(s.y - c[0, 1])))
    versplus = (r == "A") == (cote == "arriere")        # le fluide est du côté des y croissants
    j = j if versplus else j - 1
    i = np.array([np.argmin(np.abs(s.xc - v)) for v in c[:, 0]])
    k = np.array([np.argmin(np.abs(s.zc - v)) for v in c[:, 2]])
    v = s[champ][i, j, k]
    assert np.isfinite(v).all(), (s.nom, b, cote, ret)
    return c[:, 0], c[:, 2], v


def analyser(nom):
    s = champs.Solution(nom)
    p = K.complets(s.p)
    B = champs.bilan(nom)
    m = B["Time"] >= p["t_init"] - 1e-6
    moy = lambda c: float(B[c][m].mean())
    cl = [c for c in S.V_CLIM if c not in p["arret"]]
    mc = {c: -moy(f"C{c}_soufflage:m") for c in cl}
    Tsup = sum(mc[c]*moy(f"C{c}_soufflage:T") for c in cl)/sum(mc.values()) - 273.15
    rep = ["plenum"] if "plenum:m" in B else [f"C{c}_reprise" for c in cl]
    mr = {c: moy(c + ":m") for c in rep}
    r = dict(nom=nom, config=p["config"], arret=list(p["arret"]), h=p["h"], Tsup=Tsup, m_clim=sum(mc.values()),
             T_reprise=sum(mr[c]*moy(c + ":T") for c in rep)/sum(mr.values()) - 273.15,
             derivation_reprise=sum(mr[c]*moy(c + ":c") for c in rep)/sum(mc.values()), fuite=moy("fuite:m"),
             T_salle=moy("Tsalle") - 273.15, baies={})
    num = den = 0
    for b in S.RANG:
        mb = moy(f"R{b}_avant:m")
        Te, Ts = moy(f"R{b}_avant:T") - 273.15, moy(f"R{b}_arriere:T") - 273.15
        _, _, Tf = facade(s, b)
        a = np.load(os.path.join(s.case, "constant", "grille.npz"))[f"a_R{b}_avant"]
        r["baies"][b] = dict(m=mb, P=p["f_puissance"]*S.P_BAIE[b], T=Te, Tmax=float(Tf.max()) - 273.15, Ts=Ts,
                             c=moy(f"R{b}_avant:c"), sup27=float(a[Tf > 300.15].sum()/a.sum()))
        num += mb*(Te - Tsup)
        den += mb*(Ts - Tsup)
    actives = [b for b in S.RANG if S.P_BAIE[b] > 0]    # la baie 5 est vide
    q = r["baies"]
    r["m_baies"] = sum(v["m"] for v in q.values())
    r["rapport"] = r["m_clim"]/r["m_baies"]
    r["SHI"] = num/den
    # air soufflé qu'aucune baie n'aspire ; la part d'air recyclée est celle de la chaleur (SHI), et le traceur la contrôle
    r["derivation"] = 1 - (1 - r["SHI"])*r["m_baies"]/r["m_clim"]
    r["derivation_traceur"] = 1 - sum(v["m"]*v["c"] for v in q.values())/r["m_clim"]
    r["dT_moy"] = sum(q[b]["m"]*(q[b]["T"] - Tsup) for b in actives)/sum(q[b]["m"] for b in actives)
    r["dT_max"] = max(q[b]["Tmax"] for b in actives) - Tsup
    r["pire"] = max(actives, key=lambda b: q[b]["Tmax"])
    r["c_moy"] = sum(q[b]["m"]*q[b]["c"] for b in actives)/sum(q[b]["m"] for b in actives)
    r["c_min"] = min(q[b]["c"] for b in actives)
    r["T_adm"] = RECOMMANDE - r["dT_max"]
    P = sum(v["P"] for v in q.values())
    r["bilan"] = (r["m_clim"]*S.CP*(r["T_reprise"] - Tsup) + r["fuite"]*S.CP*(moy("fuite:T") - 273.15 - Tsup))/P - 1
    # stationnarité : écart entre les deux moitiés de la fenêtre de moyenne
    t = B["Time"][m]
    demi = t < 0.5*(t[0] + t[-1])
    r["derive"] = max(abs(B[f"R{b}_avant:T"][m][demi].mean() - B[f"R{b}_avant:T"][m][~demi].mean()) for b in actives)
    return r


if __name__ == "__main__":
    for nom in sys.argv[1:]:
        r = analyser(nom)
        print(f"{nom}: {r['config']} arret={r['arret']} rapport {r['rapport']:.2f}  T_sup {r['Tsup']:.2f}  T_reprise {r['T_reprise']:.2f}  "
              f"SHI {r['SHI']:.3f}  dérivation {r['derivation']:.2f}  dT_moy {r['dT_moy']:.2f} dT_max {r['dT_max']:.2f} (R{r['pire']})  "
              f"T_adm {r['T_adm']:.1f}  bilan {100*r['bilan']:+.1f} %  dérive {r['derive']:.2f} K")
        if len(sys.argv) < 5:
            for b, v in sorted(r["baies"].items()):
                print(f"   R{b:<2d} T {v['T']:.2f}  max {v['Tmax']:.2f}  sortie {v['Ts']:.2f}  c {v['c']:.3f}")
