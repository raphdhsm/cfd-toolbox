#!/usr/bin/env python3
"""yplus.py -- y+ = Cmu^1/4 k^1/2 y / nu sur les façades et les toits (loi de paroi lisse), et rapport
z_P/z0 au sol. Le domaine de validité visé pour les lois de paroi est 30 < y+ < 300.

    python3 yplus.py <nom> [...]
"""
import sys

import numpy as np

from champs import Solution

NU, CMU = 1.5e-5, 0.09


def yplus(nom):
    s = Solution(nom) if isinstance(nom, str) else nom
    k, fl = s["k"], s.cid >= 0
    r = {}
    for axe, lig, zone in ((0, s.x, "façades"), (1, s.y, "façades"), (2, s.z, "toits")):
        dy = np.diff(lig)/2
        for sens in (1, -1):
            solide = np.zeros_like(fl)                          # voisin solide dans le sens donné
            a, b = [slice(None)]*3, [slice(None)]*3
            a[axe], b[axe] = (slice(0, -1), slice(1, None)) if sens == 1 else (slice(1, None), slice(0, -1))
            solide[tuple(a)] = ~fl[tuple(b)]
            if axe == 2 and sens == 1:
                continue                                        # pas de bâtiment au-dessus de l'air
            i = np.nonzero(fl & solide)
            r.setdefault(zone, []).append(CMU**0.25*np.sqrt(k[i])*dy[i[axe]]/NU)
    r = {z: np.concatenate(v) for z, v in r.items()}
    out = {z: dict(q05=float(np.quantile(v, .05)), mediane=float(np.median(v)), q95=float(np.quantile(v, .95)),
                   dans_30_300=float(np.mean((v > 30) & (v < 300)))) for z, v in r.items()}
    out["zP_sur_z0"] = float(s.zc[0]/s.p["z0"])
    return out


if __name__ == "__main__":
    for n in sys.argv[1:]:
        y = yplus(n)
        print(n, " ".join(f"{z} : {v['q05']:.0f} / {v['mediane']:.0f} / {v['q95']:.0f} (5-50-95 %), {100*v['dans_30_300']:.0f} % dans 30-300 ;"
                          for z, v in y.items() if isinstance(v, dict)), f"z_P/z0 = {y['zP_sur_z0']:.2f}")
