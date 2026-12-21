#!/usr/bin/env python3
"""
convergence.py -- convergence en maillage (critère V4) : rapport de vitesse aux 120 points de
mesure et dépassements, pour N = 8, 12, 16 (et 24 s'il existe) mailles par côté d'immeuble.

    python3 convergence.py [config] [modele]
"""
import sys

import numpy as np

from climat import Climat, classe, seize_directions
from gci import gci
from mesures import ANGLES, calcul, mesures
from validation import existe, nom

NIVEAUX = (8, 12, 16, 24)


def etude(config="tour", mod="KE", mode="scalaire", verbeux=True):
    M, pts = mesures()
    out = {}
    for a in ANGLES:
        lv = [N for N in NIVEAUX if existe(nom(config, a, f"N{N}_{mod}"))]
        R = {N: calcul(nom(config, a, f"N{N}_{mod}"), pts, mode) for N in lv}
        d = dict(niveaux=lv, moyenne={N: float(R[N].mean()) for N in lv},
                 rms_au_fin={N: float(np.sqrt(np.mean((R[N] - R[lv[-1]])**2))) for N in lv[:-1]} if lv else {})
        if {8, 12, 16} <= set(lv):
            g = gci(R[16].mean(), R[12].mean(), R[8].mean(), 16/12, 12/8)
            d["gci_prod"], d["gci_fin"], d["p"], d["type"] = g["GCI32"], g["GCI21"], g["p"], g["type"]
            d["ext"] = g["phi_ext"]
        out[f"{a:g}"] = d
        if verbeux:
            print(f"{config} {a:4.1f}° : " + "  ".join(f"N{N} {d['moyenne'][N]:.4f}" for N in lv)
                  + "   écart RMS au plus fin " + " ".join(f"N{N} {v:.4f}" for N, v in d["rms_au_fin"].items())
                  + (f"   GCI production {100*d['gci_prod']:.2f} % (p = {d['p']:.2f}, {d['type']})" if "gci_prod" in d else ""))
    # ensemble des trois directions : moyenne sur 360 valeurs, et classes de confort aux 120 points
    lv = [N for N in NIVEAUX if all(existe(nom(config, a, f"N{N}_{mod}")) for a in ANGLES)]
    if lv:
        C = Climat()
        moy, P = {}, {}
        for N in lv:
            R = {a: calcul(nom(config, a, f"N{N}_{mod}"), pts, mode) for a in ANGLES}
            moy[N] = float(np.mean([R[a].mean() for a in ANGLES]))
            Rs = seize_directions(lambda a, q: calcul(nom(config, a, f"N{N}_{mod}"), np.column_stack([q, pts[:, 2]]), mode), pts[:, :2])
            P[N] = C.depassement(Rs)
        e = dict(niveaux=lv, moyenne=moy, P_moyen={N: float(P[N].mean()) for N in lv},
                 meme_classe={N: float(np.mean(classe(P[N]) == classe(P[lv[-1]]))) for N in lv[:-1]})
        if {8, 12, 16} <= set(lv):
            g = gci(moy[16], moy[12], moy[8], 16/12, 12/8)
            e.update(gci_prod=g["GCI32"], gci_fin=g["GCI21"], p=g["p"], type=g["type"], ext=g["phi_ext"])
        out["ensemble"] = e
        if verbeux:
            print(f"ensemble : " + "  ".join(f"N{N} R {moy[N]:.4f} P {e['P_moyen'][N]:.2f} %" for N in lv)
                  + "   même classe qu'au plus fin " + " ".join(f"N{N} {100*v:.0f} %" for N, v in e["meme_classe"].items())
                  + (f"   GCI production {100*e['gci_prod']:.2f} % (p = {e['p']:.2f}, {e['type']})" if "gci_prod" in e else ""))
    return out


if __name__ == "__main__":
    etude(*(sys.argv[1:] or ["tour"]))
