#!/usr/bin/env python3
"""
gci.py -- incertitude de maillage (Celik et al., 2008) et bilan d'incertitude de la validation (ASME V&V 20, 2009).

    python3 gci.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import salle as S                                       # noqa: E402
import validation as V                                  # noqa: E402

RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resultats")
H = (0.05, 0.075, 0.10)


def gci(f1, f2, f3, h=H, pmax=2.0):
    """
    Trois maillages du plus fin (1) au plus grossier (3) : ordre observé p (borné à pmax, 1 si la suite oscille),
    valeur extrapolée et GCI (facteur 1,25) des maillages 1 et 2, en valeur absolue.
    """
    r21, r32 = h[1]/h[0], h[2]/h[1]
    e21, e32 = f2 - f1, f3 - f2
    if abs(e21) < 1e-12 or abs(e32) < 1e-12:
        return dict(p=None, oscille=False, extrapole=f1, gci1=1.25*max(abs(e21), abs(e32)), gci2=1.25*max(abs(e21), abs(e32)))
    s = np.sign(e32/e21)
    p = 1.0
    for _ in range(200):
        q = np.log((r21**p - s)/(r32**p - s)) if (r21**p - s)*(r32**p - s) > 0 else 0.0
        pn = abs(np.log(abs(e32/e21)) + q)/np.log(r21)
        if abs(pn - p) < 1e-6:
            break
        p = 0.5*(p + pn)
    pu = 1.0 if s < 0 else float(np.clip(p, 0.5, pmax))
    d1, d2 = e21/(r21**pu - 1), e21*r21**pu/(r21**pu - 1)
    return dict(p=float(p), oscille=bool(s < 0), extrapole=f1 - d1, gci1=1.25*abs(d1), gci2=1.25*abs(d2))


def bilan_vitesses(D, base="T_kEpsilon_75"):
    """
    Écart calcul - mesure aux 17 points et incertitudes types : capteur, position de la sonde (±5 cm), débits mesurés
    (baies et climatiseurs, ±3 % ±0,04 m/s, par différences finies), turbulence des entrées (loi uniforme entre les
    essais « basse » et « haute »), maillage (GCI/2 aux 17 points).
    """
    L, z, vm, inc = V.vitesses()
    E = D["essais"]
    v = np.array(E[base]["v"])
    ref = np.array(E["S_reference_100"]["v"])
    sb = (np.array(E["S_baies_110_100"]["v"]) - ref)/0.10      # sensibilité : m/s par unité de débit relatif
    sc = (np.array(E["S_clim_110_100"]["v"]) - ref)/0.10
    ub = (0.03 + 0.04/np.mean([S.V_BAIE[b] for b in S.V_BAIE if S.P_BAIE[b] > 2000]))/np.sqrt(3)
    uc = (0.03 + 0.04/np.mean(list(S.V_CLIM.values())))/np.sqrt(3)
    u_cap = inc/np.sqrt(3)
    u_pos = V.position(base, 0.05)/np.sqrt(3)
    u_deb = np.hypot(sb*ub, sc*uc)
    m = [np.array(E[n]["v"]) for n in ("M_kEpsilon_50", base, "M_kEpsilon_100")]
    u_num = np.array([gci(a, b, c)["gci2"] for a, b, c in zip(*m)])/2
    u_tur = np.abs(np.array(E["S_turb_haute_100"]["v"]) - np.array(E["S_turb_basse_100"]["v"]))/np.sqrt(12)
    u = np.sqrt(u_cap**2 + u_pos**2 + u_deb**2 + u_tur**2 + u_num**2)
    e = v - vm
    return dict(ligne=L, z=list(z), mesure=list(vm), calcul=list(v), ecart=list(e), u_capteur=list(u_cap), u_position=list(u_pos), u_debits=list(u_deb), u_turbulence=list(u_tur),
                u_maillage=list(u_num), u_val=list(u), dedans=[bool(abs(a) <= 2*b) for a, b in zip(e, u)], rel_baies=ub, rel_clim=uc)


if __name__ == "__main__":
    D = json.load(open(os.path.join(RES, "synthese.json")))
    b = bilan_vitesses(D)
    print(f"débits, incertitude type : baies {100*b['rel_baies']:.1f} %, climatiseurs {100*b['rel_clim']:.1f} %")
    print("point     mesure calcul  écart   capteur position débits turbul. maillage  u_val  |E|/u_val")
    for i in range(17):
        print(f"{b['ligne'][i]} {b['z'][i]:.1f}   {b['mesure'][i]:.3f}  {b['calcul'][i]:.3f}  {b['ecart'][i]:+.3f}   " +
              "   ".join(f"{b[k][i]:.3f}" for k in ("u_capteur", "u_position", "u_debits", "u_turbulence", "u_maillage", "u_val")) + f"   {abs(b['ecart'][i])/b['u_val'][i]:.1f}")
    print(sum(b["dedans"]), "points sur 17 à moins de 2 u_val")
