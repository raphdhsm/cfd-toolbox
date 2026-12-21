#!/usr/bin/env python3
"""
gci.py -- Grid Convergence Index (Celik et al. 2008, J. Fluids Eng. 130:078001).

phi1 = fin, phi2 = moyen, phi3 = grossier ; r21 = h2/h1, r32 = h3/h2.
Renvoie l'ordre observé, l'extrapolation de Richardson, les erreurs relatives
et les GCI des niveaux fin (21) et moyen (32), avec un diagnostic du type de
convergence (monotone, oscillante, divergente).
"""
import math


def gci(phi1, phi2, phi3, r21=1.5, r32=1.5, Fs=1.25, p_formel=2.0):
    e21 = phi2 - phi1
    e32 = phi3 - phi2
    out = dict(phi1=phi1, phi2=phi2, phi3=phi3, r21=r21, r32=r32, Fs=Fs)
    if e21 == 0 or e32 == 0:
        out.update(type="indéterminé (écart nul)", p=float("nan"))
        return out
    R = e21/e32
    out["R"] = R
    if R < 0:
        typ = "oscillante"
    elif R < 1:
        typ = "monotone"
    else:
        typ = "divergente"
    out["type"] = typ
    s = math.copysign(1.0, e32/e21)
    # résolution par point fixe de p = |ln|e32/e21| + q(p)| / ln r21
    p = 2.0
    for _ in range(200):
        q = math.log((r21**p - s)/(r32**p - s)) if (r21**p - s) > 0 and (r32**p - s) > 0 else 0.0
        p_new = abs(math.log(abs(e32/e21)) + q)/math.log(r21)
        if abs(p_new - p) < 1e-12:
            break
        p = p_new
    out["p"] = p
    # ordre retenu pour l'incertitude : borné par l'ordre formel (Roache)
    p_u = min(max(p, 0.5), p_formel)
    out["p_retenu"] = p_u
    phi_ext = (r21**p_u*phi1 - phi2)/(r21**p_u - 1)
    out["phi_ext"] = phi_ext
    out["ea21"] = abs(e21/phi1)
    out["ea32"] = abs(e32/phi2)
    out["eext21"] = abs((phi_ext - phi1)/phi_ext)
    out["eext_moyen"] = abs((phi_ext - phi2)/phi_ext)
    # facteur de sécurité : 1.25 si p proche de p_formel, 3 sinon (Roache)
    Fs_u = Fs if (typ == "monotone" and abs(p - p_formel)/p_formel <= 0.5) else 3.0
    out["Fs_retenu"] = Fs_u
    out["GCI21"] = Fs_u*out["ea21"]/(r21**p_u - 1)
    out["GCI32"] = Fs_u*out["ea32"]/(r32**p_u - 1)
    out["asymptotique"] = out["GCI32"]/(r21**p_u*out["GCI21"]) if out["GCI21"] > 0 else float("nan")
    return out


if __name__ == "__main__":
    # cas test de Celik et al. (2008), tableau 1, colonne phi = 6.063, 5.972, 5.863
    r = gci(6.063, 5.972, 5.863, r21=1.249, r32=1.267)
    for k, v in r.items():
        print(f"{k:12s} {v}")
