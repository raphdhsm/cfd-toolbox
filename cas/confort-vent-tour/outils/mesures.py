#!/usr/bin/env python3
"""
mesures.py -- mesures de l'AIJ (cas C) et grandeurs comparables tirées du calcul RANS.

La sonde à thermistance mesure la moyenne de la norme instantanée, <|u|>, turbulence comprise ;
le RANS donne la norme de la moyenne, |<u>|, et k. Pour une turbulence gaussienne isotrope
d'écart type s = (2k/3)^1/2, <|u|> a une expression exacte (loi de Maxwell décentrée) :

    <|u|> = s (2/pi)^1/2 exp(-U^2/2s^2) + (U + s^2/U) erf(U/(s 2^1/2))

Elle est encadrée par |<u>| et (|<u>|^2 + 2k)^1/2, correction citée par Tominaga et al. (2004).
"""
import csv
import os

import numpy as np
from scipy.special import erf

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UREF = 2.434            # vitesse d'approche mesurée à z = 0,1 D (m/s)
CONFIGS = {"vide": "0D", "immeuble": "1D", "tour": "2D"}
ANGLES = (0.0, 22.5, 45.0)


def mesures():
    """{(config, angle): rapport de vitesse aux 120 points}, points (120, 3)."""
    lig = list(csv.DictReader(open(os.path.join(RACINE, "donnees", "aij", "RS_caseC.csv"), encoding="utf-8-sig")))
    nums = sorted({int(r["No."]) for r in lig})
    pos = {n: i for i, n in enumerate(nums)}
    pts = np.zeros((len(nums), 3))
    M = {}
    for r in lig:
        i = pos[int(r["No."])]
        pts[i] = float(r["x (m)"]), float(r["y (m)"]), float(r["z (m)"])
        cfg = next(k for k, v in CONFIGS.items() if v == r["CB"])
        M.setdefault((cfg, float(r["WD (deg.)"])), np.full(len(nums), np.nan))[i] = float(r["Vs (m/s)"])/UREF
    return M, pts


def vitesse_scalaire(Um, k, mode="scalaire"):
    """Um = |<u>|, k : énergie turbulente. mode : "moyenne" |<u>|, "scalaire" <|u|>, "rms" (U²+2k)^1/2."""
    Um, k = np.maximum(np.asarray(Um, float), 1e-9), np.maximum(np.asarray(k, float), 1e-12)
    if mode == "moyenne":
        return Um
    if mode == "rms":
        return np.sqrt(Um**2 + 2*k)
    s = np.sqrt(2*k/3)
    a = Um/(s*np.sqrt(2))
    return s*np.sqrt(2/np.pi)*np.exp(-a**2) + (Um + s**2/Um)*erf(a)


def stats(P, O, D=0.25, W=0.05):
    """Scores de validation : P calculé, O mesuré (rapports de vitesse)."""
    P, O = np.ravel(P), np.ravel(O)
    e = P - O
    return dict(n=len(O), biais=float(e.mean()), rmse=float(np.sqrt((e**2).mean())), mae=float(np.abs(e).mean()),
                FB=float(2*(O.mean() - P.mean())/(O.mean() + P.mean())),
                NMSE=float((e**2).mean()/(O.mean()*P.mean())),
                FAC2=float(np.mean((P >= 0.5*O) & (P <= 2*O))),
                q=float(np.mean((np.abs(e) <= D*O) | (np.abs(e) <= W))),
                r=float(np.corrcoef(P, O)[0, 1]))


def calcul(nom, pts, mode="scalaire"):
    """Rapport de vitesse calculé aux points."""
    from champs import Solution
    s = nom if not isinstance(nom, str) else Solution(nom)
    return vitesse_scalaire(np.linalg.norm(s.interpoler("U", pts), axis=1), s.interpoler("k", pts), mode)/UREF


if __name__ == "__main__":
    # contrôle de la formule par tirage aléatoire
    rng = np.random.default_rng(0)
    for U, k in ((0.1, 0.3), (0.5, 0.3), (2.0, 0.4), (3.0, 0.1)):
        u = rng.normal(0, np.sqrt(2*k/3), (400000, 3)) + [U, 0, 0]
        print(f"U={U} k={k} : formule {vitesse_scalaire(U, k):.4f}  tirage {np.linalg.norm(u, axis=1).mean():.4f}  "
              f"rms {vitesse_scalaire(U, k, 'rms'):.4f}")
    M, pts = mesures()
    # sens du vent : à 45°, la symétrie des mesures par rapport à y = x doit être bonne
    idx = {tuple(np.round(p[:2], 4)): i for i, p in enumerate(pts)}
    for (c, a), v in sorted(M.items()):
        s1 = np.array([v[idx[(p[1], p[0])]] for p in np.round(pts[:, :2], 4)])
        s2 = np.array([v[idx[(-p[1] + 0.0, -p[0] + 0.0)]] for p in np.round(pts[:, :2], 4)])
        s3 = np.array([v[idx[(p[0], -p[1] + 0.0)]] for p in np.round(pts[:, :2], 4)])
        f = lambda s: np.sqrt(np.mean((s - v)**2))
        print(f"{c:9s} {a:5.1f}°  moyenne {v.mean():.3f}  écart RMS de symétrie : y=x {f(s1):.3f}  y=-x {f(s2):.3f}  y->-y {f(s3):.3f}")
