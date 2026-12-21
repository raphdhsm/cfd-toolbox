#!/usr/bin/env python3
"""
validation.py -- confrontation aux mesures de l'AIJ.

    python3 validation.py symetries          sens du vent de l'essai : test des 8 symétries du carré
    python3 validation.py modeles [N]        cas C, tour : quatre modèles x trois définitions de la vitesse
    python3 validation.py bilan [suffixe]    cas C, 3 configurations x 3 directions x 120 points
    python3 validation.py casA [N]           tour isolée : longueurs de recirculation et 186 points

Le vent de l'essai tourne en sens horaire (vers +x, -y) ; les calculs soufflent vers (+x, +y).
Le point mesuré (x, y) est donc comparé au point calculé (x, -y).
"""
import os
import sys

import numpy as np

from champs import CALCULS, Solution
from climat import D4
from mesures import ANGLES, CONFIGS, calcul, mesures, stats, vitesse_scalaire
from profil import lire

MIROIR = np.array([1.0, -1.0, 1.0])
MODELES = {"KE": "k-epsilon standard", "RNG": "k-epsilon RNG", "RLZ": "k-epsilon réalisable", "SST": "k-omega SST"}
MODES = ("moyenne", "scalaire", "rms")


def nom(config, angle, suffixe="N12_KE"):
    return f"C_{config}_{angle:g}_{suffixe}"


def existe(n):
    d = os.path.join(CALCULS, n)
    return os.path.isdir(d) and any(t.isdigit() and t != "0" for t in os.listdir(d))


def points_calcul(pts):
    return pts*MIROIR


def rapport(config, angle, suffixe, pts, mode="scalaire"):
    """Rapport de vitesse calculé aux points de l'essai (miroir compris)."""
    return calcul(nom(config, angle, suffixe), points_calcul(pts), mode)


def ligne(t, s):
    return (f"{t:34s} n={s['n']:4d} biais {s['biais']:+.3f} rmse {s['rmse']:.3f} FB {s['FB']:+.3f} "
            f"NMSE {s['NMSE']:.3f} FAC2 {s['FAC2']:.3f} q {s['q']:.3f} r {s['r']:.3f}")


def symetries(suffixe="N12_KE"):
    M, pts = mesures()
    for a in ANGLES:
        if not existe(nom("tour", a, suffixe)):
            continue
        s = Solution(nom("tour", a, suffixe))
        print(f"tour, {a}° :")
        for g in D4:
            q = np.column_stack([pts[:, :2] @ g.T, pts[:, 2]])
            st = stats(calcul(s, q, "scalaire"), M[("tour", a)])
            print(f"   (x, y) -> ({'+-'[int(g[0] @ [1, 1] < 0)]}{'xy'[int(abs(g[0, 1]))]}, "
                  f"{'+-'[int(g[1] @ [1, 1] < 0)]}{'xy'[int(abs(g[1, 1]))]}) : r {st['r']:+.3f}  rmse {st['rmse']:.3f}")


def modeles(N=12):
    M, pts = mesures()
    R = {}
    for mod in MODELES:
        if not all(existe(nom("tour", a, f"N{N}_{mod}")) for a in ANGLES):
            continue
        for mode in MODES:
            P = [rapport("tour", a, f"N{N}_{mod}", pts, mode) for a in ANGLES]
            O = [M[("tour", a)] for a in ANGLES]
            R[(mod, mode)] = stats(np.concatenate(P), np.concatenate(O))
            print(ligne(f"{mod:4s} {mode}", R[(mod, mode)]), " r par direction",
                  " ".join(f"{stats(p, o)['r']:.3f}" for p, o in zip(P, O)),
                  " biais", " ".join(f"{stats(p, o)['biais']:+.3f}" for p, o in zip(P, O)))
    return R


def bilan(suffixe="N12_KE", mode="scalaire", verbeux=True):
    """Scores par cas, scores globaux, et effets d'un changement de bâtiment (différences)."""
    M, pts = mesures()
    P = {(c, a): rapport(c, a, suffixe, pts, mode) for c in CONFIGS for a in ANGLES if existe(nom(c, a, suffixe))}
    res = {f"{c}_{a:g}": stats(P[(c, a)], M[(c, a)]) for c, a in P}
    tous = list(P)
    res["total"] = stats(np.concatenate([P[k] for k in tous]), np.concatenate([M[k] for k in tous]))
    eff = {}
    for c1, c2 in (("immeuble", "tour"), ("vide", "immeuble"), ("vide", "tour")):
        an = [a for a in ANGLES if (c1, a) in P and (c2, a) in P]
        if an:
            dP = np.concatenate([P[(c2, a)] - P[(c1, a)] for a in an])
            dO = np.concatenate([M[(c2, a)] - M[(c1, a)] for a in an])
            pente = float((dP @ dO)/(dO @ dO))
            eff[f"{c1}->{c2}"] = dict(n=len(dO), r=float(np.corrcoef(dP, dO)[0, 1]), pente=pente,
                                      mes=float(dO.mean()), calc=float(dP.mean()),
                                      rmse=float(np.sqrt(np.mean((dP - dO)**2))),
                                      signe=float(np.mean(np.sign(dP[np.abs(dO) > 0.1]) == np.sign(dO[np.abs(dO) > 0.1]))),
                                      dP=dP, dO=dO)
    if verbeux:
        for k, s in res.items():
            print(ligne(k, s))
        for k, e in eff.items():
            print(f"effet {k:18s} n={e['n']} r {e['r']:.3f}  pente {e['pente']:.2f}  moyenne mesurée {e['mes']:+.3f} "
                  f"calculée {e['calc']:+.3f}  rmse {e['rmse']:.3f}  bon signe si |effet| > 0,1 : {e['signe']:.2f}")
    return res, eff, P


# ---------------------------------------------------------------- cas A : tour isolée
def longueurs(s, b=0.08):
    """X_F : point de recollement derrière la tour (axe, première maille) ; X_R : sur le toit."""
    U = s["U"][:, 0, :, 0]                  # plan adjacent à la symétrie
    x = s.xc

    def zero(i0, u):
        """Premier passage de u < 0 à u > 0 à partir de i0 ; None si jamais négatif."""
        neg = False
        for i in range(i0, len(u) - 1):
            if not np.isfinite(u[i]):
                break
            neg |= u[i] < 0
            if neg and u[i] < 0 <= u[i + 1]:
                return x[i] - u[i]*(x[i + 1] - x[i])/(u[i + 1] - u[i])
        return np.inf if neg else None
    aval = int(np.searchsorted(x, b/2))
    XF = zero(aval, U[:, 0])
    toit = int(np.searchsorted(s.zc, 2*b))
    i1, i2 = int(np.searchsorted(x, -b/2)), aval
    u = U[i1:i2, toit]
    XR = None
    if (u < 0).any():
        XR = "jusqu'au bord" if u[-1] < 0 else None
        for i in range(len(u) - 1):
            if u[i] < 0 <= u[i + 1]:
                XR = (x[i1 + i] - u[i]*(x[i1 + i + 1] - x[i1 + i])/(u[i + 1] - u[i]) + b/2)/b
    return (None if XF is None else (XF - b/2)/b), XR


def casA(N=18, mods=tuple(MODELES)):
    R = lire("RS-caseA.csv")
    pts, Um, km = R[:, 1:4].copy(), R[:, 4:7], R[:, 10]
    UH = 4.491 if False else None
    from profil import Profil
    UH = float(Profil("A").U(0.16))
    out = {}
    for m in mods:
        n = f"A_N{N}_{m}"
        if not existe(n):
            continue
        s = Solution(n)
        XF, XR = longueurs(s)
        U = s.interpoler("U", pts)
        k = s.interpoler("k", pts)
        st = {c: stats(U[:, i]/UH, Um[:, i]/UH) for i, c in enumerate("UVW")}
        sk = stats(k/UH**2, km/UH**2)
        st["U"]["hit"] = float(np.mean((np.abs(U[:, 0] - Um[:, 0]) <= 0.25*np.abs(Um[:, 0])) | (np.abs(U[:, 0] - Um[:, 0]) <= 0.05*UH)))
        out[m] = dict(XF=XF, XR=XR, U=st["U"], V=st["V"], W=st["W"], k=sk)
        print(f"{n:12s} X_F/b {XF:.2f}  X_R/b {XR if XR is None or isinstance(XR, str) else round(XR, 2)}   "
              f"U/U_H : rmse {st['U']['rmse']:.3f} r {st['U']['r']:.3f} q {st['U']['hit']:.2f}   "
              f"W : rmse {st['W']['rmse']:.3f} r {st['W']['r']:.3f}   k/U_H² : biais {sk['biais']:+.4f} rmse {sk['rmse']:.4f} r {sk['r']:.3f}")
    return out


if __name__ == "__main__":
    cmd, arg = sys.argv[1], sys.argv[2:]
    if cmd == "symetries":
        symetries(*arg)
    elif cmd == "modeles":
        modeles(*(int(a) for a in arg))
    elif cmd == "bilan":
        bilan(*arg)
    elif cmd == "casA":
        casA(*(int(a) for a in arg))
