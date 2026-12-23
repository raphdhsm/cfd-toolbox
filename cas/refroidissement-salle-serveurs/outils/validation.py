#!/usr/bin/env python3
"""
validation.py -- comparaison aux mesures de la salle : 17 vitesses, 15 températures.

    python3 validation.py T_kEpsilon_75 T_kOmegaSST_75 ...

La sonde de vitesse (Dantec 54T33) est omnidirectionnelle : elle mesure la moyenne du module de la
vitesse instantanée, E|v|, et non le module de la vitesse moyenne |U|. Pour une turbulence isotrope et
gaussienne d'énergie k (écart-type s = racine(2k/3) sur chaque axe), avec m = |U|/s :
    E|v| = s racine(2/pi) exp(-m²/2) + (|U| + s²/|U|) erf(m/racine(2))
"""
import csv
import os
import sys

import numpy as np
from scipy.special import erf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import salle as S                                       # noqa: E402

DON = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "donnees", "lulea")


def table(f):
    return list(csv.DictReader(open(os.path.join(DON, f))))


def vitesses():
    t = table("vitesses.csv")
    return ([r["ligne"] for r in t], np.array([float(r["z_m"]) for r in t]),
            np.array([float(r["vitesse_m_s"]) for r in t]), np.array([float(r["incertitude_m_s"]) for r in t]))


def module(U, k):
    """Moyenne du module de la vitesse instantanée, lue par une sonde omnidirectionnelle."""
    s = np.sqrt(np.maximum(2*np.asarray(k)/3, 1e-12))
    U = np.maximum(U, 1e-9)
    m = U/s
    return s*np.sqrt(2/np.pi)*np.exp(-m*m/2) + (U + s*s/U)*erf(m/np.sqrt(2))


def simulees(nom, decal=None, vers_axe=0.0):
    """
    (|U|, E|v|) aux 17 points ; decal : décalage (dx, dy) de la sonde ; vers_axe : rapprochement (m) du milieu du
    couloir chaud, pour les lignes L1 à L3.
    """
    s = nom if isinstance(nom, champs.Solution) else champs.Solution(nom)
    L, z, *_ = vitesses()
    pts = np.array([(*S.LIGNES[l], zz) for l, zz in zip(L, z)])
    if decal is not None:
        pts[:, :2] += np.asarray(decal)
    if vers_axe:
        for i, l in enumerate(L):
            if l in ("L1", "L2", "L3"):
                pts[i, 1] += vers_axe*np.sign(0.5*(S.YA[1] + S.YB[0]) - pts[i, 1])
    # énergie des fluctuations : turbulence du modèle + lentes oscillations résolues par le calcul
    ec = s["k"].copy()
    if s.existe("UPrime2Mean"):
        t = champs.lire_champ(os.path.join(s.case, s.t, "UPrime2Mean"), s.ncell)
        a = np.full(s.cid.shape, np.nan)
        a[s.cid >= 0] = 0.5*(t[:, 0] + t[:, 3] + t[:, 5])[s.cid[s.cid >= 0]]
        ec = ec + a
    U = np.linalg.norm(s.interpoler("U", pts), axis=1)
    return U, module(U, s.interpoler(ec, pts))


def position(nom, d=0.05):
    """Demi-étendue de E|v| quand la sonde se déplace de d (m) dans l'une des quatre directions horizontales."""
    s = nom if isinstance(nom, champs.Solution) else champs.Solution(nom)
    v = np.array([simulees(s, q)[1] for q in ((d, 0), (-d, 0), (0, d), (0, -d))])
    return 0.5*(np.maximum(v.max(0), simulees(s)[1]) - np.minimum(v.min(0), simulees(s)[1]))


def publiees(modele):
    L, z, *_ = vitesses()
    t = [r for r in table("profils_publies.csv") if r["modele"] == modele]
    v = []
    for l, zz in zip(L, z):
        q = np.array([(float(r["z_m"]), float(r["vitesse_m_s"])) for r in t if r["ligne"] == l])
        v.append(np.interp(zz, q[:, 0], q[:, 1]))
    return np.array(v)


def scores(v, sel=slice(None)):
    _, _, m, _ = vitesses()
    e = (v - m)[sel]
    return dict(biais=e.mean(), eam=np.abs(e).mean(), eqm=np.sqrt((e**2).mean()), r=np.corrcoef(v[sel], m[sel])[0, 1])


def temperatures(nom):
    """Écarts (calcul - mesure) aux capteurs, à l'avant et à l'arrière ; 0 K = accord."""
    s = nom if isinstance(nom, champs.Solution) else champs.Solution(nom)
    B = champs.bilan(s.nom)
    m = B["Time"] >= champs_t0(s)
    ligne = []
    for r in table("temperatures.csv"):
        b = int(r["baie"][1:])
        x = 0.5*sum(S.ouverture(b)[:2])
        yav, yar = (S.YA[0] - 0.04, S.YA[1] + 0.04) if S.RANG[b][1] == "A" else (S.YB[1] + 0.04, S.YB[0] - 0.04)
        T = s.interpoler("T", [(x, yav if r["face"] == "avant" else yar, 1.15)])[0] - 273.15
        Tf = B[f"R{b}_{r['face']}:T"][m].mean() - 273.15
        ligne.append((r["baie"], r["face"], float(r["mesure_C"] or "nan"), float(r["cfx_rsm_C"]), T, Tf))
    return ligne


def champs_t0(s):
    from cas import DEFAUT
    return {**DEFAUT, **s.p}["t_init"]


if __name__ == "__main__":
    L, z, vm, inc = vitesses()
    noms = [a for a in sys.argv[1:] if not a.startswith("-")]
    col = {n: simulees(n) for n in noms}
    pub = {m: publiees(m) for m in ("k-epsilon", "RSM", "DES")}
    print("point      mesure  " + "  ".join(f"{n[-14:]:>14s}" for n in noms) + "   " + "  ".join(f"CFX {m:>9s}" for m in pub))
    for i in range(len(vm)):
        print(f"{L[i]} z={z[i]:.1f}   {vm[i]:.3f}  " + "  ".join(f"{col[n][0][i]:6.3f}/{col[n][1][i]:6.3f} " for n in noms)
              + "   " + "  ".join(f"{pub[m][i]:13.3f}" for m in pub))
    chaud = np.array([l in ("L1", "L2", "L3") for l in L])
    for titre, sel in (("tous", slice(None)), ("couloir chaud", chaud), ("L4-L5", ~chaud)):
        print(f"--- {titre}")
        for n in noms:
            a, b = scores(col[n][0], sel), scores(col[n][1], sel)
            print(f"{n:26s} |U| biais {a['biais']:+.3f} eam {a['eam']:.3f} eqm {a['eqm']:.3f} r {a['r']:.2f}"
                  f"   E|v| biais {b['biais']:+.3f} eam {b['eam']:.3f} eqm {b['eqm']:.3f} r {b['r']:.2f}")
        for m in pub:
            a = scores(pub[m], sel)
            print(f"CFX {m:22s} |U| biais {a['biais']:+.3f} eam {a['eam']:.3f} eqm {a['eqm']:.3f} r {a['r']:.2f}")
    if "--T" in sys.argv:
        for n in noms:
            t = temperatures(n)
            print(n)
            for r in t:
                print(f"  {r[0]:4s}{r[1]:8s} mesure {r[2]:6.2f}  CFX {r[3]:6.2f}  capteur {r[4]:6.2f}  face {r[5]:6.2f}")
            for f in ("avant", "arriere"):
                e = np.array([(q[4] - q[2], q[5] - q[2], q[3] - q[2]) for q in t if q[1] == f and q[2] == q[2]])
                print(f"  {f}: écart moyen capteur {e[:, 0].mean():+.2f}, face {e[:, 1].mean():+.2f}, CFX {e[:, 2].mean():+.2f} ; "
                      f"max {np.abs(e[:, 0]).max():.2f}, {np.abs(e[:, 1]).max():.2f}, {np.abs(e[:, 2]).max():.2f}")
