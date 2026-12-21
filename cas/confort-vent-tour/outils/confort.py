#!/usr/bin/env python3
"""
confort.py -- cartes de confort NEN 8100 autour du pied de la tour, calculées et mesurées.

Zone d'étude : les rues autour de l'immeuble central, |x|, |y| <= 1,5 D (60 m x 60 m), là où se
trouvent les 120 points de mesure. Les mailles y sont uniformes (D/N) : les surfaces par classe
sont donc des comptages de mailles.

    python3 confort.py [suffixe]
"""
import os
import sys

import numpy as np

from champs import Solution
from climat import CLASSES, SEUIL, SEUIL_DANGER, Climat, classe, mesures_seize, seize_directions
from mesures import ANGLES, calcul, mesures
from validation import existe, nom

D, Z = 0.2, 0.02                # m (soufflerie) : côté d'un immeuble, plan piéton
ECH = 100.0                     # 1 m de maquette = 100 m
DEMI = 1.5                      # demi-côté de la zone d'étude (D)
BATI = {"vide": 0.0, "immeuble": 0.5, "tour": 0.5, "tour30": 0.5, "auvent": 0.5, "socle": 0.75, "ecrans": 0.5}
NOMS = {"vide": "parcelle libre", "immeuble": "immeuble 20 m", "tour": "tour 40 m", "tour30": "tour 30 m",
        "auvent": "tour + auvent", "socle": "tour + socle", "ecrans": "tour + écrans"}
_CL = {}


def climat(orientation=0.0, annees=None, z0_station=0.03):
    cle = (orientation, tuple(annees) if annees is not None else None, z0_station)
    if cle not in _CL:
        _CL[cle] = Climat(orientation, annees, z0_station)
    return _CL[cle]


def points_zone(N):
    """Centres des mailles de la zone d'étude, en (n, 2) ; grille de côté 3 N."""
    c = (np.arange(3*N) + 0.5)/N - DEMI
    X, Y = np.meshgrid(c*D, c*D, indexing="ij")
    return np.column_stack([X.ravel(), Y.ravel()])


def hors_bati(q, demi):
    return (np.abs(q[:, 0]) > demi*D) | (np.abs(q[:, 1]) > demi*D)


class Carte:
    """Rapports de vitesse des 16 directions et dépassements sur la zone d'étude."""

    def __init__(self, config, suffixe="N12_KE", mode="scalaire"):
        self.config = config
        s = {a: Solution(nom(config, a, suffixe)) for a in ANGLES}
        self.N = s[0.0].p["N"]
        self.q = points_zone(self.N)
        self.libre = hors_bati(self.q, BATI[config])
        self.commune = hors_bati(self.q, 0.75)                  # sol libre dans toutes les variantes
        self.pied = self.libre & ~self.commune                  # couronne de 5 m au pied de la tour
        self.R = seize_directions(lambda a, q: calcul(s[a], np.column_stack([q, np.full(len(q), Z)]), mode), self.q)

    def P(self, seuil=SEUIL, **kw):
        return climat(**kw).depassement(self.R, seuil)

    def bilan(self, zone="libre", **kw):
        """Surfaces (m², grandeur réelle) par classe, dépassement moyen et maximal dans la zone."""
        m = getattr(self, zone)
        P, Pd = self.P(**kw)[m], self.P(SEUIL_DANGER, **kw)[m]
        aire = (D*ECH/self.N)**2
        k = np.bincount(classe(P), minlength=5)
        return dict(surface=float(m.sum()*aire), classes=[float(v*aire) for v in k],
                    part=[float(v/m.sum()) for v in k], moyen=float(P.mean()), max=float(P.max()),
                    q95=float(np.quantile(P, 0.95)), danger_max=float(Pd.max()),
                    R_moyen=float(self.R[:, m].mean()), R_max=float(self.R[:, m].max()))

    def image(self, v):
        """Vecteur de la zone -> tableau (3N, 3N), NaN dans le bâti."""
        return np.where(self.libre, v, np.nan).reshape(3*self.N, 3*self.N)


def decision(config, suffixe="N12_KE", mode="scalaire", **kw):
    """Classe mesurée et classe calculée aux 120 points."""
    M, pts = mesures()
    Rm = mesures_seize(M, pts, config)
    s = {a: Solution(nom(config, a, suffixe)) for a in ANGLES}
    Rc = seize_directions(lambda a, q: calcul(s[a], np.column_stack([q, np.full(len(q), Z)]), mode), pts[:, :2])
    Pm, Pc = climat(**kw).depassement(Rm), climat(**kw).depassement(Rc)
    cm, cc = classe(Pm), classe(Pc)
    conf = np.zeros((5, 5), int)
    np.add.at(conf, (cm, cc), 1)
    return dict(Pm=Pm, Pc=Pc, cm=cm, cc=cc, confusion=conf, exact=float(np.mean(cm == cc)),
                une=float(np.mean(np.abs(cm - cc) <= 1)), sous=float(np.mean(cc < cm)), sur=float(np.mean(cc > cm)),
                pts=pts, Rm=Rm, Rc=Rc, biais=float(np.mean(Pc - Pm)), r=float(np.corrcoef(Pc, Pm)[0, 1]))


if __name__ == "__main__":
    suf = sys.argv[1] if len(sys.argv) > 1 else "N12_KE"
    for c in BATI:
        if not all(existe(nom(c, a, suf)) for a in ANGLES):
            continue
        C = Carte(c, suf)
        for z in ("libre", "commune", "pied"):
            if not getattr(C, z).any():
                continue
            b = C.bilan(z)
            print(f"{c:9s} {z:8s} {b['surface']:6.0f} m²  P moyen {b['moyen']:5.2f} %  q95 {b['q95']:5.2f}  max {b['max']:5.2f}  "
                  f"danger max {b['danger_max']:.4f} %  " + " ".join(f"{k}:{100*v:4.1f}%" for k, v in zip(CLASSES, b["part"])))
        if c in ("vide", "immeuble", "tour"):
            d = decision(c, suf)
            print(f"   décision : classe exacte {100*d['exact']:.1f} %, à une classe près {100*d['une']:.1f} %, "
                  f"sous-estimée {100*d['sous']:.1f} %, surestimée {100*d['sur']:.1f} %  (r = {d['r']:.3f})")
