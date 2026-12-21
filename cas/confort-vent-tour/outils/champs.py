#!/usr/bin/env python3
"""
champs.py -- lecture des champs OpenFOAM (binaires) sur la grille structurée de l'étude.

Le maillage est un produit tensoriel : chaque champ se range dans un tableau (nx, ny, nz),
NaN dans les bâtiments. L'interpolation est trilinéaire entre centres de mailles ; près d'une
paroi, les centres situés dans un bâtiment sont ignorés (poids renormalisés).
"""
import json
import os
import re

import numpy as np

CALCULS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calculs")


def lire_champ(chemin, ncell):
    """internalField d'un champ binaire ou ascii, uniforme ou non."""
    b = open(chemin, "rb").read()
    i = b.index(b"internalField")
    t = b[i:i + 200]
    vect = b"volVectorField" in b[:1200]
    m = re.match(rb"internalField\s+uniform\s+([^;]+);", t)
    if m:
        v = np.array([float(a) for a in m.group(1).strip(b"() ").split()])
        return np.tile(v, (ncell, 1)) if vect else np.full(ncell, v[0])
    m = re.match(rb"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", t)
    n, d = int(m.group(2)), i + m.end()
    assert n == ncell, (chemin, n, ncell)
    if b"format      binary" in b[:600] or b"format binary" in b[:600]:
        a = np.frombuffer(b, "<f8", n*(3 if vect else 1), d)
    else:
        a = np.array(re.sub(rb"[()]", b" ", b[d:b.index(b"\n)\n", d)]).split(), float)
    return a.reshape(n, 3).copy() if vect else a.copy()


class Solution:
    """Solution d'un calcul : s["U"] -> tableau (nx, ny, nz, 3) ; moyenne finale si elle existe."""

    def __init__(self, nom, temps=None):
        self.case = nom if os.path.isabs(nom) else os.path.join(CALCULS, nom)
        self.nom = os.path.basename(self.case)
        g = np.load(os.path.join(self.case, "constant", "grille.npz"))
        self.x, self.y, self.z, self.cid = g["x"], g["y"], g["z"], g["cid"]
        self.xc, self.yc, self.zc = (0.5*(a[1:] + a[:-1]) for a in (self.x, self.y, self.z))
        self.ncell = int(self.cid.max()) + 1
        self.p = json.load(open(os.path.join(self.case, "parametres.json")))
        ts = [d for d in os.listdir(self.case) if re.fullmatch(r"\d+(\.\d+)?", d)
              and os.path.isfile(os.path.join(self.case, d, "U"))]
        self.t = str(temps) if temps is not None else max(ts, key=float)
        self.demi = self.p["angle"] == 0 and self.p["geom"] != "fetch"
        self._c = {}

    def __getitem__(self, nom):
        if nom not in self._c:
            d = os.path.join(self.case, self.t)
            f = os.path.join(d, nom + "Mean")
            if not os.path.isfile(f):
                f = os.path.join(d, nom)
            v = lire_champ(f, self.ncell)
            a = np.full(self.cid.shape + v.shape[1:], np.nan)
            m = self.cid >= 0
            a[m] = v[self.cid[m]]
            self._c[nom] = a
        return self._c[nom]

    def interpoler(self, nom, pts):
        """Trilinéaire aux points (n, 3) ; demi-domaine complété par symétrie (y -> |y|)."""
        F = self[nom]
        pts = np.asarray(pts, float)
        ys = pts[:, 1]
        if self.demi:
            ys = np.abs(ys)
        ind, w = [], []
        for c, v in ((self.xc, pts[:, 0]), (self.yc, ys), (self.zc, pts[:, 2])):
            if len(c) == 1:
                ind.append((np.zeros(len(v), int), np.zeros(len(v), int)))
                w.append(np.zeros(len(v)))
                continue
            i = np.clip(np.searchsorted(c, v) - 1, 0, len(c) - 2)
            ind.append((i, i + 1))
            w.append(np.clip((v - c[i])/(c[i + 1] - c[i]), 0, 1))
        num, den = 0.0, 0.0
        for a in (0, 1):
            for b in (0, 1):
                for d in (0, 1):
                    val = F[ind[0][a], ind[1][b], ind[2][d]]
                    pp = (w[0] if a else 1 - w[0])*(w[1] if b else 1 - w[1])*(w[2] if d else 1 - w[2])
                    ok = np.isfinite(val if val.ndim == 1 else val[:, 0])
                    pp = np.where(ok, pp, 0.0)
                    val = np.where(ok if val.ndim == 1 else ok[:, None], val, 0.0)
                    num = num + (pp if val.ndim == 1 else pp[:, None])*val
                    den = den + pp
        den = np.where(den > 1e-12, den, np.nan)
        r = num/(den if num.ndim == 1 else den[:, None])
        if np.isnan(r).any():               # point intérieur à un bâtiment de la source
            m = np.isnan(r) if r.ndim == 1 else np.isnan(r[:, 0])
            r[m] = 0.0 if nom in ("U", "p") else np.nanmedian(F)
        if self.demi and r.ndim == 2:
            r = r.copy()
            r[:, 1] *= np.where(pts[:, 1] < 0, -1, 1)
        return r
