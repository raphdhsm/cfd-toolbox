#!/usr/bin/env python3
"""
champs.py -- lecture des champs OpenFOAM (binaires) sur la grille structurée de l'étude.

Le maillage est un produit tensoriel : chaque champ se range dans un tableau (nx, ny, nz), NaN dans
les baies, les climatiseurs et les armoires. L'interpolation est trilinéaire entre centres de mailles ;
près d'une paroi, les centres situés dans un solide sont ignorés (poids renormalisés).
"""
import json
import os
import re

import numpy as np

CALCULS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calculs")


def lire_champ(chemin, ncell):
    """internalField d'un champ binaire, uniforme ou non."""
    b = open(chemin, "rb").read()
    i = b.index(b"internalField")
    vect = b"volVectorField" in b[:1200]
    m = re.match(rb"internalField\s+uniform\s+([^;]+);", b[i:i + 200])
    if m:
        v = np.array([float(a) for a in m.group(1).strip(b"() ").split()])
        return np.tile(v, (ncell, 1)) if vect else np.full(ncell, v[0])
    m = re.match(rb"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", b[i:i + 200])
    n, d = int(m.group(2)), i + m.end()
    assert n == ncell, (chemin, n, ncell)
    nc = {b"scalar": 1, b"vector": 3, b"symmTensor": 6}[m.group(1)]
    a = np.frombuffer(b, "<f8", n*nc, d)
    return a.reshape(n, nc).copy() if nc > 1 else a.copy()


def temps(case):
    return sorted((d for d in os.listdir(case) if re.fullmatch(r"\d+(\.\d+)?", d) and float(d) > 0
                   and os.path.isfile(os.path.join(case, d, "U"))), key=float)


class Solution:
    """Solution d'un calcul : s["U"] -> tableau (nx, ny, nz, 3) ; la moyenne temporelle si elle existe."""

    def __init__(self, nom, instant=None, moyenne=True):
        self.case = nom if os.path.isabs(nom) else os.path.join(CALCULS, nom)
        self.nom = os.path.basename(self.case)
        g = np.load(os.path.join(self.case, "constant", "grille.npz"))
        self.x, self.y, self.z, self.cid = g["x"], g["y"], g["z"], g["cid"]
        self.xc, self.yc, self.zc = (0.5*(a[1:] + a[:-1]) for a in (self.x, self.y, self.z))
        self.ncell = int(self.cid.max()) + 1
        self.p = json.load(open(os.path.join(self.case, "parametres.json")))
        self.t = str(instant) if instant is not None else temps(self.case)[-1]
        self.moyenne = moyenne
        self._c = {}

    @property
    def volumes(self):
        return np.where(self.cid >= 0, np.diff(self.x)[:, None, None]*np.diff(self.y)[None, :, None]*np.diff(self.z)[None, None, :], 0)

    def existe(self, nom):
        return os.path.isfile(os.path.join(self.case, self.t, nom))

    def __getitem__(self, nom):
        if nom not in self._c:
            d = os.path.join(self.case, self.t)
            f = os.path.join(d, nom + "Mean")
            if not self.moyenne or not os.path.isfile(f):
                f = os.path.join(d, nom)
            v = lire_champ(f, self.ncell)
            a = np.full(self.cid.shape + v.shape[1:], np.nan)
            m = self.cid >= 0
            a[m] = v[self.cid[m]]
            self._c[nom] = a
        return self._c[nom]

    def interpoler(self, nom, pts):
        F = self[nom] if isinstance(nom, str) else nom
        pts = np.asarray(pts, float)
        ind, w = [], []
        for c, v in ((self.xc, pts[:, 0]), (self.yc, pts[:, 1]), (self.zc, pts[:, 2])):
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
        return num/(den if num.ndim == 1 else den[:, None])


def bilan(nom):
    """Journal du tableau de bord : dict colonne -> tableau, tous les fichiers successifs réunis."""
    d = os.path.join(CALCULS, nom, "postProcessing", "bilan")
    blocs, cols = [], None
    for t in sorted(os.listdir(d), key=float):
        for f in sorted(os.listdir(os.path.join(d, t))):
            f = os.path.join(d, t, f)
            with open(f) as fh:
                cols = fh.readline().lstrip("# ").split()
            a = np.loadtxt(f, ndmin=2)
            if blocs and len(a):
                blocs[-1] = blocs[-1][blocs[-1][:, 0] < a[0, 0] - 1e-9]
            blocs.append(a)
    A = np.concatenate(blocs)
    return {c: A[:, i] for i, c in enumerate(cols)}
