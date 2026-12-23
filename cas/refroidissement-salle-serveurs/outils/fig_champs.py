#!/usr/bin/env python3
"""fig_champs.py -- coupes de température et de vitesse dans la salle.

    python3 fig_champs.py <nom> [x]      aperçu : coupe y-z en x et plan horizontal à 1,5 m
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import distance_transform_edt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import maillage as M                                    # noqa: E402
import salle as S                                       # noqa: E402
import style as Y                                       # noqa: E402


def coupe(s, champ, axe, pos):
    """Tranche de mailles la plus proche : (coordonnées des bords u, v, tableau (nu, nv[, 3]))."""
    i = int(np.clip(np.searchsorted((s.x, s.y, s.z)[axe], pos) - 1, 0, s.cid.shape[axe] - 1))
    F = np.take(s[champ] if isinstance(champ, str) else champ, i, axis=axe)
    u, v = [a for k, a in enumerate((s.x, s.y, s.z)) if k != axe]
    return u, v, F


def coupures(config, axe, pos):
    """Parois minces du confinement qui traversent une coupe : (axe de leur normale dans la coupe, position, début, fin)."""
    zt = {"ouvert": 0.0, "porte": S.HBAIE, "rideaux": M.ZRIDEAU, "complet": S.LZ}[config]
    L = []
    if axe == 0 and pos > S.XBAIES and zt > S.HBAIE:            # coupe y-z : rideaux ou panneaux
        L += [(0, y, S.HBAIE, zt) for y in (S.YA[1], S.YB[0])]
    if axe == 2 and pos < zt:                                   # plan x-y : porte
        L.append((0, S.XBAIES, S.YA[1], S.YB[0]))
        if pos > S.HBAIE:
            L += [(1, y, S.XBAIES, S.LX) for y in (S.YA[1], S.YB[0])]
    return L


def affiner(u, v, F, cp=(), n=5):
    """Champ interpolé linéairement entre centres de mailles, sans traverser ni les solides ni les parois minces cp."""
    vide = ~np.isfinite(F)
    G = F[tuple(distance_transform_edt(vide, return_distances=False, return_indices=True))] if vide.any() else F
    B, C = (u, v), [0.5*(b[1:] + b[:-1]) for b in (u, v)]
    fins = [np.concatenate([np.linspace(a, c, n, endpoint=False) for a, c in zip(b[:-1], b[1:])] + [b[-1:]]) for b in B]
    g = np.stack(np.meshgrid(*(np.clip(0.5*(b[1:] + b[:-1]), c[0], c[-1]) for b, c in zip(fins, C)), indexing="ij"), -1)
    for k, p, a, b in cp:                                       # de chaque côté d'une paroi, la valeur de la maille voisine
        i, w = int(np.argmin(np.abs(B[k] - p))), g[..., 1 - k]
        for j, cote in ((i - 1, g[..., k] < p), (i, g[..., k] > p)):
            c = C[k][j]
            m = cote & (np.abs(g[..., k] - p) < abs(c - p)) & (w > a) & (w < b)
            g[..., k][m] = c
    H = RegularGridInterpolator(C, G)(g)
    H[np.repeat(np.repeat(vide, n, 0), n, 1)] = np.nan
    return (*fins, H)


def lisse(s, champ, axe, pos):
    """Coupe interpolée de la température (°C) ou du module de la vitesse (m/s)."""
    u, v, F = coupe(s, champ, axe, pos)
    return affiner(u, v, F - 273.15 if champ == "T" else np.linalg.norm(F, axis=-1), coupures(s.p["config"], axe, pos))


def temperature(ax, s, axe, pos, cmap=Y.DIV, norm=Y.TNORM):
    u, v, T = lisse(s, "T", axe, pos)
    h = ax.pcolormesh(u, v, T.T, cmap=cmap, norm=norm, rasterized=True)
    ax.set_facecolor(Y.BATI)
    Y.carte(ax, (u[0], u[-1], v[0], v[-1]))
    return h


def vitesse(ax, s, axe, pos, vmax=1.5):
    u, v, U = lisse(s, "U", axe, pos)
    h = ax.pcolormesh(u, v, U.T, cmap=Y.SEQ, vmin=0, vmax=vmax, rasterized=True)
    ax.set_facecolor(Y.BATI)
    Y.carte(ax, (u[0], u[-1], v[0], v[-1]))
    return h


def vecteurs(ax, s, axe, pos, pas=0.22, ech=0.30, c="#191919"):
    """Flèches de la vitesse dans le plan, sur une grille régulière."""
    k = [i for i in range(3) if i != axe]
    b = (s.x, s.y, s.z)
    gu, gv = np.meshgrid(np.arange(b[k[0]][0] + pas/2, b[k[0]][-1], pas), np.arange(b[k[1]][0] + pas/2, b[k[1]][-1], pas), indexing="ij")
    P = np.zeros((gu.size, 3))
    P[:, axe], P[:, k[0]], P[:, k[1]] = pos, gu.ravel(), gv.ravel()
    ii = [np.clip(np.searchsorted(b[i], P[:, i]) - 1, 0, s.cid.shape[i] - 1) for i in range(3)]
    ok = s.cid[tuple(ii)] >= 0
    U = s.interpoler("U", P[ok])
    ax.quiver(P[ok, k[0]], P[ok, k[1]], U[:, k[0]], U[:, k[1]], angles="xy", scale_units="xy", scale=1/ech, width=0.0028,
              headwidth=3.4, headlength=4, headaxislength=3.6, color=c, lw=0, pivot="mid")


def fleches_plan(ax, s, z, pas=0.22, ech=0.30, c="#191919"):
    """Flèches de la vitesse dans un plan horizontal, y en abscisse et x en ordonnée."""
    gx, gy = np.meshgrid(np.arange(pas/2, s.x[-1], pas), np.arange(pas/2, s.y[-1], pas), indexing="ij")
    P = np.c_[gx.ravel(), gy.ravel(), np.full(gx.size, z)]
    ii = [np.clip(np.searchsorted(b, P[:, i]) - 1, 0, s.cid.shape[i] - 1) for i, b in enumerate((s.x, s.y, s.z))]
    P = P[s.cid[tuple(ii)] >= 0]
    U = s.interpoler("U", P)
    ax.quiver(P[:, 1], P[:, 0], U[:, 1], U[:, 0], angles="xy", scale_units="xy", scale=1/ech, width=0.0028,
              headwidth=3.4, headlength=4, headaxislength=3.6, color=c, lw=0, pivot="mid")


if __name__ == "__main__":
    s = champs.Solution(sys.argv[1])
    x = float(sys.argv[2]) if len(sys.argv) > 2 else 3.6
    fig, a = plt.subplots(2, 2, figsize=(11, 8), gridspec_kw=dict(height_ratios=[3.15, 5.08]))
    for ax, f in zip(a[0], (temperature, vitesse)):
        h = f(ax, s, 0, x)
        vecteurs(ax, s, 0, x, 0.15, 0.25)
        fig.colorbar(h, ax=ax, shrink=0.7)
        ax.set_title(f"{s.nom} coupe x = {x}")
    for ax, f in zip(a[1], (temperature, vitesse)):
        u, v, T = coupe(s, "T" if f is temperature else "U", 2, 1.5)
        D = (T - 273.15) if f is temperature else np.linalg.norm(T, axis=-1)
        h = ax.pcolormesh(v, u, D, cmap=Y.DIV if f is temperature else Y.SEQ, norm=Y.TNORM if f is temperature else plt.Normalize(0, 1.2))
        ax.set_aspect("equal")
        ax.set_title("plan z = 1,5 m")
        fig.colorbar(h, ax=ax, shrink=0.7)
    out = os.path.join(sys.argv[3] if len(sys.argv) > 3 else ".", f"champs_{s.nom}.png")
    fig.savefig(out, dpi=110)
    print(out)
