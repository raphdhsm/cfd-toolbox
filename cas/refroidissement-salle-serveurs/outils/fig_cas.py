#!/usr/bin/env python3
"""fig_cas.py -- figures de présentation : plan et coupe de la salle, configurations étudiées."""
import os
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import maillage as M                                    # noqa: E402
import salle as S                                       # noqa: E402
import style as Y                                       # noqa: E402

FROID, CHAUD = "#dcecfd", "#fbe3df"
FL_F, FL_C = "#1b64be", "#dc3c3d"


def fleche(ax, a, b, c, w=0.9, ech=6, style="-|>", rad=0.0):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=ech, lw=w, color=c, shrinkA=0, shrinkB=0,
                                 connectionstyle=f"arc3,rad={rad}", zorder=6))


def boite(ax, x0, x1, y0, y1, fc=Y.BATI, ec="white", lw=0.6, z=2, **k):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=fc, ec=ec, lw=lw, zorder=z, **k))


def cote(ax, a, b, txt, dec=(0, 0), rot=0, **k):
    ax.annotate("", a, b, arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=Y.TXT2, shrinkA=0, shrinkB=0, mutation_scale=5), zorder=7)
    ax.text(0.5*(a[0] + b[0]) + dec[0], 0.5*(a[1] + b[1]) + dec[1], txt, fontsize=5.8, color=Y.TXT2, rotation=rot,
            ha="center", va="center", zorder=8, **k)


def plan(ax):
    boite(ax, 0, S.LX, 0, S.LY, fc="white", ec=Y.TXT, lw=0.9, z=0)
    boite(ax, S.XBAIES, S.LX, S.YA[1], S.YB[0], fc=CHAUD, ec="none", z=1)
    boite(ax, S.XBAIES, S.LX, S.PCLIM, S.YA[0], fc=FROID, ec="none", z=1)
    boite(ax, S.XBAIES, S.LX, S.YB[1], S.LY - S.PCLIM, fc=FROID, ec="none", z=1)
    for b, (n, r) in S.RANG.items():
        x1 = S.LX - 0.6*n
        y0, y1 = S.YA if r == "A" else S.YB
        boite(ax, x1 - 0.6, x1, y0, y1, fc="#e9e9e9" if S.P_BAIE[b] == 0 else Y.BATI)
        ax.text(x1 - 0.3, 0.5*(y0 + y1), f"R{b}", ha="center", va="center", fontsize=6.5, zorder=5)
        if S.P_BAIE[b]:
            d = 1 if r == "A" else -1
            yav, yar = (y0, y1) if r == "A" else (y1, y0)
            fleche(ax, (x1 - 0.3, yav - 0.24*d), (x1 - 0.3, yav - 0.02*d), FL_F, 0.7, 5)
            fleche(ax, (x1 - 0.3, yar + 0.02*d), (x1 - 0.3, yar + 0.24*d), FL_C, 0.7, 5)
    for c, (x0, x1) in S.XCLIM.items():
        y = (0, S.PCLIM) if S.MUR[c] == "y0" else (S.LY - S.PCLIM, S.LY)
        boite(ax, x0, x1, *y, fc="#9dc8f7")
        ax.text(0.5*(x0 + x1), sum(y)/2, f"C{c}", ha="center", va="center", fontsize=6.5, zorder=5)
        d = 1 if S.MUR[c] == "y0" else -1
        yf = y[1] if d > 0 else y[0]
        for f in (0.25, 0.75):
            u = S.XSOUF[c][0] + f*(S.XSOUF[c][1] - S.XSOUF[c][0])
            fleche(ax, (u, yf + 0.03*d), (u, yf + 0.38*d), FL_F, 0.9, 6)
    boite(ax, 0, 0.30, 0.60, 2.40, fc="#e9e9e9")
    ax.text(0.15, 1.5, "tableau électrique", rotation=90, ha="center", va="center", fontsize=4.6, color=Y.TXT2, zorder=5)
    boite(ax, 0, 0.60, *S.YB, fc="#e9e9e9")
    ax.text(0.30, 4.19, "onduleur", rotation=90, ha="center", va="center", fontsize=4.8, color=Y.TXT2, zorder=5)
    ax.plot([S.XBAIES]*2, [S.YA[1], S.YB[0]], color=Y.TXT, lw=1.6, zorder=6, solid_capstyle="butt")
    ax.text(S.XBAIES - 0.07, 3.60, "porte", ha="right", va="center", fontsize=6)
    for l, (x, y) in S.LIGNES.items():
        ax.plot(x, y, marker="o", ms=4.2, mfc=Y.C[1], mec="white", mew=0.7, zorder=9)
        dx = {"L4": -0.10}.get(l, 0.10)
        ax.text(x + dx, y, l, fontsize=6, va="center", ha="right" if dx < 0 else "left", zorder=9, weight="bold")
    ax.text(4.62, 3.24, "couloir\nchaud", fontsize=5.6, ha="center", va="center", color="#8c1518", zorder=5)
    for y in (1.22, 5.26):
        ax.text(2.80 if y < 3 else 3.6, y, "allée froide", fontsize=6.3, ha="center", va="center", color="#0e3d7e", zorder=5)
    cote(ax, (0, -0.22), (S.LX, -0.22), "5,08 m", (0, -0.22))
    cote(ax, (S.LX + 0.22, 0), (S.LX + 0.22, S.LY), "6,48 m", (0.22, 0), 90)
    ax.set_xlim(-0.1, S.LX + 0.55)
    ax.set_ylim(-0.55, S.LY + 0.1)


def coupe(ax, config="porte", legende=True):
    """Coupe y-z à x = 3,6 m : climatiseurs C2 et C4, baies R8 et R3."""
    boite(ax, 0, S.LY, 0, S.LZ, fc="white", ec=Y.TXT, lw=0.9, z=0)
    ztop = {"ouvert": S.HBAIE, "porte": S.HBAIE, "rideaux": M.ZRIDEAU, "complet": M.ZJEU}[config]
    boite(ax, S.YA[1], S.YB[0], 0, ztop, fc=CHAUD, ec="none", z=1)
    for y, d in ((0, 1), (S.LY - S.PCLIM, -1)):
        boite(ax, y, y + S.PCLIM, 0, S.HCLIM, fc="#9dc8f7")
        yf = S.PCLIM if d > 0 else y
        for z in (0.4, 1.0, 1.6):
            fleche(ax, (yf + 0.03*d, z), (yf + 0.42*d, z), FL_F, 0.9, 6)
        if config != "complet":
            fleche(ax, (y + 0.3, S.HCLIM + 0.42), (y + 0.3, S.HCLIM + 0.04), FL_C, 0.9, 6)
    for y, d in ((S.YA[0], 1), (S.YB[0], -1)):
        boite(ax, y, y + 1.0, 0, S.HBAIE, fc=Y.BATI)
        yav, yar = (y, y + 1.0) if d > 0 else (y + 1.0, y)
        for z in (0.4, 1.0, 1.6):
            fleche(ax, (yav - 0.26*d, z), (yav - 0.03*d, z), FL_F, 0.7, 5)
            fleche(ax, (yar + 0.03*d, z), (yar + 0.26*d, z), FL_C, 0.7, 5)
    if config in ("rideaux", "complet"):
        for y in (S.YA[1], S.YB[0]):
            ax.plot([y, y], [S.HBAIE, ztop], color=Y.TXT, lw=1.5, zorder=6, solid_capstyle="butt")
    if config != "ouvert":                              # porte vue au fond du couloir
        ax.add_patch(Rectangle((S.YA[1] + 0.06, 0.03), S.YB[0] - S.YA[1] - 0.12, ztop - 0.08, fc="none", ec="#8c1518", lw=0.7, zorder=3))
    if config == "complet":
        ax.plot([S.YA[1], S.YB[0]], [S.LZ]*2, color=FL_C, lw=2.2, zorder=6, solid_capstyle="butt")
        fleche(ax, (3.24, 2.45), (3.24, 3.42), FL_C, 1.1, 7)
    else:
        fleche(ax, (3.24, 1.75), (3.24, 2.75), FL_C, 1.1, 7)
        for s in (-1, 1):
            fleche(ax, (3.24 + 0.15*s, 2.86), (3.24 + 1.5*s, 2.94), FL_C, 0.9, 6)
    ax.set_xlim(-0.1, S.LY + 0.1)
    ax.set_ylim(-0.1, S.LZ + (0.45 if config == "complet" else 0.1))
    if legende:
        ax.text(0.30, 1.9, "C2", ha="center", fontsize=6.5, zorder=7)
        ax.text(S.LY - 0.30, 1.9, "C4", ha="center", fontsize=6.5, zorder=7)
        ax.text(2.29, 1.9, "R8", ha="center", fontsize=6.5, zorder=7)
        ax.text(4.19, 1.9, "R3", ha="center", fontsize=6.5, zorder=7)


def figure_salle():
    fig, (a, b) = plt.subplots(1, 2, figsize=(Y.PLEIN, 3.05), gridspec_kw=dict(width_ratios=[5.75, 7.05], wspace=0.03))
    plan(a)
    coupe(b)
    cote(b, (S.LY + 0.22, 0), (S.LY + 0.22, S.LZ), "3,15 m", (0.22, 0), 90)
    cote(b, (S.PCLIM, -0.22), (S.YA[0], -0.22), "1,19 m", (0, -0.22))
    cote(b, (S.YA[1], -0.22), (S.YB[0], -0.22), "0,90 m", (0, -0.22))
    b.set_xlim(-0.1, S.LY + 0.55)
    b.set_ylim(-0.62, S.LZ + 0.45)
    a.set_title("(a) plan", loc="left")
    b.set_title("(b) coupe à $x$ = 3,6 m", loc="left")
    for x in (a, b):
        x.set_aspect("equal")
        x.axis("off")
    Y.sauver(fig, "salle")


def figure_configurations():
    fig, ax = plt.subplots(2, 2, figsize=(Y.COL, 2.25), gridspec_kw=dict(wspace=0.04, hspace=0.16))
    for a, c, l in zip(ax.ravel(), M.CONFIGS, "abcd"):
        coupe(a, c, False)
        a.set_ylim(-0.1, S.LZ + 0.45)
        a.set_title(f"({l}) {Y.NCONF[c]}", loc="left", fontsize=7)
        a.set_aspect("equal")
        a.axis("off")
    Y.sauver(fig, "configurations")


if __name__ == "__main__":
    figure_salle()
    figure_configurations()
