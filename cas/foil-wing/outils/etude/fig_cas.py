#!/usr/bin/env python3
"""fig_cas.py -- le foil, son maillage, et les pertes de pression totale qui ont fait changer de schéma."""
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
import matplotlib.pyplot as plt

import peau as pe
from style import C, CHAUD, COL, CP, GRIS, NOMS, PIECES, PLEIN, TXT, TXT2, carte, fr, sauver


def silhouette(P, axes, n=80):
    """contour d'un nuage de sommets projete : etendue de v par tranche de u"""
    u, v = P[:, axes[0]], P[:, axes[1]]
    b = np.linspace(u.min(), u.max(), n + 1)
    k = np.clip(np.digitize(u, b) - 1, 0, n - 1)
    x, lo, hi = [], [], []
    for i in range(n):
        m = k == i
        if m.any():
            x.append(0.5 * (b[i] + b[i + 1])); lo.append(v[m].min()); hi.append(v[m].max())
    x[0], x[-1] = u.min(), u.max()
    return np.r_[x, x[::-1]], np.r_[hi, lo[::-1]]


def cote(ax, a, b, texte, decal=(0, 0), **k):
    ax.annotate("", a, b, arrowprops=dict(arrowstyle="<->", lw=0.5, color=TXT2, shrinkA=0, shrinkB=0))
    ax.text(0.5 * (a[0] + b[0]) + decal[0], 0.5 * (a[1] + b[1]) + decal[1], texte, fontsize=6, color=TXT2, **k)


def geometrie(config="foil_moyen", alpha=2.0):
    d = {p: 100 * np.asarray(pe.peau(pe.cas(config, alpha), p)["faces"].points) for p in PIECES}
    fig = plt.figure(figsize=(PLEIN, 3.05))
    ax = [fig.add_axes(r) for r in ((0.0, 0.0, 0.36, 0.93), (0.375, 0.0, 0.32, 0.93), (0.70, 0.0, 0.30, 0.93))]
    # (a) dessus
    for p in ("aile", "stab", "fuselage", "mat"):
        P = d[p]
        if p in ("aile", "stab"):
            for s in (1, -1):
                y, x = silhouette(P[:, [1, 0]], (0, 1)); ax[0].fill(s * y, -x, color=CP[p], lw=0)
        else:
            x, y = silhouette(P, (0, 1)); y = np.where(np.arange(len(y)) < len(y) // 2, y, 0)      # la piece est coupee par le plan de symetrie
            ax[0].fill(np.r_[y, -y[::-1]], -np.r_[x, x[::-1]], color=CP[p], lw=0)
    carte(ax[0], (-41, 41, -78, 13)); ax[0].set_title("(a) vue de dessus")
    cote(ax[0], (-37.4, 9), (37.4, 9), "envergure 74,8 cm", (0, 1.2), ha="center")
    cote(ax[0], (-15.8, -76), (15.8, -76), "31,6 cm", (0, 1.0), ha="center")
    cote(ax[0], (22, -1.9), (22, -66.9), "bras de levier\n65 cm", (1.5, 0), va="center")
    ax[0].plot([0, 24], [-1.9, -1.9], color=TXT2, lw=0.4, ls=":"); ax[0].plot([0, 24], [-66.9, -66.9], color=TXT2, lw=0.4, ls=":")
    # (b) cote
    for p in ("mat", "fuselage", "aile", "stab"):
        if p == "mat":
            z, x = silhouette(d[p], (2, 0), 34)
        else:
            x, z = silhouette(d[p], (0, 2))
        ax[1].fill(x, z, color=CP[p], lw=0)
    x0, x1 = d["mat"][:, 0].min(), d["mat"][:, 0].max()
    ax[1].fill([16, 28, 28, 16], [50, 50, 87.4, 87.4], color=CP["mat"], alpha=0.35, lw=0)
    ax[1].fill([-20, 95, 95, -20], [87.4, 87.4, 95, 95], color="#efe7dc", lw=0); ax[1].text(62, 91.2, "planche", fontsize=6, color=TXT2, ha="center", va="center")
    ax[1].axhline(50, color=C[0], lw=0.8); ax[1].text(88, 51.5, "surface", fontsize=6, color=C[0], ha="right")
    carte(ax[1], (-24, 96, -14, 98)); ax[1].set_title("(b) vue de côté")
    cote(ax[1], (-14, 0), (-14, 50), "immersion\n50 cm", (1.5, 0), va="center"); cote(ax[1], (40, 2.4), (40, 87.4), "mât 85 cm", (2, -20), va="center")
    cote(ax[1], (-5.3, -9), (71.7, -9), "fuselage 77 cm", (0, -4.5), ha="center")
    ax[1].annotate("", (64, 30), (84, 30), arrowprops=dict(arrowstyle="-|>", lw=0.9, color=C[0])); ax[1].text(74, 32, "sens de marche", fontsize=6, color=C[0], ha="center")
    # (c) face
    for p in ("mat", "fuselage", "stab", "aile"):
        if p == "mat":
            z, y = silhouette(d[p], (2, 1), 34); y = np.where(np.arange(len(y)) < len(y) // 2, y, 0)
        else:
            y, z = silhouette(d[p], (1, 2), 60)
        ax[2].fill(np.r_[y, -y[::-1]], np.r_[z, z[::-1]], color=CP[p], lw=0)
    ax[2].fill([-0.78, 0.78, 0.78, -0.78], [50, 50, 85, 85], color=CP["mat"], alpha=0.35, lw=0)
    ax[2].axhline(50, color=C[0], lw=0.8); carte(ax[2], (-41, 41, -14, 85)); ax[2].set_title("(c) vue de face")
    for i, p in enumerate(PIECES):
        ax[2].plot([8], [44 - 5.2 * i], "s", color=CP[p], ms=4); ax[2].text(11, 44 - 5.2 * i, NOMS[p], fontsize=6.3, va="center")
    for a in ax:
        a.set_xticks([]); a.set_yticks([]); a.set_anchor("N")
    sauver(fig, "geometrie")


def maillage(config="foil_moyen", alpha=2.0, y=0.10):
    g = pe.champ(pe.cas(config, alpha))
    s = g.slice(normal="y", origin=(0, y, 0))
    pol = [100 * p for p in pe.polygones(s, [0, 2])]
    fig, ax = plt.subplots(1, 2, figsize=(PLEIN, 2.15), gridspec_kw=dict(width_ratios=[1.62, 1]))
    for a, lim, t in zip(ax, ((-9, 32, -9, 9), (-3.05, -0.95, -0.8, 0.9)), ("(a) coupe à 10 cm du plan de symétrie", "(b) bord d'attaque et couches prismatiques")):
        k = [p for p in pol if p[:, 0].max() > lim[0] and p[:, 0].min() < lim[1] and p[:, 1].max() > lim[2] and p[:, 1].min() < lim[3]]
        a.add_collection(PolyCollection(k, facecolors="#f3f8fe", edgecolors=C[0], linewidths=0.22 if t[1] == "a" else 0.4, rasterized=len(k) > 6000))
        carte(a, lim); a.set_title(t); a.set_xlabel("x (cm)"); a.set_ylabel("z (cm)")
    fig.tight_layout(w_pad=1.0)
    sauver(fig, "maillage")


def pertes(avant, apres, U=9.144, y=0.10, noms=("schéma d'origine", "schéma retenu")):
    """perte de pression totale dans une coupe de l'aile d'essai, sur le meme maillage, avec les deux schemas"""
    fig, ax = plt.subplots(2, 1, figsize=(COL, 2.75), sharex=True)
    for a, c, n, l in zip(ax, (avant, apres), noms, "ab"):
        s = pe.champ(c).slice(normal="y", origin=(0, y, 0))
        u, p = np.asarray(s.cell_data["U"]), np.asarray(s.cell_data["p"])
        H = (p + 0.5 * (u ** 2).sum(1)) / (0.5 * U * U)
        pol = [100 * q for q in pe.polygones(s, [0, 2])]
        cx = np.array([q.mean(0) for q in pol])
        ref = np.median(H[(cx[:, 0] > -40) & (cx[:, 0] < -15) & (abs(cx[:, 1]) < 20)])
        k = (cx[:, 0] > -12) & (cx[:, 0] < 28) & (abs(cx[:, 1]) < 9)
        m = PolyCollection([q for q, v in zip(pol, k) if v], array=np.clip(ref - H[k], 1e-3, 1), cmap=CHAUD, norm=LogNorm(1e-3, 0.3), edgecolors="face", linewidths=0.1, rasterized=True)
        a.add_collection(m); carte(a, (-9, 25, -4.5, 6.5)); a.set_title("(%s) %s" % (l, n)); a.set_ylabel("z (cm)")
    ax[1].set_xlabel("x (cm)")
    fig.tight_layout(h_pad=0.6)
    b = fig.colorbar(m, ax=list(ax), fraction=0.035, pad=0.02, ticks=[1e-3, 1e-2, 1e-1]); b.ax.set_yticklabels(["0,1 %", "1 %", "10 %"]); b.outline.set_visible(False)
    b.set_label("perte de pression totale / ½U²")
    sauver(fig, "pertes")


if __name__ == "__main__":
    import sys
    import style
    style.PNG = True
    globals()[sys.argv[1]](*sys.argv[2:])
