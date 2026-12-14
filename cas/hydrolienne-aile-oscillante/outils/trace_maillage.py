#!/usr/bin/env python3
"""Trace le maillage O-grid (vue d'ensemble, zoom profil, zooms BA/BF)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

def lines(X, Y, step=1):
    segs = [np.column_stack([np.append(X[j], X[j,0]), np.append(Y[j], Y[j,0])]) for j in range(0, X.shape[0], step)]
    segs += [np.column_stack([X[:, i], Y[:, i]]) for i in range(0, X.shape[1], step)]
    return segs

def main(npz, out):
    g = np.load(npz); X, Y = g["X"], g["Y"]
    fig, axs = plt.subplots(2, 2, figsize=(12, 9))
    views = [((-42, 42), (-42, 42), "Domaine entier (R = 40c)"),
             ((-1.3, 1.6), (-1.1, 1.1), "Champ proche"),
             ((-0.38, -0.26), (-0.05, 0.05), "Bord d'attaque"),
             ((0.6, 0.72), (-0.045, 0.045), "Bord de fuite")]
    for ax, (xl, yl, tt) in zip(axs.ravel(), views):
        ax.add_collection(LineCollection(lines(X, Y), colors="#1f3b5c", linewidths=0.35))
        ax.fill(X[0], Y[0], color="#d9822b", zorder=3)
        ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.set_title(tt)
        ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
    fig.tight_layout(); fig.savefig(out, dpi=150)
    print("->", out)

if __name__ == "__main__":
    main(*sys.argv[1:3])
