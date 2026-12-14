#!/usr/bin/env python3
"""
champs.py -- vorticité instantanée sur le dernier cycle d'un calcul :
planche de 8 phases + animation GIF, ou planche PDF pour le rapport LaTeX (--article).

    python3 champs.py <cas> <sortie_prefixe> [--wmax 10] [--cycle K]
    python3 champs.py <cas> <sortie_prefixe> --article [--phases 0,0.125,...] [--grille 2,2] [--sans-barre]

Exploite la structure du maillage O-grid (points k*Ni*Nj + j*Ni + i,
cellules j*Ni + i) : aucun interpolateur générique n'est nécessaire.
Les coordonnées sont recentrées sur la position moyenne du pivot (y + H0).
"""
import glob
import json
import math
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from foamlib import FoamFile, FoamFieldFile
from PIL import Image

FOAM = "source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; "


def instants(case, t0):
    ts = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t >= t0 - 1e-9:
            ts.append((t, d))
    return sorted(ts)


def calculer_vorticite(case, t0, t1):
    subprocess.run(["bash", "-c", FOAM + f"cd '{case}' && foamPostProcess -func vorticity "
                    f"-time '{t0}:{t1}' > log.vorticity 2>&1"], check=True)


def lire(case, d, Ni, Nj):
    pts = np.asarray(FoamFile(os.path.join(case, d, "polyMesh", "points"))[None])
    n2 = Ni*Nj
    X = pts[:n2, 0].reshape(Nj, Ni)
    Y = pts[:n2, 1].reshape(Nj, Ni)
    w = np.asarray(FoamFieldFile(os.path.join(case, d, "vorticity")).internal_field)[:, 2]
    W = w.reshape(Nj - 1, Ni)
    return X, Y, W


def aux_points(W):
    """Moyenne cellules -> points (périodique en i, bord en j)."""
    Wp = 0.5*(W + np.roll(W, 1, axis=1))
    P = np.empty((W.shape[0] + 1, W.shape[1]))
    P[1:-1] = 0.5*(Wp[1:] + Wp[:-1])
    P[0] = Wp[0]
    P[-1] = Wp[-1]
    return P


def tracer(ax, X, Y, W, H0, wmax, fenetre):
    Xc = np.hstack([X, X[:, :1]])
    Yc = np.hstack([Y, Y[:, :1]]) + H0
    P = aux_points(W)
    Pc = np.hstack([P, P[:, :1]])
    jmax = np.searchsorted(np.hypot(X[:, 0], Y[:, 0]), 12.0)
    qm = ax.pcolormesh(Xc[:jmax], Yc[:jmax], Pc[:jmax], cmap="RdBu_r", vmin=-wmax, vmax=wmax,
                       shading="gouraud", rasterized=True)
    ax.fill(X[0], Y[0] + H0, color="#2b2b2b", zorder=3)
    ax.set_xlim(*fenetre[0]); ax.set_ylim(*fenetre[1]); ax.set_aspect("equal")
    return qm


def signe(x, n):
    """Nombre signé au format français, sans « −0 »."""
    if abs(x) < 0.5*10**(-n):
        return f"{0:.{n}f}".replace(".", ",")
    return f"{x:+.{n}f}".replace(".", ",").replace("-", "−")


def titre(ph, p):
    hh = p["H0"]*math.cos(2*math.pi*ph)
    th = p["theta0"]*math.sin(2*math.pi*ph)
    return f"t/T = {ph:.3f}".replace(".", ",") + f"    h/c = {signe(hh, 2)}    θ = {signe(th, 1)}°"


def virgules(ax):
    fmt = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))
    ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_formatter(fmt)


def main():
    case, prefixe = sys.argv[1], sys.argv[2]
    wmax = float(sys.argv[sys.argv.index("--wmax") + 1]) if "--wmax" in sys.argv else 10.0
    # --article : planche PDF pour le rapport LaTeX (pas d'animation). --phases 0,0.125,...
    # choisit les instants (par défaut 4 sur un demi-cycle, l'autre moitié étant symétrique),
    # --grille L,C leur disposition (2,2 par défaut ; 1,1 donne une figure d'une colonne).
    # --sans-barre omet l'échelle de couleur (planches empilées qui partagent celle du bas).
    article = "--article" in sys.argv
    sans_barre = article and "--sans-barre" in sys.argv
    if article:
        plt.rcParams.update({
            "font.size": 7.5, "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
            "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
            "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42,
        })
    p = json.load(open(os.path.join(case, "parametres.json")))
    # cycle des instantanés : le dernier par défaut, ou --cycle K si le calcul a été prolongé
    kc = int(sys.argv[sys.argv.index("--cycle") + 1]) if "--cycle" in sys.argv else p["ncycles"]
    T, H0 = p["T"], p["H0"]
    g = np.load(os.path.join(case, "constant", "ogrid.npz"))
    Nj, Ni = g["X"].shape
    t0 = (kc - 1)*T
    t1 = kc*T
    dt = p["dt"]
    # instantanés du dernier cycle, sans les deux bornes (t0 et t1 = même phase,
    # et t0 précède d'un seul pas le premier instantané de la passe 2)
    liste = [x for x in instants(case, t0) if t0 + 0.5*dt < x[0] < t1 - 0.5*dt]
    if not os.path.isfile(os.path.join(case, liste[-1][1], "vorticity")):
        calculer_vorticite(case, liste[0][1], liste[-1][1])
    fenetre = ((-1.6, 5.0), (-2.1, 2.1))
    # --- animation
    if not article:
        frames = []
        os.makedirs(prefixe + "_frames", exist_ok=True)
        for k, (t, d) in enumerate(liste):
            X, Y, W = lire(case, d, Ni, Nj)
            fig, ax = plt.subplots(figsize=(8, 5.2))
            tracer(ax, X, Y, W, H0, wmax, fenetre)
            ph = (t - t0)/T
            ax.set_title(titre(ph, p), fontsize=11)
            ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
            virgules(ax)
            ax.annotate("U∞ →", xy=(-1.45, 1.8), fontsize=11, color="#444")
            fig.tight_layout()
            fn = os.path.join(prefixe + "_frames", f"f{k:03d}.png")
            fig.savefig(fn, dpi=90)
            plt.close(fig)
            frames.append(Image.open(fn).convert("P", palette=Image.ADAPTIVE, colors=128))
        frames[0].save(prefixe + ".gif", save_all=True, append_images=frames[1:], duration=90, loop=0,
                       optimize=True)
    # --- planche
    phases = np.array([(t - t0)/T for t, _ in liste])
    if article:
        voulues = ([float(v) for v in sys.argv[sys.argv.index("--phases") + 1].split(",")]
                   if "--phases" in sys.argv else [i/8 for i in range(4)])
        nl, nc = ((int(v) for v in sys.argv[sys.argv.index("--grille") + 1].split(","))
                  if "--grille" in sys.argv else (2, 2))
        larg = 7.0 if nc > 1 else 3.4
        haut = nl*((larg/nc - 0.3)/1.571 + 0.32) + (0.12 if sans_barre else 0.5)
        fig, axs = plt.subplots(nl, nc, figsize=(larg, haut), squeeze=False)
        cases_ax = list(axs.ravel())
    else:
        voulues = [i/8 for i in range(8)]
        fig, axs = plt.subplots(4, 2, figsize=(11, 14.2))
        cases_ax = list(axs.T.ravel())
    idx = [int(np.argmin(np.abs(phases - v))) for v in voulues]
    n = len(liste)
    for ax, i in zip(cases_ax, idx):
        t, d = liste[i]
        X, Y, W = lire(case, d, Ni, Nj)
        qm = tracer(ax, X, Y, W, H0, wmax, fenetre)
        ph = (t - t0)/T
        ax.set_title(titre(ph, p), fontsize=7 if article else 10.5)
        ax.tick_params(labelsize=6 if article else 8)
        virgules(ax)
        if article:
            ax.set_xlabel("$x/c$", labelpad=1); ax.set_ylabel("$y/c$", labelpad=1)
            ax.label_outer()
    ticks = np.linspace(-wmax, wmax, 5)
    lab_cb = "vorticité ω c/U∞ (rouge : sens trigonométrique, bleu : sens horaire)"
    if article:
        fig.tight_layout(rect=(0, (0.05 if sans_barre else 0.42)/haut, 1, 1), pad=0.3, h_pad=0.5,
                         w_pad=0.8)
        cax = None if sans_barre else fig.add_axes([0.3 if nc > 1 else 0.15, 0.17/haut,
                                                    0.4 if nc > 1 else 0.7, 0.05/haut])
    else:
        fig.tight_layout(rect=(0, 0.06, 1, 1))
        cax = fig.add_axes([0.25, 0.022, 0.5, 0.009])
    if cax is not None:
        cb = fig.colorbar(qm, cax=cax, orientation="horizontal", ticks=ticks)
        cb.ax.set_xticklabels([signe(v, 0) for v in ticks])
        cb.ax.xaxis.set_label_position("top")
        cb.set_label(lab_cb if nc > 1 or not article else "vorticité ω c/U∞",
                     fontsize=6.5 if article else 9.5, labelpad=2 if article else 4)
        cb.ax.tick_params(labelsize=6 if article else 8.5)
        if article:
            cb.outline.set_linewidth(0.5)
    if article:
        fig.savefig(prefixe + "_phases.pdf", dpi=300, bbox_inches="tight", pad_inches=0.02)
        print("->", prefixe + "_phases.pdf", f"({len(idx)} instants parmi {n})")
    else:
        fig.savefig(prefixe + "_phases.png", dpi=130)
        print("->", prefixe + ".gif", prefixe + "_phases.png", f"({n} images)")

if __name__ == "__main__":
    main()
