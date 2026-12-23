#!/usr/bin/env python3
"""style.py -- style commun des figures du rapport (PDF vectoriel, A4 à deux colonnes)."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(RACINE, "rapport_latex", "figures")
PNG = False                             # True : figures/<nom>.png (page GitHub) au lieu du PDF du rapport
COL, PLEIN = 3.4, 7.0                   # largeurs (pouces) : une colonne, pleine page

C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TXT, TXT2, GRID, BATI, SOL = "#191919", "#666666", "#e7e7e7", "#c9c9c9", "#8a8a8a"


BLEU = ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e", "#08264f"]
SEQ = LinearSegmentedColormap.from_list("bleu", BLEU)                  # grandeur : une seule teinte
ROUGE = LinearSegmentedColormap.from_list("rouge", ["#ffffff", "#fbe3df", "#f5b3ae", "#ea7775", "#dc3c3d", "#b52629", "#8c1518"])   # échauffement
DIV = LinearSegmentedColormap.from_list("bleu_rouge", ["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f5b3ae", "#dc3c3d", "#8c1518"])



plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "axes.titlesize": 7.5, "axes.titleweight": "normal",
    "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.3,
    "axes.edgecolor": "#b8b8b8", "axes.labelcolor": TXT, "axes.titlecolor": TXT, "text.color": TXT,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": GRID, "grid.linewidth": 0.4, "axes.linewidth": 0.6, "lines.linewidth": 1.1,
    "lines.markersize": 3.6, "xtick.color": TXT2, "ytick.color": TXT2, "legend.frameon": False,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5, "ytick.minor.size": 1.5, "legend.handlelength": 1.8, "legend.labelspacing": 0.3,
    "legend.borderaxespad": 0.3, "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "savefig.dpi": 350, "figure.facecolor": "white",
})


class FormateurFR(matplotlib.ticker.ScalarFormatter):
    def __call__(self, x, pos=None):
        return super().__call__(x, pos).replace(".", ",")


def fr(x, n=2, signe=False):
    """Nombre au format français : virgule décimale, vrai signe moins."""
    return f"{x:{'+' if signe else ''}.{n}f}".replace(".", ",").replace("-", "−")


def sauver(fig, nom):
    for ax in fig.axes:
        for axe in (ax.xaxis, ax.yaxis):
            if isinstance(axe.get_major_formatter(), matplotlib.ticker.ScalarFormatter):
                axe.set_major_formatter(FormateurFR(useOffset=False))
    if PNG:
        fig.savefig(os.path.join(RACINE, "figures", nom + ".png"), dpi=200, pad_inches=0.08)
    else:
        os.makedirs(FIG, exist_ok=True)
        fig.savefig(os.path.join(FIG, nom + ".pdf"))
    plt.close(fig)
    print("figure", nom)


def carte(ax, lim=None):
    """Axes d'une carte : même échelle, sans grille ni cadre."""
    ax.set_aspect("equal")
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    if lim is not None:
        ax.set_xlim(*lim[:2])
        ax.set_ylim(*lim[2:])


# degré de confinement croissant : une teinte, du clair au foncé, et un marqueur par configuration
CONF = {"ouvert": "#84b9f3", "porte": "#338ced", "rideaux": "#1b64be", "complet": "#0e3d7e"}
MCONF = {"ouvert": "o", "porte": "s", "rideaux": "D", "complet": "^"}
NCONF = {"ouvert": "sans confinement", "porte": "porte seule", "rideaux": "porte et rideaux", "complet": "confinement complet"}
ALERTE = "#dc3c3d"                      # limites de température
# température : gris à 27 °C (limite recommandée), bleu en dessous, rouge au-dessus
import numpy as np                                      # noqa: E402
from matplotlib.colors import TwoSlopeNorm              # noqa: E402
TNORM = TwoSlopeNorm(vcenter=27.0, vmin=19.0, vmax=36.0)
# même lecture pour les vues 3D : échelle linéaire de 19 à 35 °C, gris à 27 °C
DIV_T = DIV
