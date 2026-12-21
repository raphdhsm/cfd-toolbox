"""Style commun des figures de l'article : largeur de colonne 3,4 po, pleine largeur 7,0 po, PDF vectoriel."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                       # noqa: E402

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(ICI)
SORTIE = os.path.join(RACINE, "rapport_latex", "figures")
COL, PLEIN = 3.4, 7.0                                                 # pouces

ENCRE, ENCRE2, GRILLE, AXE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLEU, ORANGE, VERT, VIOLET, ROSE, JAUNE = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#ee7fac", "#f2a600"
RAMPE = {250: "#84b9f3", 350: "#519ced", 450: "#257de0", 550: "#1b64be", 650: "#0f4a96", 700: "#0e3d7e"}
# Trois couleurs au plus par figure (bleu, orange, vert d'eau) : seule combinaison de la palette dont
# toutes les paires restent distinctes en vision normale et daltonienne. Les autres modèles sont en gris.
GRIS = "#8c8c8c"
MODELES = {"kEpsilon": ("k-ε", BLEU, "-"), "kOmegaSST": ("k-ω SST", ORANGE, (0, (5, 1.5))), "SSG": ("SSG (RSM)", VERT, (0, (3, 1.2, 1, 1.2))),
           "RNGkEpsilon": ("RNG k-ε", GRIS, (0, (1.2, 1.2))), "LRR": ("LRR (RSM)", GRIS, (0, (6, 1.2, 1, 1.2))),
           "kOmegaSSTSAS": ("SST-SAS", VERT, "-"), "kOmegaSSTDES": ("SST-DDES", VERT, (0, (3, 1.2, 1, 1.2)))}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "axes.titlesize": 7.5, "axes.labelsize": 7.5, "axes.titleweight": "normal",
    "axes.titlelocation": "left", "axes.labelcolor": ENCRE, "axes.titlecolor": ENCRE, "text.color": ENCRE,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "xtick.color": ENCRE2, "ytick.color": ENCRE2, "legend.fontsize": 6.5,
    "axes.edgecolor": AXE, "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRILLE, "grid.linewidth": 0.5, "axes.axisbelow": True,
    "lines.linewidth": 1.2, "lines.markersize": 3.6, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False, "legend.handlelength": 2.2, "legend.labelspacing": 0.3, "legend.borderaxespad": 0.3,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "savefig.dpi": 400, "figure.facecolor": "white",
    "axes.formatter.use_locale": True,
})
import locale                                                         # noqa: E402
for _l in ("fr_FR.UTF-8", "fr_FR.utf8"):
    try:
        locale.setlocale(locale.LC_NUMERIC, _l); break
    except locale.Error:
        pass

MESURE = dict(ls="none", marker="o", ms=2.9, mfc="white", mec=ENCRE, mew=0.7, zorder=4)


def fr(x, n=2):
    """Nombre à la française : virgule décimale, signe moins typographique."""
    return f"{x:.{n}f}".replace(".", ",").replace("-", "\u2212")


def virgules(ax, x=True, y=True):
    """Virgule décimale sur les graduations, même sans locale française installée."""
    from matplotlib.ticker import FuncFormatter

    def f(v, _):
        s = f"{v:.6g}"
        return s.replace(".", ",").replace("-", "\u2212")
    if x:
        ax.xaxis.set_major_formatter(FuncFormatter(f))
    if y:
        ax.yaxis.set_major_formatter(FuncFormatter(f))


def sauver(fig, nom):
    os.makedirs(SORTIE, exist_ok=True)
    fig.savefig(os.path.join(SORTIE, nom + ".pdf")); fig.savefig(os.path.join(RACINE, "figures", nom + ".png"), dpi=200)
    plt.close(fig); print("figure", nom)
