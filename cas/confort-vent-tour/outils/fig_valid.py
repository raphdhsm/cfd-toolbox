#!/usr/bin/env python3
"""fig_valid.py -- figures de vérification et de validation."""
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from champs import Solution
from mesures import ANGLES, CONFIGS, calcul, mesures, stats
from profil import Profil, lire
from style import BATI, C, CDIR, COL, MDIR, PLEIN, SEQ, TXT, TXT2, carte, fr, plt, sauver
from suivi import convergence, sondes
from validation import MODELES, existe, longueurs, nom, rapport

# Tominaga et al. (2004), tableau 1 : X_F/b derrière la tour isolée, par modèle
PUBLIE = {"k-ε standard": [1.66, 2.00, 2.00, 2.20, 2.41, 1.98, 2.70, 2.54],
          "k-ε modifiés": [2.80, 3.34, 2.98, 3.19, 3.11, 2.72, 3.09, 2.70],
          "DSM": [4.22], "LES": [1.02, 2.10], "DNS": [2.05]}
XF_MES = 1.42
CMOD = dict(zip(MODELES, C))
NOMMOD = {"KE": "k-ε standard", "RNG": "k-ε RNG", "RLZ": "k-ε réalisable", "SST": "k-ω SST"}


def cas_a(N=18):
    """(a) profils de U dans le plan de symétrie ; (b) longueur de recirculation : calculs, publié, mesuré."""
    b, UH = 0.08, float(Profil("A").U(0.16))
    R = lire("RS-caseA.csv")
    mods = [m for m in MODELES if existe(f"A_N{N}_{m}")]
    S = {m: Solution(f"A_N{N}_{m}") for m in mods}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(PLEIN, 2.6), gridspec_kw=dict(width_ratios=[1.75, 1], wspace=0.08))
    ax.add_patch(Rectangle((-.5, 0), 1, 2, fc=BATI, ec="none"))
    ech = 0.55
    for x0 in (-0.75, 0.0, 0.75, 1.25, 2.0, 3.25):
        m = (np.abs(R[:, 1]/b - x0) < 1e-6) & (np.abs(R[:, 2]) < 1e-9)
        ax.axvline(x0, color="#b8b8b8", lw=0.5, zorder=1)
        z = np.linspace(2.02 if abs(x0) < .5 else 0.02, 3.6, 160)
        for md in mods:
            u = S[md].interpoler("U", np.column_stack([np.full_like(z, x0*b), np.full_like(z, 1e-4), z*b]))[:, 0]/UH
            ax.plot(x0 + ech*u, z, color=CMOD[md], lw=1.0, zorder=3)
        ax.plot(x0 + ech*R[m, 4]/UH, R[m, 3]/b, "o", ms=3, mfc="white", mec=TXT, mew=0.7, zorder=4)
    ax.set_xlim(-1.1, 4.1)
    ax.set_ylim(0, 3.6)
    ax.grid(False)
    ax.set_xlabel("x/b ; profils : U/U$_H$, échelle 0,55 b")
    ax.set_ylabel("z/b")
    ax.text(0, 1, "tour\nisolée", ha="center", va="center", fontsize=6.3, color=TXT2)
    ax.set_title("(a) vitesse longitudinale dans le plan de symétrie", loc="left", pad=3)
    h = [Line2D([], [], color=CMOD[m], label=NOMMOD[m]) for m in mods] + [Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec=TXT, mew=.7, label="mesuré")]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.955), ncol=5, columnspacing=1.4)
    # (b) une ligne par famille de calculs, son nom écrit au-dessus des points
    rang = 0
    def ligne(v, nomlig, coul, marq, etiq=False, creux=False):
        nonlocal rang
        bx.plot(v, [rang]*len(v), marq, ms=4.4 if marq == "D" else 3.6, color=coul, zorder=4,
                **(dict(mfc="white", mec=coul, mew=1.0) if creux else dict(mec="white", mew=0.4)))
        bx.text(0.08, rang - 0.30, nomlig, fontsize=6.0, color=TXT2, va="bottom", zorder=3,
                bbox=dict(fc="white", ec="none", pad=0.3))
        if etiq:
            bx.text(v[0] + 0.14, rang, fr(v[0]), va="center", fontsize=6.2)
        rang += 1
    for k, v in PUBLIE.items():
        ligne(v, k + " (publiés)", "#9a9a9a", "o")
    XF = {}
    for m in mods:
        XF[m] = longueurs(S[m])[0]
        ligne([XF[m]], NOMMOD[m] + " (présente étude)", CMOD[m], "D", True)
        if m == "KE" and existe("A_N12_KE_ordre1"):
            ligne([longueurs(Solution("A_N12_KE_ordre1"))[0]], "k-ε standard, ordre 1 (N = 12)", CMOD[m], "D", True, True)
    bx.axvspan(1.66, 2.70, color="#9a9a9a", alpha=0.13, lw=0, zorder=1)
    bx.axvline(XF_MES, color=TXT2, lw=0.9, ls=(0, (4, 3)), zorder=2)
    bx.text(XF_MES + 0.06, rang - 0.42, "mesuré : 1,42", fontsize=6, color=TXT2, va="center")
    bx.set_yticks([])
    bx.set_ylim(rang - 0.2, -0.75)
    bx.set_xlim(0, 4.75)
    bx.grid(axis="y", visible=False)
    bx.spines["left"].set_visible(False)
    bx.set_xlabel("recollement derrière la tour, X$_F$/b")
    bx.set_title("(b) longueur de recirculation", loc="left", pad=3)
    sauver(fig, "casA")
    return XF


def nuages(suf, mode="scalaire"):
    """Calcul contre mesure : 3 configurations, 360 points chacune."""
    M, pts = mesures()
    cf = [c for c in CONFIGS if all(existe(nom(c, a, suf)) for a in ANGLES)]
    fig, axs = plt.subplots(1, 3, figsize=(PLEIN, 2.5), sharex=True, sharey=True, gridspec_kw=dict(wspace=0.08))
    t = np.array([0, 2.0])
    for n, (ax, c) in enumerate(zip(axs, cf)):
        ax.fill_between(t, 0.75*t, 1.25*t, color="#9a9a9a", alpha=0.15, lw=0)
        ax.plot(t, t, color=TXT2, lw=0.8)
        P = np.concatenate([rapport(c, a, suf, pts, mode) for a in ANGLES])
        O = np.concatenate([M[(c, a)] for a in ANGLES])
        g = np.repeat(ANGLES, len(pts))
        for i in np.random.default_rng(0).permutation(len(O)):          # ordre de tracé aléatoire
            ax.plot(O[i], P[i], MDIR[g[i]], ms=2.5, color=CDIR[g[i]], mec="white", mew=0.2)
        s = stats(P, O)
        ax.text(0.04, 0.96, f"({'abc'[n]}) " + {"vide": "parcelle libre", "immeuble": "immeuble de 20 m", "tour": "tour de 40 m"}[c],
                transform=ax.transAxes, va="top")
        ax.text(0.97, 0.04, f"r = {fr(s['r'])}\nbiais {fr(s['biais'], 2, True)}\nq = {fr(100*s['q'], 0)} %", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=6.5)
        ax.set_aspect("equal")
        ax.set_xlabel("R mesuré")
    axs[0].set_xlim(0, 1.8)
    axs[0].set_ylim(0, 1.8)
    axs[0].set_ylabel("R calculé")
    h = [Line2D([], [], ls="", marker=MDIR[a], ms=3.2, color=CDIR[a], label=f"vent à {a:g}°".replace(".", ",")) for a in ANGLES]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.93), ncol=3)
    sauver(fig, "nuages")


def cartes(suf, config="tour", mode="scalaire", nomfig="cartes"):
    """Rapport de vitesse à 2 m, trois directions ; pastilles : mesures, même échelle de couleur."""
    M, pts = mesures()
    fig, axs = plt.subplots(1, 3, figsize=(PLEIN, 2.55), gridspec_kw=dict(wspace=0.04))
    for n, (ax, a) in enumerate(zip(axs, ANGLES)):
        s = Solution(nom(config, a, suf))
        g = np.linspace(-0.62, 0.62, 249)
        X, Y = np.meshgrid(g, g, indexing="ij")
        q = np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, 0.02)])
        v = calcul(s, q, mode).reshape(X.shape)
        im = ax.pcolormesh(g/0.2, g/0.2, v.T, cmap=SEQ, vmin=0, vmax=1.6, shading="gouraud", rasterized=True)
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                ax.add_patch(Rectangle((2*i - .5, 2*j - .5), 1, 1, fc="#4a4a4a" if (i, j) == (0, 0) else BATI, ec="none", zorder=3))
        ax.scatter(pts[:, 0]/0.2, -pts[:, 1]/0.2, c=M[(config, a)], s=11, cmap=SEQ, vmin=0, vmax=1.6, ec="white", lw=0.45, zorder=4)
        carte(ax, (-3.1, 3.1, -3.1, 3.1))
        ax.set_xticks([])
        ax.set_yticks([])
        t = np.deg2rad(a)
        ax.annotate("", xy=(-2.95 + 0.9*np.cos(t), -2.95 + 0.9*np.sin(t)), xytext=(-2.95, -2.95), zorder=6,
                    arrowprops=dict(arrowstyle="-|>", lw=1.2, color=C[1], shrinkA=0, shrinkB=0, mutation_scale=8))
        ax.set_title(f"({'abc'[n]}) vent à {a:g}°".replace(".", ","), pad=3)
    cb = fig.colorbar(im, ax=axs, fraction=0.015, pad=0.012, ticks=[0, .4, .8, 1.2, 1.6])
    cb.set_label("rapport de vitesse R")
    cb.outline.set_visible(False)
    cb.ax.set_yticklabels([fr(v, 1) for v in (0, .4, .8, 1.2, 1.6)])
    sauver(fig, nomfig)


def effet(eff, nomfig="effet"):
    """Effet de la tour sur le rapport de vitesse (1D -> 2D) : calcul contre mesure."""
    e = eff["immeuble->tour"]
    n = len(e["dO"])//3
    fig, ax = plt.subplots(figsize=(COL, 2.75))
    ax.axhline(0, color="#b8b8b8", lw=0.6)
    ax.axvline(0, color="#b8b8b8", lw=0.6)
    ax.plot([-1, 1.2], [-1, 1.2], color=TXT2, lw=0.8)
    for i, a in enumerate(ANGLES):
        ax.plot(e["dO"][i*n:(i + 1)*n], e["dP"][i*n:(i + 1)*n], MDIR[a], ms=2.8, color=CDIR[a], mec="white", mew=0.25,
                label=f"vent à {a:g}°".replace(".", ","))
    ax.set_xlabel("ΔR mesuré (immeuble → tour)")
    ax.set_ylabel("ΔR calculé")
    ax.set_xlim(-0.8, 1.1)
    ax.set_ylim(-0.8, 1.1)
    ax.set_aspect("equal")
    ax.legend(loc="upper left")
    ax.text(0.97, 0.04, f"r = {fr(e['r'])}\npente {fr(e['pente'])}", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5)
    sauver(fig, nomfig)
