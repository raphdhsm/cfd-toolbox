#!/usr/bin/env python3
"""fig_confort.py -- figures de confort : classes mesurées et calculées, protections, mécanisme."""
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from champs import Solution
from climat import CLASSES, classe
from confort import BATI as DEMI_BATI
from confort import Z, Carte, decision, hors_bati, points_zone
from mesures import UREF, calcul
from style import BATI, C, CCL, CDIR, CMC, COL, DIV, NMC, PLEIN, SEQ, SOL, TXT, TXT2, carte, fr, plt, sauver
from validation import nom

NOMS = {"vide": "parcelle libre", "immeuble": "immeuble de 20 m", "tour": "tour de 40 m", "tour30": "tour de 30 m",
        "auvent": "tour + auvent", "socle": "tour + socle", "ecrans": "tour + écrans"}
LEG = ["A : < 2,5 %", "B : 2,5 à 5 %", "C : 5 à 10 %", "D : 10 à 20 %", "E : > 20 %"]


VOISINS = "#a3a3a3"                     # immeubles voisins, plus sombres que la classe C (#e4e4e4)


def batiments(ax, config, lim=1.6):
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if (i, j) != (0, 0):
                ax.add_patch(Rectangle((2*i - .5, 2*j - .5), 1, 1, fc=VOISINS, ec="none", zorder=3))
    if config == "socle":
        ax.add_patch(Rectangle((-.75, -.75), 1.5, 1.5, fc="#8d8d8d", ec="none", zorder=3))
    if config != "vide":
        ax.add_patch(Rectangle((-.5, -.5), 1, 1, fc="#4a4a4a", ec="none", zorder=3))
    if config == "auvent":
        ax.add_patch(Rectangle((-.75, -.75), 1.5, 1.5, fc="none", ec=TXT, lw=0.7, ls=(0, (3, 1.5)), zorder=4))
    carte(ax, (-lim, lim, -lim, lim))
    ax.set_xticks([])
    ax.set_yticks([])


def legende_classes(fig, y=0.0, x=0.5):
    fig.legend(handles=[Patch(fc=CCL[i], label=LEG[i]) for i in range(5)], loc="lower center", bbox_to_anchor=(x, y),
               ncol=5, handlelength=1.1, columnspacing=1.2, title="Temps annuel avec U > 5 m/s à 2 m du sol (classes NEN 8100)",
               title_fontsize=6.5)


def classes_mesurees(suf, mode="scalaire"):
    """Pour chaque configuration mesurée : classes déduites des essais (points) sur la carte calculée."""
    fig, axs = plt.subplots(1, 3, figsize=(PLEIN, 2.72), gridspec_kw=dict(wspace=0.05))
    fig.subplots_adjust(top=0.88, bottom=0.13)
    for n, (ax, c) in enumerate(zip(axs, ("vide", "immeuble", "tour"))):
        K = Carte(c, suf, mode)
        g = np.linspace(-1.5, 1.5, 3*K.N + 1)
        ax.pcolormesh(g, g, K.image(classe(K.P())).T, cmap=CMC, norm=NMC, rasterized=True)
        d = decision(c, suf, mode)
        ax.scatter(d["pts"][:, 0]/0.2, d["pts"][:, 1]/0.2, c=d["cm"], cmap=CMC, norm=NMC, s=15, ec=TXT, lw=0.45, zorder=5)
        batiments(ax, c)
        ax.set_title(f"({'abc'[n]}) {NOMS[c]}\nclasse exacte en {fr(100*d['exact'], 0)} % des points", pad=3)
    legende_classes(fig, -0.01)
    sauver(fig, "classes")


def protections(suf, configs=("tour", "tour30", "auvent", "socle", "ecrans"), mode="scalaire", orientation=0.0, dmax=6.0):
    """En haut : classes de confort de chaque variante ; en bas : écart du temps de dépassement à la tour."""
    n = len(configs)
    fig, axs = plt.subplots(2, n, figsize=(PLEIN, 3.25), gridspec_kw=dict(wspace=0.04, hspace=0.06))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.865, bottom=0.01)
    Kt = Carte("tour", suf, mode)
    Pt = Kt.P(orientation=orientation)
    g = np.linspace(-1.5, 1.5, 3*Kt.N + 1)
    for k, c in enumerate(configs):
        K = Kt if c == "tour" else Carte(c, suf, mode)
        P = K.P(orientation=orientation)
        ax = axs[0, k]
        ax.pcolormesh(g, g, K.image(classe(P)).T, cmap=CMC, norm=NMC, rasterized=True)
        batiments(ax, c)
        if c == "ecrans":
            for s in (-1, 1):
                for r in (-1, 1):
                    for a in (ax, axs[1, k]):
                        a.plot([.5*r, .75*r], [.5*s, .5*s], color=TXT, lw=1.3, zorder=5, solid_capstyle="butt")
                        a.plot([.5*s, .5*s], [.5*r, .75*r], color=TXT, lw=1.3, zorder=5, solid_capstyle="butt")
        ax.set_title(f"({'abcde'[k]}) {NOMS[c]}", pad=3)
        bx = axs[1, k]
        if c == "tour":
            bx.axis("off")
            continue
        im = bx.pcolormesh(g, g, K.image(P - Pt).T, cmap=DIV, vmin=-dmax, vmax=dmax, rasterized=True)
        batiments(bx, c)
    fig.legend(handles=[Patch(fc=CCL[i], label=LEG[i]) for i in range(5)], loc="upper center", bbox_to_anchor=(0.5, 1.0),
               ncol=5, handlelength=1.1, columnspacing=1.2, frameon=False)
    p = axs[1, 0].get_position()
    cax = fig.add_axes([p.x0 + 0.1*p.width, p.y0 + 0.42*p.height, 0.8*p.width, 0.07*p.height])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both", ticks=[-dmax, -dmax/2, 0, dmax/2, dmax])
    cb.outline.set_visible(False)
    cb.ax.set_xticklabels([fr(v, 0).replace("-", "−") for v in (-dmax, -dmax/2, 0, dmax/2, dmax)])
    cb.set_label("écart à la tour (a) du\ntemps au-dessus de 5 m/s\n(points de %)", fontsize=6.5)
    axs[1, 0].text(0.5, 0.95, "en haut : classe NEN 8100\nen bas : effet de la variante", ha="center", va="top",
                   fontsize=6.5, color=TXT2, transform=axs[1, 0].transAxes)
    sauver(fig, "protections")


def surfaces(bilans, incidences):
    """(a) part de la surface des rues par classe ; (b) temps de dépassement moyen selon l'incidence du vent."""
    cf = list(bilans)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(PLEIN, 0.27*len(cf) + 0.75), sharey=True, gridspec_kw=dict(wspace=0.1))
    for i, c in enumerate(cf):
        x = 0.0
        for k in range(5):
            v = 100*bilans[c]["part"][k]
            ax.barh(i, v, left=x, height=0.62, color=CCL[k], ec="white", lw=1.2)
            if v >= 7:
                ax.text(x + v/2, i, fr(v, 0), ha="center", va="center", fontsize=6, color="white" if k in (0, 4) else TXT)
            x += v
    ax.set_yticks(range(len(cf)), [NOMS[c] for c in cf])
    ax.set_ylim(len(cf) - 0.5, -0.5)
    ax.set_xlim(0, 100)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("(a) part de la surface des rues (%)")
    ax.legend(handles=[Patch(fc=CCL[i], label=CLASSES[i]) for i in range(5)], loc="lower center", bbox_to_anchor=(0.5, 1.0),
              ncol=5, handlelength=1.1, columnspacing=1.2)
    noms = {"0": "de face (0°)", "22.5": "oblique (22,5°)", "45": "sur l'angle (45°)"}
    for i, c in enumerate(cf):
        x = 0.0
        for k, a in enumerate(noms):
            v = incidences[c][a]
            bx.barh(i, v, left=x, height=0.62, color=CDIR[float(a)], ec="white", lw=1.2)
            if v >= 0.35:
                bx.text(x + v/2, i, fr(v, 1), ha="center", va="center", fontsize=6, color="white" if k == 0 else TXT)
            x += v
        bx.text(x + 0.08, i, fr(x, 1), ha="left", va="center", fontsize=6.5, color=TXT, fontweight="bold")
    bx.tick_params(axis="y", length=0)
    bx.set_xlim(0, 6.6)
    bx.grid(axis="y", visible=False)
    bx.set_xlabel("(b) temps moyen au-dessus de 5 m/s (%)")
    bx.legend(handles=[Patch(fc=CDIR[float(a)], label=t) for a, t in noms.items()], loc="lower center", bbox_to_anchor=(0.5, 1.0),
              ncol=3, handlelength=1.1, columnspacing=1.2)
    sauver(fig, "surfaces")


def exces(suf, config, angle, seuil=0.3):
    """Excès de vitesse dû à la tour au niveau des piétons, R(config) - R(immeuble de 20 m), sur la zone d'étude,
    et part de cet excès que la variante retire là où la tour ajoute plus de `seuil` (zone commune)."""
    s = {c: Solution(nom(c, angle, suf)) for c in ("immeuble", "tour", config)}
    N = s["tour"].p["N"]
    q = points_zone(N)
    R = {c: calcul(v, np.column_stack([q, np.full(len(q), Z)])) for c, v in s.items()}
    E, Et = R[config] - R["immeuble"], R["tour"] - R["immeuble"]
    g = hors_bati(q, 0.75) & (Et > seuil)
    p = (q[g]*Et[g][:, None]).sum(0)/Et[g].sum()/0.2
    return dict(E=np.where(hors_bati(q, DEMI_BATI[config]), E, np.nan).reshape(3*N, 3*N), retire=float(1 - E[g].mean()/Et[g].mean()),
                surface=float(g.sum()/hors_bati(q, 0.75).sum()), x=float(p[0]), y=float(p[1]))


def coupe(ax, config, suf):
    """Coupe verticale y = 0, vent de face : vitesse verticale et lignes de courant."""
    xg, zg = np.linspace(-1.75, 1.9, 220), np.linspace(0.004, 2.4, 145)
    X, Y = np.meshgrid(xg, zg)
    s = Solution(nom(config, 0.0, suf))
    U = s.interpoler("U", np.column_stack([X.ravel()*0.2, np.full(X.size, 1e-4), Y.ravel()*0.2])).reshape(X.shape + (3,))/UREF
    boites = [(-2.5, 1, 1), (1.5, 1, 1), (-.5, 1, {"tour30": 1.5, "immeuble": 1}.get(config, 2.0))]
    boites += [(-.75, 1.5, .25)] if config == "socle" else []
    sol = np.zeros(X.shape, bool)
    for x0, l, h in boites:
        sol |= (X > x0) & (X < x0 + l) & (Y < h)
    W = np.ma.array(U[..., 2], mask=sol)
    im = ax.pcolormesh(xg, zg, W, cmap=DIV, vmin=-1.2, vmax=1.2, shading="gouraud", rasterized=True)
    ax.streamplot(xg, zg, np.ma.array(U[..., 0], mask=sol), W, color="#4d4d4d", linewidth=0.45, density=1.4, arrowsize=0.5)
    for x0, l, h in boites:
        ax.add_patch(Rectangle((x0, 0), l, h, fc="#4a4a4a" if x0 == -.5 else "#8d8d8d" if x0 == -.75 else VOISINS, ec="none",
                               zorder=3 if x0 != -.5 else 4))
    if config == "auvent":
        ax.plot([-.75, .75], [.25, .25], color=TXT, lw=1.6, zorder=5, solid_capstyle="butt")
    ax.axhline(0.1, color=C[1], lw=0.8, ls=(0, (4, 3)), zorder=2)
    carte(ax, (-1.75, 1.9, 0, 2.4))
    ax.set_xticks([])
    ax.set_yticks([])
    return im


def mecanisme(suf, config="auvent"):
    """En haut, par vent de face, le courant descendant sans et avec auvent. En bas, l'excès de vitesse dû à la
    tour au niveau des piétons, sans et avec auvent, par vent de face et par vent d'angle."""
    fig = plt.figure(figsize=(PLEIN, 4.25))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.22, 1], hspace=0.14, left=0.01, right=0.93, top=0.96, bottom=0.01)
    haut = gs[0].subgridspec(1, 2, wspace=0.03)
    bas = gs[1].subgridspec(1, 4, wspace=0.05)
    A = [fig.add_subplot(haut[0, k]) for k in range(2)]
    for a, c, t in zip(A, ("tour", config), ("(a) tour, vent de face : coupe", "(b) avec auvent, vent de face : coupe")):
        im = coupe(a, c, suf)
        a.set_title(t, pad=3)
    B = [fig.add_subplot(bas[0, k]) for k in range(4)]
    for k, (a, c, g, t) in enumerate(((0.0, "tour", 0, "(c) tour, vent de face"), (0.0, config, 0, "(d) avec auvent"),
                                      (45.0, "tour", 0, "(e) tour, vent d'angle"), (45.0, config, 0, "(f) avec auvent"))):
        e, ax = exces(suf, c, a), B[k]
        n = e["E"].shape[0]
        g = np.linspace(-1.5, 1.5, n + 1)
        ie = ax.pcolormesh(g, g, e["E"].T, cmap=DIV, vmin=-1, vmax=1, rasterized=True)
        batiments(ax, c)
        ax.set_title(t + (f" : {fr(-100*e['retire'], 0)} %" if c != "tour" else ""), pad=3)
        d = np.array([np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))])
        p = np.array([-1.42, 1.25]) if a == 0 else np.array([-1.42, -1.42])
        ax.annotate("", xy=p + 0.62*d, xytext=p, zorder=6, arrowprops=dict(arrowstyle="-|>", color=TXT, lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=8))
    for im_, axs, tk, lab, m in ((im, A, (-1.2, -.6, 0, .6, 1.2), "vitesse verticale W / U$_{ref}$", 1),
                                 (ie, B, (-1, -.5, 0, .5, 1), "excès de R dû à la tour", 1)):
        p = axs[-1].get_position()
        cb = fig.colorbar(im_, cax=fig.add_axes([0.94, p.y0 + 0.04*p.height, 0.011, 0.92*p.height]), ticks=tk)
        cb.set_label(lab)
        cb.outline.set_visible(False)
        cb.ax.set_yticklabels([fr(v, m) for v in tk])
    sauver(fig, "mecanisme")


def robustesse(r, sufs, noms_sufs, nomfig="robustesse"):
    """Effet de chaque variante sur le dépassement moyen (par rapport à la tour) aux points de mesure communs
    à toutes les variantes, selon le modèle et le maillage ; trait vertical : effet mesuré."""
    cf = [c for c in ("vide", "immeuble", "tour30", "auvent", "socle", "ecrans") if c in r]
    fig, ax = plt.subplots(figsize=(COL, 0.27*len(cf) + 1.0))
    fig.subplots_adjust(left=0.27, right=0.985, top=0.85, bottom=0.19)
    ax.axvline(0, color="#b8b8b8", lw=0.7, zorder=1)
    marq = ["D", "o", "s"]
    for i, c in enumerate(cf):
        if "mesure" in r[c]:
            ax.plot(r[c]["mesure"]["dPcom"], i, "|", ms=10, mew=1.6, color=TXT, zorder=5)
        for k, s in enumerate(sufs):
            if s in r[c]:
                ax.plot(r[c][s]["dPcom"], i, marq[k], ms=4.6 if k == 0 else 3.8, color=C[k], mec="white", mew=0.4, zorder=4)
    ax.set_yticks(range(len(cf)), [NOMS[c] for c in cf])
    ax.set_ylim(len(cf) - 0.5, -0.6)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("écart à la tour du temps moyen\nau-dessus de 5 m/s (points de %)")
    h = [Line2D([], [], ls="", marker=marq[k], ms=4, color=C[k], label=noms_sufs[k]) for k in range(len(sufs))]
    h.append(Line2D([], [], ls="", marker="|", ms=8, mew=1.5, color=TXT, label="mesuré"))
    ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.36, 1.0), ncol=2, columnspacing=1.0, handletextpad=0.3)
    sauver(fig, nomfig)
