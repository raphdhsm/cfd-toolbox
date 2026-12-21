#!/usr/bin/env python3
"""fig_cas.py -- figures du cas d'étude : géométrie, climat, profil d'approche, maillage."""
import numpy as np
from matplotlib.patches import Rectangle

import maillage as mg
from champs import Solution
from climat import Climat, observations
from mesures import mesures
from profil import Profil
from style import BATI, C, CDIR, COL, GRID, PLEIN, SOL, TXT, TXT2, carte, fr, plt, sauver

H = 20.0                                # m réels par D


def cote(ax, p, q, txt, dx=0, dy=0, rot=0, **kw):
    ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="<->", lw=0.5, color=TXT2, shrinkA=0, shrinkB=0, mutation_scale=5))
    ax.text((p[0] + q[0])/2 + dx, (p[1] + q[1])/2 + dy, txt, ha="center", va="center", fontsize=6, color=TXT2, rotation=rot, **kw)


def geometrie():
    fig = plt.figure(figsize=(PLEIN, 2.75))
    ax = fig.add_axes([0.0, 0.02, 0.37, 0.96])
    carte(ax, (-78, 72, -66, 62))
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            t = (i, j) == (0, 0)
            ax.add_patch(Rectangle((40*i - 10, 40*j - 10), 20, 20, fc="#4a4a4a" if t else BATI, ec="none"))
            ax.text(40*i, 40*j, "tour\n40 m" if t else "20 m", ha="center", va="center", fontsize=6, color="white" if t else TXT2)
    ax.add_patch(Rectangle((-30, -30), 60, 60, fc="none", ec=TXT2, lw=0.7, ls=(0, (4, 2))))
    _, pts = mesures()
    ax.plot(pts[:, 0]*100, pts[:, 1]*100, ".", ms=2.4, color=C[0], mec="none")
    for a, c in CDIR.items():
        t = np.deg2rad(a)
        u = np.array([np.cos(t), np.sin(t)])
        p = -u*{0.0: 78, 22.5: 82, 45.0: 94}[a]
        ax.annotate("", xy=p + 15*u, xytext=p, arrowprops=dict(arrowstyle="-|>", lw=1.3, color=c, shrinkA=0, shrinkB=0, mutation_scale=8))
        ax.text(*(p - u*3 + (np.array([4, 4.5]) if a == 0 else np.array([-1, -4.5]))), f"{a:g}°".replace(".", ","), fontsize=6.5, ha="center", va="center", color=TXT)
    cote(ax, (-10, 56), (10, 56), "D = 20 m", dx=-3, dy=4)
    cote(ax, (10, 56), (30, 56), "20 m", dx=2, dy=4)
    ax.axis("off")
    ax.text(0.02, 0.98, "(a)", transform=ax.transAxes, va="top")
    # variantes : élévations, puis les écrans en plan
    noms = [("tour", "Tour de 40 m"), ("tour30", "Tour abaissée à 30 m"), ("auvent", "Auvent de 5 m"), ("socle", "Socle de 5 m"),
            ("ecrans", "Écrans d'angle"), ("plan", "Écrans d'angle, en plan")]
    for n, (cfg, t) in enumerate(noms):
        a = fig.add_axes([0.385 + 0.207*(n % 3), 0.53 - 0.50*(n//3), 0.198, 0.43])
        a.axis("off")
        a.text(0.0, 1.0, f"({'bcdefg'[n]}) {t}", va="bottom", transform=a.transAxes)
        if cfg == "plan":
            carte(a, (-26, 26, -21, 21))
            a.add_patch(Rectangle((-10, -10), 20, 20, fc="#4a4a4a", ec="none"))
            for s in (-1, 1):
                for r in (-1, 1):
                    a.plot([10*r, 15*r], [10*s, 10*s], color=C[1], lw=1.8, solid_capstyle="butt")
                    a.plot([10*s, 10*s], [10*r, 15*r], color=C[1], lw=1.8, solid_capstyle="butt")
            cote(a, (10, -13), (15, -13), "5 m", dy=-3.5)
            a.text(0, 0, "tour", ha="center", va="center", fontsize=6, color="white")
            continue
        carte(a, (-40, 40, -3, 45))
        b, auv = mg.config_ilot(cfg, H)[:2]
        for x0, x1, y0, y1, z0, z1, zone in b:
            if y0 <= 0 <= y1:
                a.add_patch(Rectangle((x0, z0), x1 - x0, z1 - z0, fc={"immeubles": BATI, "tour": "#4a4a4a", "socle": C[1]}[zone], ec="none"))
        for x0, x1, y0, y1, z in (p for p in auv if not isinstance(p[0], str)):       # auvents (les écrans à part)
            a.plot([x0, x1], [z, z], color=C[1], lw=1.6, solid_capstyle="butt")
        if cfg == "ecrans":                 # écrans du plan y = -10 m, vus de face
            for r in (-1, 1):
                a.add_patch(Rectangle((min(10*r, 15*r), 0), 5, 5, fc=C[1], ec="none"))
        a.plot([-40, 40], [0, 0], color=SOL, lw=0.8)
        h = 30 if cfg == "tour30" else 40
        cote(a, (15, 0), (15, h), f"{h} m", dx=7.8)
        if cfg in ("auvent", "socle", "ecrans"):
            a.annotate({"auvent": "débord 5 m\nà 5 m du sol", "socle": "débord 5 m,\nhauteur 5 m", "ecrans": "5 m × 5 m\naux angles"}[cfg],
                       xy=(-13, 4), xytext=(-27, 30), fontsize=5.6, color=TXT2, ha="center",
                       va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=TXT2, shrinkB=1))
    sauver(fig, "geometrie")


def rose():
    ff, dd, _ = observations()
    n = len(ff)
    d = np.arange(10, 361, 10)
    bornes = [0.05, 3, 5, 8, 60]
    coul = ["#cce3fd", "#84b9f3", "#338ced", "#0e3d7e"]
    noms = ["< 3 m/s", "3 à 5 m/s", "5 à 8 m/s", "> 8 m/s"]
    fig = plt.figure(figsize=(COL, 2.55))
    ax = fig.add_axes([0.02, 0.06, 0.62, 0.84], projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    base = np.zeros(len(d))
    for i in range(4):
        h = np.array([100*np.sum((dd == k) & (ff >= bornes[i]) & (ff < bornes[i + 1]))/n for k in d])
        ax.bar(np.deg2rad(d), h, width=np.deg2rad(8.2), bottom=base, color=coul[i], label=noms[i], lw=0)
        base += h
    ax.set_xticks(np.deg2rad(np.arange(0, 360, 45)))
    ax.set_xticklabels(["N", "NE", "E", "SE", "S", "SO", "O", "NO"])
    ax.tick_params(pad=-1)
    ax.set_yticks([2, 4])
    ax.set_yticklabels(["2 %", "4 %"], fontsize=5.8)
    ax.set_rlabel_position(120)
    ax.spines["polar"].set_visible(False)
    ax.grid(color=GRID, lw=0.5)
    ax.legend(loc="center left", bbox_to_anchor=(1.10, 0.5), title="Vent horaire à 10 m", title_fontsize=6.3, handlelength=1.0, alignment="left")
    sauver(fig, "rose")
    return dict(heures=n, frequences={int(k): float(v) for k, v in zip(d, base)}, moyenne=float(ff.mean()),
                p5=float(100*np.mean(ff > 5)), p8=float(100*np.mean(ff > 8)))


def profil():
    p = Profil("C")
    z = np.geomspace(0.0015, 1.0, 200)
    fig, axs = plt.subplots(1, 2, figsize=(COL, 2.35), sharey=True, gridspec_kw=dict(wspace=0.12))
    for ax, mes, imp, ch in ((axs[0], p.U_mes, p.U(z), "U"), (axs[1], p.k_mes, p.k(z), "k")):
        ax.plot(imp, z*100, color="#9a9a9a", lw=2.2, label="imposé à l'entrée")
        for n, c, ls, lab in (("F_z0cale", C[0], "-", "au droit de la tour,\n$z_0$ = 1,2 mm (retenu)"), ("F_z0mesure", C[1], (0, (4, 2)), "au droit de la tour,\n$z_0$ = 0,44 mm")):
            s = Solution(n)
            i = int(np.argmin(np.abs(s.xc - 2.5)))
            v = s["U"][i, 0, :, 0] if ch == "U" else s["k"][i, 0, :]
            ax.plot(v, s.zc*100, color=c, ls=ls, label=lab)
        ax.plot(mes, p.z*100, "o", ms=3.2, mfc="white", mec=TXT, mew=0.7, label="mesuré", zorder=5)
        ax.set_yscale("log")
        ax.set_ylim(0.2, 100)
        ax.axhline(2, color=TXT2, lw=0.7, ls=(0, (4, 3)))
    axs[0].set_yticks([1, 2, 10, 20, 40, 100], ["1", "2", "10", "20", "40", "100"])
    axs[0].minorticks_off()
    axs[0].set_xlabel("U (m/s)")
    axs[1].set_xlabel("k (m²/s²)")
    axs[0].set_ylabel("hauteur réelle z (m)")
    axs[0].set_xlim(0, 7)
    axs[1].set_xlim(0, 1)
    axs[0].text(6.95, 1.85, "plan piéton", fontsize=5.8, color=TXT2, ha="right", va="top")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend([h[3], h[0], h[1], h[2]], [l[3], l[0], l[1], l[2]], loc="lower center", bbox_to_anchor=(0.5, 0.90), ncol=2, fontsize=6)
    sauver(fig, "profil")


def maillage():
    """Coupe verticale y = 0 et plan du maillage de production au voisinage de la tour."""
    x, y, z = (v/0.2 for v in mg.lignes_ilot(12, 0.2))
    fig, axs = plt.subplots(2, 1, figsize=(COL, 3.25), gridspec_kw=dict(height_ratios=[2.9, 6.0], hspace=0.07))
    for ax, v, lim, boites in ((axs[0], z, (-4.5, 5.5, 0, 2.9), [(-2.5, 0, 1, 1), (-.5, 0, 1, 2), (1.5, 0, 1, 1)]),
                               (axs[1], y, (-4.5, 5.5, -3.0, 3.0), [(2*i - .5, 2*j - .5, 1, 1) for i in (-1, 0, 1) for j in (-1, 0, 1)])):
        carte(ax, lim)
        for a in x[(x > lim[0]) & (x < lim[1])]:
            ax.plot([a, a], lim[2:], color="#9dc8f7", lw=0.25)
        for a in v[(v >= lim[2]) & (v < lim[3])]:
            ax.plot(lim[:2], [a, a], color="#9dc8f7", lw=0.25)
        for bx, by, lx, ly in boites:
            ax.add_patch(Rectangle((bx, by), lx, ly, fc="#4a4a4a" if (bx == -.5 and (v is z or by == -.5)) else BATI, ec="none", zorder=3))
        ax.set_yticks([0, 1, 2] if v is z else [-2, 0, 2])
        ax.set_ylabel("z/D" if v is z else "y/D")
    axs[0].set_xticklabels([])
    axs[1].set_xlabel("x/D")
    axs[0].text(-4.4, 2.78, "(a) coupe verticale y = 0", va="top", bbox=dict(fc="white", ec="none", pad=1), zorder=5)
    axs[1].text(-4.4, 2.88, "(b) plan horizontal", va="top", bbox=dict(fc="white", ec="none", pad=1), zorder=5)
    sauver(fig, "maillage")


if __name__ == "__main__":
    geometrie()
    print(rose())
    profil()
    maillage()
