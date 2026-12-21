#!/usr/bin/env python3
"""
images.py -- images de la page GitHub (figures/) : des figures du rapport en PNG, et une animation qui
cumule les 16 directions de vent, pondérées par le climat, jusqu'à la classe de confort.

    python3 images.py [nom ...]        (sans argument : celles de la page ; « animation » pour la seule animation)
"""
import os
import sys

import numpy as np
from matplotlib.patches import Patch
from PIL import Image

import style
from climat import classe
from confort import Carte, climat
from fig_confort import LEG, batiments
from figures import FIGURES, SUF
from style import C, CCL, CMC, NMC, RACINE, SEQ, TXT, TXT2, fr, plt

SECTEURS = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSO", "SO", "OSO", "O", "ONO", "NO", "NNO"]
SORTIE = os.path.join(RACINE, "figures")
PAGE = ("animation", "geometrie", "casA", "cartes", "nuages", "classes", "protections", "surfaces", "mecanisme", "robustesse")


def animation(suf, config="tour"):
    """À gauche, la vitesse à 2 m du sol pour chaque direction de vent ; à droite, le temps passé au-dessus
    de 5 m/s, cumulé direction après direction, rangé par classe NEN 8100."""
    K, cl = Carte(config, suf), climat()
    part = cl.par_secteur(K.R)                              # % du temps au-dessus de 5 m/s apporté par chaque secteur
    ordre = [(12 - k) % 16 for k in range(16)]              # vent de N, puis sens horaire ; n : direction « vers », trigonométrique
    g, n = np.linspace(-1.5, 1.5, 3*K.N + 1), 3*K.N
    fig = plt.figure(figsize=(8.4, 4.35), dpi=100)
    A, B = fig.add_axes([0.015, 0.13, 0.385, 0.745]), fig.add_axes([0.60, 0.13, 0.385, 0.745])
    im = A.pcolormesh(g, g, np.zeros((n, n)), cmap=SEQ, vmin=0, vmax=1.6)
    ic = B.pcolormesh(g, g, np.zeros((n, n)), cmap=CMC, norm=NMC)
    for ax in (A, B):
        batiments(ax, config)
    cb = fig.colorbar(im, cax=fig.add_axes([0.07, 0.085, 0.275, 0.022]), orientation="horizontal", ticks=[0, 0.4, 0.8, 1.2, 1.6])
    cb.outline.set_visible(False)
    cb.ax.set_xticklabels([fr(v, 1) for v in (0, 0.4, 0.8, 1.2, 1.6)])
    fig.legend(handles=[Patch(fc=CCL[i], label=LEG[i]) for i in range(4)], loc="center", bbox_to_anchor=(0.7925, 0.06), ncol=4,
               handlelength=1.0, columnspacing=0.9, handletextpad=0.5, fontsize=6.8)
    A.set_title("Vitesse à 2 m du sol / vitesse d'approche", pad=6, fontsize=8.5)
    B.set_title("Temps annuel au-dessus de 5 m/s (classes NEN 8100)", pad=6, fontsize=8.5)
    rose = fig.add_axes([0.431, 0.52, 0.139, 0.268], projection="polar")
    rose.set_theta_zero_location("N")
    rose.set_theta_direction(-1)
    freq = np.array([100*cl.p[m] for m in ordre])
    barres = rose.bar(np.deg2rad(22.5*np.arange(16)), freq, width=np.deg2rad(20), color="#dcdcdc", lw=0)
    rose.set_xticks(np.deg2rad([0, 90, 180, 270]), ["N", "E", "S", "O"])
    rose.set_yticks([])
    rose.tick_params(pad=-3)
    rose.spines["polar"].set_visible(False)
    rose.grid(False)
    t1 = fig.text(0.50, 0.43, "", ha="center", fontsize=10.5, color=TXT, fontweight="bold")
    t2 = fig.text(0.50, 0.385, "", ha="center", fontsize=8, color=TXT2)
    t3 = fig.text(0.50, 0.27, "", ha="center", fontsize=8, color=TXT2, linespacing=1.5)
    fleche, vues, cumul = None, [], np.zeros(K.q.shape[0])
    for k, m in enumerate(ordre):
        cumul = cumul + part[m]
        im.set_array(K.image(K.R[m]).T)
        ic.set_array(K.image(classe(cumul)).T)
        for i, b in enumerate(barres):
            b.set_color(C[1] if i == k else "#9dc8f7" if i < k else "#dcdcdc")
        if fleche:
            fleche.remove()
        d = np.array([np.cos(np.deg2rad(22.5*m)), np.sin(np.deg2rad(22.5*m))])
        fleche = A.annotate("", xy=0.36*d, xytext=-0.36*d, zorder=8,
                            arrowprops=dict(arrowstyle="-|>", color=C[1], lw=2.4, shrinkA=0, shrinkB=0, mutation_scale=15))
        t1.set_text(f"vent de {SECTEURS[k]}")
        t2.set_text(f"{fr(freq[k], 1)} % du temps")
        t3.set_text(f"cumul de {k + 1} direction{'s' if k else ''} sur 16\nmoyenne des rues : {fr(cumul[K.commune].mean(), 1)} %")
        fig.canvas.draw()
        vues.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
    plt.close(fig)
    planche = Image.new("RGB", (vues[0].width, vues[0].height*4))
    for i, k in enumerate((2, 7, 11, 15)):
        planche.paste(vues[k], (0, i*vues[0].height))
    palette = planche.quantize(255, dither=Image.Dither.NONE)
    p = np.array(palette.getpalette()).reshape(-1, 3)
    p[p.min(1) >= 246] = 255                                # fond blanc exact
    palette.putpalette(p.ravel().tolist())
    vues = [v.quantize(palette=palette, dither=Image.Dither.NONE) for v in vues]
    f = os.path.join(SORTIE, "seize_directions.gif")
    vues[0].save(f, save_all=True, append_images=vues[1:], duration=[700]*15 + [3500], loop=0, optimize=True)
    print("animation", f"{os.path.getsize(f)/1e6:.2f} Mo")
    return vues


if __name__ == "__main__":
    os.makedirs(SORTIE, exist_ok=True)
    style.PNG = True
    for nom in sys.argv[1:] or PAGE:
        animation(SUF) if nom == "animation" else FIGURES[nom]()
