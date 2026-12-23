#!/usr/bin/env python3
"""
animation.py -- animation du dépôt et du site : python3 animation.py [regimes]

    regimes   la courbe C(Re) parcourue de Re = 1 à 1e6, avec le champ de vitesse de chaque calcul
              (de Re = 300 à 2 000 : calculs instationnaires I3B, devenus stationnaires)
Sorties dans figures/ : GIF (dépôt), MP4, WebM et affiche PNG (site).
"""
import os
import shutil
import subprocess
import sys

import numpy as np

import analyse as A
import depouille as Dp
import figures as F
import gci
import reference as R
from style import AXE, BLEU, ENCRE, ENCRE2, NORME, ORANGE, RACINE, plt, virgules

IMG = os.path.join(RACINE, "figures", "_images"); SORTIE = os.path.join(RACINE, "figures")


def grand(Re):
    """Nombre avec espaces fines entre les milliers."""
    return f"{Re:,.0f}".replace(",", "\u202f")


def carte(ax, c, x0, x1, vmax):
    """Vitesse et lignes de courant dans tout le plan méridien (les deux moitiés sont symétriques)."""
    for s in (1, -1):
        h = F.carte(ax, c, x0, x1, vmax, signe=s)
    F.plaque(ax, c.p); ax.set(xlim=(x0, x1), ylim=(-0.5, 0.5), aspect="equal"); ax.grid(False); ax.set_xticks([]); ax.set_yticks([])
    for k in ("left", "bottom"):
        ax.spines[k].set_visible(False)
    for s in (0.5, -0.5):
        ax.axhline(s, color=ENCRE, lw=1.6, clip_on=False)
    return h


def assembler(nom, ips, gif_ips=None):
    """Images numérotées -> GIF, MP4, WebM et affiche."""
    e = os.path.join(IMG, "%03d.png"); q = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(ips), "-i", e]; s = os.path.join(SORTIE, nom)
    subprocess.run(q + ["-vf", "scale=1200:-2,fps=24,format=yuv420p", "-c:v", "libx264", "-crf", "23", "-movflags", "+faststart", s + ".mp4"], check=True)
    subprocess.run(q + ["-vf", "scale=1200:-2,fps=24,format=yuv420p", "-c:v", "libvpx-vp9", "-crf", "34", "-b:v", "0", s + ".webm"], check=True)
    subprocess.run(q + ["-vf", "scale=900:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96:stats_mode=full[p];[b][p]paletteuse=dither=bayer:bayer_scale=4", s + ".gif"], check=True)
    for x in (".mp4", ".webm", ".gif"):
        print(nom + x, "%.2f Mo" % (os.path.getsize(s + x)/1e6))


def regimes():
    shutil.rmtree(IMG, ignore_errors=True); os.makedirs(IMG); b = A.BR
    L = [(n, float(Re), "lam") for Re in (1, 2, 3, 5, 10, 20, 30, 50, 100, 200) for n in (f"L3B_{Re}_m",) if gci.resultat(n)]
    L += [(n, float(Re), "inst") for Re in (300, 500, 1000, 2000) for n in (f"I3B_L{Re}_g",) if gci.resultat(n)]
    L += [(n, Re, "sst") for n, Re in (("T3B_3e3_m", 3e3), ("T3B_5e3_m", 5e3), ("T3B_1e4_m", 1e4), ("T3B_2e4_m", 2e4), ("T3B_4p47e4_m", 4.47e4), ("R3B_1e5_m", 1e5), ("T3B_2p2e5_m", 2.2e5), ("T3B_3p68e5_m", 3.68e5), ("T3B_1e6_m", 1e6)) if gci.resultat(n)]
    X = np.array([l[1] for l in L]); C = np.array([gci.resultat(l[0])["C_DD2"] for l in L]); T = np.array([l[2] for l in L]); mot = dict(lam="régime laminaire", inst="régime laminaire", sst="régime turbulent (k-ω SST)")
    for k, (n, Re, t) in enumerate(L):
        fig = plt.figure(figsize=(6.0, 3.8)); a = fig.add_axes([0.03, 0.62, 0.94, 0.25]); z = fig.add_axes([0.085, 0.13, 0.88, 0.36])
        carte(a, Dp.Champs(n), -1.0, 5.0, 6.5); fig.text(0.03, 0.925, f"Re = {grand(Re)}", fontsize=12, color=ENCRE, weight="bold"); fig.text(0.97, 0.93, mot[t], fontsize=9, color=ENCRE2, ha="right")
        x = np.geomspace(5e3, 1.5e6, 50); z.plot(x, R.rhg(b, x), **{**NORME, "color": ENCRE, "lw": 1.1, "zorder": 5})
        for m, col in ((T != "sst", ORANGE), (T == "sst", BLEU)):
            z.plot(X[m], C[m], "-o", color=col, lw=1.4, ms=3.5, mec="white", mew=0.5)
        z.plot([Re], [C[k]], "o", ms=10, mfc="none", mec=ENCRE, mew=1.6, zorder=6); z.axvline(Re, color=AXE, lw=0.8, zorder=1)
        z.text(1.5e6, 0.55, "norme ISO 5167-2 (tirets)", fontsize=7, color=ENCRE2, ha="right", va="top"); z.set(xscale="log", xlim=(0.7, 2e6), ylim=(0.1, 0.8), xlabel="nombre de Reynolds de la conduite"); z.set_title(f"coefficient de décharge C = {C[k]:.3f}".replace(".", ","), fontsize=9); virgules(z, x=False)
        with plt.rc_context({"savefig.bbox": "standard"}):         # image entière, 1200 x 760 (le style rogne les figures)
            fig.savefig(os.path.join(IMG, f"{k:03d}.png"), dpi=200)
        plt.close(fig)
    assembler("regimes", 1.6); shutil.copy(os.path.join(IMG, f"{int(np.argmin(np.abs(X - 200))):03d}.png"), os.path.join(SORTIE, "regimes_affiche.png"))


TOUTES = dict(regimes=regimes)
if __name__ == "__main__":
    for n in sys.argv[1:] or TOUTES:
        TOUTES[n]()
