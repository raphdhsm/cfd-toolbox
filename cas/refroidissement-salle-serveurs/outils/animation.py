#!/usr/bin/env python3
"""
animation.py -- animation de la perte de l'eau glacée : deux salles en coupe, et l'air le plus chaud devant les baies.

    python3 animation.py [--duree 90] [--gauche P_porte_179] [--droite P_complet_120]

Écrit figures/perte_eau.mp4, .webm, .gif et une image fixe .webp.
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import fig_champs as FC                                 # noqa: E402
import figures as F                                     # noqa: E402
import panne as PA                                      # noqa: E402
import salle as S                                       # noqa: E402
import style as Y                                       # noqa: E402

SORTIE = os.path.join(Y.RACINE, "figures")
X = 3.62                                                # coupe à travers deux climatiseurs et deux baies
NORME = TwoSlopeNorm(27, 18, 46)                        # échelle élargie : la salle dépasse 36 °C en une minute
TITRES = {"P_porte_179": "Porte seule, débit actuel", "P_complet_120": "Confinement complet, débit réduit",
          "P_porte_120": "Porte seule, débit réduit"}
COUL = [Y.C[0], Y.C[1]]


def tranches(nom):
    """Températures (°C) de la coupe à chaque instant écrit, avec l'état initial : (t, valeurs, axes)."""
    T = champs.temps(os.path.join(champs.CALCULS, nom))
    L = [(0.0, champs.Solution(champs.Solution(nom, instant=T[0], moyenne=False).p["init"], moyenne=False))]
    L += [(float(t), champs.Solution(nom, instant=t, moyenne=False)) for t in T]
    V = []
    for _, s in L:
        y, z, a = FC.coupe(s, "T", 0, X)
        V.append(a - 273.15)
    return np.array([t for t, _ in L]), np.array(V), (y, z)


def image(a):
    i, t, G, noms, courbes, dossier = a
    plt.rcParams["savefig.bbox"] = "standard"
    fig = plt.figure(figsize=(12, 7.6), dpi=100)
    fig.text(0.030, 0.945, "Eau glacée coupée", fontsize=23, weight="bold", va="center")
    fig.text(0.970, 0.945, f"{t:.0f} s", fontsize=27, weight="bold", va="center", ha="right")
    for k, (nom, (V, (y, z), conf)) in enumerate(zip(noms, G)):
        a1 = fig.add_axes([0.030 + 0.450*k, 0.500, 0.430, 0.330])
        u, v, F_ = FC.affiner(y, z, V, FC.coupures(conf, 0, X), 4)
        h = a1.pcolormesh(u, v, F_.T, cmap=Y.DIV, norm=NORME)
        a1.set_facecolor(Y.BATI)
        Y.carte(a1, (0, S.LY, 0, S.LZ))
        F.cloisons(a1, conf, 3)
        a1.set_xticks([])
        a1.set_yticks([])
        a1.set_title(TITRES.get(nom, nom), fontsize=17, loc="left", pad=9, color=COUL[k], weight="bold")
        for yy, n in ((0.30, "clim."), (2.29, "baie"), (4.19, "baie"), (6.18, "clim.")):
            a1.text(yy, 0.95, n, fontsize=13, ha="center", va="center", rotation=90, color=Y.TXT)
    cb = fig.colorbar(h, cax=fig.add_axes([0.926, 0.500, 0.014, 0.330]), ticks=[18, 21, 24, 27, 32, 37, 42, 46])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0, labelsize=13)
    cb.ax.set_title("°C", fontsize=14)
    c1 = fig.add_axes([0.062, 0.098, 0.862, 0.292])
    fin = max(tt[-1] for tt, _ in courbes.values())
    for s_, n_ in ((27, "recommandé"), (32, "toléré")):
        c1.axhline(s_, color=Y.TXT2, lw=1.4, ls=(0, (5, 3)))
        c1.text(fin, s_ - 0.6, f"{n_} : {s_} °C", fontsize=14, ha="right", va="top", color=Y.TXT2)
    for k, nom in enumerate(noms):
        tt, TT = courbes[nom]
        m = tt <= t + 1e-6
        c1.plot(tt, TT, color=COUL[k], lw=1.6, alpha=0.22)
        c1.plot(np.append(tt[m], t), np.append(TT[m], np.interp(t, tt, TT)), color=COUL[k], lw=3.6)
        c1.plot(t, np.interp(t, tt, TT), "o", color=COUL[k], ms=11, mec="white", mew=1.6, clip_on=False, zorder=5)
    c1.set_xlim(0, fin)
    c1.set_ylim(18, 46)
    c1.set_yticks([20, 25, 30, 35, 40, 45])
    c1.tick_params(labelsize=14, length=4)
    c1.set_title("air le plus chaud aspiré par les baies (°C)", fontsize=17, loc="left", pad=9)
    c1.set_xlabel("temps depuis la coupure (s)", fontsize=15)
    f = os.path.join(dossier, f"i{i:04d}.png")
    fig.savefig(f, dpi=100)
    plt.close(fig)
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--duree", type=float, default=90)
    ap.add_argument("--gauche", default="P_porte_179")
    ap.add_argument("--droite", default="P_complet_120")
    ap.add_argument("--ips", type=int, default=12)
    ap.add_argument("--vitesse", type=float, default=7.5, help="secondes de panne par seconde d'animation")
    ap.add_argument("--essai", type=float, help="une seule image, à cet instant")
    a = ap.parse_args()
    noms = [a.gauche, a.droite]
    D, C, conf = [], {}, []
    for n in noms:
        D.append(tranches(n))
        t, _, Tx, _ = PA.cfd(n)
        k = t <= a.duree + 1e-6
        C[n] = (t[k], Tx[k])
        conf.append(champs.Solution(n, instant=champs.temps(os.path.join(champs.CALCULS, n))[0]).p["config"])
    inst = np.arange(0, a.duree + 1e-6, a.vitesse/a.ips) if a.essai is None else [a.essai]
    dossier = os.path.join(SORTIE, "_images")
    os.makedirs(dossier, exist_ok=True)
    taches = []
    for i, t in enumerate(inst):
        G = []
        for (tt, V, axes), c in zip(D, conf):
            j = int(np.clip(np.searchsorted(tt, t) - 1, 0, len(tt) - 2))
            w = np.clip((t - tt[j])/(tt[j + 1] - tt[j]), 0, 1)
            G.append(((1 - w)*V[j] + w*V[j + 1], axes, c))
        taches.append((i, t, G, noms, C, dossier))
    with ProcessPoolExecutor(3) as ex:
        im = list(ex.map(image, taches))
    print(len(im), "images")
    if a.essai is not None:
        return
    base = os.path.join(SORTIE, "perte_eau")
    e = ["-y", "-loglevel", "error", "-framerate", str(a.ips), "-i", os.path.join(dossier, "i%04d.png")]
    fin = ["-vf", "tpad=stop_mode=clone:stop_duration=2"]
    subprocess.run(["ffmpeg", *e, *fin, "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "-movflags", "+faststart", base + ".mp4"], check=True)
    subprocess.run(["ffmpeg", *e, *fin, "-c:v", "libvpx-vp9", "-b:v", "0", "-crf", "34", base + ".webm"], check=True)
    subprocess.run(["ffmpeg", *e, "-vf", "tpad=stop_mode=clone:stop_duration=2,fps=8,scale=900:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse=dither=none", base + ".gif"], check=True)
    from PIL import Image
    Image.open(im[int(len(im)*0.33)]).convert("RGB").save(base + ".webp", quality=86)
    for x in ("mp4", "webm", "gif", "webp"):
        print(base + "." + x, os.path.getsize(base + "." + x)//1024, "ko")


if __name__ == "__main__":
    main()
