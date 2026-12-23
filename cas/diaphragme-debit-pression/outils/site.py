#!/usr/bin/env python3
"""
site.py -- figure de la page web de l'étude (1200 x 620 px, lisible dans une colonne de 600 px) : figures/site_diaphragme.png

    à gauche : coefficient de décharge de la plaque beta = 0,495 de Re = 1 à 1e6, prises à la bride, norme et essais du NIST
    à droite : écart du calcul aux 30 essais du NIST, six plaques, et incertitude de la norme
"""
import json
import os

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

import reference as R
from style import BLEU, ENCRE, ENCRE2, GRIS, RACINE, RAMPE, plt, virgules

plt.rcParams.update({"font.size": 11, "axes.titlesize": 11.5, "axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
                     "legend.fontsize": 10, "lines.linewidth": 1.8, "axes.linewidth": 0.8, "savefig.bbox": None})


def main():
    S = json.load(open(os.path.join(RACINE, "resultats", "synthese.json"))); q = S["plaques"]["3B"]; b = q["beta"]
    fig = plt.figure(figsize=(6.0, 3.1)); a = fig.add_axes([0.08, 0.16, 0.39, 0.72]); z = fig.add_axes([0.60, 0.16, 0.375, 0.72])
    P = sorted(q["laminaire"] + q["sst"], key=lambda d: d["Re"]); x = np.array([d["Re"] for d in P]); c = np.array([d["C_bride"] for d in P])
    lam = x <= 2500
    a.plot(x[lam], c[lam], "-", color=BLEU, marker="o", ms=3.6, mec="white", mew=0.5, label="calcul")
    a.plot(x[~lam], c[~lam], "-", color=BLEU, marker="o", ms=3.6, mec="white", mew=0.5)
    r = np.geomspace(5e3, 1e6, 60); a.plot(r, R.rhg(b, r, "bride"), color=ENCRE2, lw=1.4, ls=(0, (6, 4)), label="norme ISO 5167-2")
    r = np.geomspace(150, 5e3, 60); a.plot(r, R.rhg(b, r, "bride"), color=ENCRE2, lw=1.1, ls=(0, (1.2, 2.2)), label="norme prolongée")
    e = q["essais"]; a.plot([d["Re"] for d in e], [d["C"] for d in e], ls="none", marker="o", ms=5.5, mfc="white", mec=ENCRE, mew=1.1, zorder=5, label="essais NIST")
    a.set(xscale="log", xlim=(0.7, 2e6), ylim=(0.1, 0.9), xlabel="nombre de Reynolds de la conduite")
    a.set_xticks([1, 1e2, 1e4, 1e6], ["1", "100", "10 000", "10⁶"]); a.minorticks_off()
    a.set_title("coefficient de décharge C", loc="left"); a.legend(loc="lower right"); virgules(a, x=False)
    T = LinearSegmentedColormap.from_list("t", [RAMPE[250], RAMPE[450], "#08264f"])
    for pl, p in S["plaques"].items():
        L = [d for d in p["sst"] if "ecart_nist" in d]; bb = p["beta"]; w = float(R.u_iso(bb, 1e5))
        for s in (w, -w):
            z.plot([bb - .025, bb + .025], [s, s], color=ENCRE2, lw=1.0)
        for i, d in enumerate(L):
            z.plot(bb + (i - (len(L) - 1)/2)*0.011, 100*d["ecart_nist"], "o", color=T(i/max(1, len(L) - 1)), ms=6, mec="white", mew=0.6, zorder=4)
    z.axhline(0, color=ENCRE2, lw=1.0, ls=(0, (6, 4))); z.plot([], [], "o", color=BLEU, ms=6, label="calcul")
    z.plot([], [], color=ENCRE2, lw=1.0, label="incertitude de la norme")
    z.set_xticks([0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
    z.set(xlabel="rapport d'ouverture β", ylim=(-1.6, 1.0), xlim=(0.16, 0.79)); z.set_title("écart aux essais du NIST (%)", loc="left")
    z.legend(loc="lower left", fontsize=9.5); virgules(z)
    fig.savefig(os.path.join(RACINE, "figures", "site_diaphragme.png"), dpi=200); plt.close(fig)
    print("figures/site_diaphragme.png")


if __name__ == "__main__":
    main()
