#!/usr/bin/env python3
"""fig_valid.py -- figures de validation : profils de vitesse, températures, modèles, maillage."""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import champs                                           # noqa: E402
import salle as S                                       # noqa: E402
import style as Y                                       # noqa: E402
import validation as V                                  # noqa: E402

LIEUX = {"L1": "couloir chaud, derrière R8", "L2": "couloir chaud, derrière R2", "L3": "couloir chaud, derrière R10",
         "L4": "devant la porte", "L5": "devant le climatiseur C2"}


def profil(nom, ligne, decal=0.0, n=160):
    """Vitesse que lirait la sonde (moyenne du module) le long d'une ligne ; decal : rapprochement du milieu du couloir (m)."""
    s = nom if isinstance(nom, champs.Solution) else champs.Solution(nom)
    x, y = S.LIGNES[ligne]
    y += decal*(1 if y < 3.24 else -1)
    z = np.linspace(0.02, S.LZ - 0.02, n)
    P = np.c_[np.full(n, x), np.full(n, y), z]
    return z, V.module(np.linalg.norm(s.interpoler("U", P), axis=1), s.interpoler("k", P))


def figure_profils(nom, autres=(), fichier="profils", titres=None, decal=0.10):
    """Vitesse le long des cinq lignes : calcul, sonde rapprochée du milieu du couloir (L1 à L3), CFX publié, mesures."""
    L, zm, vm, inc = V.vitesses()
    L = np.array(L)
    t = V.table("profils_publies.csv")
    fig, axs = plt.subplots(1, 5, figsize=(Y.PLEIN, 2.5), sharey=True, gridspec_kw=dict(wspace=0.10))
    zz = np.linspace(0, S.LZ, 200)
    sol = [champs.Solution(n) for n in (nom, *autres)]
    h2 = None
    for ax, (l, lieu) in zip(axs, LIEUX.items()):
        c = []
        for m in ("k-epsilon", "RSM", "DES"):
            q = np.array([(float(r["z_m"]), float(r["vitesse_m_s"])) for r in t if r["ligne"] == l and r["modele"] == m])
            c.append(np.interp(zz, q[:, 0], q[:, 1]))
        h0 = ax.fill_betweenx(zz, np.min(c, 0), np.max(c, 0), color="#dcdcdc", lw=0, label="CFX publié (3 modèles)")
        if decal and l < "L4":
            z, v = profil(sol[0], l, decal)
            h2, = ax.plot(v, z, color=Y.C[0], lw=1.0, ls=(0, (3, 1.5)), label=f"sonde rapprochée de {100*decal:.0f} cm du milieu du couloir")
        hs = []
        for k, s in enumerate(sol):
            z, v = profil(s, l)
            hs.append(ax.plot(v, z, color=Y.C[k], lw=1.4 if k == 0 else 1.0, label=(titres or [s.nom for s in sol])[k])[0])
        i = L == l
        h1 = ax.errorbar(vm[i], zm[i], xerr=inc[i], fmt="o", ms=3.8, color=Y.TXT, mec="white", mew=0.5, elinewidth=0.8, capsize=1.5,
                         zorder=5, label="mesure")
        ax.set_title(f"{l} : {lieu.split(', ')[-1] if l < 'L4' else lieu}", loc="left", fontsize=6.6)
        ax.set_xlim(0, 1.6)
        ax.set_ylim(0, S.LZ)
        ax.set_xticks([0, 0.5, 1, 1.5], ["0", "0,5", "1", "1,5"])
        ax.set_xlabel("vitesse (m/s)")
    axs[0].set_ylabel("altitude $z$ (m)")
    fig.legend(handles=[h1, *hs, *([h2] if h2 else []), h0], loc="upper center", ncol=5, bbox_to_anchor=(0.5, 1.07))
    Y.sauver(fig, fichier)


if __name__ == "__main__":
    a = sys.argv[1:]
    figure_profils(a[0], a[1:], "profils_essai")
