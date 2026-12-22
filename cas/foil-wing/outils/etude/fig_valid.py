#!/usr/bin/env python3
"""fig_valid.py -- vérification (bande du mât, maillage) et validation sur les essais en bassin."""
import json
import os

import numpy as np
import matplotlib.pyplot as plt

import synthese as sy
from style import C, COL, GRIS, PLEIN, RACINE, TXT, TXT2, fr, sauver

COUL = {3.09: C[0], 0.59: C[1]}
NOMH = {3.09: "3,09 cordes", 0.59: "0,59 corde"}


def essais(S):
    """portance et trainee de l'aile d'essai, calculees et mesurees"""
    V = S["validation"]
    fig, ax = plt.subplots(1, 3, figsize=(PLEIN, 2.85), gridspec_kw=dict(width_ratios=[1.12, 1, 1]))
    for h in sy.HH:
        c, k = COUL[h], "%.2f" % h
        for v in (15, 20, 25, 35):
            m = sy.mesures("CL", h, v); m = m[m[:, 0] > -3]
            ax[0].plot(m[:, 0], m[:, 1], "o", ms=1.8, color=c, alpha=0.28, mew=0)
        m = sy.mesures("CL", h); m = m[m[:, 0] > -3]
        ax[0].plot(m[:, 0], m[:, 1], "o", ms=4, mfc="white", mec=c, mew=0.9, label="essai, " + NOMH[h])
        p = np.array([(q["alpha"], q["CL"]) for q in V["points"] if q["h"] == h])
        ax[0].plot(p[:, 0], p[:, 1], "-", color=c, lw=1.0); ax[0].plot(p[:, 0], p[:, 1], "D", ms=3.8, color=c, label="calcul, " + NOMH[h])
        a = np.array([-2.9, 5]); t = V["theorie"][k]["pente"]
        z = np.mean(p[:, 1]) - t * np.mean(p[:, 0])
        ax[0].plot(a, t * a + z, ":", color=c, lw=0.9)
    ax[0].plot([], [], ":", color=TXT2, label="pente de la théorie potentielle")
    ax[0].set_xlabel("incidence (°)"); ax[0].set_ylabel("$C_L$"); ax[0].set_title("(a) portance"); ax[0].legend(loc="upper left"); ax[0].set_ylim(-0.05, 0.75)
    for a, h, l in zip(ax[1:], sy.HH, "bc"):
        c, k = COUL[h], "%.2f" % h
        for v in (15, 20, 25, 35):
            m = sy.polaire_mesuree(h, v); a.plot(m[:, 0], m[:, 1], "o", ms=1.8, color=c, alpha=0.28, mew=0)
        m = sy.polaire_mesuree(h); a.plot(m[:, 0], m[:, 1], "o", ms=4, mfc="white", mec=c, mew=0.9)
        p = np.array([(q["CL"], q["CD"], q["CD_corrige"]) for q in V["points"] if q["h"] == h]); a.plot(p[:, 0], p[:, 1], "D", ms=3.8, color=c)
        a.plot(p[:, 0], p[:, 2], "D", ms=3.8, mfc="white", mec=c, mew=0.9)
        x = np.linspace(-0.03, 0.5, 60)
        for g, s in (("turbulent", "--"), ("bassin", "-")):
            a.plot(x, V["theorie"][k]["k"] * x ** 2 + sy.profil2d("essai", 1.74e6, g, x), s, color=TXT2, lw=0.9)
        a.set_xlabel("$C_L$"); a.set_ylabel("$C_D$"); a.set_title("(%s) traînée à %s" % (l, NOMH[h])); a.set_ylim(0, 0.036); a.set_xlim(-0.08, 0.53)
    fig.tight_layout(w_pad=0.8, rect=(0, 0.075, 1, 1))
    trait = lambda **k: plt.Line2D([], [], color=TXT2, **k)                      # legende commune a (b) et (c), sans couleur d'immersion
    h = [trait(ls="", marker="o", ms=4, mfc="white", mew=0.9), trait(ls="", marker="D", ms=3.8), trait(ls="", marker="D", ms=3.8, mfc="white", mew=0.9), trait(ls="--", lw=0.9), trait(ls="-", lw=0.9)]
    t = ["essai", "calcul, turbulent partout", "calcul corrigé de la transition", "théorie, turbulent", "théorie, transition naturelle"]
    fig.legend(h, t, loc="lower center", ncol=5, columnspacing=1.6, bbox_to_anchor=(0.5, -0.005))
    sauver(fig, "essais")


def convergence(S):
    """ecart au maillage le plus fin, portance et trainee"""
    fig, ax = plt.subplots(1, 2, figsize=(COL, 1.9), sharey=True)
    cas = [("naca", "aile d'essai, 4°", C[4], "s"), ("foil2", "foil, 2°", C[0], "o"), ("foil8", "foil, 8°", C[1], "D")]
    for a, g, t in zip(ax, ("L", "D"), ("(a) portance", "(b) traînée")):
        for k, n, c, m in cas:
            q = S["convergence"][k][g]; v = np.array(q["valeurs"]); N = np.array(q["mailles"]) / 1e6
            a.plot(N, 100 * (v / v[-1] - 1), "-" + m, color=c, label=n, ms=3.4)
        a.axhline(0, color=GRIS, lw=0.6); a.set_xscale("log"); a.set_xlabel("millions de mailles"); a.set_title(t)
        a.set_xticks([0.3, 1, 3]); a.set_xticklabels(["0,3", "1", "3"]); a.minorticks_off()
    ax[0].set_ylabel("écart au maillage fin (%)"); ax[0].legend(loc="lower right", fontsize=5.8)
    fig.tight_layout(w_pad=0.6)
    sauver(fig, "convergence")


def bande(S):
    """trainee d'une tranche du mat : schema et bord de fuite"""
    B = S["bande"]
    L = [("bord de fuite de 1,2 mm\nlinearUpwindV, gradient limité", "V_1.2"), ("bord de fuite de 1,2 mm\nlinearUpwind, gradient limité", "L_1.2"), ("bord de fuite de 1,2 mm\nschéma retenu", "lu_1.2"),
         ("bord de fuite de 0,3 mm\nschéma retenu", "lu_0.3"), ("maillage structuré 2D\nbord de fuite pointu", "2d")]
    fig, ax = plt.subplots(figsize=(COL, 2.0))
    y = np.arange(len(L))[::-1]
    f, p = np.array([B[k]["CDf"] for _, k in L]) * 1e4, np.array([B[k]["CDp"] for _, k in L]) * 1e4
    ax.barh(y, f, color=C[0], height=0.62, label="frottement"); ax.barh(y, p, left=f, color=C[1], height=0.62, label="pression")
    for i, a, b in zip(y, f, p):
        ax.text(a + b + 2, i, fr(a + b, 0), va="center", fontsize=6.5)
    ax.set_yticks(y); ax.set_yticklabels([n for n, _ in L], fontsize=6); ax.grid(axis="y", visible=False); ax.set_xlim(0, 205)
    ax.set_xlabel("$C_D$ × 10⁴"); ax.legend(loc="lower right", ncol=1)
    sauver(fig, "bande")
