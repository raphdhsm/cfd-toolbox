#!/usr/bin/env python3
"""fig_foil.py -- le foil complet : polaire, charge en envergure, vol, appuis, cavitation."""
import numpy as np
import matplotlib.pyplot as plt

import peau as pe
import synthese as sy
import style
from style import C, COL, CP, DIV, GRIS, NOMS, PIECES, PLEIN, TXT, TXT2, carte, fr, sauver

REF, ALT = "foil_moyen", "foil_stab-3.5"


def polaire(S):
    P = S["foil"]["configs"][REF]["points"]
    a = np.array([p["alpha"] for p in P])
    fig, ax = plt.subplots(1, 3, figsize=(PLEIN, 2.35))
    ax[0].plot(a, [p["CL"] for p in P], "-o", color=TXT, label="foil complet")
    for k in ("aile", "stab"):
        ax[0].plot(a, [p["L_" + k] / (32000 * 0.08) for p in P], "-o", color=CP[k], label=NOMS[k], ms=2.8)
    ax[0].set_xlabel("incidence (°)"); ax[0].set_ylabel("$C_L$ (surface de l'aile)"); ax[0].legend(); ax[0].set_title("(a) portance")
    b = np.zeros(len(a))
    for k in ("mat", "fuselage", "stab", "aile"):
        d = np.array([p["D_" + k] for p in P]); x = np.linspace(a[0], a[-1], 80); f = lambda v: np.polyval(np.polyfit(a, v, 3), x)
        ax[1].fill_between(x, f(b), f(b + d), color=CP[k], lw=0, label=NOMS[k]); b = b + d
    ax[1].plot(a, b, "o", color=TXT, ms=3); ax[1].set_xlabel("incidence (°)"); ax[1].set_ylabel("traînée à 8 m/s (N)"); ax[1].legend(loc="upper left"); ax[1].set_title("(b) traînée par pièce"); ax[1].set_ylim(0); ax[1].grid(False)
    ax[2].plot(a, [p["finesse"] for p in P], "-o", color=TXT); ax[2].set_xlabel("incidence (°)"); ax[2].set_ylabel("finesse"); ax[2].set_ylim(0); ax[2].set_title("(c) finesse")
    fig.tight_layout(w_pad=0.8)
    sauver(fig, "polaire")


def charge(S, U=8.0, angles=(2.0, 4.0, 8.0)):
    """portance le long de l'envergure, comparee a la theorie potentielle"""
    P = pe.parametres(REF)
    fig, ax = plt.subplots(1, 2, figsize=(PLEIN, 2.3), gridspec_kw=dict(width_ratios=[1.9, 1]))
    q = 0.5 * sy.RHO * U * U
    for piece, a in zip(("aile", "stab"), ax):
        for al, c in zip(angles, (C[0], C[2], C[1])):
            v = sy.voilure(pe.cas(REF, al), piece, U)
            d = v["dedans"]
            ax_y = 100 * v["y"]
            a.plot(ax_y[d:], v["L"][d:], "-", color=c, label="%g°" % al)
            if piece == "aile" and "aile_vrillage" in P:
                y, g = sy.charge_theorique(P, v, al, U)
                a.plot(100 * y, g, ":", color=c, lw=1.0)
        a.axhline(0, color=GRIS, lw=0.6); a.set_xlabel("distance au plan de symétrie (cm)"); a.set_xlim(0)
    ax[0].set_ylabel("portance (N/m)"); ax[0].set_title("(a) aile avant"); ax[1].set_title("(b) stab")
    ax[0].plot([], [], ":", color=TXT2, label="théorie potentielle"); ax[0].legend(loc="lower left", ncol=2)
    fig.tight_layout(w_pad=0.8)
    sauver(fig, "charge")


def pression(S, alpha=4.0, U=8.0):
    """pression sur l'extrados et l'intrados, vue de dessus"""
    from matplotlib.collections import PolyCollection
    fig, ax = plt.subplots(1, 2, figsize=(PLEIN, 2.9))
    d_mat = pe.peau(pe.cas(REF, alpha), "mat")
    for a, s, t in zip(ax, (1, -1), ("(a) dessus", "(b) dessous")):
        for piece in (("mat",) if s > 0 else ()) + (("aile", "stab", "fuselage") if s > 0 else ("fuselage", "aile", "stab")):
            d = pe.peau(pe.cas(REF, alpha), piece)
            pol = pe.polygones(d["faces"], [1, 0])
            k = d["S"][:, 2] * s > 0
            cp = d["p"] / (0.5 * U * U)
            for m in (1, -1):
                c = PolyCollection([np.c_[m * 100 * p[:, 0], -100 * p[:, 1]] for p, v in zip(pol, k) if v], array=cp[k], cmap=DIV, clim=(-1, 1), edgecolors="face", linewidths=0.05, rasterized=True)
                a.add_collection(c)
        if s > 0:                                                               # section du mat, coupee
            z = d_mat["faces"].points; o = np.argsort(z[:, 0]); x_ = np.linspace(z[:, 0].min(), z[:, 0].max(), 40)
            k = abs(z[:, 2] - z[:, 2].max()) < 0.12; e = [np.max(z[k & (abs(z[:, 0] - v) < 0.004), 1], initial=0) for v in x_]
            a.fill(100 * np.r_[e, -np.array(e)[::-1]], -100 * np.r_[x_, x_[::-1]], color="#d9dde2", lw=0)
        carte(a, (-39, 39, -73, 4)); a.set_title(t); a.set_xticks([]); a.set_yticks([])
    fig.tight_layout(w_pad=0.2)
    b = fig.colorbar(c, ax=list(ax), fraction=0.022, pad=0.01); b.outline.set_visible(False); b.set_label("$C_p$")
    sauver(fig, "pression")


def vol(S):
    K = S["foil"]["configs"][REF]; T = K["vol"]
    V = np.array([t["V"] for t in T])
    fig, ax = plt.subplots(1, 3, figsize=(PLEIN, 2.4))
    ax[0].plot(V, [t["alpha"] for t in T], "-o", color=TXT); ax[0].set_xlabel("vitesse (m/s)"); ax[0].set_ylabel("incidence en vol (°)"); ax[0].set_title("(a) assiette"); ax[0].set_ylim(0)
    b = np.zeros(len(V)); x = np.linspace(V[0], V[-1], 80); f = lambda v: np.interp(x, V, v)
    ind = np.array([t["induite_aile"] for t in T])
    for n, d, c in (("mât", [t["pieces"]["mat"] for t in T], CP["mat"]), ("fuselage", [t["pieces"]["fuselage"] for t in T], CP["fuselage"]), ("stab", [t["pieces"]["stab"] for t in T], CP["stab"]),
                    ("aile : frottement et forme", np.array([t["pieces"]["aile"] for t in T]) - ind, CP["aile"]), ("aile : induite par la portance", ind, "#9dc8f7")):
        d = np.array(d); ax[1].fill_between(x, f(b), f(b + d), color=c, lw=0, label=n); b = b + d
    ax[1].plot(V, b, "o", color=TXT, ms=3); ax[1].set_xlabel("vitesse (m/s)"); ax[1].set_ylabel("traînée (N)"); ax[1].set_title("(b) traînée en vol"); ax[1].set_ylim(0, 1.32 * b.max()); ax[1].legend(loc="upper left", fontsize=5.8); ax[1].grid(False)
    ax[2].plot(V, b, "-o", color=TXT, label="turbulent partout (calcul)")
    g = np.array([t["gain bassin"] for t in T]); ax[2].plot(V, b - g, "--", color=C[2], label="transition naturelle (estimation)")
    ax[2].fill_between(V, b - g, b, color=C[2], alpha=0.15, lw=0); ax[2].set_xlabel("vitesse (m/s)"); ax[2].set_ylabel("traînée (N)"); ax[2].set_ylim(0, 1.32 * b.max()); ax[2].set_title("(c) fourchette de traînée"); ax[2].legend(loc="upper left", fontsize=5.8)
    fig.tight_layout(w_pad=0.8)
    sauver(fig, "vol")


def tracer_appuis(ax, S):
    for k, c in ((REF, C[0]), (ALT, C[1])):
        K = S["foil"]["configs"][k]; V = [t["V"] for t in K["vol"]]; x = [t["appuis_cm"] for t in K["vol"]]
        ax.plot(V, x, "-o", color=c); ax.text(V[-1] + 0.15, x[-1], "stab à %s°" % fr(K["calage"], 1), color=c, fontsize=6.5, va="center")
    ax.set_xlim(4.8, 14.6); ax.set_ylim(0, 21); ax.set_xticks(range(5, 13)); ax.set_yticks(range(0, 21, 5)); ax.set_xlabel("vitesse (m/s)"); ax.set_ylabel("appuis devant le mât (cm)")


def tracer_cavitation(ax, S):
    K = S["foil"]["configs"][REF]; P = K["points"]; a = np.array([p["alpha"] for p in P])
    V = np.linspace(5, 19, 80); al = np.interp(V, [t["V"] for t in S["foil"]["vol_fin"]], [t["alpha"] for t in S["foil"]["vol_fin"]])
    ax.plot(V, [sy.CAVITE(v, 0.5) for v in V], color=TXT, lw=1.3); ax.text(12.0, 1.62, "nombre de cavitation σ\nà 50 cm sous la surface", fontsize=6.3)
    for k in ("aile", "stab", "fuselage"):
        ax.plot(V, -np.interp(al, a, [p["cp_" + k] for p in P]), color=CP[k], label="$-C_{p,min}$ " + NOMS[k])
        v = K["cavitation"].get(k)
        if v and v < 19:
            ax.plot([v], [sy.CAVITE(v, 0.5)], "o", color=CP[k], ms=4)
    ax.set_ylim(0, 3.2); ax.set_xlim(5, 19); ax.set_xlabel("vitesse (m/s)"); ax.legend(loc="upper right")


def appuis(S):
    """page GitHub : une figure seule ; rapport : (a) appuis et (b) cavitation cote a cote"""
    if style.PNG:
        fig, ax = plt.subplots(figsize=(COL, 2.1)); tracer_appuis(ax, S)
    else:
        fig, ax = plt.subplots(1, 2, figsize=(PLEIN, 2.25)); tracer_appuis(ax[0], S); tracer_cavitation(ax[1], S)
        ax[0].set_title("(a) position des appuis"); ax[1].set_title("(b) cavitation"); fig.tight_layout(w_pad=1.5)
    sauver(fig, "appuis")


def cavitation(S):
    if style.PNG:
        fig, ax = plt.subplots(figsize=(COL, 2.2)); tracer_cavitation(ax, S); sauver(fig, "cavitation")
