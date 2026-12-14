#!/usr/bin/env python3
"""
analyse.py -- dépouillement complet de l'étude : convergence itérative (cycles),
symétrie de demi-période, convergence en espace (Δt fixe), en temps (maillage fixe),
en domaine, carte de convergence en phase, historiques, balayages, bilan
d'incertitude et comparaison à Kinsey & Dumas (2008). Écrit les figures dans
figures/ et la synthèse chiffrée dans donnees/synthese.json.

    python3 analyse.py            (relançable : ignore les calculs absents)
"""
import glob
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
from gci import gci                      # noqa: E402
from puissance import analyser, aitken   # noqa: E402

RACINE = os.path.dirname(ICI)
CALC = os.path.join(RACINE, "calculs")
# --article : figures du rapport LaTeX (PDF vectoriel, A4 à deux colonnes : colonne 8,5 cm,
# pleine largeur 17,6 cm, texte à 7,5 pt), écrites dans rapport_latex/figures.
ARTICLE = "--article" in sys.argv
FIG = os.path.join(RACINE, "rapport_latex", "figures") if ARTICLE else os.path.join(RACINE, "figures")
DON = os.path.join(RACINE, "donnees")
os.makedirs(FIG, exist_ok=True)
os.makedirs(DON, exist_ok=True)

# ---------------------------------------------------------------- style
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TXT, TXT2, GRID = "#191919", "#666666", "#e8e8e8"
COUL = dict(grossier=C[0], moyen=C[1], fin=C[2])
MARQ = dict(grossier="o", moyen="s", fin="D")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10.5,
    "axes.edgecolor": "#b8b8b8", "axes.labelcolor": TXT, "axes.titlesize": 11.5,
    "axes.titleweight": "bold", "axes.titlecolor": TXT, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": TXT2, "ytick.color": TXT2, "legend.frameon": False,
    "lines.linewidth": 1.8, "lines.markersize": 6.5, "savefig.dpi": 160,
    "figure.facecolor": "white",
})
if ARTICLE:
    plt.rcParams.update({
        "font.size": 7.5, "axes.titlesize": 7.5, "axes.titleweight": "normal", "axes.labelsize": 7.5,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.3,
        "axes.linewidth": 0.6, "grid.linewidth": 0.4, "lines.linewidth": 1.1, "lines.markersize": 3.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
        "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "legend.handlelength": 1.8, "legend.labelspacing": 0.3, "legend.borderaxespad": 0.3,
        "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "savefig.dpi": 600,
    })


def tx(web, art=None):
    """Taille explicite (police, marqueur, trait) : valeur web, ou réduite pour l'article."""
    if not ARTICLE:
        return web
    return art if art is not None else round(0.75*web, 2)


def titre(ax, web, art=""):
    """Titre d'axe : celui du rapport web, ou sa version courte pour l'article (None : aucun)."""
    t = art if (ARTICLE and art != "") else web
    if t:
        ax.set_title(t)

# Référence publiée (Re = 1100, NACA 0015, H0 = c, pivot c/3, phi = 90 deg)
KD_ETA = 0.34          # rendement maximal, Kinsey & Dumas (2008) -- cité de seconde main
W = (5, 6)             # fenêtre des calculs partis du repos à 6 cycles (balayages, temps grossier)
WV = (7, 8)            # fenêtre de vérification des séries démarrées à 3T (prolongées à 8 cycles)

# noms des calculs
G, M, F = "V4_grossier_n1333", "V1_moyen_n2000", "V5_fin_n3000"
M1, M3 = "V2_moyen_n1000", "S_moyen_n3000"
G3, G667, G2667, GO3 = "S_grossier_n3000", "T_grossier_n667", "T_grossier_n2667", "N_grossier_n1333_o3"
R20, R80 = "D_grossier_R20", "D_grossier_R80"
GO3_667, GO3_2667 = "N_grossier_n667_o3", "N_grossier_n2667_o3"
MO3, FO3 = "N_moyen_n1000_o3", "N_fin_n3000_o3"     # contrôles à 3 boucles, repartis à 6T
FO3_KO = "X_fin_n1500_o3_instable"                   # premier essai sur le fin, divergé (Co max > 50)

SYN = {"fenetre": W, "fenetre_verif": WV}
_CACHE = {}


class FormateurFR(matplotlib.ticker.ScalarFormatter):
    def __call__(self, x, pos=None):
        return super().__call__(x, pos).replace(".", ",")


def fr(x, n=2):
    """Nombre au format français pour les figures : virgule décimale, vrai signe moins."""
    return f"{x:.{n}f}".replace(".", ",").replace("-", "−")


def sauver(fig, nom):
    for ax in fig.axes:
        for axe in (ax.xaxis, ax.yaxis):
            if isinstance(axe.get_major_formatter(), matplotlib.ticker.ScalarFormatter):
                axe.set_major_formatter(FormateurFR(useOffset=False))
    if ARTICLE:
        nom = os.path.splitext(nom)[0] + ".pdf"
    fig.savefig(os.path.join(FIG, nom))
    plt.close(fig)


# ---------------------------------------------------------------- données
def charge(nom):
    """Résultats cycle par cycle + série temporelle complète (None si absent)."""
    if nom in _CACHE:
        return _CACHE[nom]
    case = os.path.join(CALC, nom)
    r = None
    if os.path.isfile(os.path.join(case, "parametres.json")):
        try:
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = analyser(case, 2)
            if not r["cycles"]:
                raise ValueError("aucun cycle complet")
            s = dict(np.load(os.path.join(case, "serie.npz")))
            r["serie"] = s
            r["T"] = float(s["T"])
            p = json.load(open(os.path.join(case, "parametres.json")))
            r["complet"] = r["ncycles"] >= p["ncycles"]
            r["param"] = p
            completer_cycles(r)
        except Exception as e:                  # calcul pas encore exploitable
            print(f"  [{nom}] non exploitable : {e}")
            r = None
    _CACHE[nom] = r
    return r


def completer_cycles(r):
    """Ajoute à chaque cycle : pic de C_P, moyennes de demi-cycle, C_y moyen."""
    s, T = r["serie"], r["T"]
    t = s["t"]
    for c in r["cycles"]:
        k = c["k"]
        m = (t >= (k - 1)*T - 1e-9) & (t <= k*T + 1e-9)
        h1 = (t >= (k - 1)*T - 1e-9) & (t <= (k - 0.5)*T + 1e-9)
        h2 = (t >= (k - 0.5)*T - 1e-9) & (t <= k*T + 1e-9)
        moy = lambda a, mm: float(np.trapezoid(a[mm], t[mm])/(t[mm][-1] - t[mm][0]))
        c["CPmax"] = float(np.max(s["CP"][m]))
        c["CP_demi1"] = moy(s["CP"], h1)
        c["CP_demi2"] = moy(s["CP"], h2)
        c["Cy_moy"] = moy(s["Cy"], m)
        c["Cy_ampl"] = float(np.max(np.abs(s["Cy"][m])))


CLES = ("CP", "CPy", "CPth", "Cx", "Cy_max", "CPmax")


def fenetre(r, k0=W[0], k1=W[1]):
    """Moyennes sur les cycles k0..k1 (inclus) ; None si incomplet."""
    if r is None:
        return None
    cs = [c for c in r["cycles"] if k0 <= c["k"] <= k1]
    if len(cs) < (k1 - k0 + 1):
        return None
    out = {k: float(np.mean([c[k] for c in cs])) for k in CLES}
    out["eta"] = out["CP"]/r["d_sur_c"]
    return out


TAU = {}   # facteur de queue par fenêtre, calibré sur les calculs longs (voir calibrer_queue)


def calibrer_queue():
    """Modèle de queue : limite ≈ W + τ·d, où W est la moyenne de la fenêtre (k0, k1) et
    d = C̄P(k1) − C̄P(k0) la dérive sur la fenêtre. τ est mesuré sur les trois calculs longs
    (R = 20, 40, 80 c), dont la limite périodique est connue (plateau). On retient la valeur
    de R = 40 c, le domaine de tous les autres calculs."""
    out = {}
    for win in (W, WV):
        pts = []
        for nom, R in ((R20, 20), (G, 40), (R80, 80)):
            r = charge(nom)
            if r is None or r["cycles"][-1]["k"] < 12:
                continue
            L, meth = limite(r)
            cs = {c["k"]: c for c in r["cycles"]}
            w = 0.5*(cs[win[0]]["CP"] + cs[win[1]]["CP"])
            d = cs[win[1]]["CP"] - cs[win[0]]["CP"]
            pts.append(dict(cas=nom, R=R, fenetre=w, derive=d, limite=L, tau=(w - L)/(-d)))
        if not pts:
            continue
        t40 = next((p["tau"] for p in pts if p["R"] == 40), float(np.mean([p["tau"] for p in pts])))
        TAU[win] = t40
        out[f"{win[0]}-{win[1]}"] = dict(points=pts, tau=t40, tau_min=min(p["tau"] for p in pts),
                                        tau_max=max(p["tau"] for p in pts))
    SYN["queue"] = out
    return out


def periodique(r, win):
    """Limite périodique estimée par le modèle de queue, pour toutes les grandeurs de CLES.
    None si la fenêtre n'est pas complète."""
    w = fenetre(r, *win)
    if w is None:
        return None
    cs = {c["k"]: c for c in r["cycles"]}
    tau = TAU.get(win, 2.0)
    derive = cs[win[1]]["CP"] - cs[win[0]]["CP"]
    if derive > 0:
        # dérive inversée : la moyenne remonte. Le modèle est calibré sur une queue qui décroît ;
        # on ne l'extrapole pas (L = W), l'incertitude est traitée dans le bilan.
        out = {k: w[k] for k in CLES}
    else:
        out = {k: w[k] + tau*(cs[win[1]][k] - cs[win[0]][k]) for k in CLES}
    out["derive"] = derive
    out["queue_inversee"] = derive > 0
    out["eta"] = out["CP"]/r["d_sur_c"]
    out["brut"] = w["CP"]
    out["correction_queue"] = out["CP"] - w["CP"]
    return out


def limite(r, cle="CP", tol=2e-4):
    """Limite périodique des moyennes de cycle : plateau (3 derniers cycles dans
    une bande relative tol), sinon extrapolation d'Aitken, sinon dernier cycle."""
    v = [c[cle] for c in r["cycles"]]
    if len(v) >= 3 and np.ptp(v[-3:]) <= tol*abs(v[-1]):
        return float(np.mean(v[-3:])), "plateau"
    a = aitken(v)
    if not math.isnan(a):
        return a, "Aitken"
    return float(v[-1]), "dernier cycle"


def phase(r, k, cles=("CP", "CPy", "CPth", "Cy", "Cm", "Cx", "alpha"), n=600):
    """Grandeurs du cycle k ré-échantillonnées sur une grille de phase commune."""
    s, T = r["serie"], r["T"]
    t = s["t"]
    m = (t >= (k - 1)*T - 1e-9) & (t <= k*T + 1e-9)
    ph = (t[m] - (k - 1)*T)/T
    g = np.linspace(0, 1, n, endpoint=False)
    return g, {c: np.interp(g, ph, s[c][m]) for c in cles}


# ---------------------------------------------------------------- figures de contexte
def fig_maillages():
    noms = [("s1.5000_R40", "Grossier : 200 × 92"), ("s1.0000_R40", "Moyen : 300 × 138"),
            ("s0.6667_R40", "Fin : 450 × 207")]
    from matplotlib.collections import LineCollection
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 3.7) if ARTICLE else (13, 6.6))
    tab = []
    for col, (tag, titre) in enumerate(noms):
        f = os.path.join(CALC, "_maillages", tag, "constant", "ogrid.npz")
        if not os.path.isfile(f):
            continue
        g = np.load(f)
        X, Y, d = g["X"], g["Y"], g["d"]
        dd = np.diff(d)
        ds = np.hypot(np.diff(np.append(X[0], X[0, 0])), np.diff(np.append(Y[0], Y[0, 0])))
        tab.append(dict(niveau=titre.split(" :")[0], Ntheta=int(X.shape[1]), Nr=int(X.shape[0] - 1),
                        cellules=int(X.shape[1]*(X.shape[0] - 1)), h1=float(dd[0]),
                        raison_paroi=float(dd[1]/dd[0]), raison_max=float(np.max(dd[1:]/dd[:-1])),
                        ds_BA=float(ds[np.argmin(X[0])]), ds_BF=float(ds[0]),
                        n_couche_BA=int(np.sum(d[1:] <= 0.034)), n_couche_BF=int(np.sum(d[1:] <= 0.15))))
        segs = [np.column_stack([np.append(X[j], X[j, 0]), np.append(Y[j], Y[j, 0])]) for j in range(X.shape[0])]
        segs += [np.column_stack([X[:, i], Y[:, i]]) for i in range(X.shape[1])]
        for row, (xl, yl) in enumerate((((-0.42, 0.8), (-0.33, 0.33)), ((-0.36, -0.24), (-0.05, 0.05)))):
            ax = axs[row, col]
            ax.add_collection(LineCollection(segs, colors="#1f3b5c", linewidths=tx(0.3, 0.12),
                                             rasterized=ARTICLE))
            ax.fill(X[0], Y[0], color=C[1], zorder=3)
            ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.grid(False)
            ax.tick_params(labelsize=tx(8, 6))
            if ARTICLE and row == 1:
                ax.set_xticks([-0.35, -0.30, -0.25])
            if row == 0:
                ax.set_title(titre)
    axs[0, 0].set_ylabel("profil entier : $y/c$"); axs[1, 0].set_ylabel("bord d'attaque : $y/c$")
    fig.tight_layout()
    sauver(fig, "maillages_famille.png")
    SYN["maillages"] = tab


def fig_cinematique():
    f, H0, th0 = 0.14, 1.0, math.radians(76.33)
    w = 2*math.pi*f
    T = 1/f
    t = np.linspace(0, T, 400)
    h = H0*np.cos(w*t)
    th = th0*np.sin(w*t)
    hd = -H0*w*np.sin(w*t)
    alpha = np.degrees(np.arctan(-hd) - th)
    g = np.load(os.path.join(CALC, "_maillages", "s1.0000_R40", "constant", "ogrid.npz"))
    xs, ys = g["X"][0], g["Y"][0]
    fig = plt.figure(figsize=(7.0, 4.3) if ARTICLE else (12, 7.6))
    ax0 = fig.add_axes([0.08, 0.53, 0.9, 0.45] if ARTICLE else [0.06, 0.52, 0.9, 0.42])
    for k, ph in enumerate(np.linspace(0, 1, 13)):
        tt = ph*T
        hh = H0*math.cos(w*tt)
        a = th0*math.sin(w*tt)
        xp = xs*math.cos(a) - ys*math.sin(a)
        yp = xs*math.sin(a) + ys*math.cos(a) + hh
        x0 = -ph*T
        ax0.fill(x0 + xp, yp, color=C[0] if ph < 0.5 else C[1], alpha=0.85, zorder=3)
        if k % 3 == 0:
            ax0.annotate(f"t/T = {ph:.2f}".replace(".", ","), (x0, 1.62), ha="center",
                         fontsize=tx(8.5, 6.3), color=TXT2)
            ax0.plot([x0, x0], [1.45, 1.52], color=TXT2, lw=0.8)
    tt = np.linspace(0, T, 300)
    ax0.plot(-tt, H0*np.cos(w*tt), color=TXT2, lw=1, zorder=1)
    ax0.set_aspect("equal"); ax0.set_xlim(-T - 0.8, 0.9); ax0.set_ylim(-1.95, 1.85)
    ax0.set_xlabel(r"$x/c$ dans le repère du fluide au repos (un cycle : $U_\infty T$ = 7,14 $c$)")
    ax0.set_ylabel("$y/c$")
    titre(ax0, "Un cycle de la cinématique de référence (f* = 0,14, θ0 = 76,33°, H0 = c) "
               ": bleu en descente, orange en montée", None)
    ax0.annotate("", xy=(0.75, -1.5), xytext=(-0.25, -1.5),
                 arrowprops=dict(arrowstyle="->", color=TXT2))
    ax0.text(0.25, -1.8, "écoulement relatif U∞", ha="center", color=TXT2, fontsize=tx(9, 6.3))
    ax1 = fig.add_axes([0.08, 0.09, 0.39, 0.27] if ARTICLE else [0.06, 0.08, 0.40, 0.33])
    ax1.plot(t/T, h, color=C[0])
    ax1.set_xlabel("$t/T$"); ax1.set_ylabel("$h/c$")
    titre(ax1, "Pilonnement h(t) = H0 sin(ωt + 90°)", r"Pilonnement $h(t) = H_0 \sin(\omega t + 90°)$")
    ax2 = fig.add_axes([0.59, 0.09, 0.39, 0.27] if ARTICLE else [0.56, 0.08, 0.40, 0.33])
    ax2.plot(t/T, np.degrees(th), color=C[1], label=r"tangage $\theta(t)$")
    ax2.plot(t/T, alpha, color=C[2], label=r"incidence effective $\alpha(t)$")
    ax2.axhline(0, color="#999", lw=0.8)
    ax2.set_xlabel("$t/T$"); ax2.set_ylabel("angle (°)"); ax2.legend(loc="lower left", fontsize=tx(9, 6.3))
    titre(ax2, "Angles : α = arctan(−ḣ/U∞) − θ", r"Angles : $\alpha = \arctan(-\dot h/U_\infty) - \theta$")
    sauver(fig, "cinematique.png")
    SYN["alpha_max_ref"] = float(np.max(np.abs(alpha)))


# ---------------------------------------------------------------- 1. convergence itérative
def iteratif():
    out = {}
    for nom in (G, R20, R80, M, F, M3, G3, M1, GO3, GO3_667, GO3_2667):
        r = charge(nom)
        if r is None:
            continue
        cs = r["cycles"]
        if cs[-1]["k"] >= 12:
            lim, meth = limite(r)
        else:
            pq = periodique(r, WV) or periodique(r, W)
            lim, meth = (pq["CP"], "modèle de queue") if pq else limite(r)
        win = fenetre(r)
        wv = fenetre(r, *WV)
        out[nom] = dict(cycles=[dict(k=c["k"], CP=c["CP"]) for c in cs], limite=lim, methode=meth,
                        fenetre=win["CP"] if win else None,
                        fenetre_verif=wv["CP"] if wv else None,
                        biais_fenetre=(win["CP"] - lim)/lim if win else None,
                        biais_fenetre_verif=(wv["CP"] - lim)/lim if wv else None,
                        derive_derniere=(cs[-1]["CP"] - cs[-2]["CP"])/cs[-1]["CP"] if len(cs) > 1 else None)
    # test a posteriori de l'extrapolation d'Aitken sur le calcul long
    r = charge(G)
    if r is not None and len(r["cycles"]) >= 12:
        v = [c["CP"] for c in r["cycles"]]
        vrai = out[G]["limite"]
        out["test_aitken"] = [dict(cycles=f"{k - 2}-{k}", estimation=aitken(v[:k]),
                                   erreur_rel=(aitken(v[:k]) - vrai)/vrai) for k in range(5, 11)]
        k_conv = next((c["k"] for c in r["cycles"] if abs(c["CP"] - vrai)/vrai < 1e-3), None)
        out["cycle_convergence_0.1pc"] = k_conv
        # calibration pour la fenêtre de vérification : Aitken sur les cycles WV[0]-1..WV[1]
        # comparé à la vraie correction (limite - fenêtre) du grossier
        w = out[G]["fenetre_verif"]
        a = aitken(v[:WV[1]])
        out["calibration_aitken"] = dict(cycles=f"{WV[1] - 2}-{WV[1]}", correction_vraie=vrai - w,
                                         correction_aitken=a - w,
                                         erreur_sur_correction=abs(a - vrai)/abs(vrai - w))
    SYN["iteratif"] = out
    return out


def fig_convergence_cycles(it):
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6) if ARTICLE else (12.5, 4.6))
    series = ((G, "grossier, R = 40c (référence)", C[0], "o"),
              (R20, "grossier, R = 20c", C[4], "v"),
              (R80, "grossier, R = 80c", C[6], "^"),
              (M, "moyen, R = 40c (initialisé à 3T)", C[1], "s"),
              (F, "fin, R = 40c (initialisé à 3T)", C[2], "D"))
    for nom, lab, col, mk in series:
        if nom not in it:
            continue
        cs = it[nom]["cycles"]
        k = np.array([c["k"] for c in cs])
        cp = np.array([c["CP"] for c in cs])
        axs[0].plot(k, cp, marker=mk, color=col, label=lab, ms=tx(5, 3))
        if len(cp) > 1:
            axs[1].semilogy(k[1:], np.abs(np.diff(cp))/np.abs(cp[1:]), marker=mk, color=col, label=lab,
                            ms=tx(5, 3))
    if G in it:
        axs[0].axhline(it[G]["limite"], color=C[0], lw=0.8, ls="--")
        axs[0].text(16.8, it[G]["limite"] - 0.004, f"limite R = 40c : {fr(it[G]['limite'], 4)}",
                    color=TXT2, fontsize=tx(8.5), ha="right", va="top")
    axs[0].axvspan(WV[0] - 0.5, WV[1] + 0.5, color="#f2f2f2", zorder=0)
    axs[0].text(7.5, 0.905, "fenêtre\n7–8", ha="center", fontsize=tx(8.5), color=TXT2)
    axs[0].set_ylim(0.835, 0.915)
    axs[0].set_xlabel("cycle $k$"); axs[0].set_ylabel(r"$\overline{C}_P$ moyen sur le cycle $k$")
    titre(axs[0], "Tendance : puissance moyenne cycle par cycle", "(a) Puissance moyenne par cycle")
    if not ARTICLE:
        axs[0].legend(fontsize=8.3, loc="upper right")
    axs[1].axhline(1e-3, color=TXT2, lw=tx(0.9, 0.7))
    axs[1].text(16.8, 1.15e-3, "0,1 %", color=TXT2, fontsize=tx(9), ha="right")
    axs[1].set_xlabel("cycle $k$")
    axs[1].set_ylabel(r"$|\overline{C}_{P,k} - \overline{C}_{P,k-1}|\,/\,\overline{C}_{P,k}$")
    titre(axs[1], "Dérive relative d'un cycle au suivant", "(b) Dérive relative d'un cycle au suivant")
    for ax in axs:
        ax.set_xlim(0.5, 17)
    if ARTICLE:
        hs, ls = axs[0].get_legend_handles_labels()
        fig.legend(hs, ls, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0))
        fig.tight_layout(rect=(0, 0.13, 1, 1))
    else:
        fig.tight_layout()
    sauver(fig, "convergence_cycles.png")


# ---------------------------------------------------------------- 2. symétrie de demi-période
def symetrie():
    """Profil symétrique + cinématique antisymétrique sur T/2 : C_P(t+T/2) = C_P(t),
    C_y(t+T/2) = -C_y(t). Écart = mémoire du démarrage ou défaut numérique."""
    out = []
    for nom, lab in ((G, "grossier"), (M, "moyen"), (F, "fin")):
        r = charge(nom)
        if r is None:
            continue
        for c in r["cycles"]:
            if c["k"] in (2, 4, 6, 8, 12, 16) or c["k"] == r["cycles"][-1]["k"]:
                out.append(dict(niveau=lab, cas=nom, k=c["k"],
                                ecart_demi=(c["CP_demi1"] - c["CP_demi2"])/c["CP"],
                                Cy_moy_rel=c["Cy_moy"]/c["Cy_ampl"]))
    # dédoublonnage
    vu, res = set(), []
    for o in out:
        if (o["cas"], o["k"]) not in vu:
            vu.add((o["cas"], o["k"]))
            res.append(o)
    SYN["symetrie"] = res


# ---------------------------------------------------------------- 3. espace, temps, domaine
def etude_espace():
    """Série spatiale à Δt fixe (T/3000) et série combinée (Δt ∝ h)."""
    out = {}
    for tag, noms in (("dt_fixe", (F, M3, G3)), ("combinee", (F, M, G))):
        v = [periodique(charge(n), WV) for n in noms]
        if not all(v):
            continue
        out[tag] = dict(niveaux=dict(fin=v[0], moyen=v[1], grossier=v[2]),
                        gci={k: gci(v[0][k], v[1][k], v[2][k]) for k in CLES + ("eta",)})
    SYN["espace"] = out
    return out


def etude_temps():
    """Séries temporelles à maillage fixe (r = 2)."""
    out = {}
    for tag, noms, ns, win in (("moyen", (M3, M, M1), (3000, 2000, 1000), WV),
                               ("grossier", (G2667, G, G667), (2667, 1333, 667), W),
                               ("grossier_o3", (GO3_2667, GO3, GO3_667), (2667, 1333, 667), W)):
        v = [periodique(charge(n), win) for n in noms]
        if not all(v):
            continue
        r21, r32 = ns[0]/ns[1], ns[1]/ns[2]
        out[tag] = dict(n=ns, noms=noms, niveaux=v, fenetre=win,
                        gci={k: gci(v[0][k], v[1][k], v[2][k], r21=r21, r32=r32, p_formel=2.0)
                             for k in ("CP", "CPy", "CPth", "Cx", "eta")})
    # points supplémentaires
    extra = {}
    for nom, win in ((G3, WV), (GO3, W)):
        v = periodique(charge(nom), win)
        if v:
            extra[nom] = v
    out["extra"] = extra
    # diagnostic PIMPLE : même histoire jusqu'à 3T, même pas de temps, 1 ou 3 boucles externes
    # référence en temps : série à 3 boucles PIMPLE (667/1333/2667), presque insensible à Δt
    rG = charge(G)
    LG = limite(rG)[0] if rG else float("nan")
    cG = {c["k"]: c["CP"] for c in rG["cycles"]} if rG else {}

    def meilleure(nom):
        """Limite estimée sur la fenêtre la plus tardive disponible (7-8, sinon 5-6). Contrôles :
        la même estimation sur la fenêtre 5-6, et la « méthode des écarts » : limite du calcul
        long à 1 boucle + écart au dernier cycle commun (les deux calculs partagent l'histoire
        jusqu'à 3T, la queue de démarrage s'annule en grande partie dans l'écart)."""
        r = charge(nom)
        v = periodique(r, WV) or periodique(r, W)
        if v:
            v["fenetre"] = "7-8" if periodique(r, WV) else "5-6"
            v56 = periodique(r, W)
            v["CP_56"] = v56["CP"] if v56 else float("nan")
            kx = r["cycles"][-1]["k"]
            if nom != G and kx in cG:
                v["CP_ecarts"] = LG + r["cycles"][-1]["CP"] - cG[kx]
                v["k_ecarts"] = kx
        return v
    o3 = [(n, meilleure(nom)) for n, nom in ((667, GO3_667), (1333, GO3), (2667, GO3_2667))]
    o3 = [(n, v) for n, v in o3 if v]
    if any(v["fenetre"] == "7-8" for _, v in o3):     # ne pas mêler les fenêtres 5-6 et 7-8
        o3 = [(n, v) for n, v in o3 if v["fenetre"] == "7-8"]
    vo1 = meilleure(G)
    if vo1 and o3:
        ref = float(np.mean([v["CP"] for _, v in o3]))   # série presque plate : moyenne des niveaux
        etendue = max(v["CP"] for _, v in o3) - min(v["CP"] for _, v in o3)
        pm = dict(o3={str(n): v for n, v in o3}, ref=ref, etendue_o3=etendue, n_ref=o3[-1][0])
        # erreurs de la série à 1 boucle par rapport à cette référence
        o1 = []
        for n, nom in ((667, G667), (1333, G), (2667, G2667), (3000, G3)):
            v = meilleure(nom)
            if v:
                o1.append(dict(n=n, CP=v["CP"], CPy=v["CPy"], CPth=v["CPth"], erreur=v["CP"] - ref,
                               fenetre=v["fenetre"], CP_ecarts=v.get("CP_ecarts", float("nan"))))
        pm["o1"] = o1
        # ordre local entre niveaux successifs à 1 boucle
        pm["p_local"] = [dict(entre=f"{a['n']}-{b['n']}",
                              p=math.log(a["erreur"]/b["erreur"])/math.log(b["n"]/a["n"]))
                         for a, b in zip(o1, o1[1:]) if a["erreur"]*b["erreur"] > 0]
        if "grossier" in out:
            pm["richardson_o1"] = out["grossier"]["gci"]["CP"]["phi_ext"]
            pm["p_o1"] = out["grossier"]["gci"]["CP"]["p"]
        out["pimple"] = pm
    # coût par pas (temps CPU) des calculs grossiers à 1 et 3 boucles
    out["cout"] = {n: cout_cpu(n) for n in (G, GO3, G3, G2667, GO3_667, GO3_2667)}
    SYN["temps"] = out
    return out


def controle_o3():
    """Erreur de la boucle unique mesurée directement : un calcul à 3 boucles repart du même
    état que le calcul de production, et l'on compare les cycles qui suivent. Le transitoire de
    bascule (1 -> 3 boucles) est calibré sur le grossier, où la bascule a eu lieu à 3T et où les
    deux calculs ont été poussés à 8 cycles : on y compare l'écart au 2e cycle après la bascule
    à l'écart entre limites périodiques."""
    out = {}
    nan = float("nan")
    r1, r3 = charge(G), charge(GO3)
    if r1 and r3:
        c1 = {c["k"]: c for c in r1["cycles"]}
        c3 = {c["k"]: c for c in r3["cycles"]}
        ecarts = {k: c3[k]["CP"] - c1[k]["CP"] for k in sorted(c3) if k in c1 and k > 3}
        L1 = limite(r1)[0]
        v3 = periodique(r3, WV) or periodique(r3, W)
        dL = v3["CP"] - L1
        out["grossier"] = dict(ecarts={str(k): v for k, v in ecarts.items()}, ecart_limites=dL,
                               residu_2_cycles=(ecarts.get(5, nan) - dL)/dL,
                               residu_1_cycle=(ecarts.get(4, nan) - dL)/dL,
                               dispersion=max((abs(v - dL)/abs(dL) for k, v in ecarts.items() if k >= 5),
                                              default=nan))
    for tag, n1, n3 in (("moyen", M, MO3), ("fin", F, FO3)):
        r1, r3 = charge(n1), charge(n3)
        if not (r1 and r3):
            continue
        c1 = {c["k"]: c for c in r1["cycles"]}
        c3 = {c["k"]: c for c in r3["cycles"]}
        if 8 not in c3 or 8 not in c1:
            continue
        out[tag] = dict(ecart8={k: c3[8][k] - c1[8][k] for k in CLES},
                        ecart7={k: c3[7][k] - c1[7][k] for k in CLES},
                        CP8_o1=c1[8]["CP"], CP8_o3=c3[8]["CP"])
        res = out.get("grossier", {}).get("residu_2_cycles", 0.0)
        out[tag]["ecart_asymptotique"] = out[tag]["ecart8"]["CP"]/(1 + res)
    SYN["controle_o3"] = out
    return out


def espace_dt0(es, tm):
    """Série spatiale à Δt -> 0 : chaque maillage est ramené à sa limite en temps grâce aux
    calculs à 3 boucles. Grossier : moyenne des calculs à 3 boucles (667/1333/2667 pas).
    Moyen et fin : limite périodique à 1 boucle + écart mesuré au cycle 8 avec le calcul à
    3 boucles reparti de 6T, corrigé du transitoire de bascule calibré sur le grossier."""
    co = SYN.get("controle_o3", {})
    pm = tm.get("pimple", {})
    if not ("moyen" in co and "fin" in co and pm):
        return None
    res = co.get("grossier", {}).get("residu_2_cycles", 0.0)
    cles = CLES
    niv = {"grossier": {k: float(np.mean([v[k] for v in pm["o3"].values()])) for k in cles}}
    for tag, nom in (("moyen", M), ("fin", F)):
        base = periodique(charge(nom), WV)
        e8 = co[tag]["ecart8"]
        niv[tag] = {k: base[k] + e8[k]/(1 + res) for k in cles}
    d = charge(F)["d_sur_c"]
    for v in niv.values():
        v["eta"] = v["CP"]/d
    es["dt0"] = dict(niveaux=niv, gci={k: gci(niv["fin"][k], niv["moyen"][k], niv["grossier"][k])
                                       for k in cles + ("eta",)})
    SYN["espace"] = es
    return es["dt0"]


def co_max(nom):
    """Nombre de Courant max et moyen sur le dernier cycle calculé (journal du solveur)."""
    import re
    case = os.path.join(CALC, nom)
    logs = sorted(glob.glob(os.path.join(case, "log.foamRun*")), key=lambda x: (len(x), x))
    p = json.load(open(os.path.join(case, "parametres.json")))
    co = []
    for lf in logs[::-1]:
        co = re.findall(r"^Courant Number mean: ([0-9.eE+-]+) max: ([0-9.eE+-]+)",
                        open(lf, errors="ignore").read(), flags=re.M) + co
        if len(co) >= p["nsteps"]:
            break
    co = co[-p["nsteps"]:]
    if not co:
        return None
    return dict(max=max(float(m) for _, m in co), moyen=float(np.mean([float(a) for a, _ in co])))


def cout_cpu(nom):
    """Temps CPU total (s) et nombre de pas d'un calcul, lus dans ses journaux."""
    import re
    case = os.path.join(CALC, nom)
    tot, pas = 0.0, 0
    for lf in sorted(glob.glob(os.path.join(case, "log.foamRun*"))):
        txt = open(lf, errors="ignore").read()
        nprocs = re.search(r"nProcs\s*:\s*(\d+)", txt)
        ex = re.findall(r"ExecutionTime = ([0-9.eE+-]+) s", txt)
        if ex:
            tot += float(ex[-1])*(int(nprocs.group(1)) if nprocs else 1)
        pas += len(re.findall(r"^Time = ", txt, flags=re.M))
    return dict(cpu_s=tot, pas=pas, s_par_pas=tot/pas if pas else float("nan"))


def modele_temps(tm, n, cle="CP"):
    """Erreur temporelle prédite à n pas/cycle par le modèle phi = phi0 + A dt^p
    ajusté sur la série à r = 2 (dt en unités de T)."""
    g = tm["gci"][cle]
    if math.isnan(g.get("p", float("nan"))):
        return None
    p = g["p"]
    phi1, phi0 = g["phi1"], g["phi_ext"]
    dt1 = 1.0/tm["n"][0]
    A = (phi1 - phi0)/dt1**g["p_retenu"]
    return dict(p=p, phi0=phi0, A=A, erreur=A*(1.0/n)**g["p_retenu"])


def etude_domaine():
    out = {}
    pts = []
    for nom, R in ((R20, 20.0), (G, 40.0), (R80, 80.0)):
        r = charge(nom)
        if r is None:
            continue
        lim, meth = limite(r)
        limx, _ = limite(r, "Cx")
        win = fenetre(r)
        pts.append(dict(cas=nom, R=R, CP_lim=lim, methode=meth, Cx_lim=limx, ncycles=r["ncycles"],
                        CP_fenetre=win["CP"] if win else None))
    out["points"] = pts
    if len(pts) == 3:
        out["gci"] = gci(pts[2]["CP_lim"], pts[1]["CP_lim"], pts[0]["CP_lim"], r21=2.0, r32=2.0,
                         p_formel=1.0)
        out["gci_Cx"] = gci(pts[2]["Cx_lim"], pts[1]["Cx_lim"], pts[0]["Cx_lim"], r21=2.0, r32=2.0,
                            p_formel=1.0)
    SYN["domaine"] = out
    return out


def fig_espace_temps(es, tm):
    if ARTICLE:      # deux figures : maillage (a, c) en pleine largeur, pas de temps (b) sur une colonne
        fig, (axa, axc) = plt.subplots(1, 2, figsize=(7.0, 2.55))
        fig_t, axb = plt.subplots(figsize=(3.4, 2.75))
    else:
        fig, (axa, axb, axc) = plt.subplots(1, 3, figsize=(14, 4.4))
        fig_t = None
    # (a) espace, Δt fixe
    ax = axa
    h = np.array([1.0, 1.5, 2.25])
    for tag, lab, col, mk, ls in (("dt0", "Δt → 0 (contrôles à 3 boucles)", C[7], "P", "-"),
                                  ("dt_fixe", "Δt fixe = T/3000, 1 boucle", C[0], "o", "--"),
                                  ("combinee", "Δt ∝ h (Courant constant), 1 boucle", C[1], "s", "--")):
        if tag not in es:
            continue
        nv = es[tag]["niveaux"]
        ax.plot(h, [nv["fin"]["CP"], nv["moyen"]["CP"], nv["grossier"]["CP"]], marker=mk, color=col,
                ls=ls, label=lab, ms=tx(8, 5) if mk == "P" else None,
                lw=tx(1.8, 1.3) if tag == "dt0" else tx(1.2, 0.9))
    ref = "dt0" if "dt0" in es else "dt_fixe"
    if ref in es:
        g = es[ref]["gci"]["CP"]
        col = C[7] if ref == "dt0" else C[0]
        if g["type"] == "monotone" and not math.isnan(g.get("phi_ext", float("nan"))):
            ax.errorbar([0], [g["phi_ext"]], yerr=[g["GCI21"]*abs(g["phi1"])], fmt="*", color=col,
                        ms=tx(11, 7), capsize=tx(4, 2.5), label=f"Richardson (p = {fr(g['p'])}) et GCI")
        else:
            ax.errorbar([0], [g["phi1"]], yerr=[g["GCI21"]*abs(g["phi1"])], fmt="none", ecolor=col,
                        capsize=tx(4, 2.5), label=f"GCI du fin (convergence {g['type']})")
    ax.set_xlabel(r"taille de maille relative $h/h_\mathrm{fin}$")
    ax.set_ylabel(r"$\overline{C}_P$, limite périodique")
    ax.set_title("(a) Convergence en maillage"); ax.set_xlim(-0.15, 2.45)
    ax.legend(fontsize=tx(8.5, 6))
    # (b) temps : 1 boucle contre 3 boucles PIMPLE
    ax = axb
    pm = tm.get("pimple", {})
    if pm:
        ax.axhspan(pm["ref"] - 0.5*pm["etendue_o3"] - 1e-4, pm["ref"] + 0.5*pm["etendue_o3"] + 1e-4,
                   color=C[7], alpha=0.10, zorder=0)
        o3 = sorted((int(n), v) for n, v in pm["o3"].items())
        ax.plot([1000/n for n, _ in o3], [v["CP"] for _, v in o3], marker="P", ms=tx(9, 5.5), color=C[7],
                label="grossier, 3 boucles" if ARTICLE else "grossier, 3 boucles PIMPLE")
        o1 = [o for o in pm["o1"] if o["n"] != 3000]
        ax.plot([1000/o["n"] for o in o1], [o["CP"] for o in o1], marker="o", color=C[0],
                label="grossier, 1 boucle")
        o13 = next((o for o in pm["o1"] if o["n"] == 3000), None)
        if o13:
            ax.plot([1000/3000], [o13["CP"]], marker="o", mfc="white", color=C[0], ls="none",
                    label="idem, autre historique" if ARTICLE else "grossier, 1 boucle, n = 3000 (autre histoire)")
        if "grossier" in tm:
            g = tm["grossier"]["gci"]["CP"]
            ns = np.array(tm["grossier"]["n"], dtype=float)
            A = (g["phi1"] - g["phi_ext"])/(1.0/ns[0])**g["p_retenu"]
            xx = np.linspace(0, 1000/ns.min(), 60)
            ax.plot(xx, g["phi_ext"] + A*(xx/1000)**g["p_retenu"], color=C[0], lw=tx(0.9, 0.8), ls=":")
            ax.plot([0], [g["phi_ext"]], marker="*", ms=tx(12, 7), color=C[0], ls="none",
                    label=(f"extrapolation (p = {fr(g['p'], 2)})" if ARTICLE
                           else f"extrapolation de la série à 1 boucle (p = {fr(g['p'], 2)})"))
    if "moyen" in tm:
        ns = np.array(tm["moyen"]["n"], dtype=float)
        ax.plot(1000/ns, [v["CP"] for v in tm["moyen"]["niveaux"]], marker="s", color=C[1],
                label="moyen, 1 boucle")
    ax.set_xlabel(r"pas de temps $10^3\,\Delta t/T$"); ax.set_ylabel(r"$\overline{C}_P$, limite périodique")
    titre(ax, "(b) Pas de temps : 1 boucle PIMPLE contre 3", None); ax.set_xlim(-0.05, 1.6)
    if ARTICLE:
        hs, ls = ax.get_legend_handles_labels()
        # deux colonnes remplies l'une après l'autre : la série à 1 boucle et son « idem » se suivent
        fig_t.legend(hs, ls, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0),
                     columnspacing=1.2, handletextpad=0.5)
    else:
        ax.legend(fontsize=7.8, loc="lower left")
    # (c) composantes (série de référence)
    ax = axc
    if ref in es:
        nv = es[ref]["niveaux"]
        y = [nv["fin"]["CPy"], nv["moyen"]["CPy"], nv["grossier"]["CPy"]]
        th = [nv["fin"]["CPth"], nv["moyen"]["CPth"], nv["grossier"]["CPth"]]
        y0, th0 = y[0], th[0]
        ax.plot(h, np.array(y) - y0, marker="o", color=C[6],
                label=r"pilonnement $\overline{C}_{Py} - \overline{C}_{Py,\mathrm{fin}}$")
        ax.plot(h, np.array(th) - th0, marker="s", color=C[3],
                label=r"tangage $\overline{C}_{P\theta} - \overline{C}_{P\theta,\mathrm{fin}}$")
        ax.plot(h, np.array(y) + np.array(th) - y0 - th0, marker="D", color=TXT, lw=tx(1.2, 0.9),
                label=r"total $\overline{C}_P - \overline{C}_{P,\mathrm{fin}}$")
        ax.axhline(0, color="#999", lw=0.8)
    ax.set_xlabel(r"taille de maille relative $h/h_\mathrm{fin}$"); ax.set_ylabel("écart au maillage fin")
    ax.set_title(("(b)" if ARTICLE else "(c)") + " Composantes, " + ("Δt → 0" if ref == "dt0" else "Δt fixe"))
    ax.legend(fontsize=tx(8.5, 6))
    fig.tight_layout()
    if fig_t is None:
        sauver(fig, "convergence_espace_temps.png")
    else:
        sauver(fig, "convergence_maillage.png")
        fig_t.tight_layout(rect=(0, 0.17, 1, 1))
        sauver(fig_t, "convergence_pas_de_temps.png")


def fig_domaine(dm):
    pts = dm.get("points", [])
    if len(pts) < 2:
        return
    fig, ax = plt.subplots(figsize=(3.4, 2.4) if ARTICLE else (6.6, 4.3))
    x = np.array([1/p["R"] for p in pts])
    y = np.array([p["CP_lim"] for p in pts])
    ax.plot(x, y, marker="o", color=C[0], label="limite périodique (grossier)")
    yw = [p["CP_fenetre"] for p in pts]
    ax.plot(x, yw, marker="o", mfc="white", color=C[0], ls="--", lw=tx(1, 0.8), label="moyenne des cycles 5–6")
    if "gci" in dm and not math.isnan(dm["gci"].get("phi_ext", float("nan"))):
        g = dm["gci"]
        ax.plot([0, x.min()], [g["phi_ext"], y[np.argmin(x)]], color=C[0], lw=tx(0.9, 0.8), ls=":")
        ax.plot([0], [g["phi_ext"]], marker="*", ms=tx(12, 7), color=C[0], ls="none",
                label=f"extrapolé R → ∞ (p = {fr(g['p'])})")
    for p in pts:
        ax.annotate(f"R = {p['R']:.0f}c", (1/p["R"], p["CP_lim"]), textcoords="offset points",
                    xytext=(4, -9) if ARTICLE else (6, -12), fontsize=tx(8.5), color=TXT2)
    ax.set_xlabel("$c/R$"); ax.set_ylabel(r"$\overline{C}_P$")
    titre(ax, "Influence de la frontière extérieure", None)
    ax.set_xlim(-0.003, 0.056)
    ax.legend(fontsize=tx(8.5, 6), loc="upper left")
    fig.tight_layout()
    sauver(fig, "domaine.png")


# ---------------------------------------------------------------- 4. carte de convergence en phase
def carte_phase():
    """Règle 9 : grandeur locale. Écarts entre maillages phase par phase (cycle 6,
    Δt fixe), indice de compensation = moyenne de |écart| / |écart moyen|."""
    kc = WV[1]
    ok = lambda rs: all(rs) and all(r["cycles"][-1]["k"] >= kc for r in rs)
    rs = [charge(n) for n in (FO3, MO3, GO3)]
    serie = "3 boucles, Δt → 0"
    if not ok(rs):
        rs = [charge(n) for n in (F, M3, G3)]
        serie = "Δt = T/3000"
    if not ok(rs):
        return None
    g, dF = phase(rs[0], kc)
    _, dM = phase(rs[1], kc)
    _, dG = phase(rs[2], kc)
    out = {}
    for c in ("CP", "CPy", "CPth"):
        e21 = dF[c] - dM[c]
        e32 = dM[c] - dG[c]
        out[c] = dict(moy21=float(np.mean(e21)), abs21=float(np.mean(np.abs(e21))),
                      moy32=float(np.mean(e32)), abs32=float(np.mean(np.abs(e32))),
                      compensation21=float(np.mean(np.abs(e21))/abs(np.mean(e21))),
                      compensation32=float(np.mean(np.abs(e32))/abs(np.mean(e32))))
    # ordre observé local là où la convergence est monotone et les écarts significatifs
    e21, e32 = dF["CP"] - dM["CP"], dM["CP"] - dG["CP"]
    mono = (e21*e32 > 0) & (np.abs(e32) > 0.02)
    out["fraction_monotone"] = float(np.mean(e21*e32 > 0))
    pl = np.log(np.abs(e32[mono]/e21[mono]))/math.log(1.5)
    out["p_local_mediane"] = float(np.median(pl)) if pl.size else float("nan")
    SYN["phase"] = out
    fig, axs = plt.subplots(2, 1, figsize=(3.4, 3.5) if ARTICLE else (11, 6.8), sharex=True)
    for d, lab in ((dG, "grossier"), (dM, "moyen"), (dF, "fin")):
        axs[0].plot(g, d["CP"], color=COUL[lab], label=lab, lw=tx(1.5, 0.9))
    axs[0].axhline(0, color="#999", lw=0.8)
    lo, hi = axs[0].get_ylim()
    axs[0].set_ylim(lo, hi + 0.22*(hi - lo))
    axs[0].set_ylabel(r"$C_P(t)$"); axs[0].legend(fontsize=tx(9, 6.3), loc="upper left", ncol=3)
    titre(axs[0], f"Puissance instantanée au cycle {kc} ({serie}) : trois maillages", None)
    out["serie"] = serie
    axs[1].plot(g, e32, color=C[0], label="moyen − grossier", lw=tx(1.4, 0.9))
    axs[1].plot(g, e21, color=C[2], label="fin − moyen", lw=tx(1.4, 0.9))
    axs[1].axhline(0, color="#999", lw=0.8)
    axs[1].set_xlabel("$t/T$"); axs[1].set_ylabel(r"écart de $C_P(t)$")
    titre(axs[1], f"Écarts phase par phase : moyenne de |écart| = {fr(out['CP']['abs21'], 3)} (fin − moyen), "
                  f"écart moyen = {fr(out['CP']['moy21'], 4)}", None)
    lo, hi = axs[1].get_ylim()
    axs[1].set_ylim(lo, hi + 0.3*(hi - lo))
    axs[1].legend(fontsize=tx(9, 6.3), loc="upper center", ncol=2)
    fig.tight_layout()
    sauver(fig, "convergence_phase.png")
    return out


# ---------------------------------------------------------------- 5. historiques (fin)
def fig_historiques():
    r, lab = charge(FO3), "maillage fin, 3 boucles PIMPLE"
    if r is None or r["cycles"][-1]["k"] < WV[1]:
        r, lab = charge(F), "maillage fin, 1 boucle PIMPLE"
    if r is None:
        return
    SYN["historiques_source"] = lab
    k = r["cycles"][-1]["k"]
    g, d = phase(r, k)
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 4.1) if ARTICLE else (12, 7.2), sharex=True)
    axs[0, 0].plot(g, d["CPy"], color=C[6], label=r"pilonnement $C_{Py} = C_y\,\dot h/U_\infty$")
    axs[0, 0].plot(g, d["CPth"], color=C[3], label=r"tangage $C_{P\theta} = C_m\,\dot\theta\,c/U_\infty$")
    axs[0, 0].plot(g, d["CP"], color=TXT, lw=tx(1.3, 1.0), label=r"total $C_P$")
    axs[1, 0].plot(g, d["Cy"], color=C[0])
    axs[1, 1].plot(g, d["Cm"], color=C[0])
    axs[0, 1].plot(g, d["Cx"], color=C[0])
    for ax in axs.ravel():
        ax.axhline(0, color="#999", lw=0.8)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    lo, hi = axs[0, 0].get_ylim()
    axs[0, 0].set_ylim(lo, hi + 0.45*(hi - lo))
    axs[0, 0].set_ylabel(r"$C_P(t)$")
    titre(axs[0, 0], "Puissance extraite et sa décomposition", "(a) Puissance extraite et sa décomposition")
    axs[0, 0].legend(fontsize=tx(8.5, 6), loc="upper center", ncol=2)
    axs[0, 1].set_ylabel(r"$C_x(t)$")
    titre(axs[0, 1], "Effort dans le sens de l'écoulement (traînée > 0)", "(b) Effort longitudinal (traînée > 0)")
    axs[1, 0].set_ylabel(r"$C_y(t)$"); titre(axs[1, 0], "Effort vertical", "(c) Effort vertical")
    axs[1, 1].set_ylabel(r"$C_m(t)$ au pivot")
    titre(axs[1, 1], "Moment de tangage au pivot", "(d) Moment de tangage au pivot")
    for ax in axs[1]:
        ax.set_xlabel("$t/T$" if ARTICLE else f"t/T ({lab}, cycle {k})")
    fig.tight_layout()
    sauver(fig, "historiques_reference.png")
    SYN["pic_CP_fin"] = float(np.max(d["CP"]))
    SYN["phase_pic_CP_fin"] = float(g[np.argmax(d["CP"])] % 0.5)
    SYN["pic_CPth_fin"] = float(np.max(d["CPth"]))
    SYN["phase_pic_CPth_fin"] = float(g[np.argmax(d["CPth"])] % 0.5)
    SYN["Cm_min_fin"] = float(np.min(d["Cm"]))


# ---------------------------------------------------------------- 6. balayages
def balayages():
    bth, bf = [], []
    for nom in sorted(glob.glob(os.path.join(CALC, "G_th*_f0.14"))) + [os.path.join(CALC, G)]:
        r = charge(os.path.basename(nom))
        v = fenetre(r)
        if v:
            v.update(theta0=r["theta0"], fstar=r["fstar"], chi=r["chi"], d=r["d_sur_c"], nom=r["cas"])
            bth.append(v)
    for nom in sorted(glob.glob(os.path.join(CALC, "G_th76.33_f*"))) + [os.path.join(CALC, G)]:
        r = charge(os.path.basename(nom))
        v = fenetre(r)
        if v:
            v.update(theta0=r["theta0"], fstar=r["fstar"], chi=r["chi"], d=r["d_sur_c"], nom=r["cas"],
                     nsteps=r["nsteps"])
            bf.append(v)
    for v in bth + bf:
        v["eta_prop"] = (-v["Cx"])/(-v["CP"]) if (v["Cx"] < 0 and v["CP"] < 0) else None
    SYN["balayage_theta0"] = sorted(bth, key=lambda v: v["theta0"])
    SYN["balayage_fstar"] = sorted(bf, key=lambda v: v["fstar"])
    return SYN["balayage_theta0"], SYN["balayage_fstar"]


def fig_balayages(bth, bf, corr):
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 4.9) if ARTICLE else (12.5, 8.2))
    kd = 0.62 if ARTICLE else 1.0       # décalages d'annotation (points) proportionnés à la figure
    chi1 = math.degrees(math.atan(2*math.pi*0.14))
    if bth:
        th = np.array([v["theta0"] for v in bth])
        cp = np.array([v["CP"] for v in bth])
        cx = np.array([v["Cx"] for v in bth])
        eta = np.array([v["eta"] for v in bth])
        # (a) puissance moyenne : changement de signe à chi ~ 1
        ax = axs[0, 0]
        ax.axvspan(-5, chi1, color="#f4f7fb", zorder=0)
        ax.plot(th, cp, marker="o", color=C[0])
        ax.axvline(chi1, color=TXT2, lw=tx(1, 0.7))
        ax.axhline(0, color="#999", lw=tx(0.8, 0.6))
        ax.text(chi1 + 1.5, -1.45, "χ = 1", color=TXT2, fontsize=tx(9))
        ax.text(2, 0.55, "propulsion (χ < 1) :\nle profil reçoit de la puissance", color=TXT2, fontsize=tx(8.8))
        ax.text(chi1 + 9, -0.75, "extraction (χ > 1) :\nle profil fournit de la puissance", color=TXT2,
                fontsize=tx(8.8))
        ax.set_xlim(-5, 95)
        ax.set_xlabel(r"amplitude de tangage $\theta_0$ (°), $f^*$ = 0,14")
        ax.set_ylabel(r"$\overline{C}_P$ (puissance reçue du fluide)")
        ax.set_title("(a) Du régime propulsif au régime d'extraction")
        # (b) traînée moyenne
        ax = axs[1, 0]
        ax.axvspan(-5, chi1, color="#f4f7fb", zorder=0)
        ax.plot(th, cx, marker="o", color=C[0])
        ax.axvline(chi1, color=TXT2, lw=tx(1, 0.7))
        ax.axhline(0, color="#999", lw=tx(0.8, 0.6))
        decal = {0: (-4, 48), 30: (-30, 62)}
        pos_art = {0: (-3, 2.25), 30: (-3, 1.25)}     # article : textes empilés dans la zone χ < 1
        for v in bth:
            if v.get("eta_prop"):
                th_ = int(round(v["theta0"]))
                dx, dy = decal.get(th_, (0, 40))
                ax.annotate(f"θ0 = {v['theta0']:.0f}° : poussée,\nrendement propulsif {fr(100*v['eta_prop'], 0)} %",
                            (v["theta0"], v["Cx"]), textcoords="data" if ARTICLE else "offset points",
                            xytext=pos_art.get(th_, (-3, 1.8)) if ARTICLE else (kd*dx, kd*dy),
                            fontsize=tx(8.3), color=TXT2,
                            arrowprops=dict(arrowstyle="-", color="#aaaaaa", lw=tx(0.8, 0.6), shrinkA=2, shrinkB=4))
        ax.set_xlim(-5, 95)
        ax.set_xlabel(r"amplitude de tangage $\theta_0$ (°), $f^*$ = 0,14")
        ax.set_ylabel(r"$\overline{C}_x$ (traînée > 0, poussée < 0)")
        ax.set_title("(c) Effort moyen dans le sens de l'écoulement")
        # (c) rendement, zone d'extraction
        ax = axs[0, 1]
        m = th >= 55
        ax.plot(th[m], 100*eta[m], marker="o", color=C[0], label="maillage grossier, n = 1333")
        if corr:
            ax.plot(th[m], 100*eta[m]*corr, marker="o", mfc="white", color=C[0], ls="--", lw=tx(1, 0.8),
                    label="corrigé du biais mesuré au point de référence")
        ax.axhline(100*KD_ETA, color=C[7], lw=tx(1, 0.8), ls="--")
        if ARTICLE:
            ax.text(59.5, 100*KD_ETA + 0.7, "Kinsey & Dumas ≈ 34 %", color=C[7], fontsize=6.3,
                    ha="left")
        else:
            ax.text(90.5, 100*KD_ETA + 0.6, "η max de Kinsey & Dumas ≈ 34 %", color=C[7], fontsize=8.8,
                    ha="right")
        ax.axvline(76.33, color="#cccccc", lw=tx(0.8, 0.6), zorder=0)
        ax.set_xlabel(r"amplitude de tangage $\theta_0$ (°), $f^*$ = 0,14")
        ax.set_ylabel("rendement η (%)")
        ax.set_title("(b) Rendement en extraction : amplitude")
        ax.set_ylim(15, 42)
        ax.legend(fontsize=tx(8.3, 6), loc="lower right")
    if bf:
        fs = np.array([v["fstar"] for v in bf])
        eta = np.array([v["eta"] for v in bf])
        ax = axs[1, 1]
        ax.plot(fs, 100*eta, marker="o", color=C[0], label="maillage grossier")
        if corr:
            ax.plot(fs, 100*eta*corr, marker="o", mfc="white", color=C[0], ls="--", lw=tx(1, 0.8),
                    label="corrigé du biais mesuré au point de référence")
        ax.axhline(100*KD_ETA, color=C[7], lw=tx(1, 0.8), ls="--")
        ax.axvline(0.14, color="#cccccc", lw=tx(0.8, 0.6), zorder=0)
        ax.set_xlabel(r"fréquence réduite $f^* = fc/U_\infty$, $\theta_0$ = 76,33°")
        ax.set_ylabel("rendement η (%)")
        ax.set_title("(d) Rendement en extraction : fréquence")
        ax.set_ylim(0, 42)
        ax.legend(fontsize=tx(8.3, 6), loc="lower center")
    fig.tight_layout()
    sauver(fig, "balayages.png")


# ---------------------------------------------------------------- 7. bilan
def bilan(it, es, tm, dm):
    """Valeur de référence et bilan d'incertitude sur C̄P (puis eta).
    Base : calcul fin, moyenne brute des cycles 7-8. Corrections signées δ et incertitudes U :
    (1) cycles : modèle de queue calibré (U = 100 % de la correction ; si la dérive est inversée,
        pas de correction et U = max(τ|d|, biais du calcul long sur la même fenêtre)) ;
    (2) maillage : GCI sur les limites périodiques à Δt -> 0 (pas de correction si oscillant) ;
    (3) pas de temps : écart mesuré au cycle 8 entre le fin à 3 boucles et le fin de production ;
    (4) domaine : correction relative en 1/R mesurée sur le grossier (limites périodiques)."""
    b = {}
    rF = charge(F)
    if rF is None or "dt_fixe" not in es:
        return None
    d = rF["d_sur_c"]
    wF = fenetre(rF, *WV)
    phiW = wF["CP"]
    phiF = es["dt_fixe"]["niveaux"]["fin"]["CP"]
    b["fin_fenetre"] = phiW
    # (1) cycles. Queue normale (dérive négative) : correction du modèle, U = 100 % de la
    # correction (couvre la plage de τ). Dérive inversée : pas de correction ; U couvre à la
    # fois l'extrapolation de la remontée (τ·|d|) et une queue décroissante comme celle du
    # calcul long sur la même fenêtre (biais W - L du grossier).
    vF = periodique(rF, WV)
    q = SYN.get("queue", {}).get(f"{WV[0]}-{WV[1]}", {})
    pG = next((x for x in q.get("points", []) if x["cas"] == G), None)
    biais_long = (pG["fenetre"] - pG["limite"]) if pG else 0.0
    if vF.get("queue_inversee"):
        b["iteratif"] = dict(delta=0.0, U=max(TAU.get(WV, 2.0)*abs(vF["derive"]), abs(biais_long)),
                             tau=TAU.get(WV), derive=vF["derive"], inversee=True, biais_long=biais_long)
    else:
        b["iteratif"] = dict(delta=phiF - phiW, U=abs(phiF - phiW), tau=TAU.get(WV), derive=vF["derive"],
                             inversee=False, biais_long=biais_long)
    # (2) maillage : série à Δt -> 0 si elle existe (sinon Δt fixe). Pas de correction si la
    # convergence n'est pas monotone ; l'incertitude est le GCI du niveau fin.
    serie = "dt0" if "dt0" in es else "dt_fixe"
    g = es[serie]["gci"]["CP"]
    corrige = g["type"] == "monotone"
    b["espace"] = dict(serie=serie, p=g["p"], type=g["type"], phi_ext=g["phi_ext"],
                       delta=(g["phi_ext"] - g["phi1"]) if corrige else 0.0,
                       U=g["GCI21"]*abs(g["phi1"]), Fs=g["Fs_retenu"], corrige=corrige)
    # (3) pas de temps : mesure directe sur le fin (calcul à 3 boucles reparti de 6T) si elle
    # existe ; sinon GCI de la série du moyen. U : écart entre mesure brute et corrigée du
    # transitoire de bascule, plus 10 % de la correction, plus l'étendue de la série à
    # 3 boucles, le tout × 1,25.
    co = SYN.get("controle_o3", {})
    if "fin" in co:
        dt_brut = co["fin"]["ecart8"]["CP"]
        dt = co["fin"]["ecart_asymptotique"]
        # + étendue de la série à 3 boucles du grossier (667/1333/2667 pas) : dépendance
        # résiduelle à Δt des calculs de contrôle eux-mêmes
        et3 = tm.get("pimple", {}).get("etendue_o3", 0.0)
        b["temps"] = dict(methode="direct", delta=dt, brut=dt_brut,
                          U=1.25*(abs(dt_brut - dt) + 0.1*abs(dt) + et3), etendue_o3=et3,
                          residu=co.get("grossier", {}).get("residu_2_cycles"))
        if "moyen" in tm:
            gt = tm["moyen"]["gci"]["CP"]
            b["temps"]["gci_moyen"] = dict(p=gt["p"], type=gt["type"], delta=gt["phi_ext"] - gt["phi1"],
                                           U=gt["GCI21"]*abs(gt["phi1"]))
    elif "moyen" in tm:
        gt = tm["moyen"]["gci"]["CP"]
        b["temps"] = dict(methode="GCI moyen", p=gt["p"], type=gt["type"], delta=gt["phi_ext"] - gt["phi1"],
                          U=gt["GCI21"]*abs(gt["phi1"]), Fs=gt["Fs_retenu"])
    if "temps" in b:
        pm = tm.get("pimple", {})
        e3000 = next((o["erreur"] for o in pm.get("o1", []) if o["n"] == 3000), None)
        if e3000 is not None:
            b["temps"]["erreur_n3000_grossier_mesuree"] = e3000
    # (4) domaine : correction relative mesurée sur le grossier, appliquée à la meilleure
    # estimation à R = 40 c (après corrections de cycles, de maillage et de pas de temps)
    if "gci" in dm:
        gd = dm["gci"]
        p40 = dm["points"][1]["CP_lim"]
        rel = (gd["phi_ext"] - p40)/p40
        base = phiW + sum(b[k]["delta"] for k in ("espace", "temps", "iteratif") if k in b)
        b["domaine"] = dict(p=gd["p"], type=gd["type"], rel=rel, delta=rel*base,
                            U=(gd["Fs_retenu"] if gd["type"] == "monotone" else 3)*abs(rel*base),
                            Fs=gd["Fs_retenu"])
    comp = [k for k in ("espace", "temps", "iteratif", "domaine") if k in b]
    b["valeur_corrigee"] = phiW + sum(b[k]["delta"] for k in comp)
    b["U_total"] = math.sqrt(sum(b[k]["U"]**2 for k in comp))
    b["eta_fin"] = phiW/d
    b["eta_corrige"] = b["valeur_corrigee"]/d
    b["U_eta"] = b["U_total"]/d
    b["KD_eta"] = KD_ETA
    b["KD_CP"] = KD_ETA*d
    b["ecart_KD"] = b["eta_corrige"] - KD_ETA
    b["composantes"] = comp
    b["d_sur_c"] = d
    SYN["bilan"] = b
    return b


def fig_bilan(b, es):
    """Comparaison des rendements : niveaux de calcul, valeur corrigée, référence."""
    if not b:
        return
    fig, ax = plt.subplots(figsize=(3.4, 2.3) if ARTICLE else (9.5, 4.4 if "dt0" in es else 3.9))
    rows = []
    nv = es.get("combinee", {}).get("niveaux", {})
    sfx = "" if ARTICLE else " (cycles 7–8)"
    for lab, key in (("grossier, 1333 pas/cycle" + sfx, "grossier"),
                     ("moyen, 2000 pas/cycle" + sfx, "moyen")):
        if key in nv:
            rows.append((lab, 100*nv[key]["brut"]/charge(F)["d_sur_c"], None, C[0], "o"))
    rows.append(("fin, 3000 pas/cycle" + sfx, 100*b["eta_fin"], None, C[0], "o"))
    if "dt0" in es:
        rows.append(("fin, Δt → 0" + ("" if ARTICLE else ", limite périodique"),
                     100*es["dt0"]["niveaux"]["fin"]["eta"], None, C[7], "P"))
    rows.append(("valeur corrigée ± U" + ("" if ARTICLE else " (cette étude)"), 100*b["eta_corrige"],
                 100*b["U_eta"], C[1], "D"))
    rows.append(("Kinsey & Dumas (2008)" + ("" if ARTICLE else ", cité"), 100*KD_ETA, None, TXT2, "s"))
    for i, (lab, x, u, col, mk) in enumerate(rows[::-1]):
        if u:
            ax.axvspan(x - u, x + u, color=C[1], alpha=0.10, zorder=0)
            ax.errorbar([x], [i], xerr=[u], fmt=mk, color=col, ms=tx(8, 4.5), capsize=tx(5, 3), lw=tx(1.6, 1.0))
        else:
            ax.plot([x], [i], marker=mk, color=col, ms=tx(8, 4.5), ls="none")
        ax.text(x, i + 0.24, fr(x, 1) + " %", ha="center", fontsize=tx(9, 6.2), color=TXT2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=tx(9.5, 6.5))
    ax.set_xlabel("rendement η (%)")
    titre(ax, "Rendement au point de référence (f* = 0,14, θ0 = 76,33°)", None)
    if ARTICLE:
        lo = min(r[1] - (r[2] or 0) for r in rows)
        hi = max(r[1] + (r[2] or 0) for r in rows)
        ax.set_xlim(lo - 0.45, hi + 0.45)
    ax.set_ylim(-0.6, len(rows) - 0.35)
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    sauver(fig, "bilan.png")


# ---------------------------------------------------------------- main
def main():
    fig_maillages()
    fig_cinematique()
    calibrer_queue()
    it = iteratif()
    fig_convergence_cycles(it)
    symetrie()
    es = etude_espace()
    tm = etude_temps()
    controle_o3()
    espace_dt0(es, tm)
    SYN["courant"] = {n: co_max(n) for n in (G667, G, G2667, G3, M1, M, M3, F, GO3_667, GO3, GO3_2667, MO3, FO3,
                                             FO3_KO) if os.path.isdir(os.path.join(CALC, n))}
    dm = etude_domaine()
    fig_espace_temps(es, tm)
    fig_domaine(dm)
    carte_phase()
    fig_historiques()
    b = bilan(it, es, tm, dm)
    fig_bilan(b, es)
    bth, bf = balayages()
    # facteur de correction du balayage : (valeur corrigée) / (grossier n1333, cycles 5-6)
    corr = None
    vg = fenetre(charge(G))
    if b and vg:
        corr = b["valeur_corrigee"]/vg["CP"]
        SYN["facteur_balayage"] = corr
    fig_balayages(bth, bf, corr)
    fb = os.path.join(DON, "banc_cout.json")
    if os.path.isfile(fb):
        SYN["banc"] = json.load(open(fb))
    with open(os.path.join(DON, "synthese.json"), "w") as fh:
        json.dump(SYN, fh, indent=1, default=float)
    resume()


def resume():
    it = SYN.get("iteratif", {})
    for win, v in SYN.get("queue", {}).items():
        print(f"=== queue {win} : τ(R40) = {v['tau']:.2f}  [{v['tau_min']:.2f} ; {v['tau_max']:.2f}]")
        for q in v["points"]:
            print(f"  {q['cas']:18s} W={q['fenetre']:.4f} d={q['derive']:+.4f} L={q['limite']:.4f} τ={q['tau']:.2f}")
    print("=== convergence itérative")
    for nom, v in it.items():
        if isinstance(v, dict) and "limite" in v:
            c = v["cycles"]
            d = 100*(c[-1]["CP"] - c[-2]["CP"])/c[-1]["CP"] if len(c) > 1 else float("nan")
            print(f"  {nom:22s} limite={v['limite']:.4f} ({v['methode']}, {c[-1]['k']} cycles, dérive finale {d:+.3f}%)"
                  f" biais 5-6={100*(v['biais_fenetre'] or 0):+.2f}%"
                  + (f" biais 7-8={100*v['biais_fenetre_verif']:+.2f}%" if v.get('biais_fenetre_verif') is not None else ""))
    for t in it.get("test_aitken", []):
        print(f"  Aitken cycles {t['cycles']}: {t['estimation']:.4f} (erreur {100*t['erreur_rel']:+.2f}%)")
    print("  cycle de convergence à 0,1 % :", it.get("cycle_convergence_0.1pc"))
    print("=== symétrie")
    for s in SYN.get("symetrie", []):
        print(f"  {s['niveau']:9s} k={s['k']:2d} écart demi-cycles={100*s['ecart_demi']:+.3f}%"
              f" Cy_moy/ampl={100*s['Cy_moy_rel']:+.3f}%")
    for tag, v in SYN.get("espace", {}).items():
        print(f"=== espace [{tag}]")
        for lab in ("grossier", "moyen", "fin"):
            n = v["niveaux"][lab]
            print(f"  {lab:9s} CP={n['CP']:.4f} CPy={n['CPy']:.4f} CPth={n['CPth']:.4f} Cx={n['Cx']:.4f}"
                  f" Cymax={n['Cy_max']:.3f} CPmax={n['CPmax']:.3f}")
        for k, g in v["gci"].items():
            print(f"  GCI {k:6s}: {g['type']:10s} p={g.get('p', float('nan')):.2f} ext={g.get('phi_ext', float('nan')):.4f}"
                  f" GCI21={100*g.get('GCI21', float('nan')):.2f}% GCI32={100*g.get('GCI32', float('nan')):.2f}%")
    for tag, v in SYN.get("temps", {}).items():
        if tag in ("pimple", "cout"):
            continue
        if tag == "extra":
            for nom, w in v.items():
                print(f"  extra {nom:22s} CP={w['CP']:.4f} CPy={w['CPy']:.4f} CPth={w['CPth']:.4f}")
            continue
        print(f"=== temps [{tag}] n={v['n']}")
        for n, w in zip(v["n"], v["niveaux"]):
            print(f"  n={n:5d} CP={w['CP']:.4f} CPy={w['CPy']:.4f} CPth={w['CPth']:.4f} Cx={w['Cx']:.4f}")
        for k, g in v["gci"].items():
            print(f"  GCI {k:6s}: {g['type']:10s} p={g.get('p', float('nan')):.2f} ext={g.get('phi_ext', float('nan')):.4f}"
                  f" GCI21={100*g.get('GCI21', float('nan')):.2f}%")
    pm = SYN.get("temps", {}).get("pimple")
    if pm:
        print(f"=== PIMPLE : référence 3 boucles = {pm['ref']:.4f}, étendue = {pm['etendue_o3']:.4f}")
        for n, v in sorted(pm["o3"].items(), key=lambda x: int(x[0])):
            print(f"  3 boucles n={n:>5s} [{v['fenetre']}]: CP={v['CP']:.4f} (brut {v['brut']:.4f}, queue {v['correction_queue']:+.4f})"
                  f" CPy={v['CPy']:.4f} CPth={v['CPth']:.4f} | fenêtre 5-6 {v.get('CP_56', float('nan')):.4f},"
                  f" méthode des écarts (cycle {v.get('k_ecarts', '-')}) {v.get('CP_ecarts', float('nan')):.4f}")
        for o in pm["o1"]:
            print(f"  1 boucle  n={o['n']:5d} [{o['fenetre']}]: CP={o['CP']:.4f} erreur={o['erreur']:+.4f}"
                  f" | méthode des écarts {o.get('CP_ecarts', float('nan')):.4f}")
        for q in pm.get("p_local", []):
            print(f"  ordre local {q['entre']}: p={q['p']:.2f}")
        print(f"  Richardson à 1 boucle : {pm.get('richardson_o1', float('nan')):.4f} (p={pm.get('p_o1', float('nan')):.2f})")
    co = SYN.get("controle_o3", {})
    if co:
        print("=== contrôle direct à 3 boucles")
        g = co.get("grossier")
        if g:
            print("  grossier : écarts 3-1 boucles par cycle " + ", ".join(f"{k}:{v:+.4f}" for k, v in g["ecarts"].items())
                  + f" | écart des limites {g['ecart_limites']:+.4f} | résidu 1 cycle {100*g['residu_1_cycle']:+.0f} %,"
                  f" 2 cycles {100*g['residu_2_cycles']:+.0f} %")
        for tag in ("moyen", "fin"):
            if tag in co:
                v = co[tag]
                print(f"  {tag:8s}: écart cycle 7 {v['ecart7']['CP']:+.4f}, cycle 8 {v['ecart8']['CP']:+.4f}"
                      f" (CPy {v['ecart8']['CPy']:+.4f}, CPth {v['ecart8']['CPth']:+.4f}) -> asymptotique {v['ecart_asymptotique']:+.4f}")
    for n, c in SYN.get("temps", {}).get("cout", {}).items():
        print(f"  coût {n:22s} {c['cpu_s']/3600:6.2f} h CPU, {c['pas']} pas, {c['s_par_pas']:.3f} s/pas")
    dm = SYN.get("domaine", {})
    print("=== domaine")
    for p in dm.get("points", []):
        print(f"  R={p['R']:4.0f} CP_lim={p['CP_lim']:.4f} ({p['methode']}, {p['ncycles']} cycles)"
              f" Cx_lim={p['Cx_lim']:.4f} fenêtre5-6={p['CP_fenetre']}")
    if "gci" in dm:
        g = dm["gci"]
        print(f"  GCI domaine : {g['type']} p={g['p']:.2f} ext={g['phi_ext']:.4f} GCI(R80)={100*g['GCI21']:.2f}%"
              f" GCI(R40)={100*g['GCI32']:.2f}%")
    ph = SYN.get("phase")
    if ph:
        print(f"=== phase (cycle {WV[1]}, {SYN['phase'].get('serie', '')})")
        for c in ("CP", "CPy", "CPth"):
            v = ph[c]
            print(f"  {c:5s} fin-moyen: moyenne={v['moy21']:+.4f} |.|={v['abs21']:.4f} compensation={v['compensation21']:.1f}"
                  f" | moyen-grossier: moyenne={v['moy32']:+.4f} |.|={v['abs32']:.4f} compensation={v['compensation32']:.1f}")
        print(f"  fraction monotone={ph['fraction_monotone']:.2f} p local médian={ph['p_local_mediane']:.2f}")
    b = SYN.get("bilan")
    if b:
        print("=== bilan")
        print(f"  fin (cycles {WV[0]}-{WV[1]}) CP={b['fin_fenetre']:.4f} eta={100*b['eta_fin']:.2f}%")
        for k in b["composantes"]:
            print(f"  {k:9s} delta={b[k]['delta']:+.4f} U={b[k]['U']:.4f} ({100*b[k]['U']/b['d_sur_c']:.2f} pt eta)"
                  + (f" p={b[k]['p']:.2f}" if 'p' in b[k] else ""))
        if "erreur_n3000_grossier_mesuree" in b.get("temps", {}):
            print(f"  erreur temporelle à n=3000 mesurée sur le grossier (réf. 3 boucles) :"
                  f" {b['temps']['erreur_n3000_grossier_mesuree']:+.4f}")
        print(f"  => CP corrigé = {b['valeur_corrigee']:.4f} ± {b['U_total']:.4f}  eta = {100*b['eta_corrige']:.2f} ± {100*b['U_eta']:.2f} %"
              f"  (K&D {100*KD_ETA:.0f} %, écart {100*b['ecart_KD']:+.2f} pt)")
    print("=== balayages")
    for v in SYN.get("balayage_theta0", []):
        print(f"  th0={v['theta0']:6.2f} chi={v['chi']:.2f} eta={100*v['eta']:7.2f}% CP={v['CP']:+.4f} Cx={v['Cx']:+.4f}"
              + (f" eta_prop={100*v['eta_prop']:.1f}%" if v.get("eta_prop") else ""))
    for v in SYN.get("balayage_fstar", []):
        print(f"  f*={v['fstar']:.2f} chi={v['chi']:.2f} eta={100*v['eta']:6.2f}% CP={v['CP']:+.4f} Cx={v['Cx']:+.4f}"
              f" (n={v.get('nsteps')})")


if __name__ == "__main__":
    main()
