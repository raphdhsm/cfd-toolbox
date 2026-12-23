#!/usr/bin/env python3
"""figures.py -- figures du rapport (PDF vectoriel) : python3 figures.py [nom ...] ; sans argument, toutes."""
import json
import os
import sys

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

import analyse as A
import depouille as Dp
import gci
import reference as R
from style import (AXE, BLEU, COL, ENCRE, ENCRE2, GRILLE, GRIS, MESURE, NORME, ORANGE, PLEIN, RACINE, RAMPE, VERT, fr, plt, sauver, virgules)

S = json.load(open(os.path.join(RACINE, "resultats", "synthese.json")))
D, (RHO, MU) = R.D_NIST, (float(v) for v in R.eau(20.0)); NU = MU/RHO
BLEUS = LinearSegmentedColormap.from_list("bleus", ["#ffffff", "#d3e5fb", RAMPE[250], RAMPE[450], RAMPE[650], "#08264f"])
debit_eau = lambda Re: np.asarray(Re)*NU*np.pi/4*D*3600                    # m3/h
kpa = lambda Re, dp: np.asarray(dp)*RHO*(np.asarray(Re)*NU/D)**2/1e3   # kPa, à partir de dp/(rho V^2)
TEINTE = dict(zip(A.PLAQUES, ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#08264f")))


def branche(pl, cle, *g):
    L = S["plaques"][pl][cle]; return [np.array([np.nan if d.get(k) is None else d[k] for d in L], float) for k in g]


def psi(c):
    """Fonction de courant aux noeuds, rapportée au débit."""
    W, _ = c.vitesse(); P = c.tr["P"]; rn = 0.5*(P[:-1, :, 1] + P[1:, :, 1]); a = np.pi*(rn[:, 1:]**2 - rn[:, :-1]**2)
    q = np.c_[np.zeros(len(W)), np.nancumsum(np.where(c.fl, W*a, 0), axis=1)]; q /= q[:, -1:]
    q = np.vstack([q[:1], 0.5*(q[1:] + q[:-1]), q[-1:]]); return q


def carte(ax, c, x0, x1, vmax, signe=1, lignes=np.arange(0.1, 1, 0.1), tourb=6):
    """Module de la vitesse et lignes de courant dans le plan méridien ; signe = -1 pour la moitié basse."""
    P = c.tr["P"]; W, V = c.vitesse(); m = np.ma.masked_invalid(np.hypot(W, V)); i = (P[:, 0, 0] >= x0 - 0.3) & (P[:, 0, 0] <= x1 + 0.3); s = slice(np.argmax(i), len(i) - np.argmax(i[::-1]))
    h = ax.pcolormesh(P[s, :, 0], signe*P[s, :, 1], m[s.start:s.stop - 1], cmap=BLEUS, vmin=0, vmax=vmax, shading="flat", rasterized=True, lw=0)
    q = psi(c)[s]; ax.contour(P[s, :, 0], signe*P[s, :, 1], q, levels=lignes, colors=ENCRE, linewidths=0.35)
    if q.max() > 1.004:
        ax.contour(P[s, :, 0], signe*P[s, :, 1], q, levels=np.linspace(1, q.max(), tourb + 1)[1:-1], colors=ENCRE, linewidths=0.35, linestyles=[(0, (4, 2))])
    if q.min() < -0.004:
        ax.contour(P[s, :, 0], signe*P[s, :, 1], q, levels=np.linspace(q.min(), 0, 4)[1:-1], colors=ENCRE, linewidths=0.35, linestyles=[(0, (4, 2))])
    return h


def plaque(ax, p, bas=True):
    b, e = p["beta"], p.get("E", p["e"])
    for s in ((1, -1) if bas else (1,)):
        ax.add_patch(Rectangle((0, min(s*b/2, s*0.5)), e, 0.5 - b/2, fc=ENCRE, ec="none", zorder=5))


def config():
    c = Dp.Champs(next(n for n in ("R3B_1e5_m", "R3B_1e5_i", "R3B_1e5_g") if gci.resultat(n))); p, P = c.p, c.tr["P"]
    fig = plt.figure(figsize=(PLEIN, 2.3)); a = fig.add_axes([0.055, 0.37, 0.665, 0.52]); z = fig.add_axes([0.79, 0.165, 0.21, 0.21*PLEIN/2.3])
    h = carte(a, c, -1.35, 2.6, 6.5)
    pas = 4; seg = [P[i, :, :]*[1, -1] for i in range(0, P.shape[0], pas)] + [P[:, j, :]*[1, -1] for j in range(0, P.shape[1], pas)]
    a.add_collection(LineCollection(seg, colors="#9a9a9a", linewidths=0.25)); plaque(a, p)
    a.set(xlim=(-1.35, 2.6), ylim=(-0.5, 0.5), aspect="equal", xlabel="x / D", ylabel="r / D"); a.grid(False)
    b = Dp.BRIDE; T = [(-1, "o"), (0.5, "o"), (-b, "s"), (p["e"] + b, "s")]
    for x, m in T:
        a.plot([x], [0.5], m, ms=3.4, mfc="white", mec=ENCRE, mew=0.8, clip_on=False, zorder=8)
    for x, s in ((-1, "prise D"), (0.0, "brides"), (0.72, "prise D/2")):
        a.text(x, 0.565, s, ha="center", va="bottom", fontsize=6.5)
    cb = fig.colorbar(h, cax=fig.add_axes([0.2, 0.135, 0.38, 0.028]), orientation="horizontal"); cb.set_label("vitesse / V", labelpad=1); cb.outline.set_visible(False); cb.ax.tick_params(size=1.5)
    z.add_collection(LineCollection([P[i, :, :] for i in range(P.shape[0])] + [P[:, j, :] for j in range(P.shape[1])], colors="#6f6f6f", linewidths=0.3)); plaque(z, p, False)
    z.set(xlim=(-0.035, 0.055), ylim=(0.2125, 0.3025), aspect="equal", xlabel="x / D"); z.grid(False); z.set_title("maillage à l'arête")
    for q in (a, z):
        virgules(q)
    sauver(fig, "configuration")


def maillage():
    """Écart du coefficient C au maillage de référence : finesse globale, puis maille d'arête seule."""
    fig, (a, z) = plt.subplots(1, 2, figsize=(COL, 1.95), sharey=True, gridspec_kw=dict(wspace=0.1)); C0 = gci.resultat("R3B_1e5_m")["C_DD2"]; e = lambda n: 100*(gci.resultat(n)["C_DD2"]/C0 - 1)
    for q in (a, z):
        q.axhspan(-0.2, 0.2, color="#efefef", lw=0); q.axhline(0, color=AXE, lw=0.7)
    for base, nom, col, m, ls in (("R3B_1e5", "linearUpwind", BLEU, "o", "-"), ("V_limlin", "limitedLinear", ORANGE, "s", (0, (4, 2)))):
        L = [(1/f, e(f"{base}_{s}")) for s, f in (("g", 0.5), ("i", 2**-0.5), ("m", 1), ("h", 2**0.5), ("f", 2)) if gci.resultat(f"{base}_{s}")]
        a.plot(*zip(*L), marker=m, color=col, ls=ls, lw=1.0, mec="white", mew=0.6, ms=5, label=nom, zorder=4)
    L = [(x, e(n)) for x, n in ((4, "V_de4_m"), (2, "R3B_1e5_m"), (1, "V_de1_m")) if gci.resultat(n)]; z.plot(*zip(*L), "-o", color=BLEU, lw=1.0, mec="white", mew=0.6, ms=5, zorder=4)
    a.set(xlabel="maille relative 1/f", xlim=(0, 2.2), ylim=(-0.3, 0.42), xticks=[0, 0.5, 1, 1.5, 2]); a.legend(loc="upper left"); a.set_title("écart sur C (%)"); z.set(xlabel="maille d'arête (10$^{-4}$ D)", xlim=(0, 4.6)); virgules(a); virgules(z)
    sauver(fig, "maillage")


def courbe():
    """Courbe débit-pression de la plaque 3B dans l'eau à 20 degrés, et écarts sur le débit."""
    pl, b = "3B", A.BR; fig, (a, z) = plt.subplots(1, 2, figsize=(PLEIN, 2.9), gridspec_kw=dict(width_ratios=[1.12, 1], wspace=0.24))
    Re, dp = branche(pl, "laminaire", "Re", "dp_DD2"); a.plot(debit_eau(Re), kpa(Re, dp), "-s", color=ORANGE, ms=4, mec="white", mew=0.6, label="calcul laminaire", zorder=3)
    Re, dp = branche(pl, "sst", "Re", "dp_DD2"); a.plot(debit_eau(Re), kpa(Re, dp), "-o", color=BLEU, ms=4.4, mec="white", mew=0.6, label="calcul k-ω SST", zorder=3)
    x = np.geomspace(5e3, 1.5e6, 100); a.plot(debit_eau(x), kpa(x, R.dp_reduit(b, R.rhg(b, x))), label="ISO 5167-2", **{**NORME, "zorder": 5, "color": ENCRE})
    n = R.nist(); k = n["plaque"] == pl; a.plot(debit_eau(n["Re"][k]), kpa(n["Re"][k], R.dp_reduit(b, n["C"][k])), label="essais NIST", **MESURE)
    a.set(xscale="log", yscale="log", xlabel="débit d'eau à 20 °C (m³/h), conduite DN 100", ylabel="pression différentielle (kPa)"); a.legend(loc="upper left"); a.set_title("plaque β = 0,495 (d = 50,8 mm)")
    a.text(4e-3, 2.6e-8, "Δp ∝ Q", fontsize=6.5, color=ENCRE2); a.text(26, 0.4, "Δp ∝ Q²", fontsize=6.5, color=ENCRE2)
    u = np.geomspace(5e3, 1.5e6, 200); w = R.u_iso(b, u); z.fill_between(u, -w, w, color="#efefef", lw=0, label="incertitude ISO (±0,5 %)"); z.axhline(0, **NORME)
    Re, e, U = branche(pl, "sst", "Re", "ecart_iso_DD2", "U_C_DD2"); z.errorbar(Re, 100*e, 100*np.nan_to_num(U), fmt="o", ms=4.4, color=BLEU, mec="white", mew=0.6, elinewidth=0.8, label="calcul k-ω SST (prises D et D/2)", zorder=4)
    E = S["plaques"][pl]["essais"]; r = np.array([g["Re"] for g in E]); c = np.array([g["C"] for g in E]); z.plot(r, 100*(c/R.rhg(b, r, "bride") - 1), label="essais NIST (brides), moyenne par palier", **MESURE)
    z.set(xscale="log", xlim=(2.2e3, 1.6e6), ylim=(-1.3, 1.3), xlabel="nombre de Reynolds de conduite Re$_D$"); z.set_title("écart sur le débit, à Δp donné, par rapport à l'ISO (%)"); z.legend(loc="lower right"); virgules(z, x=False)
    sauver(fig, "courbe_debit_pression")


def coefficient():
    b = A.BR; fig, (a, z) = plt.subplots(1, 2, figsize=(PLEIN, 2.9), gridspec_kw=dict(width_ratios=[1.12, 1], wspace=0.2))
    p = A.params("L3B_10_g"); x = np.geomspace(0.6, 60, 50); a.plot(x, A.rampant(b, p["e"])(x), color=ENCRE2, lw=0.8, ls=(0, (1, 1.5)), label="solution rampante")
    x = np.geomspace(1, 2e4, 200); a.plot(x, A.wu(x/b)*np.sqrt(1 - b**4), color=GRIS, lw=1.0, ls=(0, (5, 1.5, 1, 1.5)), label="Wu et al. (2002)")
    x = np.geomspace(5e3, 1.5e6, 100); a.plot(x, R.rhg(b, x), label="ISO 5167-2", **{**NORME, "color": ENCRE}); x = np.geomspace(3e2, 5e3, 50); a.plot(x, R.rhg(b, x), label="ISO prolongée hors domaine", color=ENCRE, lw=0.8, ls=(0, (1.5, 2)))
    Re, C = branche("3B", "laminaire", "Re", "C_DD2"); a.plot(Re, C, "-s", color=ORANGE, ms=4, mec="white", mew=0.6, label="calcul laminaire", zorder=3); a.plot(*branche("3B", "sst", "Re", "C_DD2"), "-o", color=BLEU, ms=4.4, mec="white", mew=0.6, label="calcul k-ω SST", zorder=3)
    k = np.array([bool(d.get("instationnaire")) for d in S["plaques"]["3B"]["laminaire"]])
    if k.any():
        a.plot(Re[k], C[k], "s", ms=4, mfc="white", mec=ORANGE, mew=1.0, label="  dont calcul instationnaire", zorder=4)
    n = R.nist(); k = n["plaque"] == "3B"; a.plot(n["Re"][k], n["C"][k], label="essais NIST", **MESURE)
    a.set(xscale="log", ylim=(0, 0.82), xlabel="nombre de Reynolds de conduite Re$_D$"); a.set_title("coefficient de décharge C, β = 0,495"); a.legend(loc="lower right"); virgules(a, x=False)
    for pl, b in A.PLAQUES.items():
        for cle, m in (("laminaire", "s"), ("sst", "o")):
            Re, C = branche(pl, cle, "Re", "C_DD2")
            if len(Re):
                z.plot(Re/b, C, "-", marker=m, color=TEINTE[pl], ms=3.2, mec="white", mew=0.4, lw=0.9, label=f"β = {fr(b, 3)}" if cle == "laminaire" else None)
    z.set(xscale="log", ylim=(0, 0.92), xlabel="nombre de Reynolds de l'orifice Re$_d$ = Re$_D$/β"); z.set_title("les six plaques"); z.legend(loc="lower right", ncol=2); virgules(z, x=False)
    sauver(fig, "coefficient_reynolds")


def laminaire():
    """Validation du laminaire : orifice cylindrique L = d, essai à l'huile publié en 2023."""
    fig, a = plt.subplots(figsize=(COL, 2.3)); m = np.array([[float(x) for x in l.split(",")] for l in open(os.path.join(RACINE, "donnees", "orifice_laminaire_2023.csv")) if l[0] != "#"])
    L = S["orifice_laminaire"]["points"]; P = sorted([gci.resultat(n) for n in A.noms(r"G_\d+_plat_g")], key=lambda r: r["Re"])
    a.errorbar(m[:, 4], m[:, 5], yerr=0.02*m[:, 5], fmt="none", ecolor="#dddddd", elinewidth=1.6, zorder=1); a.plot(m[:, 4], m[:, 5], label="essai, ±2 %", **MESURE)
    a.plot([r["Re"] for r in L], [r["C"] for r in L], "-s", color=ORANGE, ms=4.4, mec="white", mew=0.6, label="calcul, profil d'entrée établi", zorder=5)
    a.plot([r["Re"] for r in P], [r["C_coin"] for r in P], ls=(0, (4, 2)), marker="D", color=VERT, lw=1.0, ms=4, mec="white", mew=0.6, label="calcul, profil d'entrée plat", zorder=5)
    a.set(xlabel="nombre de Reynolds de conduite Re$_D$", xlim=(80, 960)); a.set_title("coefficient C, orifice β = 0,5 et L = d, prises d'angle"); a.legend(loc="lower right"); virgules(a); sauver(fig, "validation_laminaire")


def champs():
    L = [(n, t) for n, t in (("L3B_1", "Re$_D$ = 1"), ("L3B_20", "Re$_D$ = 20"), ("L3B_200", "Re$_D$ = 200"), ("R3B_1e5", "Re$_D$ = 100 000 (k-ω SST)")) if gci.resultat(n + "_g")]
    fig, ax = plt.subplots(2, 2, figsize=(PLEIN, 1.95), gridspec_kw=dict(wspace=0.07, hspace=0.3))
    for q, (n, t) in zip(ax.flat, L):
        c = Dp.Champs(n + ("_m" if gci.resultat(n + "_m") else "_g")); h = carte(q, c, -1, 5, 6.5); plaque(q, c.p, False)
        q.set(xlim=(-1, 5), ylim=(0, 0.5), aspect=2.0); q.set_title(t, pad=2); q.grid(False); virgules(q)
    for q in ax[1]:
        q.set_xlabel("x / D")
    for q in ax[:, 0]:
        q.set_ylabel("r / D")
    for q in ax[:, 1]:
        q.set_yticklabels([])
    cb = fig.colorbar(h, ax=ax, fraction=0.02, pad=0.015); cb.set_label("vitesse / V"); cb.outline.set_visible(False); cb.ax.tick_params(size=1.5); sauver(fig, "champs")


def pression():
    fig, ax = plt.subplots(2, 1, figsize=(COL, 3.3), gridspec_kw=dict(hspace=0.42))
    for n, pl in (("T1B_6p82e4", "1B"), ("R3B_1e5", "3B"), ("T6B_1p16e5", "6B")):
        nom = next((n + s for s in ("_m", "_g") if gci.resultat(n + s)), None)
        if not nom:
            continue
        c = Dp.Champs(nom); P = c.lire("p")[:, -1]; x = c.x[:, -1]; r = gci.resultat(nom); y = (P - np.interp(-1, x[:c.tr["i0"]], P[:c.tr["i0"]]))/r["dp_DD2"]
        for q in ax:
            for s in (slice(0, c.tr["i0"]), slice(c.tr["i1"], None)):
                q.plot(x[s], y[s], color=TEINTE[pl], lw=1.2, label=f"β = {fr(A.PLAQUES[pl], 3)}" if s.start == 0 else None)
    ax[0].set(xlim=(-1.5, 7), ylim=(-1.15, 0.15)); ax[0].legend(loc="upper right"); ax[0].set_title("pression pariétale (p − p$_1$)/Δp"); ax[1].set(xlim=(0, 1.35), ylim=(-1.012, -0.965), xlabel="x / D"); ax[1].set_title("détail au droit de la prise aval D/2")
    for x in (-1, 0.5):
        ax[0].axvline(x, color=AXE, lw=0.7, zorder=1)
    ax[1].axvline(0.5, color=AXE, lw=0.7, zorder=1)
    for q in ax:
        virgules(q)
    sauver(fig, "pression_parietale")


def famille():
    fig, a = plt.subplots(figsize=(COL, 2.35)); T = LinearSegmentedColormap.from_list("t", [RAMPE[250], RAMPE[450], "#08264f"])
    for pl, q in S["plaques"].items():
        L = [d for d in q["sst"] if "ecart_nist" in d]; b = q["beta"]; w = float(R.u_iso(b, 1e5)); a.plot([b - .022, b + .022], [w, w], color=ENCRE2, lw=0.8); a.plot([b - .022, b + .022], [-w, -w], color=ENCRE2, lw=0.8)
        for i, d in enumerate(L):
            x = b + (i - (len(L) - 1)/2)*0.009; a.plot(x, 100*d["ecart_nist"], "o", color=T(i/max(1, len(L) - 1)), ms=4.4, mec="white", mew=0.5, zorder=4)
            a.plot(x, 100*d["iso_nist"], "x", color=GRIS, ms=3, mew=0.8, zorder=3)
    a.axhline(0, **NORME); a.plot([], [], "o", color=BLEU, ms=4.4, label="calcul (du clair au foncé : Re croissant)"); a.plot([], [], "x", color=GRIS, ms=3, label="ISO 5167-2"); a.plot([], [], color=ENCRE2, lw=0.8, label="incertitude de l'ISO"); a.legend(loc="lower left")
    a.set(xlabel="rapport d'ouverture β", ylim=(-1.75, 0.95)); a.set_title("écart sur C par rapport aux essais NIST (%)"); virgules(a); sauver(fig, "famille")


def perte():
    """Perte au sens de la norme (de D en amont à 6 D en aval, frottement compris) ; Idel'cik : perte singulière."""
    fig, (a, z) = plt.subplots(2, 1, figsize=(COL, 3.2), sharex=True, gridspec_kw=dict(height_ratios=[1.35, 1], hspace=0.2)); x = np.linspace(0.2, 0.76, 100); Ki = R.perte_iso(x, R.rhg(x, 1e5))[1]
    a.plot(x, Ki, label="ISO 5167-2", **{**NORME, "color": ENCRE}); a.plot(x, R.idelchik(x), color=GRIS, lw=1.0, ls=(0, (1, 1.2)), label="Idel'cik"); z.plot(x, 100*(R.idelchik(x)/Ki - 1), color=GRIS, lw=1.0, ls=(0, (1, 1.2))); z.axhline(0, **{**NORME, "color": ENCRE})
    for i, (pl, q) in enumerate(S["plaques"].items()):
        L = [d for d in q["sst"] if d["Re"] >= 5e4]; b = q["beta"]
        if L:
            a.plot([b]*len(L), [d["K_iso"] for d in L], "o", color=BLEU, ms=4.4, mec="white", mew=0.5, label="calcul, Re$_D$ ≥ 50 000" if i == 0 else None); z.plot([b]*len(L), [100*(d["K_iso"]/d["K_iso_norme"] - 1) for d in L], "o", color=BLEU, ms=4.4, mec="white", mew=0.5)
    a.set(yscale="log"); a.legend(); a.set_title("coefficient de perte de charge K = 2Δϖ/(ρV²)"); z.set_title("écart par rapport à l'ISO (%)"); z.set_xlabel("rapport d'ouverture β"); virgules(z); sauver(fig, "perte_charge")


NOMS = {"R3B_1e5": "k-ω SST (référence)", "kOmega2006": "k-ω 2006", "kOmega": "k-ω 1998", "LaunderSharmaKE": "k-ε Launder-Sharma", "SpalartAllmaras": "Spalart-Allmaras", "v2f": "v²-f",
        "kEpsilon_loi": "k-ε standard, lois de paroi", "RNGkEpsilon_loi": "RNG k-ε, lois de paroi", "realizableKE_loi": "k-ε réalisable, lois de paroi", "kOmegaSST_loi": "k-ω SST, lois de paroi", "SSG_loi": "SSG (Rij), lois de paroi", "LRR_loi": "LRR (Rij), lois de paroi"}


COURT = {"R3B_1e5": "k-ω SST (étude)", "SpalartAllmaras": "Spalart-Allmaras", "kOmega": "k-ω 1998", "kOmega2006": "k-ω 2006", "LaunderSharmaKE": "k-ε Launder-Sharma",
         "v2f": "v²-f", "kEpsilon_loi": "k-ε", "RNGkEpsilon_loi": "k-ε RNG", "realizableKE_loi": "k-ε réalisable", "kOmegaSST_loi": "k-ω SST", "SSG_loi": "SSG", "LRR_loi": "LRR"}


def modeles():
    """Écart de C aux essais et de K à la norme au point de référence, pour les modèles qui convergent (les autres sont cités
    dans le texte). Symboles pleins : sous-couche résolue ; creux : lois de paroi."""
    L = sorted([d for d in S["modeles"] if d["converge"]], key=lambda d: abs(d["ecart_nist"])); y = -np.arange(len(L))
    fig, (a, z) = plt.subplots(1, 2, figsize=(COL, 0.55 + 0.2*len(L)), sharey=True, gridspec_kw=dict(wspace=0.16)); fig.subplots_adjust(left=0.25, right=0.98)
    for q, k in ((a, "ecart_nist"), (z, "ecart_K")):
        v = 100*np.array([d[k] for d in L]); m = 1.25*np.abs(v).max()
        for yi, vi, d in zip(y, v, L):
            c = BLEU if d["nom"] == "R3B_1e5" else GRIS
            q.hlines(yi, 0, vi, color=c, lw=1.4); q.scatter([vi], [yi], s=20, zorder=3, color="white" if d["nom"].endswith("_loi") else c, edgecolors=c, linewidths=1.2)
        q.axvline(0, color=ENCRE2, lw=0.8); q.grid(axis="y", visible=False); q.set_xlim(-m, m); virgules(q, y=False)
    a.set_yticks(y, [COURT.get(d["nom"], d["nom"]) for d in L]); a.tick_params(axis="y", length=0, labelcolor=ENCRE)
    a.set_title("C : écart aux essais", loc="center"); z.set_title("K : écart à la norme", loc="center"); sauver(fig, "modeles")


def usure():
    """Effet du rayon de l'arête amont : calcul et règle de l'ISO/TR 12767 (+0,5 % pour r/d = 0,001, environ +5 % pour 0,01)."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    fig, a = plt.subplots(figsize=(COL, 2.45)); x = np.geomspace(3e-4, 0.025, 60); k = x <= 0.01
    a.plot(x[k], 500*x[k], label="ISO/TR 12767 : 500 r/d", **{**NORME, "color": ENCRE}); a.plot(x[~k], 500*x[~k], color=ENCRE, lw=0.8, ls=(0, (1.5, 2)))
    for (pl, q), m in zip(sorted(S["usure"].items(), key=lambda v: A.PLAQUES[v[0]]), "soD"):
        P = q["points"]
        if P:
            a.plot([d["r_d"] for d in P], [100*d["dC"] for d in P], "-", marker=m, color=TEINTE[pl], ms=4.4, mec="white", mew=0.5, label=f"calcul, β = {fr(A.PLAQUES[pl], 3)}")
    a.axvline(4e-4, color=AXE, lw=0.8); a.text(4.3e-4, 7.5, "arête vive\nselon la norme", fontsize=6.5, color=ENCRE2, va="top")
    a.set(xscale="log", yscale="log", xlim=(3e-4, 0.025), ylim=(0.1, 15), xlabel="rayon de l'arête amont r/d"); a.set_title("augmentation du coefficient de décharge (%)")
    f = FuncFormatter(lambda v, _: f"{v:g}".replace(".", ","))
    for ax, L in ((a.xaxis, (5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2)), (a.yaxis, (0.1, 0.2, 0.5, 1, 2, 5, 10))):
        ax.set_major_locator(FixedLocator(L)); ax.set_major_formatter(f); ax.set_minor_locator(NullLocator())
    a.legend(loc="lower right"); sauver(fig, "arete_usee")


def epaisseur():
    """Longueur de l'alésage droit : calcul (rapporté à e = 0,02 D) et essais relevés dans l'ISO/TR 12767 (beta = 0,5)."""
    fig, a = plt.subplots(figsize=(COL, 2.3)); I = A.lire_csv("isotr12767_epaisseur.csv")
    a.axvspan(0.005, 0.02, color=AXE, alpha=0.25, lw=0); a.text(0.0125, 0.45, "domaine\nde la norme", fontsize=6.5, color=ENCRE2, ha="center", va="center")
    a.plot(I["Ee_D"], I["variation_C_pourcent"], "o", mfc="white", mec=ENCRE, mew=0.9, ms=4.4, label="essais, β = 0,5 (ISO/TR 12767)")
    for L, nom, c, m in ((S["epaisseur"], "calcul, β = 0,495", BLEU, "o"), (S["epaisseur_1B"], "calcul, β = 0,217", TEINTE["1B"], "s")):
        P = sorted([(q["e"], 100*q["dC"]) for q in L if not q.get("E")] + [(0.02, 0.0)])
        if len(P) > 1:
            a.plot(*zip(*P), "-", marker=m, color=c, ms=4.2, mec="white", mew=0.5, label=nom)
    ch = [q for q in S["epaisseur"] if q.get("E")]
    if ch:
        a.plot([ch[0]["e"]], [100*ch[0]["dC"]], "^", color=ORANGE, ms=5.5, mec="white", mew=0.5, label="calcul, alésage 0,01 D\net chanfrein à 45°")
    a.axhline(0, color=AXE, lw=0.8, zorder=1); a.set(xlim=(0, 0.135), ylim=(-0.4, 1.3), xlabel="longueur de l'alésage droit e/D"); a.set_title("variation du coefficient de décharge (%)")
    a.legend(loc="upper left", bbox_to_anchor=(0.155, 1.0)); virgules(a); sauver(fig, "epaisseur")


def detente():
    fig, a = plt.subplots(figsize=(COL, 2.4)); x = np.linspace(0, 0.38, 60)
    for pl, c, m in (("3B", BLEU, "o"), ("1B", ORANGE, "s"), ("6B", VERT, "D")):
        L = [d for d in S["detente"] if d["plaque"] == pl and d["niveau"] == "g"]; y = R.detente(A.PLAQUES[pl], x)
        if L:
            a.plot(x[x <= .25], y[x <= .25], color=c, lw=1.0); a.plot(x[x >= .25], y[x >= .25], color=c, lw=0.8, ls=(0, (2, 2))); a.plot([d["dpp1_DD2"] for d in L], [d["eps_DD2"] for d in L], m, color=c, ms=4.6, mec="white", mew=0.5, label=f"calcul, β = {fr(A.PLAQUES[pl], 3)}")
    a.plot([], [], color=ENCRE2, lw=1, label="ISO 5167-2 (tireté : hors domaine)"); a.set(xlabel="Δp/p$_1$", xlim=(0, 0.4)); a.set_title("facteur de détente ε de l'air"); a.legend(loc="lower left"); virgules(a); sauver(fig, "detente")


def abaque():
    """À gauche, les six courbes dans l'eau ; à droite, C en fonction d'un nombre de Reynolds tiré de la pression lue (lecture sans itération)."""
    import debit
    fig, (a, z) = plt.subplots(1, 2, figsize=(PLEIN, 3.1), gridspec_kw=dict(wspace=0.24)); x = np.geomspace(5e3, 1e6, 80); bouts = []; T = debit.Table("DD2")
    for pl, b in A.PLAQUES.items():
        (R1, p1), (R2, p2) = branche(pl, "laminaire", "Re", "dp_DD2"), branche(pl, "sst", "Re", "dp_DD2"); Re, dp = np.r_[R1, R2], np.r_[p1, p2]; c = TEINTE[pl]
        a.plot(debit_eau(Re), kpa(Re, dp), "-", marker="o", color=c, lw=1.1, ms=3.0, mec="white", mew=0.4); i = np.argmax(Re); bouts.append((debit_eau(Re[i]), kpa(Re[i], dp[i]), b))
        k = x >= R.re_min_iso(b); a.plot(debit_eau(x[k]), kpa(x[k], R.dp_reduit(b, R.rhg(b, x[k]))), color=ENCRE, lw=0.7, ls=(0, (6, 4)), zorder=5)
        u = np.geomspace(1, 1e6, 240); C = np.array([debit.coefficient(T, b, v, "DD2", D)[0] for v in u]); z.plot(u/C, C, color=c, lw=1.2, label=f"β = {fr(b, 3)}")
    a.plot([], [], color=BLEU, marker="o", ms=3.0, label="calcul"); a.plot([], [], color=ENCRE, lw=0.7, ls=(0, (6, 4)), label="ISO 5167-2, dans son domaine"); a.legend(loc="upper left")
    a.set(xscale="log", yscale="log", xlabel="débit d'eau à 20 °C (m³/h), conduite DN 100"); a.set_title("pression différentielle (kPa)"); a.set_ylim(2e-9, 1e6); a.set_xlim(1.5e-4, 1.2e4); fig.canvas.draw()
    y = [np.log10(q[1]) for q in bouts]; h = 14.7*7.6/(a.get_window_extent().height*72/fig.dpi)     # étiquettes écartées d'au moins une ligne
    for _ in range(500):
        for i in range(1, len(y)):
            if y[i - 1] - y[i] < h:
                m = 0.5*(y[i - 1] + y[i]); y[i - 1], y[i] = m + 0.5*h, m - 0.5*h
    for (q, v, b), w in zip(bouts, y):
        a.annotate(f"β = {fr(b, 3)}", (q, v), xytext=(700, 10**w), textcoords="data", fontsize=6.5, va="center", arrowprops=dict(arrowstyle="-", color=AXE, lw=0.5, shrinkA=0, shrinkB=2))
    z.set(xscale="log", xlim=(3, 2e6), ylim=(0.1, 0.92), xlabel="Re$_Δ$, tiré de la pression lue (équation du texte)"); z.set_title("coefficient C (prises D et D/2)"); z.legend(loc="lower right", ncol=2); virgules(z, x=False); sauver(fig, "abaque")


TOUTES = dict(laminaire=laminaire, config=config, maillage=maillage, courbe=courbe, coefficient=coefficient, champs=champs, pression=pression, famille=famille, perte=perte, modeles=modeles, usure=usure, epaisseur=epaisseur, detente=detente, abaque=abaque)
if __name__ == "__main__":
    for n in sys.argv[1:] or TOUTES:
        try:
            TOUTES[n]()
        except Exception as ex:                                        # données pas encore calculées
            print(f"figure {n} impossible : {type(ex).__name__} {ex}")
