#!/usr/bin/env python3
"""
figures.py -- figures de l'article (PDF vectoriel dans rapport_latex/figures, PNG dans figures).

    python3 figures.py [nom ...]        sans argument : toutes
"""
import json
import os
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
from style import *                                                   # noqa: E402,F403
import entrees as E                                                   # noqa: E402
import foam as F                                                      # noqa: E402
import maillage as M                                                  # noqa: E402
import validation as V                                                # noqa: E402

REF, DON = os.path.join(RACINE, "donnees", "reference"), os.path.join(RACINE, "donnees")


def ref(nom):
    return np.loadtxt(os.path.join(REF, nom + ".csv"), delimiter=",")


def don(nom):
    return json.load(open(os.path.join(DON, nom + ".json")))


def dispo(noms):
    return [n for n in noms if F_ok(n)]


def F_ok(n):
    """Vrai si le calcul a des résultats ; sinon le signale, car la figure sera tracée sans lui."""
    c = os.path.join(F.CALCULS, n); ok = os.path.isdir(c) and any(float(t) > 0 for t in F.instants(c))
    if not ok:
        print(f"   courbe absente : {n}, calcul non lancé ici")
    return ok


# ---------------------------------------------------------------------------
VCAS = (("V_kEpsilon", "k-ε, lois de paroi", BLEU, "-"), ("V_kOmegaSST", "k-ω SST, lois de paroi", ORANGE, (0, (5, 1.5))),
        ("V_SST_basRe", "k-ω SST, sous-couche résolue", VERT, (0, (3, 1.2, 1, 1.2))))
VSANS = (("V_SST_sansLimiteur", "k-ω SST, sans limiteur de $\\nu_t$", GRIS, (0, (1.2, 1.2))),)


def validation_profils():
    """U et W normales à la paroi, quatre stations du diffuseur."""
    xs = (25, 100, 250, 405); mods = [c for c in VCAS if F_ok(c[0])]
    C = {m[0]: F.Ercoftac(m[0]) for m in mods}
    fig, ax = plt.subplots(2, 4, figsize=(PLEIN, 3.15), sharey="row", sharex="col", gridspec_kw=dict(wspace=0.10, hspace=0.12))
    for j, x in enumerate(xs):
        y, U, W, _, _ = V.mesures(x); yc = np.linspace(0.0008, y.max()*1.02, 260)
        for i, (q, mes) in enumerate((("U", U), ("W", W))):
            a = ax[i, j]
            for m, n, c, ls in mods:
                u, w, _ = C[m].station(x*1e-3, yc)
                a.plot(yc*1e3, (u if q == "U" else w)/V.U0, color=c, ls=ls, label=n)
            a.plot(y*1e3, mes/V.U0, label="mesures", **MESURE)
            virgules(a)
        ax[0, j].set_title(f"x = {x} mm"); ax[1, j].set_xlabel("y (mm)")
        ax[0, j].set_xlim(0, y.max()*1e3*1.03)
    ax[0, 0].set_ylabel("$U/U_0$"); ax[1, 0].set_ylabel("$W/U_0$"); ax[0, 0].set_ylim(0, 1.08); ax[1, 0].set_ylim(-0.06, 0.68)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.03))
    sauver(fig, "validation_profils")


def validation_cp():
    """Pression pariétale et frottement le long du diffuseur."""
    mods = [c for c in VCAS + VSANS if F_ok(c[0])]
    fig, ax = plt.subplots(2, 1, figsize=(COL, 3.5), sharex=True, gridspec_kw=dict(hspace=0.12, height_ratios=(1.15, 1)))
    xm, cm = V.cp_mesure().T; tm = V.cisaillement()
    r0 = np.interp(-14, xm, cm)
    for m, n, col, ls in mods:
        c = F.Ercoftac(m); x, cp = c.cp_paroi(); p0 = np.interp(-0.014, x, cp)
        ax[0].plot(x*1e3, p0 - cp, color=col, ls=ls, label=n)
        tx, tt = c.tau(); ax[1].plot(x*1e3, np.hypot(tx, tt)*1e3, color=col, ls=ls)
    ax[0].plot(xm, r0 - cm, label="mesures", **MESURE); ax[1].plot(tm[:, 0], np.hypot(tm[:, 1], tm[:, 2])*1e3, **MESURE)
    # récupération idéale, écoulement uniforme
    x = np.linspace(0, 510, 100); R1 = M.R0E + x*1e-3*np.sin(np.radians(10))
    ax[0].set_ylabel("récupération $(p-p_{-14})/\\frac{1}{2}\\rho U_0^2$"); ax[1].set_ylabel("$\\tau_w/\\rho U_0^2$ ($\\times 10^{3}$)")
    ax[1].set_xlabel("abscisse le long de la paroi x (mm)"); ax[0].set_ylim(-0.1, 1.0); ax[1].set_ylim(0, 4.8); ax[1].set_xlim(-30, 515)
    ax[0].legend(loc="lower right", fontsize=6); virgules(ax[0]); virgules(ax[1])
    sauver(fig, "validation_cp")


def geometrie():
    """Coupe méridienne (maillage en haut, repères en bas) et section droite du maillage 3D."""
    from matplotlib.collections import LineCollection
    f = 0.8; ann, zc, rc = M.nappe_flindt(f); Rp, zent = M.paroi_flindt(), M.entree_flindt()
    fig, ax = plt.subplots(1, 2, figsize=(PLEIN, 2.15), gridspec_kw=dict(width_ratios=(2.78, 1), wspace=0.10))
    a = ax[0]; L = []
    L += [ann[i] for i in range(ann.shape[0])] + [ann[:, j] for j in range(ann.shape[1])]
    e = np.linspace(0, 1, round(8*f) + 1)
    L += [np.c_[np.full(len(e), z), r*e] for z, r in zip(zc, rc)] + [np.c_[zc, rc*k] for k in e]
    a.add_collection(LineCollection(L, lw=0.22, colors="#8aa4c0", rasterized=False))
    r = np.linspace(M.A_[1], M.B_[1], 80); z = np.linspace(M.B_[0], M.ZFIN, 300); trait = dict(color=ENCRE, lw=1.0)
    for s in (1, -1):
        a.plot(z, s*Rp(z), **trait); a.plot([M.A_[0], M.C_[0], M.C_[0]], [s*M.A_[1], s*M.C_[1], 0], **trait)
        a.plot(zent(r), s*r, color=BLEU, lw=1.4)
    a.axhline(0, color=ENCRE2, lw=0.5, ls=(0, (8, 2, 1.5, 2)))
    for x, n in ((M.ZS1, "section S1"), (M.ZS2, "section S2"), (M.ZCONE, "fin du cône")):
        a.plot([x, x], [-Rp(x), 0], color=ENCRE2, lw=0.7, ls=(0, (4, 2))); a.text(x + 0.05, -0.52, n, rotation=90, ha="left", va="center", fontsize=6)
    for x in (1.50, 2.42):
        a.plot([x], [-Rp(x)], marker="o", ms=4.2, mfc=ORANGE, mec="white", mew=0.6, zorder=5)
        a.annotate("", (x, -Rp(x) - 0.04), (1.96, -1.60), arrowprops=dict(arrowstyle="-", lw=0.5, color=ENCRE2))
    a.text(1.96, -1.62, "capteurs de pression", fontsize=6.5, ha="center", va="top")
    a.annotate("sortie de roue", (float(zent(0.80)), -0.80), (0.28, -1.22), fontsize=6.5, ha="center", va="center", arrowprops=dict(arrowstyle="-", lw=0.5, color=ENCRE2))
    a.text(0.30, 0, "moyeu", fontsize=6.5, ha="right", va="center", bbox=dict(fc="white", ec="none", pad=0.8))
    a.text(5.0, -0.72, "coude équivalent", fontsize=6.5, ha="center", va="center")
    a.annotate("", (1.15, -0.45), (0.80, -0.38), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=BLEU, mutation_scale=7))
    a.set_aspect("equal"); a.set_xlim(-0.35, 7.45); a.set_ylim(-1.95, 1.5); a.grid(False); a.set_xlabel("z/R"); a.set_ylabel("r/R"); virgules(a)
    b = ax[1]; n, m = round(20*f), max(3, round(4*f)); C, K = M.coeur(n, m, 1.0)
    zs = M.ZS1; i = np.argmin(abs(ann[:, -1, 0] - 2.3)); rr = ann[i, :, 1]; r0 = rr[0]; th = 2*np.pi*np.arange(4*n + 1)/(4*n) - 0.75*np.pi
    L = [C[k]*r0 for k in range(n + 1)] + [C[:, k]*r0 for k in range(n + 1)] + [np.vstack([K[k], K[k][:1]])*r0 for k in range(m + 1)] + [K[:, k]*r0 for k in range(4*n)]
    L += [np.c_[x*np.cos(th), x*np.sin(th)] for x in rr] + [np.array([[rr[0]*np.cos(q), rr[0]*np.sin(q)], [rr[-1]*np.cos(q), rr[-1]*np.sin(q)]]) for q in th]
    b.add_collection(LineCollection(L, lw=0.22, colors="#8aa4c0")); b.plot(rr[-1]*np.cos(th), rr[-1]*np.sin(th), **trait)
    b.set_aspect("equal"); b.set_xlim(-1.28, 1.28); b.set_ylim(-1.28, 1.28); b.axis("off")
    ax[0].set_title("(a) coupe méridienne"); b.set_title("(b) section droite", loc="center")
    sauver(fig, "geometrie")


def debit():
    """Plage de fonctionnement : essai sur l'aspirateur complet, cône seul calculé, vitesse sur l'axe."""
    D, K = don("debit"), don("criticite"); fc = K["phi_c"]
    def s(suf, g):
        L = [(v["phi"], g(v)) for n, v in D.items() if (n.count("_") == 1 if not suf else n.endswith(suf))
             and v["res_U"] < 1e-4]                                     # calculs non convergés écartés
        return np.array(sorted(L)).T
    fig, ax = plt.subplots(3, 1, figsize=(COL, 4.8), sharex=True, gridspec_kw=dict(hspace=0.32))
    m = ref("flindt_recuperation_mesuree"); a = ax[0]
    a.plot(m[:, 0], m[:, 1], color=ENCRE, lw=0.8, marker="o", ms=2.9, mfc="white", mec=ENCRE, mew=0.7, label="essai, aspirateur complet")
    a.set_ylabel("$\\chi$ mesuré"); a.set_title("(a) récupération de l'aspirateur complet (essai)")
    b = ax[1]
    for suf, c, ls, mk, lab in (("", BLEU, "-", "o", "k-ε"), ("_SST", ORANGE, (0, (5, 1.5)), "s", "k-ω SST"), ("_sansSwirl", GRIS, (0, (1.2, 1.2)), "D", "k-ε, sans rotation")):
        x, y = s(suf, lambda v: v["cone"]["chi_p"]); b.plot(x, y, color=c, ls=ls, marker=mk, ms=3.2, mec="white", mew=0.5, label=lab)
    b.set_ylabel("$\\chi_p$ du cône"); b.set_title("(b) récupération du cône seul (calcul)"); b.legend(loc="upper right", fontsize=6)
    c_ = ax[2]
    for suf, c, ls, mk in (("", BLEU, "-", "o"), ("_SST", ORANGE, (0, (5, 1.5)), "s")):
        x, y = s(suf, lambda v: v["axe_min"]); c_.plot(x, y, color=c, ls=ls, marker=mk, ms=3.2, mec="white", mew=0.5)
    c_.axhline(0, color=AXE, lw=0.8); c_.set_ylabel("$V_z$ min. sur l'axe / débitante"); c_.set_title("(c) vitesse minimale sur l'axe du cône")
    c_.set_xlabel("coefficient de débit $\\varphi$"); c_.set_xlim(0.337, 0.413)
    for q in ax:
        q.axvline(fc, color=ENCRE2, lw=0.9, ls=(0, (6, 4))); virgules(q)
    ax[0].text(fc - 0.0012, ax[0].get_ylim()[0] + 0.05*np.ptp(ax[0].get_ylim()), "état critique\n$\\varphi_c$ = " + fr(fc, 3), fontsize=6, ha="right", va="bottom")
    sauver(fig, "debit")


def carte():
    """Récupération d'un cône de longueur 3 R selon son demi-angle et le débit."""
    D = don("carte"); phis = sorted({v["phi"] for v in D.values() if v["swirl"] > 0})
    fig, ax = plt.subplots(figsize=(COL, 2.5)); coul = [RAMPE[k] for k in (250, 350, 550, 700)]
    for phi, c in zip(phis, coul):
        x, y, S = np.array(sorted((v["demi_angle"], v["cone"]["chi_m"], v["S"]) for v in D.values() if v["swirl"] > 0 and v["phi"] == phi)).T
        ax.plot(x, y, color=c, marker="o", mec="white", mew=0.5, label=f"$\\varphi$ = {fr(phi, 3)} (S = {fr(S[0])})")
    x, y = np.array(sorted((v["demi_angle"], v["cone"]["chi_m"]) for v in D.values() if v["swirl"] == 0)).T
    ax.plot(x, y, color=GRIS, ls=(0, (1.2, 1.2)), marker="D", ms=3, mec="white", mew=0.5, label="sans rotation")
    f = os.path.join(DON, "carteSST.json")
    if os.path.exists(f):                                              # contrôle : SST à sous-couche résolue
        S = json.load(open(f)); lab = "SST, sous-couche résolue"
        for v in S.values():
            cc = GRIS if v["swirl"] == 0 else coul[phis.index(v["phi"])]
            ax.plot(v["demi_angle"], v["cone"]["chi_m"], ls="none", marker="s", ms=5, mfc="none", mec=ENCRE if v["swirl"] == 0 else cc, mew=0.9, zorder=5, label=lab); lab = None
    ax.set_xlabel("demi-angle du cône (°)"); ax.set_ylabel("récupération moyenne $\\chi_m$"); ax.legend(loc="lower right"); virgules(ax)
    sauver(fig, "carte")


def _torche(nom):
    return json.load(open(os.path.join(DON, f"torche_{nom}.json")))


def ldv():
    """Vitesses moyennes en S1 et S2 à phi = 0,26 : mesures LDV, calcul axisymétrique, calcul 3D."""
    import exploitation as X
    Vr = E.vref(E.N_PL); c = X.Flindt2D("P_kEpsilon"); T = _torche("T_SAS")
    fig, ax = plt.subplots(1, 4, figsize=(PLEIN, 2.15), gridspec_kw=dict(wspace=0.30))
    for j, (s, z) in enumerate((("S1", M.ZS1), ("S2", M.ZS2))):
        o = c.section(z); d = T[s]
        for i, (q, nom, v2, v3) in enumerate((("axiale", "$V_z$", o.vz, d["vz"]), ("tangentielle", "$V_\\theta$", o.vt, d["vt"]))):
            a = ax[2*j + i]; m = ref(f"flindt_phi026_LDV_{s}_{q}"); p = ref(f"flindt_phi026_CFD2008_{s}_{q}_sansSRM")
            a.plot(np.abs(m[:, 0]), np.abs(m[:, 1]) if q == "tangentielle" else m[:, 1], label="mesures LDV", **MESURE)
            a.plot(p[:, 0], p[:, 1], color=GRIS, ls=(0, (1.2, 1.2)), label="calcul 2D publié")
            a.plot(o.r/X.R, v2/Vr, color=BLEU, label="2D, k-ε"); a.plot(d["r"], np.array(v3)/Vr, color=ORANGE, ls=(0, (5, 1.5)), label="3D, SST-SAS, moyenne")
            a.axhline(0, color=AXE, lw=0.8); a.set_xlim(0, float(M.paroi_flindt()(z))*1.01); a.set_ylim(-0.16, 0.43); virgules(a)
            a.set_title(f"({'abcd'[2*j + i]}) {s}, {nom}"); a.set_xlabel("r/R")
    ax[0].set_ylabel("vitesse / $\\sqrt{2gH}$")
    h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.10)); sauver(fig, "ldv")


def pression():
    """Signaux pariétaux du calcul 3D, spectres, et amplitudes en moyenne de phase comparées à l'essai."""
    import torche as T
    n = "T_SAS"; d = _torche(n); cm2 = d["haut"]["cm2"]; t0 = d["haut"]["t0"]
    fig, ax = plt.subplots(1, 3, figsize=(PLEIN, 2.25), gridspec_kw=dict(wspace=0.22, width_ratios=(1.45, 1, 1.05)))
    t, P = T.serie(n, "paroiBas", "p"); P = (P - P[t > t0*T.TN].mean(0))/cm2; x = t/T.TN; m = x > x[-1] - 32; a = ax[0]
    for j, c in enumerate((250, 350, 550, 700)):
        a.plot(x[m], P[m, j], color=RAMPE[c], lw=0.75, label=f"{90*j}°")
    a.set_xlabel("temps (tours de roue)"); a.set_title("(a) $C_p$ aux quatre capteurs, z = 2,42 R")
    a.legend(loc="upper center", ncol=4, columnspacing=0.9, handlelength=1.3); y = np.abs(P[m]).max(); a.set_ylim(-1.15*y, 1.45*y); a.set_xlim(x[m][0], x[-1]); virgules(a)
    b = ax[1]; k = x > t0; s, A = T.decomposer(P[k]); dt = np.median(np.diff(t))
    f, sp = T.spectre(A, dt); g = f > 0; b.plot(f[g]*T.TN, sp[g], color=BLEU, label="tournante"); f, sp = T.spectre(s, dt); b.plot(f*T.TN, sp, color=ORANGE, ls=(0, (5, 1.5)), label="synchrone")
    b.axvline(0.30, color=ENCRE2, lw=0.8, ls=(0, (6, 4))); b.set_xlim(0, 1.2); b.set_ylim(0, 1.32*b.get_ylim()[1]); b.text(0.33, b.get_ylim()[1]*0.97, "essai, 0,30 n", fontsize=6, va="top"); b.legend(loc="upper right", bbox_to_anchor=(1.0, 0.90))
    b.set_xlabel("fréquence / n"); b.set_title("(b) spectres de $C_p$, z = 2,42 R"); b.yaxis.set_major_locator(plt.MultipleLocator(0.05)); virgules(b)
    c = ax[2]; import csv
    L = [l for l in csv.reader(open(os.path.join(REF, "flindt_phi026_pression_parietale.csv"))) if l and not l[0].startswith("#")]
    for i, (niv, q) in enumerate((("1.50", d["haut"]), ("2.42", d["bas"]))):
        for j, l in enumerate([l for l in L if l[0] == niv]):
            x0 = i*6 + j; c.plot([x0, x0], [float(l[2]), float(l[3])], color=ENCRE, lw=1.1, marker="_", ms=5, label="essai, quatre capteurs" if i + j == 0 else None)
        lo, hi = min(q["phase_min"]), max(q["phase_max"])
        c.plot([i*6 + 4.1]*2, [lo, hi], color=BLEU, lw=3.2, solid_capstyle="butt", label="calcul 3D" if i == 0 else None)
    c.axhline(0, color=AXE, lw=0.8); c.set_xticks([2, 8], ["z = 1,50 R", "z = 2,42 R"]); c.set_title("(c) $C_p$ en moyenne de phase"); c.grid(axis="x", visible=False)
    c.legend(loc="lower left"); virgules(c, x=False); lo, hi = c.get_ylim(); c.set_ylim(lo - 0.30*(hi - lo), hi); sauver(fig, "pression")


# calculs 3D sans jet, placés sur l'échelle de temps du calcul de référence : instant de départ (tours), couleur = pas de temps
CHRONO = (("T_SAS", 0, "référence, pas de 6°", BLEU, "-"), ("T_SAS_temoin", 68, "", BLEU, "-"),      # témoin : la référence, prolongée
          ("T_SAS_retour6", 82, "pas de 3°, puis retour à 6°", BLEU, (0, (4, 1.4))),
          ("T_SAS_2boucles", 68, "pas de 6°, deux boucles", BLEU, (0, (1.3, 1.2))),
          ("T_SAS_dt3", 40, "pas de 3°", ORANGE, "-"), ("T_SAS_dt3b", 68, "pas de 3°, second départ", ORANGE, (0, (1.3, 1.2))),
          ("T_SAS_fin", 40, "maillage fin, pas de 6°", GRIS, "-"), ("T_SAS_fin_dt3", 68, "maillage fin, pas de 3°", GRIS, (0, (1.3, 1.2))),
          ("T_DES_dt3", 68, "DES, pas de 3°", VERT, "-"))


def chronologie():
    """Amplitude de la torche au niveau bas selon le temps : calcul de référence et calculs de contrôle qui en repartent."""
    import analyse3d as A
    import torche as T
    fig, a = plt.subplots(figsize=(PLEIN, 1.95))
    for nom, d0, lab, col, ls in CHRONO:
        if not os.path.isdir(os.path.join(F.CALCULS, nom, "postProcessing", "paroiBas")):
            print(f"   courbe absente : {nom}, calcul non lancé ici"); continue
        t, P = T.serie(nom, "paroiBas", "p"); x = t/T.TN; n1 = round(1/np.median(np.diff(x))); cm2 = 0.5*(F.params(nom)["Q"]/(np.pi*T.R**2))**2
        if x[-1] < 6:
            continue                                                 # calcul à peine commencé
        _, C = T.decomposer((P - P.mean(0))/cm2); y = A.lisser(np.abs(C), 2*n1); m = (x > (12 if d0 == 0 else x[0] + 1)) & (x < x[-1] - 1)
        a.plot(x[m] + d0, y[m], color=col, ls=ls, label=lab or None, zorder=2 if col == GRIS else 3)
    if not a.lines:
        raise OSError("aucun calcul 3D")
    a.set_xlabel("temps depuis le début du calcul de référence (tours de roue)"); a.set_title("amplitude de la composante tournante à z = 2,42 R ($C_p$)"); a.set_ylim(0); a.margins(x=0.01); virgules(a)
    h, l = a.get_legend_handles_labels(); fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.16), columnspacing=1.6); sauver(fig, "chronologie")


ETA_PL = 0.835                       # rendement mesuré à phi = 0,26 (Ciocan et al., 2007), pour le jet pris en amont


def jet():
    """Jet axial par le moyeu (calculs 2D) : charge en sortie de roue, zone morte, charge de buse, bilan net."""
    D = don("jet"); r0 = don("charge2d")["P_kEpsilon"]
    fig, ax = plt.subplots(1, 4, figsize=(PLEIN, 1.95), gridspec_kw=dict(wspace=0.27))
    for nom, rj, c, ls, mk in (("large", 0.1701, BLEU, "-", "o"), ("etroit", 0.1205, ORANGE, (0, (5, 1.5)), "s")):
        L = sorted((v["jet"], v["h1"], v["recirc"], v["hjet"], v["pw"][2]) for n, v in D.items() if n.endswith(nom))
        x, h1, rec, hj, pw = np.array([(0, r0["h1"], r0["recirc"], np.nan, r0["pw"][2])] + L).T
        kw = dict(color=c, ls=ls, marker=mk, ms=3.2, mec="white", mew=0.5, label=f"buse r = {fr(rj)} R")
        g = r0["h1"] - h1
        ax[0].plot(100*x, 100*h1, **kw); ax[1].plot(100*x, rec, **kw); ax[2].plot(100*x[1:], 100*hj[1:], **kw)
        ax[3].plot(100*x, 100*(g - x*np.nan_to_num(hj)), **kw)                              # pompé depuis l'aval, pompe idéale
        ax[3].plot(100*x, 100*(g - x*ETA_PL)/(1 + x), color=c, ls=(0, (1.2, 1.2)), marker=mk, ms=3.2, mfc="white", mec=c, mew=0.8)  # pris en amont
        if nom == "large":
            ax[2].fill_between([0, 13], [100*pw[1:].min()]*2, [100*pw[1:].max()]*2, color=GRILLE, lw=0, zorder=0)
            ax[2].text(12.5, -1.1, "pression pariétale\nen fin de cône", fontsize=5.8, va="top", ha="right")
    ax[2].set_yscale("symlog", linthresh=10); ax[2].set_ylim(-5.5, 400)
    from matplotlib.ticker import FixedLocator
    ax[2].yaxis.set_major_locator(FixedLocator([0, 5, 10, 30, 100, 300]))
    ax[3].axhline(0, color=AXE, lw=0.8); ax[3].set_ylim(-8.5, 1.5)

    from matplotlib.lines import Line2D
    for a, s in zip(ax, ("(a) charge en sortie\nde roue $h_1$ (% gH)", "(b) recirculation\nsur l'axe (longueur / R)", "(c) charge exigée\npar la buse (% gH)", "(d) gain net (points\nde rendement)")):
        a.set_xlabel("débit du jet (% de Q)"); a.set_title(s); a.set_xlim(-0.5, 12.7); virgules(a)
    h, l = ax[0].get_legend_handles_labels()
    h += [Line2D([], [], color=ENCRE2), Line2D([], [], color=ENCRE2, ls=(0, (1.2, 1.2)))]; l += ["(d) jet pompé depuis l'aval", "(d) jet pris en amont"]
    fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.20)); sauver(fig, "jet")


def _rendu_torche(nom, fichier, piso=None):
    """Isosurface de pression du dernier instant (image PNG), vue de côté ; retourne la pression d'isosurface."""
    import pyvista as pv
    if not F_ok(nom):
        raise OSError(f"{nom} sans résultats")
    cas = os.path.join(F.CALCULS, nom); open(os.path.join(cas, "rendu.foam"), "w").close()
    r = pv.OpenFOAMReader(os.path.join(cas, "rendu.foam")); r.set_active_time_value(r.time_values[-1])
    r.enable_all_cell_arrays(); r.cell_to_point_creation = True
    m = r.read()["internalMesh"]; m = m.clip_box((-1, 1, -1, 1, 0.0, 3.0*E.RCOL), invert=False)
    zc = m.cell_centers().points[:, 2]; p = np.asarray(m.cell_data["p"])
    if piso is None:
        piso = float(np.percentile(p[(zc > 0.65*E.RCOL) & (zc < 2.6*E.RCOL)], 3.5))
    iso = m.contour([piso], scalars="p")
    peau = m.extract_surface(algorithm="dataset_surface").compute_normals(cell_normals=True, point_normals=False)
    peau = peau.extract_cells(np.flatnonzero(np.abs(peau.cell_data["Normals"][:, 2]) < 0.97))      # sans les plans de coupe
    paroi = peau.extract_feature_edges(boundary_edges=True, feature_angle=25)
    pl = pv.Plotter(off_screen=True, window_size=(1500, 1500)); pl.set_background("white")
    pl.add_mesh(peau, color="#c9d6e3", opacity=0.14, smooth_shading=True)
    pl.add_mesh(iso, color=BLEU, smooth_shading=True, specular=0.25, ambient=0.25)
    pl.add_mesh(paroi, color="#8aa4c0", line_width=1.2)
    pl.camera_position = [(1.30, -0.60, 0.33), (0.0, 0.0, 0.33), (0, 0, -1)]          # roue en haut, écoulement vers le bas
    pl.camera.zoom(1.25); pl.enable_anti_aliasing("ssaa")
    pl.screenshot(fichier); pl.close(); os.remove(os.path.join(cas, "rendu.foam"))
    return piso


def torche3d():
    """(a) Torche du calcul 3D : isosurface de pression ; (b) vitesse axiale moyenne dans le plan méridien, centre de la torche et PIV."""
    import torche as T
    import matplotlib.image as mpimg
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    n = "T_SAS"; d = _torche(n); png = os.path.join(RACINE, "figures", "_torche3d.png")
    piso = _rendu_torche(n, png, -9.0); cm2 = d["haut"]["cm2"]
    fig, ax = plt.subplots(1, 2, figsize=(PLEIN, 2.75), gridspec_kw=dict(width_ratios=(1, 2.15), wspace=0.08))
    im = mpimg.imread(png); h, w = im.shape[:2]; k = np.argwhere(im[..., :3].min(-1) < 0.97); (y0, x0), (y1, x1) = k.min(0), k.max(0)
    ax[0].imshow(im[max(0, y0 - 10):y1 + 10, max(0, x0 - 10):x1 + 10]); ax[0].axis("off")
    ax[0].set_title(f"(a) isosurface $p/(\\rho C_m^2/2)$ = {fr(piso/cm2, 1)}")
    c = T.coupe(n, "meridienne"); m = c["t"] > d["haut"]["t0"]*T.TN; x, z = c["c"][:, 0]/E.RCOL, c["c"][:, 2]/E.RCOL
    uz = c["U"][m][..., 2].mean(0)/E.vref(E.N_PL); s = (z < 3.4)
    cmap = LinearSegmentedColormap.from_list("div", [ORANGE, "#f4f4f4", BLEU])
    b = ax[1]; tc = b.tricontourf(z[s], x[s], uz[s], levels=np.linspace(-0.12, 0.42, 28), cmap=cmap, norm=TwoSlopeNorm(0, -0.12, 0.42), extend="both")
    b.tricontour(z[s], x[s], uz[s], levels=[0], colors=ENCRE2, linewidths=0.7)
    Rp = M.paroi_flindt(); zz = np.linspace(M.B_[0], 3.4, 100)
    for sg in (1, -1):
        b.plot(zz, sg*Rp(zz), color=ENCRE, lw=1.0)
    C = np.array(d["centre"]); pv_ = ref("flindt_phi026_torche_PIV")
    b.fill_between(C[:, 0], C[:, 2], C[:, 3], color="white", alpha=0.55, lw=0); b.plot(C[:, 0], C[:, 1], color=ENCRE, lw=1.1, label="centre de la torche, calcul (médiane, quartiles)")
    b.plot(pv_[:, 0], pv_[:, 1], ls="none", marker="o", ms=3.4, mfc=VERT, mec="white", mew=0.6, label="centre du tourbillon, PIV")
    b.set_aspect("equal"); b.set_xlim(0.55, 3.4); b.set_ylim(-1.32, 1.32); b.set_xlabel("z/R"); b.set_ylabel("r/R"); b.grid(False); virgules(b)
    b.set_title("(b) vitesse axiale moyenne / $\\sqrt{2gH}$, plan méridien"); b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=6)
    cb = fig.colorbar(tc, ax=b, shrink=0.8, pad=0.02, ticks=[-0.1, 0, 0.1, 0.2, 0.3, 0.4]); cb.ax.tick_params(labelsize=6); cb.outline.set_linewidth(0.4)
    cb.ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: fr(v, 1)))
    sauver(fig, "torche3d")


JETS3D = (("T_SAS", 0.0, ENCRE2, (0, (5, 1.5)), "o"), ("T_J04", 0.04, RAMPE[250], "-", "s"), ("T_J06", 0.06, RAMPE[450], "-", "^"),
          ("T_J08", 0.08, RAMPE[700], "-", "D"))


def jet3d():
    """Jet axial en 3D (buse large) : vitesse sur l'axe, spectre de la composante tournante, amplitude de la torche, charge en sortie de roue."""
    import torche as T
    L = [c for c in JETS3D if os.path.exists(os.path.join(DON, f"torche_{c[0]}.json"))]
    fig, ax = plt.subplots(1, 4, figsize=(PLEIN, 2.2), gridspec_kw=dict(wspace=0.27, width_ratios=(1.25, 1.1, 1, 1)))
    vref = E.vref(E.N_PL)
    for nom, x, col, ls, mk in L:
        d = _torche(nom); t0 = d["haut"]["t0"]; lab = "sans jet" if x == 0 else f"jet {100*x:.0f} %"
        c = T.coupe(nom, "meridienne"); m = c["t"] > t0*T.TN; xx, zz = c["c"][:, 0]/E.RCOL, c["c"][:, 2]/E.RCOL
        axe = np.abs(xx) < 0.045; uz = c["U"][m][:, axe, 2].mean(0)/vref; zb = np.arange(0.7, 3.42, 0.06)
        k = np.digitize(zz[axe], zb) - 1; v = np.array([uz[k == i].mean() if (k == i).any() else np.nan for i in range(len(zb) - 1)])
        zc = 0.5*(zb[1:] + zb[:-1]); ok = np.isfinite(v); ax[0].plot(zc[ok], v[ok], color=col, ls=ls, label=lab)
        tt, P = T.serie(nom, "paroiBas", "p"); g = tt > t0*T.TN; P = (P[g] - P[g].mean(0))/d["bas"]["cm2"]
        _, A = T.decomposer(P); f, sp = T.spectre(A, np.median(np.diff(tt))); h = (f > 0)
        ax[1].plot(f[h]*T.TN, sp[h], color=col, ls=ls, label=lab)
        for niv, mf in (("haut", "white"), ("bas", col)):                 # barres : étendue sur des fenêtres glissantes de 14 tours
            y = d[niv]["tournante"]; y0, y1 = d[niv]["fenetres"]["tournante"]
            ax[2].errorbar(100*x, y, yerr=[[max(0, y - y0)], [max(0, y1 - y)]], ls="none", marker=mk, ms=4.2, mfc=mf, mec=col, mew=0.9,
                           ecolor=col, elinewidth=0.9, capsize=2)
        e = d["energies"]; ax[3].errorbar(100*x, 100*e["h1"], yerr=100*np.ptp(e["h1_blocs"])/2, color=col, marker=mk, ms=4.2, mec="white", mew=0.5, capsize=2, lw=0.9, zorder=4)
    for niv, ls in (("haut", (0, (1.2, 1.2))), ("bas", "-")):
        X = [100*c[1] for c in L]; Y = [_torche(c[0])[niv]["tournante"] for c in L]
        ax[2].plot(X, Y, color=GRIS, lw=0.8, ls=ls, zorder=1)
    D = don("jet"); r0 = don("charge2d")["P_kEpsilon"]
    J = sorted((v["jet"], v["h1"]) for n, v in D.items() if n.endswith("large")); x2, h2 = np.array([(0, r0["h1"])] + J).T
    ax[3].plot(100*x2, 100*h2, color=GRIS, lw=0.9, ls=(0, (1.2, 1.2)), marker="o", ms=2.4, mfc="white", mec=GRIS, mew=0.7, label="axisymétrique", zorder=2)
    a = ax[0]; a.axhline(0, color=AXE, lw=0.8); a.set_xlabel("z/R"); a.set_title("(a) vitesse moyenne\nsur l'axe / $\\sqrt{2gH}$")
    a.set_xlim(0.7, 3.4); virgules(a)
    b = ax[1]; b.set_xlim(0, 1.0); b.set_ylim(0); b.set_xlabel("fréquence / n"); b.set_title("(b) spectre tournant\nde $C_p$, z = 2,42 R"); virgules(b)
    from matplotlib.lines import Line2D
    c = ax[2]; c.set_xlabel("débit du jet (% de Q)"); c.set_title("(c) amplitude tour-\nnante moyenne ($C_p$)"); c.set_ylim(0, 1.27*c.get_ylim()[1]); c.set_xlim(-0.8, 8.8); virgules(c)
    c.legend([Line2D([], [], ls="none", marker="o", mfc="white", mec=ENCRE2), Line2D([], [], ls="none", marker="o", mfc=ENCRE2, mec=ENCRE2)], ["z = 1,50 R", "z = 2,42 R"], loc="upper right", bbox_to_anchor=(1.04, 1.02), handletextpad=0.1, fontsize=6)
    fig.legend([Line2D([], [], color=k[2], ls=k[3], marker=k[4], ms=4, mec="white", mew=0.5) for k in L], ["sans jet" if k[1] == 0 else f"jet de {100*k[1]:.0f} %" for k in L],
               loc="upper center", ncol=len(L), bbox_to_anchor=(0.5, 1.14), columnspacing=2.4)
    dd = ax[3]; dd.set_xlabel("débit du jet (% de Q)"); dd.set_title("(d) charge en sortie\nde roue $h_1$ (% gH)"); dd.set_xlim(-0.8, 8.8); virgules(dd)
    dd.legend([Line2D([], [], ls="none", color=ENCRE2, marker="o", ms=4, mec="white"), Line2D([], [], color=GRIS, ls=(0, (1.2, 1.2)), marker="o", ms=2.4, mfc="white", mec=GRIS)], ["3D, SST-SAS", "2D, k-ε"], loc="lower left", fontsize=6)
    sauver(fig, "jet3d")


def _rangee_iso(L, sortie):
    """Rangée d'isosurfaces de basse pression (dernier instant, même seuil) ; L : (calcul, titre)."""
    import matplotlib.image as mpimg
    L = [c for c in L if F_ok(c[0])]
    if not L:
        raise OSError("aucun calcul 3D")
    fig, ax = plt.subplots(1, len(L), figsize=(PLEIN, 1.72*4/max(4, len(L))), gridspec_kw=dict(wspace=0.04))
    for a, (nom, titre) in zip(np.atleast_1d(ax), L):
        png = os.path.join(RACINE, "figures", f"_iso_{nom}.png"); _rendu_torche(nom, png, -9.0); im = mpimg.imread(png)
        k = np.argwhere(im[..., :3].min(-1) < 0.97); (y0, x0), (y1, x1) = k.min(0), k.max(0)
        a.imshow(im[max(0, y0 - 10):y1 + 10:2, max(0, x0 - 10):x1 + 10:2]); a.axis("off"); a.set_title(titre, loc="center")
    sauver(fig, sortie)


def jet_iso():
    """Cœur de basse pression au dernier instant, sans jet puis avec un jet de 4, 6 et 8 % (même isosurface), et le jet de 8 % sur le maillage fin."""
    _rangee_iso([(n, "sans jet" if x == 0 else f"jet de {100*x:.0f} %") for n, x, *_ in JETS3D] + [("T_J08_fin_dt3", "8 %, maillage fin")], "jet_iso")


def etats_iso():
    """Cœur de basse pression au dernier instant des calculs sans jet : la torche, ou l'état éteint."""
    _rangee_iso([("T_SAS", "référence, 6°"), ("T_SAS_dt3", "pas de 3°"), ("T_SAS_2boucles", "6°, deux boucles"), ("T_DES_dt3", "DES, 3°"),
                 ("T_SAS_retour6", "retour à 6°"), ("T_SAS_fin_dt3", "maillage fin, 3°")], "etats_iso")


TOUTES = [geometrie, validation_profils, validation_cp, debit, carte, ldv, pression, chronologie, etats_iso, jet, torche3d, jet_iso, jet3d]

if __name__ == "__main__":
    v = sys.argv[1:]; manque = []
    for f in TOUTES:
        if not v or f.__name__ in v:
            try:
                f()
            except (OSError, IndexError, KeyError, ValueError) as e:   # figure tirée des champs d'un calcul non lancé ici
                manque.append(f.__name__); plt.close("all"); print(f"figure {f.__name__} : calcul absent ? {e!r}")
    sys.exit(f"figures non produites : {', '.join(manque)}" if manque else 0)
