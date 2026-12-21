#!/usr/bin/env python3
"""
analyse3d.py -- chiffres de la comparaison 3D (sections 5 et 6.4 du rapport), à partir des calculs dépouillés par torche.py.

    python3 analyse3d.py mesures [<calcul> ...]      écarts aux mesures LDV et PIV
    python3 analyse3d.py respiration [<calcul> ...]  modulation lente de la torche, creux de pression au plus fort du cycle
    python3 analyse3d.py position [<calcul> ...]     excentricité du cœur de la torche dans trois sections, au cours du temps
    python3 analyse3d.py turbulence [<calcul> ...]   part résolue des fluctuations, viscosité turbulente dans le cône
    python3 analyse3d.py bandes [<calcul> ...]       énergie des vitesses par bande de fréquence : torche ou turbulence fine ?
    python3 analyse3d.py jets                        torche et bilan énergétique selon le débit du jet
    python3 analyse3d.py tableau                     tableau LaTeX de tous les calculs 3D

Sans nom de calcul, tous les calculs 3D dépouillés sont traités.
"""
import json
import os
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import entrees as E                                                   # noqa: E402
import exploitation as X                                              # noqa: E402
import foam as F                                                      # noqa: E402
import maillage as M                                                  # noqa: E402
import torche as T                                                    # noqa: E402

RACINE = os.path.dirname(ICI)
DON = os.path.join(RACINE, "donnees")
VREF = E.vref(E.N_PL)                                                  # racine(2gH)
ETA = 0.835                                                            # rendement mesuré de la turbine à phi = 0,26
CAS = (("T_SAS", "Référence"), ("T_SAS_temoin", "Référence, prolongée"), ("T_SAS_fin", "Maillage fin"), ("T_SAS_2boucles", "Deux boucles PIMPLE"),
       ("T_SAS_dt3", "Pas de 3°"), ("T_SAS_dt3b", "Pas de 3°, second départ"), ("T_SAS_fin_dt3", "Pas de 3°, maillage fin"),
       ("T_DES_dt3", "Pas de 3°, DES"), ("T_SAS_retour6", "Retour au pas de 6°"), ("T_URANS", "\\sst{} sans SAS"),
       ("T_J04", "Jet de 4\\,\\%"), ("T_J06", "Jet de 6\\,\\%"), ("T_J08", "Jet de 8\\,\\%"),
       ("T_J08_fin_dt3", "Jet de 8\\,\\%, maillage fin"))
fr = lambda v, n=2: ("" if v >= 0 else "$-") + f"{abs(v):.{n}f}".replace(".", ",") + ("" if v >= 0 else "$")


def don(nom):
    return json.load(open(os.path.join(DON, f"{nom}.json")))


def existe(n):
    return os.path.exists(os.path.join(DON, f"torche_{n}.json"))


def ref(f):
    return np.loadtxt(os.path.join(DON, "reference", f"{f}.csv"), delimiter=",")


def interp(r, x, y):
    x, y = np.asarray(x, float), np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y)
    return np.interp(r, x[m], y[m])


# --------------------------------------------------------------------------- écarts aux mesures
def ecart_ldv(profils):
    """Écart quadratique (% de racine(2gH)) des vitesses axiale et tangentielle en S1 et S2, hors de la couche limite."""
    L = []
    for s, z in (("S1", M.ZS1), ("S2", M.ZS2)):
        for i, q in enumerate(("axiale", "tangentielle")):
            m = ref(f"flindt_phi026_LDV_{s}_{q}"); r = np.abs(m[:, 0]); k = r < 0.97*float(M.paroi_flindt()(z))
            x, v = profils[s][0], profils[s][1 + i]; a, b = interp(r[k], x, v), m[k, 1]
            if i:
                a, b = np.abs(a), np.abs(b)
            L.append(100*np.sqrt(np.mean((a - b)**2)))
    return dict(axiale=float(np.sqrt((L[0]**2 + L[2]**2)/2)), tangentielle=float(np.sqrt((L[1]**2 + L[3]**2)/2)), detail=L)


def profils(d):
    return {s: (d[s]["r"], np.array(d[s]["vz"], float)/VREF, np.array(d[s]["vt"], float)/VREF) for s in ("S1", "S2")}


def ecart_piv(d):
    """Écart moyen (en R) entre le rayon du centre de la torche et la PIV."""
    pv, C = ref("flindt_phi026_torche_PIV"), np.array(d["centre"]); return float(np.abs(np.interp(pv[:, 0], C[:, 0], C[:, 1]) - pv[:, 1]).mean())


def mesures(noms):
    pub = {s: (lambda a, t: (a[:, 0], a[:, 1], interp(a[:, 0], t[:, 0], t[:, 1])))(*(ref(f"flindt_phi026_CFD2008_{s}_{q}_sansSRM") for q in ("axiale", "tangentielle"))) for s in ("S1", "S2")}
    lignes = [("calcul publié 2008", pub, None)]
    try:
        c = X.Flindt2D("P_kEpsilon"); lignes.append(("2D, k-epsilon", {s: (o.r/X.R, o.vz/VREF, o.vt/VREF) for s, o in (("S1", c.section(M.ZS1)), ("S2", c.section(M.ZS2)))}, None))
    except (OSError, IndexError):
        print("P_kEpsilon : calcul non lancé ici")
    lignes += [(n, profils(don(f"torche_{n}")), don(f"torche_{n}")) for n in noms if "J" not in n]
    print("écart quadratique aux mesures LDV (% de racine(2gH)) et écart moyen à la trajectoire PIV (en R)")
    for n, p, d in lignes:
        e = ecart_ldv(p); print(f"  {n:20s} axiale {e['axiale']:.1f}  tangentielle {e['tangentielle']:.1f}" + (f"  PIV {ecart_piv(d):.3f}" if d and "centre" in d else ""))


# --------------------------------------------------------------------------- respiration de la torche
def lisser(x, n):
    w = np.hanning(n + 2)[1:-1]; return np.convolve(x, w/w.sum(), "same")


def correlation(x, y, kmax):
    """Extremum de la corrélation croisée de deux signaux, pour un décalage de kmax points au plus."""
    n = len(x); c = np.array([np.corrcoef(x[max(0, -k):n - max(0, k)], y[max(0, k):n - max(0, -k)])[0, 1] for k in range(-kmax, kmax + 1)])
    return float(c[np.abs(c).argmax()])


def respiration(noms):
    print("raie : fréquence dominante de la pression synchrone ; période : moyenne et fluctuation d'un passage de la torche à l'autre ;\n"
          "corrélations de la pression synchrone avec l'amplitude et la fréquence ; creux : minimum des moyennes de phase, au total et dans le quart du temps le plus fort")
    for nom in noms:
        t0 = F.params(nom)["t_moy_tours"]
        for g in ("paroiHaut", "paroiBas"):
            try:
                t, P = T.serie(nom, g, "p")
            except OSError:
                print(f"  {nom} : signaux absents, calcul non lancé ici"); break
            m = t > t0*T.TN; t, P = t[m]/T.TN, P[m]; n1 = round(1/np.median(np.diff(t))); cm2 = 0.5*(F.params(nom)["Q"]/(np.pi*T.R**2))**2
            s, A = T.decomposer((P - P.mean(0))/cm2); ph = np.unwrap(np.angle(A))/(2*np.pi)
            sl, a = lisser(s, 2*n1), lisser(np.abs(A), 2*n1); f = lisser(np.gradient(ph, t), 3*n1)
            x, y = T.spectre(sl, 1/n1); k = (x > 0.03) & (x < 0.25); raie = x[k][y[k].argmax()]
            mono = np.maximum.accumulate(ph); tk = [t[np.argmax(mono >= v)] for v in np.arange(np.ceil(mono[0]), np.floor(mono[-1]) + 1)]; dt = np.diff(tk)
            b = np.minimum((np.mod(ph, 1)*36).astype(int), 35); fort = a >= np.quantile(a, 0.75); Q = (P - P.mean(0))/cm2
            creux = lambda q: [min(Q[(b == i) & q, j].mean() for i in range(36) if ((b == i) & q).any()) for j in range(4)]
            c0, c1 = creux(np.ones(len(t), bool)), creux(fort)
            print(f"  {nom:10s} {g[5:]:4s} raie {raie:.3f} n | période {dt.mean():.2f} tours à {100*dt.std()/dt.mean():.0f} % ({len(dt)}) | corr. {correlation(sl, a, 8*n1):+.2f} {correlation(sl, f, 8*n1):+.2f}"
                  f" | creux {max(c0):.2f} à {min(c0):.2f}, au plus fort {max(c1):.2f} à {min(c1):.2f}, instantané {Q.min():.2f}")


def excentricite(nom, plan, rmax=0.85):
    """Distance à l'axe (en R) du cœur de basse pression dans une section droite : barycentre des 10 % de mailles les plus creuses."""
    c = T.coupe(nom, plan); x, y = c["c"][:, 0]/T.R, c["c"][:, 1]/T.R; q = np.hypot(x, y) < rmax; e = []
    for p in c["p"]:
        v = p[q]; w = np.maximum(np.quantile(v, 0.10) - v, 0)*c["a"][q]; e.append(np.hypot((w*x[q]).sum(), (w*y[q]).sum())/w.sum())
    return c["t"]/T.TN, np.array(e)


def position(noms, pas=4.0):
    print(f"excentricité du cœur de la torche (en R), médiane par tranches de {pas:.0f} tours")
    for nom in noms:
        for plan in ("S1", "S2", "cone"):
            if not os.path.exists(os.path.join(F.CALCULS, nom, f"coupe_{plan}.npz")):
                print(f"  {nom} : coupes absentes, calcul non lancé ici"); break
            t, e = excentricite(nom, plan); t0 = F.params(nom)["t_moy_tours"]; B = np.arange(t0, t[-1] - pas/2, pas)
            L = [np.median(e[(t >= b) & (t < b + pas)]) for b in B]
            print(f"  {nom:10s} {plan:4s} de {min(L):.2f} à {max(L):.2f} | " + " ".join(f"{v:.2f}" for v in L))


# --------------------------------------------------------------------------- turbulence
def turbulence(noms, z0=1.2, z1=2.7, rmax=0.8):
    """Énergies turbulentes modélisée et résolue (plan méridien), et viscosité turbulente au dernier instant, dans le cône (r < rmax)."""
    import pyvista as pv
    print(f"cône : {z0} < z/R < {z1}, r < {rmax} R ; énergies rapportées à Cm²/2")
    for nom in noms:
        if not os.path.exists(os.path.join(F.CALCULS, nom, "coupe_meridienne.npz")):
            print(f"  {nom} : coupes absentes, calcul non lancé ici"); continue
        c = T.coupe(nom, "meridienne"); m = c["t"] > F.params(nom)["t_moy_tours"]*T.TN; cm2 = 0.5*(F.params(nom)["Q"]/(np.pi*T.R**2))**2
        r, z = np.abs(c["c"][:, 0])/T.R, c["c"][:, 2]/T.R; s = (z > z0) & (z < z1) & (r < rmax); w = c["a"][s]*r[s]; w = w/w.sum()
        km = float((c["k"][m][:, s].mean(0)*w).sum())/cm2; kr = float((0.5*c["U"][m][:, s].var(0).sum(-1)*w).sum())/cm2
        f = os.path.join(F.CALCULS, nom, "nut.foam"); open(f, "w").close(); L = pv.OpenFOAMReader(f); ts = [t for t in L.time_values if t > 0]; nt = ""
        if ts:
            L.set_active_time_value(ts[-1]); L.enable_all_cell_arrays(); g = L.read()["internalMesh"]; p = g.cell_centers().points/T.R
            v = np.asarray(g.compute_cell_sizes(length=False, area=False)["Volume"]); q = (p[:, 2] > z0) & (p[:, 2] < z1) & (np.hypot(p[:, 0], p[:, 1]) < rmax)
            nt = f" | nu_t/nu à {ts[-1]/T.TN:.0f} tours : {np.average(np.asarray(g.cell_data['nut'])[q], weights=v[q])/E.NU_EAU:.0f}"
        os.remove(f); print(f"  {nom:10s} k modélisée {km:.3f}, résolue {kr:.3f} : part résolue {100*kr/(kr + km):.0f} %{nt}")


SONDES = ("axe 0,8R", "S1 axe", "S1 0,35R", "S2 axe", "S2 0,5R", "2,7R 0,6R")


def bandes(noms, seuils=(0.03, 1, 3, 1e9)):
    """Part de l'énergie des fluctuations résolues sous n, de n à 3n et au-delà, aux sondes intérieures."""
    print("énergie de vitesse aux sondes (m²/s²), et parts en % : sous n / de n à 3n / au-delà de 3n")
    for nom in noms:
        try:
            t, v = T.serie(nom, "interieur", "U")
        except OSError:
            print(f"  {nom} : sondes absentes, calcul non lancé ici"); continue
        m = t > F.params(nom)["t_moy_tours"]*T.TN; x, u = t[m]/T.TN, v[m].reshape(m.sum(), -1, 3); w = np.hanning(len(x)); f = np.fft.rfftfreq(len(x), np.median(np.diff(x)))
        S = (np.abs(np.fft.rfft((u - u.mean(0))*w[:, None, None], axis=0))**2).sum(-1)/(w**2).sum()/len(x); o = []
        for i, s in enumerate(SONDES):
            e = [S[(f >= a) & (f < b), i].sum() for a, b in zip(seuils[:-1], seuils[1:])]; o.append(f"{s} {sum(e):.2f} ({'/'.join(f'{100*q/sum(e):.1f}' for q in e)})")
        print(f"  {nom:14s} " + " | ".join(o))


# --------------------------------------------------------------------------- jets
def jets():
    """Effet du jet sur la torche et gain net de rendement (points), pompe idéale, pompe à 70 %, prise en amont de la roue.
    Chaque calcul est comparé à celui dont il repart : même maillage, même pas de temps, sans jet."""
    j2 = don("jet"); h2 = don("charge2d")["P_kEpsilon"]["h1"]
    for n, _ in CAS:
        x = F.params(n).get("jet", 0) if os.path.isdir(os.path.join(F.CALCULS, n)) else 0
        if not x or not existe(n):
            continue
        r = don(f"torche_{F.params(n)['depuis']}"); h0 = r["energies"]["h1"]
        d = don(f"torche_{n}"); e = d["energies"]; q = j2[f"J_{100*x:02.0f}_large"]; print(f"{n}, comparé à {F.params(n)['depuis']}")
        for dim, g, h in (("3D", h0 - e["h1"], e["hjet"]), ("2D", h2 - q["h1"], q["hjet"])):
            print(f"  jet {100*x:.0f} % {dim} : h1 {100*((h0 if dim == '3D' else h2) - g):.2f} % gH, gain {100*g:+.2f}, buse {100*h:.1f} % | gain net : pompe idéale {100*(g - x*h):+.2f}, pompe à 70 % {100*(g - x*h/0.7):+.2f}, prise en amont {100*(g - x*ETA)/(1 + x):+.2f}")
        print("      sans jet / avec jet : " + ", ".join(f"{k} {niv} {r[niv][c]/d[niv][c]:.1f}" for k, c in (("tournante", "tournante"), ("synchrone", "synchrone_eff")) for niv in ("haut", "bas"))
              + f" | creux au niveau bas {min(r['bas']['phase_min']):.2f} -> {min(d['bas']['phase_min']):.2f} | fréquence {d['bas']['f_n']:.2f} n")


def tableau():
    for n, nom in CAS:
        if not existe(n):
            continue
        d = don(f"torche_{n}"); p = F.params(n); h, b, w = d["haut"], d["bas"], d["bas"].get("fenetres"); jet = bool(p.get("jet")); q = 3 if jet and b["tournante"] < 0.05 else 2
        if n == "T_J04":
            print("\\midrule")
        a = [fr(v, q) for v in w["tournante"]] if w else ["--"]
        print(" & ".join([nom, f"{p['mailles']/1e3:.0f}", f"{p['pas_deg']:.0f}°", f"{b['tours']:.0f}", f"{fr(h['f_n'])}/{fr(b['f_n'])}", fr(h["tournante"], q), fr(b["tournante"], q), "--".join(dict.fromkeys(a)),
                          fr(min(b["phase_min"])), fr(100*d["energies"]["h1"], 1), "--" if jet else fr(ecart_ldv(profils(d))["axiale"], 1), "--" if jet else fr(ecart_piv(d))]) + " \\\\")


if __name__ == "__main__":
    a = sys.argv[1:]; noms = a[1:] or [n for n, _ in CAS if existe(n)]
    if not a or a[0] not in ("mesures", "respiration", "position", "turbulence", "bandes", "jets", "tableau"):
        sys.exit(__doc__)
    globals()[a[0]](*([] if a[0] in ("jets", "tableau") else [noms]))
