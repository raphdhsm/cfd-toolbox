#!/usr/bin/env python3
"""
torche.py -- dépouillement des calculs 3D instationnaires (torche de charge partielle).

    python3 torche.py <calcul> [<calcul> ...]        tableau + donnees/torche_<calcul>.json

Signaux pariétaux : quatre capteurs à 90 degrés par niveau. Leur moyenne est la composante
synchrone (la même partout, transmise au circuit hydraulique) ; le premier harmonique
azimutal est la composante tournante, dont la phase donne la précession de la torche.
"""
import glob
import json
import os
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import entrees as E                                                   # noqa: E402
import foam as F                                                      # noqa: E402
import maillage as M                                                  # noqa: E402

RACINE = os.path.dirname(ICI)
R, TN = E.RCOL, 1/E.N_PL
ANGLES = np.radians((1.5, 91.5, 181.5, 271.5))


def serie(nom, groupe, fichier=None):
    """Séries temporelles d'une fonction (reprises concaténées) : t, valeurs."""
    base = os.path.join(F.CALCULS, nom, "postProcessing", groupe)
    T, V = [], []
    for d in sorted(os.listdir(base), key=float):
        f = os.path.join(base, d, fichier or "surfaceFieldValue.dat")
        L = [l.replace("(", " ").replace(")", " ").split() for l in open(f) if not l.startswith("#")]
        n = min(map(len, L)); a = np.array([[float(v) for v in l[:n]] for l in L])
        if T:                                                 # reprise : instants déjà enregistrés écartés
            a = a[a[:, 0] > T[-1][-1] + 1e-9]
        T.append(a[:, 0]); V.append(a[:, 1:])
    return np.concatenate(T), np.vstack(V)


def spectre(x, dt, zeros=8):
    """Spectre d'amplitude (fenêtre de Hann) d'un signal réel ou complexe : f (signée si complexe), amplitude."""
    n = len(x); w = np.hanning(n); N = zeros*n
    if np.iscomplexobj(x):
        a = np.fft.fftshift(np.fft.fft((x - x.mean())*w, N))/w.sum(); f = np.fft.fftshift(np.fft.fftfreq(N, dt))
        return f, np.abs(a)
    a = np.fft.rfft((x - x.mean())*w, N)/w.sum()
    return np.fft.rfftfreq(N, dt), 2*np.abs(a)


def pic(f, a, fmin=0.05/TN, fmax=2/TN):
    m = np.flatnonzero((np.abs(f) > fmin) & (np.abs(f) < fmax)); i = m[a[m].argmax()]
    if 0 < i < len(f) - 1:                                # interpolation parabolique du sommet
        y0, y1, y2 = a[i - 1:i + 2]; d = 0.5*(y0 - y2)/(y0 - 2*y1 + y2)
        return f[i] + d*(f[1] - f[0]), y1 - 0.25*(y0 - y2)*d
    return f[i], a[i]


def centroide(f, a, fmin=0.1/TN, fmax=0.8/TN):
    """Fréquence moyenne pondérée par l'énergie (premier moment du spectre de puissance) entre fmin et fmax."""
    m = (f > fmin) & (f < fmax)
    return float((f[m]*a[m]**2).sum()/(a[m]**2).sum())


def decomposer(P):
    """P (nt, 4) -> synchrone (nt), tournante complexe (nt) : p = s + Re(A exp(-i theta)) + ..."""
    s = P.mean(1)
    A = 2/4*(P @ np.exp(1j*ANGLES))
    return s, A


def fenetres(t, P, cm2, n=14.0, pas=0.5):
    """Dispersion statistique : fréquence et amplitude tournante (min, max) sur des fenêtres glissantes de n tours."""
    x = t/TN; f, a = [], []
    for x0 in np.arange(x[0], x[-1] - n + 1e-6, pas):
        k = (x >= x0) & (x < x0 + n); _, A = decomposer(P[k] - P[k].mean(0))
        a.append(np.abs(A).mean()/cm2); f.append(np.polyfit(x[k], np.unwrap(np.angle(A)), 1)[0]/(2*np.pi))
    return dict(n=n, f_n=[float(min(f)), float(max(f))], tournante=[float(min(a)), float(max(a))]) if a else None


def capteurs(nom, groupe, t0):
    """Analyse d'un niveau de capteurs à partir du tour t0."""
    t, P = serie(nom, groupe, "p"); m = t > t0*TN; t, P = t[m], P[m]; dt = np.median(np.diff(t))
    cm2 = 0.5*(F.params(nom)["Q"]/(np.pi*R**2))**2            # Cm^2/2, Cm = Q/A_ref (Ciocan et al., 2007)
    s, A = decomposer(P - P.mean(0))
    # précession : pente de la phase dépliée, et pic du spectre
    ph = np.unwrap(np.angle(A)); pente = np.polyfit(t, ph, 1)[0]/(2*np.pi)
    f, a = spectre(A, dt); fp, ap = pic(f, a)
    fs, as_ = spectre(s, dt); fsp, asp = pic(fs, as_)
    # moyenne de phase, calée sur la phase de la composante tournante
    phi = np.mod(ph/(2*np.pi), 1); nb = 36; k = np.minimum((phi*nb).astype(int), nb - 1)
    MP = np.array([[P[k == b, j].mean() if (k == b).any() else np.nan for j in range(4)] for b in range(nb)]) - P.mean(0)
    # incertitude : fréquence par blocs d'une dizaine de tours
    nbl = max(2, int((t[-1] - t[0])/TN/10)); pb = [np.polyfit(t[i], ph[i], 1)[0]/(2*np.pi) for i in np.array_split(np.arange(len(t)), nbl)]
    return dict(t0=t0, tours=(t[-1] - t[0])/TN, f_n=pente*TN, f_pic_n=fp*TN, f_blocs_n=[v*TN for v in pb], f_centre_n=centroide(f, a)*TN,
                tournante=float(np.abs(A).mean()/cm2), tournante_pic=float(ap/cm2),
                synchrone_eff=float(s.std()/cm2), synchrone_pic=float(asp/cm2), synchrone_f_n=fsp*TN,
                synchrone_cc=float((np.percentile(s, 98.5) - np.percentile(s, 1.5))/cm2), fenetres=fenetres(t, P, cm2),
                eff=(P.std(0)/cm2).tolist(), phase_min=(MP.min(0)/cm2).tolist(), phase_max=(MP.max(0)/cm2).tolist(),
                phase=(MP/cm2).tolist(), cm2=cm2)


def energies(nom, t0):
    """Charge totale à l'entrée (rapportée à gH), énergie cinétique résiduelle, buse ; moyennes après t0."""
    gH = E.vref(E.N_PL)**2/2; p = F.params(nom)
    t, pe = serie(nom, "pEntree"); _, ee = serie(nom, "entreeEnergie"); _, so = serie(nom, "sortieEnergie")
    m = t > t0*TN
    h = pe[:, 0] + 0.5*ee[:, 0]
    d = dict(h1=h[m].mean()/gH, h1_eff=h[m].std()/gH, p1=pe[m, 0].mean()/gH, ec1=0.5*ee[m, 0].mean()/gH, ec2=0.5*so[m, 0].mean()/gH, p2=so[m, 1].mean()/gH, k2=so[m, 2].mean()/gH)
    bl = np.array_split(h[m]/gH, 4); d["h1_blocs"] = [float(b.mean()) for b in bl]
    if p.get("rjet"):
        _, pb = serie(nom, "pBuse"); d["hjet"] = (pb[m, 0].mean() + 0.5*p["vjet"]**2)/gH
    return d


# ---------------------------------------------------------------------------
#  coupes VTK -> npz compacts
# ---------------------------------------------------------------------------
def compacter(nom, effacer=True):
    """Réunit les coupes VTK (géométrie constante) en un fichier npz par plan ; complète le fichier d'une reprise."""
    import pyvista as pv
    base = os.path.join(F.CALCULS, nom, "postProcessing", "coupes")
    if not os.path.isdir(base):
        return
    ts = sorted((d for d in os.listdir(base) if os.path.isdir(os.path.join(base, d))), key=float)
    if not ts:
        return
    for plan in ("meridienne", "S1", "S2", "cone"):
        T, U, P, K, geo = [], [], [], [], None
        for d in ts:
            f = os.path.join(base, d, plan + ".vtk")
            if not os.path.exists(f):
                continue
            g = pv.read(f)
            if geo is None:
                geo = dict(points=np.asarray(g.points, np.float32), faces=np.asarray(g.faces), c=np.asarray(g.cell_centers().points),
                           a=np.asarray(g.compute_cell_sizes(length=False, volume=False)["Area"]))
            T.append(float(d)); U.append(np.asarray(g.cell_data["U"], np.float32)); P.append(np.asarray(g.cell_data["p"], np.float32)); K.append(np.asarray(g.cell_data["k"], np.float32))
        s = os.path.join(F.CALCULS, nom, f"coupe_{plan}.npz"); T, U, P, K = np.array(T), np.array(U), np.array(P), np.array(K)
        if os.path.exists(s):                                          # calcul prolongé : instants nouveaux ajoutés
            o = np.load(s); m = T > o["t"][-1] + 1e-9
            assert o["c"].shape == geo["c"].shape, f"{s} : maillage différent"
            T, U, P, K = (np.concatenate([o[k], v[m]]) for k, v in (("t", T), ("U", U), ("p", P), ("k", K)))
        np.savez(s, t=T, U=U, p=P, k=K, **geo)
    if effacer:
        import shutil
        shutil.rmtree(base)


def coupe(nom, plan):
    return np.load(os.path.join(F.CALCULS, nom, f"coupe_{plan}.npz"))


def profil(nom, plan, t0=None, nb=40):
    """Moyenne temporelle et azimutale sur une section : r/R, Vz, Vr, Vt (m/s), p, k, vz' efficace."""
    c = coupe(nom, plan); m = c["t"] > (t0 or 0)*TN; x, y = c["c"][:, 0], c["c"][:, 1]; a = c["a"]
    r = np.hypot(x, y); ct, st = x/np.maximum(r, 1e-12), y/np.maximum(r, 1e-12)
    U = c["U"][m]; vz = U[..., 2]; vr = U[..., 0]*ct + U[..., 1]*st; vt = -U[..., 0]*st + U[..., 1]*ct
    Rm = np.sqrt(a.sum()/np.pi); b = Rm*np.sqrt(np.linspace(0, 1, nb + 1)) if nb < 0 else np.linspace(0, Rm*1.0005, nb + 1)
    k = np.clip(np.digitize(r, b) - 1, 0, nb - 1); w = np.bincount(k, a, nb); w[w == 0] = np.nan
    g = lambda q: np.bincount(k, q*a, nb)/w
    vzm, vrm, vtm = vz.mean(0), vr.mean(0), vt.mean(0)
    o = dict(r=np.bincount(k, r*a, nb)/w/R, vz=g(vzm), vr=g(vrm), vt=g(vtm), p=g(c["p"][m].mean(0)), k=g(c["k"][m].mean(0)),
             vz_eff=np.sqrt(g(vz.var(0))), vt_eff=np.sqrt(g(vt.var(0))), Rm=Rm/R)
    q = vz*a; Q = q.sum(1)
    o["flux"] = dict(Q=float(Q.mean()), p=float(((c["p"][m]*q).sum(1)/Q).mean()), ec=float(((0.5*(U**2).sum(-1)*q).sum(1)/Q).mean()),
                     k=float(((c["k"][m]*q).sum(1)/Q).mean()))
    return o


def centre_torche(nom, t0, rmin=0.12, seuil=0.35):
    """
    Centre de la torche dans la coupe méridienne : minimum local de pression de chaque demi-plan, station par
    station, aux instants où elle traverse le plan. Retourne z, r médian, quartiles (rayons de col).
    """
    c = coupe(nom, "meridienne"); m = c["t"] > t0*TN; x, z = c["c"][:, 0]/R, c["c"][:, 2]/R; P = c["p"][m]
    Zs = np.arange(0.9, 3.0, 0.1); out = []
    for z0 in Zs:
        s = np.abs(z - z0) < 0.04; xs, ps = x[s], P[:, s]
        pm = ps.mean(0); rr = []
        for sg in (1, -1):
            d = (sg*xs > rmin); xd, pd = np.abs(xs[d]), ps[:, d]
            jm = pd.argmin(1); v = pd[np.arange(len(pd)), jm]
            lim = np.quantile(v, seuil*0.3)                # passages francs : creux les plus profonds
            rr += list(xd[jm[v <= lim]])
        rr = np.array(rr); out.append([z0, np.median(rr), *np.quantile(rr, (0.25, 0.75))])
    return np.array(out)


def analyser(nom, t0):
    d = dict(nom=nom, params=F.params(nom), haut=capteurs(nom, "paroiHaut", t0), bas=capteurs(nom, "paroiBas", t0), energies=energies(nom, t0))
    if os.path.exists(os.path.join(F.CALCULS, nom, "coupe_S1.npz")):
        for s in ("S1", "S2", "cone"):
            o = profil(nom, s, t0); d[s] = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in o.items()}
        d["centre"] = centre_torche(nom, t0).tolist()
    return d


if __name__ == "__main__":
    print(f"{'calcul':16s} {'tours':>5s} | {'f/n pente':>9s} {'centre':>6s} {'pic':>6s} {'blocs (min-max)':>15s} | {'tourn. H/B':>13s} {'sync eff H/B':>13s} {'f sync':>6s} | {'h1/gH':>7s} {'ec1':>6s} {'ec2':>6s} {'hjet':>6s}")
    for n in sys.argv[1:]:
        compacter(n); p = F.params(n); d = analyser(n, p["t_moy_tours"]); a, b, e = d["haut"], d["bas"], d["energies"]
        print(f"{n:16s} {a['tours']:5.1f} | {a['f_n']:9.3f} {a['f_centre_n']:6.3f} {a['f_pic_n']:6.3f} {min(a['f_blocs_n']):7.3f}-{max(a['f_blocs_n']):<7.3f} | {a['tournante']:6.3f}/{b['tournante']:<6.3f} "
              f"{a['synchrone_eff']:6.3f}/{b['synchrone_eff']:<6.3f} {a['synchrone_f_n']:6.3f} | {e['h1']:7.4f} {e['ec1']:6.4f} {e['ec2']:6.4f} {e.get('hjet', float('nan')):6.3f}")
        json.dump(d, open(os.path.join(RACINE, "donnees", f"torche_{n}.json"), "w"), indent=1, default=float)
