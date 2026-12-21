#!/usr/bin/env python3
"""
validation.py -- dépouillement du diffuseur ERCOFTAC 60 (Clausen, Koh et Wood, 1993).

Écarts aux mesures, modèle par modèle et station par station ; convergence en maillage (GCI) ;
sensibilités à la sortie et à la turbulence d'entrée. Écrit donnees/validation.json.

    python3 validation.py                                    tableau de tous les calculs
    python3 validation.py limiteur V_kOmegaSST [...]         action du limiteur du SST près de la paroi
"""
import json
import os
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import cas as K                                                       # noqa: E402
import foam as F                                                      # noqa: E402

RACINE = os.path.dirname(ICI)
REF = os.path.join(RACINE, "donnees", "reference", "ercoftac60")
STATIONS = (25, 60, 100, 175, 250, 330, 405)
U0 = 11.6


def lit(f):
    return np.array([[float(v) for v in l.split()] for l in open(os.path.join(REF, f)) if l.strip() and not l.startswith("#")])


def mesures(x):
    """y (m), U, W (m/s) et k (m2/s2, sur ses propres y)."""
    s = "-25" if x < 0 else f"{x:03d}"
    m = lit(f"mm{s}.dat")[:-1]
    t = [lit(f"{c}{s}.dat") for c in ("usq", "vsq", "wsq")]
    n = min(len(a) for a in t)
    k = 0.5*sum(np.interp(t[0][:n, 0], a[:, 0], a[:, 1]) for a in t)*1e-2*U0**2
    return m[:, 0]*1e-3, m[:, 1], m[:, 2], t[0][:n, 0]*1e-3, k


def cisaillement():
    """tau_x, tau_theta, beta mesurés (en-têtes des fichiers)."""
    import re
    out = []
    for x in (-25,) + STATIONS:
        s = "-25" if x < 0 else f"{x:03d}"
        t = open(os.path.join(REF, f"mm{s}.dat")).read()
        a = re.search(r"twx = ([\d.]+) twz = ([\d.]+) beta = ([\d.]+)", t)
        out.append((x, float(a[1]), float(a[2]), float(a[3])))
    return np.array(out)


def cp_mesure():
    return lit("cp.dat")


def ecarts(c):
    """Écarts quadratiques moyens / U0 en U et W (toutes stations), en Cp, en k et en frottement."""
    d = dict(U=[], W=[], k=[])
    for x in STATIONS:
        y, U, W, yk, k = mesures(x)
        u, w, _ = c.station(x*1e-3, y)
        d["U"].append(np.sqrt(np.mean((u - U)**2))/U0); d["W"].append(np.sqrt(np.mean((w - W)**2))/U0)
        _, _, kc = c.station(x*1e-3, yk)
        d["k"].append(np.sqrt(np.mean((kc - k)**2))/U0**2)
    xm, cm = cp_mesure().T
    xc, cc = c.cp_paroi()
    m = xm > -25
    d["Cp"] = float(np.sqrt(np.mean((np.interp(xm[m]*1e-3, xc, cc) - cm[m])**2)))
    tm = cisaillement(); tx, tt = c.tau(); xs = np.where(c.z > 0, c.z/np.cos(c.a), c.z)
    tc = np.hypot(np.interp(tm[1:, 0]*1e-3, xs, tx), np.interp(tm[1:, 0]*1e-3, xs, tt)); tmm = np.hypot(tm[1:, 1], tm[1:, 2])
    d["tau"] = float(np.mean(np.abs(tc/tmm - 1)))
    return {k: (np.array(v) if isinstance(v, list) else v) for k, v in d.items()}


def recuperation(c, x0=-0.014, x1=0.4049):
    """Récupération de pression pariétale entre deux prises de pression (positive)."""
    x, cp = c.cp_paroi()
    return float(np.interp(x0, x, cp) - np.interp(x1, x, cp))


def decollement(c):
    """Premier point de paroi où la vitesse axiale s'annule (mm le long de la paroi), ou None."""
    u = c.Uz[:, -1]
    i = np.flatnonzero((u < 0) & (c.z > 0))
    return float(c.z[i[0]]/np.cos(c.a)*1e3) if len(i) else None


def gci(phi, h, Fs=1.25):
    """Trois niveaux, phi et h du plus fin au plus grossier (Celik et al., 2008)."""
    p1, p2, p3 = phi; r21, r32 = h[1]/h[0], h[2]/h[1]
    e21, e32 = p2 - p1, p3 - p2
    s = np.sign(e32/e21) if e21 else 1
    p = 2.0
    for _ in range(200):
        q = np.log((r21**p - s)/(r32**p - s)) if r21 != r32 else 0.0
        pn = abs(np.log(abs(e32/e21)) + q)/np.log(r21)
        if abs(pn - p) < 1e-10:
            break
        p = pn
    pr = min(max(p, 0.5), 2.0)
    ext = p1 + (p1 - p2)/(r21**pr - 1)
    return dict(p=float(p), p_retenu=float(pr), oscillant=bool(s < 0), extrapole=float(ext),
                GCI=float(Fs*abs(p1 - p2)/(r21**pr - 1)), valeurs=[float(v) for v in phi])


def tout(noms):
    S = {}
    for n in noms:
        try:
            c = F.Ercoftac(n)
        except (OSError, ValueError, AttributeError, KeyError) as e:
            print(f"{n:28s} illisible : {e!r}"); continue
        it, cpu, fini = F.iterations(c.cas)
        e = ecarts(c)
        b0, b1 = c.bilan(-0.02), c.bilan(0.49)
        axe = c.Uz[:, 0]
        S[n] = dict(mailles=c.p["mailles"], iterations=it, cpu_min=cpu/60, fini=fini,
                    yplus=[float(c.yplus()[5:].min()), float(c.yplus()[5:].max())],
                    U=float(np.sqrt(np.mean(e["U"]**2))), W=float(np.sqrt(np.mean(e["W"]**2))), k=float(np.sqrt(np.mean(e["k"]**2))),
                    Cp=e["Cp"], tau=e["tau"], U_stations=e["U"].tolist(), W_stations=e["W"].tolist(),
                    recup=recuperation(c), axe_405=float(np.interp(0.405, c.z, axe)/U0), axe_min=float(axe.min()/U0),
                    decol=decollement(c), perte=float((b0["pq"] + b0["ec"] - b1["pq"] - b1["ec"])/(0.5*U0**2)))
    return S


def limiteur(noms, xmax=28.0):
    """nu_t*omega/k dans les deux premières mailles de paroi, de l'entrée à xmax (mm) : 1 si le limiteur du SST est inactif."""
    for n in noms:
        c = F.Ercoftac(n); om = F.lire(os.path.join(c.cas, c.t, "omega"))[:c.ni*c.nj].reshape(c.ni, c.nj)
        x = np.where(c.z > 0, c.z/np.cos(c.a), c.z)*1e3; q = (c.nut*om/c.k)[x < xmax]
        print(f"{n:24s} maille de paroi : {q[:, -1].min():.2f} à {q[:, -1].max():.2f} ; deuxième maille : {q[:, -2].min():.2f} à {q[:, -2].max():.2f}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["limiteur"]:
        limiteur(sys.argv[2:] or ["V_kOmegaSST", "V_SST_sansLimiteur", "V_SST_b1_071"]); sys.exit()
    noms = sorted(d for d in os.listdir(F.CALCULS) if d.startswith("V_") and os.path.isdir(os.path.join(F.CALCULS, d)))
    sortie = os.path.join(RACINE, "donnees", "validation.json"); pub = json.load(open(sortie)) if os.path.exists(sortie) else {}
    S = tout([n for n in noms if K.termine(n)])                        # un calcul non lancé ici garde son résultat publié
    S = {n: S.get(n, pub.get(n)) for n in noms if n in S or n in pub}
    cm = cp_mesure()
    rm = float(np.interp(-14, *cm.T) - np.interp(404.9, *cm.T))
    print(f"{'calcul':28s} {'mailles':>7s} {'it':>5s} {'min':>5s} {'y+':>12s} {'eU%':>5s} {'eW%':>5s} {'ek%':>5s} {'eCp':>6s} {'tau%':>5s} {'recup':>6s} {'axe':>6s} {'perte':>6s} décol.")
    for n, s in S.items():
        print(f"{n:28s} {s['mailles']:7d} {s['iterations']:5d} {s['cpu_min']:5.1f} {s['yplus'][0]:5.1f}-{s['yplus'][1]:<6.1f} "
              f"{100*s['U']:5.2f} {100*s['W']:5.2f} {100*s['k']:5.2f} {s['Cp']:6.3f} {100*s['tau']:5.1f} {s['recup']:6.3f} {s['axe_405']:6.3f} {s['perte']:6.4f} {s['decol']}")
    print("mesures : récupération pariétale de -14 à 405 mm = %.3f ; axe à 405 mm = %.3f" % (rm, 1.1698/U0))
    for base, noms3 in (("kEpsilon", ("V_kEpsilon_fin", "V_kEpsilon", "V_kEpsilon_grossier")),
                        ("kOmegaSST", ("V_kOmegaSST_fin", "V_kOmegaSST", "V_kOmegaSST_grossier"))):
        if all(n in S and S[n]["fini"] for n in noms3):
            for q in ("recup", "axe_405", "perte"):
                g = gci([S[n][q] for n in noms3], (1/1.5, 1.0, 1.5)); S.setdefault("GCI", {}).setdefault(base, {})[q] = g
                print(f"GCI {base:10s} {q:8s} p={g['p']:.2f} ext={g['extrapole']:.4f} GCI={100*g['GCI']/abs(g['valeurs'][0]):.2f} %  {g['valeurs']}")
    S["mesures"] = dict(recup=rm, axe_405=1.1698/U0)
    json.dump(S, open(sortie, "w"), indent=1)
