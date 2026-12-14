#!/usr/bin/env python3
"""
puissance.py -- efforts, puissance extraite et rendement d'un calcul d'aile
oscillante, cycle par cycle.

    python3 puissance.py <cas> [--last 2]

Conventions (c = U = rho = b = 1) :
  h(t)     = H0 cos(wt) - H0        (repère maillage ; h(0) = 0)
  theta(t) = theta0 sin(wt)         (positif = sens trigo = piqué)
  F        = efforts du fluide sur le profil (pression + visqueux)
  M_p,z    = M_O,z + y_p F_x        (moment ramené au pivot mobile, x_p = 0)
  P(t)     = F_y hdot + M_p,z thetadot      (puissance reçue du fluide)
  C_P      = P / (1/2 rho U^3 c b) ;  eta = mean(C_P) c / d
  d        = débattement vertical total du profil (tous points de peau)
  alpha    = atan(-hdot/U) - theta          (incidence effective, K&D 2008)
"""
import glob
import json
import math
import os
import sys

import numpy as np


def lire_forces(case):
    fichiers = glob.glob(os.path.join(case, "postProcessing", "forces*", "*", "forces.dat"))
    if not fichiers:
        raise FileNotFoundError(f"pas de forces.dat dans {case}")
    fichiers.sort(key=lambda f: float(os.path.basename(os.path.dirname(f))))
    blocs = []
    for f in fichiers:
        rows = []
        with open(f) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                v = line.replace("(", " ").replace(")", " ").split()
                if len(v) == 13:
                    rows.append([float(x) for x in v])
        if rows:
            blocs.append(np.array(rows))
    # concaténation : un bloc postérieur remplace les instants qu'il recouvre
    data = blocs[0]
    for b in blocs[1:]:
        data = np.vstack([data[data[:, 0] < b[0, 0] - 1e-12], b])
    return data


def aitken(x):
    """Extrapolation d'Aitken d'une suite convergeant géométriquement.
    Renvoie nan si la suite n'est pas monotone (pas de tendance exploitable)."""
    if len(x) < 3:
        return float("nan")
    a, b, c = x[-3], x[-2], x[-1]
    d1, d2 = b - a, c - b
    if d1 == 0 or d1*d2 <= 0 or abs(d2) >= abs(d1):
        return float("nan")
    return float(c - d2*d2/(d2 - d1))


def debattement(case, H0, th0, w):
    g = np.load(os.path.join(case, "constant", "ogrid.npz"))
    xs, ys = g["X"][0], g["Y"][0]
    t = np.linspace(0, 2*math.pi/w, 4001)
    h = H0*np.cos(w*t) - H0
    th = th0*np.sin(w*t)
    y = h[:, None] + xs[None, :]*np.sin(th)[:, None] + ys[None, :]*np.cos(th)[:, None]
    return float(y.max() - y.min())


def analyser(case, last=2):
    p = json.load(open(os.path.join(case, "parametres.json")))
    f, H0 = p["fstar"], p["H0"]
    th0 = math.radians(p["theta0"])
    w = 2*math.pi*f
    T = 1.0/f
    D = lire_forces(case)
    t = D[:, 0]
    Fx = D[:, 1] + D[:, 4]
    Fy = D[:, 2] + D[:, 5]
    Mz = D[:, 9] + D[:, 12]
    Fpx, Fpy = D[:, 1], D[:, 2]
    h = H0*np.cos(w*t) - H0
    hd = -H0*w*np.sin(w*t)
    th = th0*np.sin(w*t)
    thd = th0*w*np.cos(w*t)
    Mp = Mz + h*Fx
    Py = Fy*hd
    Pth = Mp*thd
    CP = 2*(Py + Pth)
    alpha = np.degrees(np.arctan(-hd) - th)
    d = debattement(case, H0, th0, w)
    ncyc = int(math.floor(t[-1]/T + 1e-6))
    cycles = []
    for k in range(ncyc):
        m = (t >= k*T - 1e-9) & (t <= (k + 1)*T + 1e-9)
        if m.sum() < 10:
            continue
        tt = t[m]
        moy = lambda a: float(np.trapezoid(a[m], tt)/(tt[-1] - tt[0]))
        cycles.append(dict(k=k + 1, CP=moy(CP), CPy=moy(2*Py), CPth=moy(2*Pth),
                           Cx=moy(2*Fx), Cy_max=float(np.max(np.abs(2*Fy[m]))),
                           Cx_pression=moy(2*Fpx)))
    der = cycles[-last:]
    res = dict(
        cas=os.path.basename(os.path.normpath(case)), fstar=f, theta0=p["theta0"], H0=H0,
        scale=p["scale"], R=p["R"], nsteps=p["nsteps"], ncycles=ncyc, d_sur_c=d,
        chi=p["theta0"]/math.degrees(math.atan(H0*w)),
        CP=float(np.mean([c["CP"] for c in der])),
        CPy=float(np.mean([c["CPy"] for c in der])),
        CPth=float(np.mean([c["CPth"] for c in der])),
        Cx=float(np.mean([c["Cx"] for c in der])),
        dispersion_CP=float(np.ptp([c["CP"] for c in der])) if len(der) > 1 else float("nan"),
        derive_CP=float(cycles[-1]["CP"] - cycles[-2]["CP"]) if len(cycles) > 1 else float("nan"),
        cycles=cycles,
    )
    res["eta"] = res["CP"]/d
    # limite périodique estimée par Aitken (delta^2) sur les trois derniers cycles
    res["CP_aitken"] = aitken([c["CP"] for c in cycles])
    # série du dernier cycle (pour les tracés en phase)
    m = (t >= (ncyc - 1)*T - 1e-9) & (t <= ncyc*T + 1e-9)
    np.savez_compressed(os.path.join(case, "serie.npz"), t=t, CP=CP, CPy=2*Py, CPth=2*Pth,
                        Cx=2*Fx, Cy=2*Fy, Cm=2*Mp, alpha=alpha, h=h + H0,
                        theta=np.degrees(th), T=T, dernier=m)
    with open(os.path.join(case, "resultats.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    case = sys.argv[1]
    last = int(sys.argv[sys.argv.index("--last") + 1]) if "--last" in sys.argv else 2
    r = analyser(case, last)
    print(f"{r['cas']}: f*={r['fstar']} theta0={r['theta0']} chi={r['chi']:.3f} d/c={r['d_sur_c']:.4f}")
    for c in r["cycles"]:
        print(f"  cycle {c['k']:2d}: CP={c['CP']:+.4f}  CPy={c['CPy']:+.4f}  CPth={c['CPth']:+.4f}"
              f"  Cx={c['Cx']:+.4f}  |Cy|max={c['Cy_max']:.3f}")
    print(f"  => limite périodique (Aitken, 3 derniers cycles) : CP={r['CP_aitken']:.4f}")
    print(f"  => moyenne des {last} derniers cycles : CP={r['CP']:.4f}  eta={100*r['eta']:.2f} %"
          f"  (dispersion {r['dispersion_CP']:.2e}, dérive {r['derive_CP']:+.2e})")


if __name__ == "__main__":
    main()
