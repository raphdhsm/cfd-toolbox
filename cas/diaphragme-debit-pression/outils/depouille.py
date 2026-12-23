#!/usr/bin/env python3
"""
depouille.py -- grandeurs globales d'un calcul de diaphragme (variables réduites D = V = rho = 1).

    python3 depouille.py <nom>

  C_DD2, C_bride, C_coin   coefficient de décharge aux prises D-D/2, à la bride (25,4 mm) et dans les angles
  K                        perte de charge singulière : perte totale moins le frottement établi amont et aval
  K_iso                    perte entre -D et +6D, frottement compris (définition de l'ISO 5167-2)
  x_recol                  recollement du jet (changement de signe du frottement pariétal)
  Cc, x_vc                 contraction du jet (tube de courant du débit) et abscisse de la section contractée
"""
import json
import os
import re
import sys

import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import cas as K                                                       # noqa: E402
import maillage as M                                                  # noqa: E402

BRIDE = 25.4/102.6668                                                  # distance des prises à la bride, en diamètres


class Champs:
    """Champs rangés sur le treillis (ni, nj) ; NaN dans la plaque."""

    def __init__(self, nom, t=None):
        self.nom, self.cas = nom, os.path.join(K.CALC, nom)
        self.p = json.load(open(os.path.join(self.cas, "parametres.json")))
        self.tr = tr = M.treillis(self.p); self.c = M.centres(tr); self.fl = tr["fluide"]
        self.x, self.r = self.c[..., 0], self.c[..., 1]
        self.t = t or K.dernier(self.cas)

    def lire(self, var):
        a = K.lire_interne(os.path.join(self.cas, self.t, var), int(self.fl.sum()))
        F = np.full(self.fl.shape + a.shape[1:], np.nan); F[self.fl] = a
        return F

    def vitesse(self):
        U = self.lire("U")
        return U[..., 2], U[..., 0]                                    # axiale, radiale


def iterations(cas):
    log = open(os.path.join(cas, "log.foamRun")).read()
    n = len(re.findall(r"(?m)^Time = ", log)); res = {}
    for v, r in re.findall(r"Solving for (\w+), Initial residual = (\S+),", log[-6000:]):
        res[v] = float(r)
    return n, float(re.findall(r"ExecutionTime = ([\d.]+)", log)[-1]), res


def depouiller(nom, t=None, complet=True):
    c = Champs(nom, t); p, tr = c.p, c.tr
    b, E, e = p["beta"], p.get("E", p["e"]), p["e"]
    i0, i1, nj = tr["i0"], tr["i1"], tr["nj"]
    P = c.lire("p"); W, V = c.vitesse()
    xw, pw = c.x[:, -1], P[:, -1]
    am, av = slice(0, i0), slice(i1, None)
    pa = lambda x: float(np.interp(x, xw[am], pw[am]))
    pv = lambda x: float(np.interp(x, xw[av], pw[av]))
    Cd = lambda dp: float(np.sqrt(1 - b**4)/(b**2*np.sqrt(2*dp))) if dp > 0 else float("nan")
    out = dict(nom=nom, Re=p["Re"], beta=b, modele=p["modele"], f_conduite=p["f_conduite"], ncell=p["ncell"])
    dps = dict(DD2=pa(-1.0) - pv(0.5), bride=pa(-BRIDE) - pv(E + BRIDE), coin=pa(-1e-9) - pv(E + 1e-9))
    for k, dp in dps.items():
        out["dp_" + k], out["C_" + k] = dp, Cd(dp)
    # perte singulière : référence amont en -2,5 D, aval dans la zone à gradient établi
    f = p["f_conduite"]; L = p["Lav"]; xf = 0.8*L
    tot = lambda x: 2*(pa(-2.5) - pv(x)) - f*(x + 2.5)
    out["K"], out["K_06L"] = tot(xf), tot(0.6*L)
    out["f_aval"] = -2*(pv(0.9*L) - pv(0.7*L))/(0.2*L)
    out["K_iso"] = 2*(pa(-1.0) - pv(6.0)) if L > 6.5 else None
    # débit, tube de courant du jet, contraction
    rn = 0.5*(tr["P"][:-1, :, 1] + tr["P"][1:, :, 1]); A = np.pi*(rn[:, 1:]**2 - rn[:, :-1]**2); rn = rn[:, 1:]
    q = np.nancumsum(np.where(c.fl, W*A, 0), axis=1); Q = q[0, -1]
    out["ecart_debit"] = float(np.nanmax(np.abs(q[:, -1]/Q - 1)))
    ii = np.flatnonzero((c.x[:, 0] > 0) & (c.x[:, 0] < 3)); rs = []
    for i in ii:
        w = np.maximum.accumulate(q[i]); k = np.argmax(w >= Q*(1 - 1e-9)) if (w >= Q*(1 - 1e-9)).any() else nj - 1
        rs.append(np.interp(Q, w[:k + 1], rn[i, :k + 1]) if k else np.nan)
    rs = np.array(rs); m = int(np.nanargmin(rs))
    out["Cc"], out["x_vc"] = float((rs[m]/(0.5*b))**2), float(c.x[ii[m], 0])
    out["U_max"] = float(np.nanmax(W)); im = np.unravel_index(np.nanargmax(W), W.shape); out["x_Umax"], out["r_Umax"] = float(c.x[im]), float(c.r[im])
    # recollement et y+
    y = 0.25*(tr["P"][:-1, -1, 1] - tr["P"][:-1, -2, 1] + tr["P"][1:, -1, 1] - tr["P"][1:, -2, 1]); tau = W[:, -1]/(y*p["Re"])
    s = np.flatnonzero((tau[i1:-1] < 0) & (tau[i1 + 1:] >= 0))
    if len(s):
        k = i1 + s[-1]; out["x_recol"] = float(np.interp(0, [tau[k], tau[k + 1]], [xw[k], xw[k + 1]]))
    yp = lambda d, u: d*np.sqrt(np.abs(u)/(d*p["Re"]))*p["Re"]
    out["yp_paroi"] = float(np.max(yp(y, W[:, -1])))
    j0 = tr["j0"]; d1 = np.abs(c.x[i0 - 1, j0:]) + 1e-15; out["yp_face_amont"] = float(np.max(yp(d1, V[i0 - 1, j0:])))
    try:
        n, tcpu, res = iterations(c.cas); out.update(iterations=n, cpu_s=tcpu, residus=res)
        h = K.suivi(c.cas); w = h[h[:, 0] > h[-1, 0] - 400]; v = w[:, 1] - w[:, 2]
        if np.ptp(v) > 3e-4*abs(v.mean()) and h[-1, 0] > 1600:         # battement entretenu : moyenne plus longue
            w = h[h[:, 0] > h[-1, 0] - max(800, 0.5*h[-1, 0]*(np.ptp(v) > 3e-3*abs(v.mean())))]
        out["cycle_dp"] = float(np.ptp(w[:, 1] - w[:, 2])/abs((w[:, 1] - w[:, 2]).mean()))   # amplitude crête à crête résiduelle
        out["cycle_perte"] = float(np.ptp(w[:, 5] - w[:, 6])/abs((w[:, 5] - w[:, 6]).mean()))
        if not p.get("transitoire") and len(w) > 10:                   # recale le dernier champ sur la moyenne du cycle résiduel
            bat = out["cycle_dp"] > 1e-3                               # battement rapide : moyenne des sondes, sans passer par le dernier champ
            rap = lambda i, j, k: float((w[:, i] - w[:, j]).mean()/(out["dp_" + k] if bat else h[-1, i] - h[-1, j]))
            for k, q in (("coin", rap(3, 4, "bride")), ("DD2", rap(1, 2, "DD2")), ("bride", rap(3, 4, "bride"))):
                out["dp_" + k] *= q; out["C_" + k] = Cd(out["dp_" + k])
            if out["cycle_dp"] > 1e-3:                                 # le dernier champ n'est pas représentatif : perte prise sur les sondes
                out["K"] = out["K_06L"] = float(2*(w[:, 5] - w[:, 7]).mean() - f*(xf + 3.0))
            else:
                d = 2*float((w[:, 5] - w[:, 7]).mean() - (h[-1, 5] - h[-1, 7])); out["K"] += d; out["K_06L"] += d
            if out["K_iso"]:
                out["K_iso"] = 2*float((w[:, 1] - w[:, 6]).mean())
    except (OSError, IndexError, ValueError):
        pass
    return out


def moyenner(nom, r, debut=0.5):
    """
    Calcul instationnaire : remplace les grandeurs du dernier instant par leur moyenne temporelle, prise
    sur les sondes de pression après la fraction debut de la durée ; ajoute écarts types et période dominante.
    """
    cas = os.path.join(K.CALC, nom); p = json.load(open(os.path.join(cas, "parametres.json"))); h = K.suivi(cas)
    h = h[h[:, 0] > debut*h[-1, 0]]; b, f, L = p["beta"], p["f_conduite"], p["Lav"]; m = h.shape[0]//2
    Cd = lambda dp: float(np.sqrt(1 - b**4)/(b**2*np.sqrt(2*dp)))
    w = np.gradient(h[:, 0]); M = lambda v: float(np.sum(w*v)/np.sum(w))   # moyenne pondérée par le temps (pas variable)
    dd, br, xf = h[:, 1] - h[:, 2], h[:, 3] - h[:, 4], 0.8*L
    q = 2*(h[:, 5] - h[:, 7]) - f*(xf + 3.0)                           # perte singulière entre -3 D et 0,8 Lav
    out = dict(r, instant=dict(C_DD2=r["C_DD2"], C_bride=r["C_bride"], K=r["K"]), t0=float(h[0, 0]), t1=float(h[-1, 0]))
    for k, v in (("DD2", dd), ("bride", br)):
        out["dp_" + k], out["C_" + k], out["ecart_type_dp_" + k] = M(v), Cd(M(v)), float(np.sqrt(M((v - M(v))**2))/M(v))
        out["moities_" + k] = [Cd(float(np.sum(w[:m]*v[:m])/np.sum(w[:m]))), Cd(float(np.sum(w[m:]*v[m:])/np.sum(w[m:])))]
    q0 = out["dp_bride"]/float(br[-1]); out["dp_coin"] = r["dp_coin"]*q0; out["C_coin"] = Cd(out["dp_coin"])   # l'angle suit la bride
    out["K_iso"] = M(2*(h[:, 1] - h[:, 6])) if L > 6.5 else None
    out["K"], out["ecart_type_K"], out["moities_K"] = M(q), float(np.sqrt(M((q - M(q))**2))/M(q)), [float(np.sum(w[:m]*q[:m])/np.sum(w[:m])), float(np.sum(w[m:]*q[m:])/np.sum(w[m:]))]
    tu = np.linspace(h[0, 0], h[-1, 0], len(h)); s = np.interp(tu, h[:, 0], h[:, 4]); s -= s.mean()   # rééchantillonnage régulier pour la FFT
    F = np.abs(np.fft.rfft(s*np.hanning(len(s)))); fr = np.fft.rfftfreq(len(s), tu[1] - tu[0])
    out["frequence"] = float(fr[1 + np.argmax(F[1:])]) if s.std() > 1e-9 else None
    return out


if __name__ == "__main__":
    for nom in sys.argv[1:]:
        r = depouiller(nom)
        print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}, ensure_ascii=False))
