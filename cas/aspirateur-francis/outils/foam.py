#!/usr/bin/env python3
"""
foam.py -- lecture des résultats OpenFOAM et reconstruction des champs structurés.

Les mailles d'un maillage 2D de maillage.py sont numérotées bloc par bloc, ligne par
ligne : les champs se rangent donc directement en tableaux (ni, nj), sans interpolation.
"""
import json
import os
import re
import sys
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import maillage as M                                                  # noqa: E402

CALCULS = os.path.join(os.path.dirname(ICI), "calculs")
NC = dict(scalar=1, vector=3, symmTensor=6, tensor=9)


def params(nom):
    return json.load(open(os.path.join(CALCULS, nom, "parametres.json")))


def instants(cas):
    t = [d for d in os.listdir(cas) if re.fullmatch(r"[0-9.]+(e-?\d+)?", d)]
    return sorted(t, key=float)


def _bloc(b, i, binaire):
    """Lit « nonuniform List<type> N ( ... ) » à partir de l'octet i."""
    m = re.compile(rb"nonuniform\s+List<(\w+)>\s*(\d+)\s*\(").search(b, i)
    typ, n = m.group(1).decode(), int(m.group(2)); nc = NC[typ]
    if binaire:
        a = np.frombuffer(b, float, n*nc, m.end())
    else:
        fin = b.index(b"\n)", m.end())
        a = np.array(b[m.end():fin].replace(b"(", b" ").replace(b")", b" ").split(), float)
    return a.reshape(n, nc) if nc > 1 else a


def lire(fichier, patch=None, n=None):
    """Champ interne (patch=None) ou valeurs d'un patch ; n sert aux champs uniformes."""
    b = open(fichier, "rb").read()
    binaire = re.search(rb"format\s+(\w+)", b[:800]).group(1) == b"binary"
    if patch is None:
        i = b.index(b"internalField")
    else:
        m = re.compile(rb"\n\s*" + patch.encode() + rb"\s*\n\s*\{").search(b, b.index(b"boundaryField"))
        i = m.end()
        i = re.compile(rb"\n\s*value\s").search(b, i).start()
    u = re.compile(rb"\S+\s+(uniform|nonuniform)").search(b, i)
    if u.group(1) == b"uniform":
        v = re.compile(rb"uniform\s+(\([^)]*\)|\S+?);").search(b, i).group(1)
        a = np.array(v.strip(b"()").split(), float)
        a = a if len(a) > 1 else a[0]
        return np.broadcast_to(a, (n,) + np.shape(a)) if n else a
    return _bloc(b, i, binaire)


def iterations(cas):
    log = open(os.path.join(cas, "log.foamRun")).read()
    return len(re.findall(r"(?m)^Time = ", log)), float(re.findall(r"ExecutionTime = ([\d.]+)", log)[-1]), "\nEnd" in log[-3000:]


def derive(cas, fenetre=500):
    """Variation relative de la pression d'entrée sur les dernières itérations (critère de convergence)."""
    import glob
    fs = sorted(glob.glob(os.path.join(cas, "postProcessing", "pEntree", "*", "*.dat")),
                key=lambda f: float(os.path.basename(os.path.dirname(f))))              # reprises concaténées
    a = np.array([[float(v) for v in l.split()] for f in fs for l in open(f) if not l.startswith("#")])
    b = a[a[:, 0] >= a[-1, 0] - fenetre, 1]
    return float(np.ptp(b)/abs(b[-1]))


def residus(cas, nmax=None):
    """Résidus initiaux par variable, dernier passage de chaque itération."""
    R = {}
    for l in open(os.path.join(cas, "log.foamRun")):
        m = re.match(r"\w+:\s+Solving for (\w+), Initial residual = ([\d.e+-]+)", l)
        if m:
            R.setdefault(m.group(1), []).append(float(m.group(2)))
    return R


class Ercoftac:
    """Champs structurés du diffuseur : z(i), eta(j), U, p, k..."""

    def __init__(self, nom):
        self.nom, self.cas = nom, os.path.join(CALCULS, nom)
        self.p = p = params(nom)
        self.a = np.radians(10.0)
        self.ni, self.nj = p["nz"], p["nr"]
        t = instants(self.cas)[-1]
        self.t = t
        d = os.path.join(self.cas, t)
        # noeuds : identiques à ceux du mailleur
        f, d1 = p.get("f", 1.0), p.get("d1", 1.6e-3)
        eta = 1 - M.bilaterale(1.0, self.nj, d1/M.R0E, 2.6e-3/f/M.R0E)[::-1]
        n1, n2 = round(10*f), round(110*f)
        x = np.r_[np.linspace(-0.025, 0, n1 + 1)[:-1], M.geometrique(M.XE*np.cos(self.a), n2, 0.0025/f)]
        self.zn, self.etan = x, eta
        self.z, self.eta = 0.5*(x[1:] + x[:-1]), 0.5*(eta[1:] + eta[:-1])
        self.R = M.R0E + np.maximum(self.z, 0)*np.tan(self.a)
        N = self.ni*self.nj
        g = lambda nm: lire(os.path.join(d, nm))[:N].reshape((self.ni, self.nj, -1)).squeeze()
        U = g("U"); self.Ur, self.Ut, self.Uz = U[..., 0], U[..., 1], U[..., 2]
        self.P, self.k = g("p"), g("k")
        self.nut = g("nut")
        self.NU, self.U0 = 1.5e-5, 11.6

    def interp(self, F, z, eta, paroi=None):
        from scipy.interpolate import RegularGridInterpolator
        e, G = np.r_[0.0, self.eta], np.c_[F[:, :1], F]        # symétrie sur l'axe
        if paroi is not None:
            e, G = np.r_[e, 1.0], np.c_[G, np.full(len(F), paroi)]
        else:
            e, G = np.r_[e, 1.0], np.c_[G, F[:, -1:]]
        return RegularGridInterpolator((self.z, e), G, bounds_error=False, fill_value=None)(np.c_[z, eta])

    def station(self, x, y):
        """Profil normal à la paroi : U parallèle à la paroi, W, k à la distance y (x le long de la paroi)."""
        a = self.a if x > 0 else 0.0
        zw, rw = (x*np.cos(a), M.R0E + x*np.sin(a)) if x > 0 else (x, M.R0E)
        z, r = zw + y*np.sin(a), np.maximum(rw - y*np.cos(a), 0)
        eta = r/(M.R0E + np.maximum(z, 0)*np.tan(self.a))
        uz, ur, w, k = (self.interp(F, z, eta, 0.0 if F is not self.k else None) for F in (self.Uz, self.Ur, self.Ut, self.k))
        sg = 1.0
        return uz*np.cos(a) + sg*ur*np.sin(a), w, k

    def cp_paroi(self):
        """(x le long de la paroi, Cp = -2p/U0^2) : convention des mesures (dépression positive)."""
        x = np.where(self.z > 0, self.z/np.cos(self.a), self.z)
        return x, -2*self.P[:, -1]/self.U0**2

    def yplus(self):
        y = (self.R*(1 - self.eta[-1]))*np.cos(self.a)
        return y*self.utau()/self.NU

    def utau(self):
        """Vitesse de frottement, loi de paroi en k si y+ > 11, gradient sinon."""
        y = self.R*(1 - self.eta[-1])*np.cos(self.a)
        Ul = np.hypot(self.Uz[:, -1]*np.cos(self.a) + self.Ur[:, -1]*np.sin(self.a), self.Ut[:, -1])
        uk = 0.09**0.25*np.sqrt(np.maximum(self.k[:, -1], 0)); yp = uk*y/self.NU
        log = uk*0.41*Ul/np.log(np.maximum(9.8*yp, 1.01))
        return np.where(yp > 11.5, np.sqrt(log), np.sqrt(self.NU*Ul/y))

    def tau(self):
        """(tau_x, tau_theta)/U0^2 le long de la paroi."""
        u = self.Uz[:, -1]*np.cos(self.a) + self.Ur[:, -1]*np.sin(self.a); w = self.Ut[:, -1]; V = np.hypot(u, w)
        t = self.utau()**2/self.U0**2
        return t*u/V, t*w/V

    def bilan(self, z):
        """Moyennes de section : pression (aire), flux d'énergie cinétique, débit, pression totale."""
        e0, e1 = self.etan[:-1], self.etan[1:]
        out = []
        for F in (self.P, self.Uz, 0.5*(self.Uz**2 + self.Ur**2 + self.Ut**2), 0.5*self.Uz**2, 0.5*self.Ut**2):
            out.append(np.array([np.interp(z, self.z, F[:, j]) for j in range(self.nj)]))
        p, uz, ec, ex, et = out
        R = M.R0E + max(z, 0)*np.tan(self.a)
        dA = np.pi*R**2*(e1**2 - e0**2); Q = (uz*dA).sum()
        return dict(A=dA.sum(), Q=Q, p=(p*dA).sum()/dA.sum(), pq=(p*uz*dA).sum()/Q, ec=(ec*uz*dA).sum()/Q,
                    ez=(ex*uz*dA).sum()/Q, et=(et*uz*dA).sum()/Q, pw=p[-1])
