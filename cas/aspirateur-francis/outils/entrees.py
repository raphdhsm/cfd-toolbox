#!/usr/bin/env python3
"""
entrees.py -- conditions d'entrée tirées des mesures publiées.

  ErcoftacEntree   profils de Clausen, Koh et Wood (1993), cas ERCOFTAC 60, x = -25 mm
  SortieRoue       sortie de roue FLINDT à charge partielle (phi = 0,26), d'après les
                   figures vectorielles de Susan-Resiga et al. (2008)
  TroisTourbillons section S1 autour du rendement optimal (phi = 0,34 à 0,41) : modèle à
                   trois tourbillons de Susan-Resiga et al. (2006), tableau 1

    python3 entrees.py        contrôle des débits et des nombres de swirl
"""
import os
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(os.path.dirname(ICI), "donnees", "reference")
KAPPA, E_ = 0.41, 9.8


def spalding(yp):
    """u+(y+) par la loi de Spalding."""
    yp = np.atleast_1d(yp).astype(float)
    u = np.minimum(yp, np.log(1 + KAPPA*yp)/KAPPA + 5)
    for _ in range(60):
        ku = np.minimum(KAPPA*u, 40)
        f = u + (np.exp(ku) - 1 - ku - ku**2/2 - ku**3/6)/E_ - yp
        d = 1 + KAPPA*(np.exp(ku) - 1 - ku - ku**2/2)/E_
        u = u - f/d
    return u


# ---------------------------------------------------------------------------
#  ERCOFTAC cas 60
# ---------------------------------------------------------------------------
class ErcoftacEntree:
    U0, R, NU = 11.6, 0.130, 1.5e-5
    TWX, TWZ = 0.00282, 0.00190              # contraintes pariétales mesurées / U0^2

    def __init__(self, rapport_nut=14.5):
        d = os.path.join(REF, "ercoftac60")
        lit = lambda f: np.array([[float(v) for v in l.split()] for l in open(os.path.join(d, f))
                                  if l.strip() and not l.startswith("#")])
        m = lit("mm-25.dat")[:-1]                        # dernier point : axe extrapolé
        m = m[m[:, 0] < 129.9]
        self.y, self.U, self.W = np.r_[m[:, 0]*1e-3, 0.130], np.r_[m[:, 1], 11.254], np.r_[m[:, 2], 0.0]
        uu, vv, ww, uv, vw = (lit(f"{c}-25.dat") for c in ("usq", "vsq", "wsq", "uv", "vw"))
        U2 = self.U0**2
        self.yk = uu[:, 0]*1e-3
        self.k = 0.5*(uu[:, 1] + vv[:, 1] + ww[:, 1])*1e-2*U2
        self.ut = (np.hypot(self.TWX, self.TWZ)*U2)**0.5
        # viscosité turbulente mesurée : |tau|/|dV/dy| dans la couche limite
        dU = np.gradient(self.U, self.y); dW = np.gradient(self.W + 0*self.y, self.y)
        S = np.hypot(np.interp(self.yk, self.y, dU), np.interp(self.yk, self.y, dW))
        self.nut_mes = np.hypot(uv[:, 1], vw[:, 1])*1e-2*U2/np.maximum(S, 1e-9)
        self.r_nut = rapport_nut

    def vitesse(self, r):
        y = np.maximum(self.R - np.asarray(r, float), 1e-9)
        U, W = np.interp(y, self.y, self.U), np.interp(y, self.y, self.W)
        bas = y < self.y[0]                              # sous le premier point : loi de Spalding
        f = spalding(y[bas]*self.ut/self.NU)/spalding(self.y[0]*self.ut/self.NU)
        U[bas], W[bas] = self.U[0]*f, self.W[0]*f
        return U, W

    def turbulence(self, r):
        """k et nut : mesures dans la couche limite, nut/nu imposé dans le coeur."""
        y = np.maximum(self.R - np.asarray(r, float), 1e-9)
        kp = self.ut**2/0.3                              # équilibre de paroi
        yk, k = np.r_[0.0, 1.5e-3, self.yk, 0.130], np.r_[kp, kp, self.k, self.k[-1]]
        ki = np.exp(np.interp(y, yk, np.log(k)))
        nc = self.r_nut*self.NU
        lm = KAPPA*y*self.ut
        nmax = self.nut_mes[:5].max()
        bl = np.interp(y, np.r_[0, 0.010, 0.016, 0.130], np.r_[nmax, nmax, nc, nc])
        nut = np.maximum(np.minimum(lm, bl), 0.05*self.NU)
        yp = y*self.ut/self.NU
        ki = ki*(1 - np.exp(-yp/8.0))**2 + 1e-8           # amortissement en sous-couche
        return ki, nut


# ---------------------------------------------------------------------------
#  FLINDT : constantes du modèle réduit
# ---------------------------------------------------------------------------
RCOL, NU_EAU, RHO, G = 0.200, 1.0e-6, 998.0, 9.81
N_PL = 750.0/60                    # tr/s : Re = 6,3e6 au point phi = 0,26 (Ciocan et al., 2007)
N_OPT = 1000.0/60                  # tr/s : mesures LDV autour de l'optimum (2006)
PSI = 1.18


def vref(n, psi=PSI):
    """sqrt(2 g H) : vitesse de référence des figures de 2008."""
    return np.sqrt(psi)*2*np.pi*n*RCOL


class SortieRoue:
    """
    phi = 0,26 : Vm(s) et Vtheta(s) lus sur la figure 2, section de sortie de roue de
    la figure 1. La direction méridienne n'est pas publiée : on la prend tangente au
    cône de roue (-27,5 deg) et à la ceinture (+8,5 deg), avec
        delta(s) = 8,5 - 36 (1 - s)^m,
    où m est réglé pour retrouver le débit publié phi = 0,26.
    """
    PHI = 0.26

    def __init__(self, phi=None, tu=0.035, rapport_nut=110.0):
        import maillage as M
        lit = lambda n: np.loadtxt(os.path.join(REF, n + ".csv"), delimiter=",")
        self.vm, self.vt = lit("flindt_phi026_entree_vm"), lit("flindt_phi026_entree_vtheta")
        self.r = np.linspace(M.A_[1], M.B_[1], 4001)
        self.z = M.entree_flindt()(self.r)
        s = np.r_[0, np.cumsum(np.hypot(np.diff(self.z), np.diff(self.r)))]
        self.s = s/s[-1]
        self.phi = phi or self.PHI
        self.tu, self.rnut = tu, rapport_nut
        smax = self.vm[-1, 0]
        # paroi comprise dans la figure (Vm -> 0) : on garde le profil hors sous-couche
        self.Vm = np.interp(self.s*smax, *self._coeur(self.vm).T)
        self.Vt = np.interp(self.s*smax, *self._coeur(self.vt).T)
        from scipy.optimize import brentq
        self.m = brentq(lambda m: self._phi(m) - self.phi, 0.3, 12)
        self.delta = self._delta(self.m)

    @staticmethod
    def _coeur(c):
        """Retire les points tracés dans la sous-couche, aux deux extrémités."""
        s, v = c[:, 0], c[:, 1]
        ok = (s > 0.004) & (s < s[-1] - 0.004) & (v > 0.02)
        s, v = s[ok], v[ok]
        _, i = np.unique(s, return_index=True)
        s, v = s[i], v[i]
        return np.c_[np.r_[0, s, c[-1, 0]], np.r_[v[0], v, v[-1]]]

    def _delta(self, m):
        return np.radians(8.5 - 36.0*(1 - self.s)**m)

    def flux(self, delta):
        """Composante normale intégrable : Vz dr - Vr dz, par unité de dr."""
        return self.Vm*(np.cos(delta) - np.sin(delta)*np.gradient(self.z, self.r))

    def _phi(self, m):
        return 2*np.trapezoid(self.flux(self._delta(m))*self.r, self.r)*np.sqrt(PSI)

    def swirl(self):
        f = self.flux(self.delta)*self.r
        return (np.trapezoid(self.r*self.Vt*f, self.r)/np.trapezoid(self.Vm*f, self.r)/self.r[-1],
                np.trapezoid(self.r*self.Vt*f, self.r)/np.trapezoid(self.Vm*f, self.r))

    def vitesse(self, r, n=N_PL):
        """(Vz, Vr, Vtheta) en m/s aux rayons r (m) de la section d'entrée."""
        x = np.asarray(r)/RCOL; V = vref(n)
        vm, vt, de = (np.interp(x, self.r, a) for a in (self.Vm, self.Vt, self.delta))
        return V*vm*np.cos(de), V*vm*np.sin(de), V*vt

    def turbulence(self, r, n=N_PL):
        vz, vr, vt = self.vitesse(r, n)
        k = 1.5*self.tu**2*(vz**2 + vr**2 + vt**2)
        return k, np.full_like(k, self.rnut*NU_EAU)


class TroisTourbillons:
    """
    w(r) = W0 r + W1 R1^2/r [1-exp(-r^2/R1^2)] + W2 R2^2/r [1-exp(-r^2/R2^2)]
    u(r) = U0 + U1 exp(-r^2/R1^2) + U2 exp(-r^2/R2^2)
    en unités de rayon de col et de vitesse périphérique. Paramètres lissés en phi sur
    les 17 points du tableau 1 (droites ; parabole pour W2), comme dans l'article.
    """
    TAB = np.array([
        # phi    psi    n     W0       W1       W2      U0       U1       U2       R1       R2
        [0.340, 1.18, 1000, 0.31765, -0.62888, 2.2545, 0.30697, 0.01056, -0.31889, 0.46643, 0.13051],
        [0.360, 1.18, 1000, 0.26675, -0.79994, 3.3512, 0.31501, 0.07324, -0.29672, 0.36339, 0.09304],
        [0.368, 1.18, 1000, 0.27113, -0.80310, 3.4960, 0.31991, 0.08710, -0.27350, 0.37291, 0.08305],
        [0.380, 1.18, 1000, 0.27536, -0.81730, 3.5187, 0.32447, 0.10618, -0.23545, 0.38125, 0.07188],
        [0.390, 1.18, 1000, 0.27419, -0.86579, 3.2687, 0.32916, 0.12677, -0.19061, 0.37819, 0.06502],
        [0.410, 1.18, 1000, 0.28802, -0.96687, 1.4590, 0.33623, 0.19121, -0.09215, 0.39108, 0.05012],
        [0.368, 1.00, 1000, 0.27710, -0.77440, 3.3913, 0.31704, 0.08107, -0.24619, 0.38128, 0.08289],
        [0.380, 1.00, 1000, 0.26726, -0.83772, 3.1082, 0.32442, 0.11387, -0.19284, 0.35948, 0.07312],
        [0.370, 1.11, 1000, 0.28119, -0.77668, 3.5520, 0.31731, 0.08308, -0.25254, 0.38947, 0.07904],
        [0.368, 1.30, 1000, 0.29078, -0.79348, 3.4239, 0.31599, 0.10086, -0.25499, 0.39536, 0.07939],
        [0.380, 1.30, 1000, 0.27618, -0.85846, 3.2696, 0.32691, 0.12280, -0.19933, 0.37413, 0.06734],
        [0.410, 1.30, 1000, 0.27670, -0.96571, 2.2165, 0.33816, 0.17829, -0.10984, 0.37930, 0.05021],
        [0.370, 1.11, 500, 0.27854, -0.77371, 3.4491, 0.31685, 0.09058, -0.21118, 0.38535, 0.07827],
        [0.340, 1.18, 500, 0.29630, -0.67299, 2.7487, 0.30509, 0.02987, -0.32612, 0.41942, 0.11679],
        [0.368, 1.18, 500, 0.27151, -0.78970, 3.5902, 0.31617, 0.09131, -0.22465, 0.37450, 0.07914],
        [0.380, 1.18, 500, 0.27659, -0.79568, 3.3111, 0.32135, 0.11063, -0.17502, 0.38765, 0.07002],
        [0.410, 1.18, 500, 0.28624, -0.93559, 0.76010, 0.33243, 0.19587, -0.06119, 0.39588, 0.05147]])
    R0 = 1.0636
    DEG = dict(W0=1, W1=1, W2=2, U0=1, U1=1, U2=1, R1=1, R2=1)

    def __init__(self, phi, point=None, tu=0.035, rapport_nut=110.0, swirl=1.0):
        """point : indice de ligne du tableau (sinon, lissage en phi) ; swirl : facteur sur w."""
        self.tu, self.rnut, self.fs = tu, rapport_nut, swirl
        noms = list(self.DEG)
        if point is not None:
            self.p = dict(zip(noms, self.TAB[point, 3:])); self.phi = self.TAB[point, 0]
        else:
            self.p = {c: np.polyval(np.polyfit(self.TAB[:, 0], self.TAB[:, 3 + i], self.DEG[c]), phi)
                      for i, c in enumerate(noms)}
            self.phi = phi
        r = np.linspace(1e-6, self.R0, 20001)
        self.brut = 2*np.trapezoid(self._u(r)*r, r)      # phi avant recalage
        self.f = 1.0
        self.f = self.phi/(2*np.trapezoid(self.u(r)*r, r))

    def _u(self, r):
        p = self.p
        return p["U0"] + p["U1"]*np.exp(-r**2/p["R1"]**2) + p["U2"]*np.exp(-r**2/p["R2"]**2)

    def _bl(self, r, d=0.010):
        """Couche limite pariétale mince (puissance 1/7), absente du modèle publié."""
        return np.clip((self.R0 - r)/d, 1e-6, 1)**(1/7)

    def u(self, r):
        return self.f*self._u(r)*self._bl(r)

    def w(self, r):
        p = self.p; r = np.maximum(r, 1e-9)
        return self.fs*self._bl(r)*(p["W0"]*r + p["W1"]*p["R1"]**2/r*(1 - np.exp(-r**2/p["R1"]**2))
                                    + p["W2"]*p["R2"]**2/r*(1 - np.exp(-r**2/p["R2"]**2)))

    def swirl(self):
        """Nombre de swirl, équation (23) de Susan-Resiga et al. (2006)."""
        r = np.linspace(1e-6, self.R0, 20001); u, w = self.u(r), self.w(r)
        g = w**2/r
        I = np.r_[0, np.cumsum(0.5*(g[1:] + g[:-1])*np.diff(r))]
        dp = -(I[-1] - I)
        return np.trapezoid(u*w*r**2, r)/np.trapezoid((u**2 + dp)*r, r)/self.R0

    def vitesse(self, r, n=N_OPT):
        x = np.asarray(r)/RCOL; V = 2*np.pi*n*RCOL
        return V*self.u(x), 0*x, V*self.w(x)

    def turbulence(self, r, n=N_OPT):
        vz, vr, vt = self.vitesse(r, n)
        k = 1.5*self.tu**2*(vz**2 + vt**2)
        return k, np.full_like(k, self.rnut*NU_EAU)


if __name__ == "__main__":
    e = ErcoftacEntree(); r = np.linspace(0, e.R, 200001)[:-1]
    U, W = e.vitesse(r); k, nut = e.turbulence(r)
    print("ERCOFTAC  débit : U moyen = %.3f m/s (publié U0 = 11,6) ; W max / U0 = %.3f (publié 0,59)"
          % (2*np.trapezoid(U*r, r)/e.R**2, W.max()/e.U0))
    print("          u_tau = %.3f m/s ; nut/nu mesuré dans la couche limite :" % e.ut, np.round(e.nut_mes/e.NU, 1))
    for y in (0.0008, 0.002, 0.004, 0.008, 0.012, 0.02, 0.1):
        i = np.argmin(np.abs(e.R - r - y)); print("          y = %5.1f mm  U %.2f  W %.2f  k/U0^2 %.5f  nut/nu %.1f"
                                                  % (y*1e3, U[i], W[i], k[i]/e.U0**2, nut[i]/e.NU))
    s = SortieRoue()
    print("FLINDT phi = 0,26 : exposant m = %.3f ; phi = %.4f ; Sw = %.3f (R entrée) / %.3f (R col), publié 0,64"
          % (s.m, s._phi(s.m), *s.swirl()))
    print("          sqrt(2gH) = %.2f m/s, H = %.2f m, Re = %.2e" % (vref(N_PL), vref(N_PL)**2/2/G,
                                                                   2*np.pi*N_PL*RCOL*2*RCOL/NU_EAU))
    print("FLINDT S1, trois tourbillons lissés en phi :")
    for phi in np.arange(0.34, 0.4101, 0.01):
        t = TroisTourbillons(phi); print("   phi = %.3f  phi intégré avant recalage %.4f (%+.1f %%)  S = %+.3f  w paroi %.3f  u axe %.3f"
                                         % (phi, t.brut, 100*(t.brut/phi - 1), t.swirl(), t.w(1.04), t.u(1e-6)))
    for j in range(6):
        t = TroisTourbillons(None, point=j); print("   tableau 1, phi = %.3f : phi intégré %.4f, S = %+.3f" % (t.phi, t.brut, t.swirl()))
