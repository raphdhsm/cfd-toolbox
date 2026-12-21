#!/usr/bin/env python3
"""
profil.py -- profils d'approche mesurés (AIJ) et conditions d'entrée du calcul.

U(z)  : valeurs mesurées, interpolation monotone (PCHIP) en ln z ; sous le premier point de
        mesure, loi logarithmique rugueuse de même vitesse.
k(z)  : cas A, mesurée ; cas C, k = sigma_u^2 (règle de l'AIJ ; le rapport k/sigma_u^2 du
        cas A vaut 0,85 à 1,0).
eps(z): production = dissipation, eps = Cmu^1/2 k dU/dz, avec dU/dz pris sur un lissage de U
        (polynôme de degré 4 en ln z) ; échelle de longueur plafonnée au-dessus de la couche
        limite.
z0    : loi logarithmique passant par le premier point de mesure, avec u* = Cmu^1/4 k^1/2
        (méthode de l'AIJ ; elle redonne z0 = 1,7e-4 m sur le cas A, contre 1,8e-4 publié).
"""
import csv
import os

import numpy as np
from scipy.interpolate import PchipInterpolator

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CMU, KAPPA = 0.09, 0.41


def lire(nom):
    with open(os.path.join(RACINE, "donnees", "aij", nom), encoding="utf-8-sig") as fh:
        r = [l for l in csv.reader(fh) if l]
    return np.array([[float(a) for a in l] for l in r[1:]])


class Profil:
    def __init__(self, cas, fact_k=1.0, fact_eps=1.0):
        P = lire({"A": "AF_caseA.csv", "C": "AF_caseC.csv"}[cas])
        self.cas = cas
        self.z, self.U_mes, self.su = P[:, 0], P[:, 1], P[:, 2]
        self.k_mes = P[:, 5] if cas == "A" else self.su**2
        self.zref = {"A": 0.16, "C": 0.02}[cas]         # cas A : toit ; cas C : plan piéton
        z1, U1 = self.z[0], self.U_mes[0]
        self.ustar = CMU**0.25*np.sqrt(self.k_mes[0])
        # U1 = u*/kappa ln((z1+z0)/z0)
        self.z0 = z1/np.expm1(KAPPA*U1/self.ustar)
        self.Lmax = 0.16 if cas == "C" else 0.10
        self.fact_k, self.fact_eps = fact_k, fact_eps
        lz = np.log(self.z)
        self._U = PchipInterpolator(lz, self.U_mes)
        self._k = PchipInterpolator(lz, self.k_mes)
        self._c = np.polyfit(lz, self.U_mes, 4)

    def U(self, z):
        z = np.asarray(z, float)
        log = self.ustar/KAPPA*np.log((z + self.z0)/self.z0)
        mes = self._U(np.log(np.clip(z, self.z[0], self.z[-1])))
        return np.where(z < self.z[0], log, mes)

    def k(self, z):
        return self.fact_k*self._k(np.log(np.clip(z, self.z[0], self.z[-1])))

    def dUdz(self, z):
        z = np.asarray(z, float)
        zz = np.clip(z, 2*self.z[0], self.z[-1])
        lisse = np.polyval(np.polyder(self._c), np.log(zz))/zz
        log = self.ustar/KAPPA/(z + self.z0)
        # raccord en log-log entre la loi logarithmique (z1) et le lissage (2 z1)
        w = np.clip(np.log(z/self.z[0])/np.log(2.0), 0, 1)
        return np.exp((1 - w)*np.log(log) + w*np.log(np.maximum(lisse, 1e-3)))

    def eps(self, z):
        k = self.k(z)
        e = self.fact_eps*np.sqrt(CMU)*k*self.dUdz(z)
        return np.maximum(e, CMU**0.75*k**1.5/self.Lmax)

    def omega(self, z):
        return self.eps(z)/(CMU*self.k(z))


if __name__ == "__main__":
    for c in "AC":
        p = Profil(c)
        print(f"cas {c} : u* = {p.ustar:.4f} m/s, z0 = {p.z0:.2e} m, U(zref = {p.zref}) = {float(p.U(p.zref)):.3f} m/s")
        for z in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.2):
            k, e = float(p.k(z)), float(p.eps(z))
            print(f"  z={z:6.3f}  U={float(p.U(z)):6.3f}  k={k:6.3f}  eps={e:8.4f}  L={CMU**.75*k**1.5/e:6.3f}  nut/nu={CMU*k*k/e/1.5e-5:7.0f}")
