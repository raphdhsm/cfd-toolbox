#!/usr/bin/env python3
"""
criticite.py -- état critique de l'écoulement tournant en sortie de roue (Benjamin, 1962).

Reprend l'analyse de Susan-Resiga et al. (2006) : petites perturbations axisymétriques
stationnaires psi(y) exp(i kappa z), y = r^2/2, de l'équation de Long-Squire :
    psi'' - C(y) psi = kappa^2 psi/(2y),   psi(0) = psi(Y0) = 0,
    C = u''/u - K K'/(2 y^2 u^2),          K = r w.
Toutes les valeurs propres négatives : écoulement supercritique. Une valeur positive :
écoulement subcritique, capable de porter des ondes stationnaires.

    python3 criticite.py      -> seuil phi_c et donnees/criticite.json
"""
import json
import os
import sys
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import entrees as E                                                   # noqa: E402


def valeurs_propres(t, N=600, nb=4):
    """kappa^2 (les nb plus grandes) pour un profil TroisTourbillons t (dérivées analytiques)."""
    p = t.p; Y0 = t.R0**2/2
    # noeuds resserrés vers l'axe, où se trouve le tourbillon central
    y = Y0*np.linspace(0, 1, N + 2)**1.6
    ym = 0.5*(y[1:] + y[:-1]); h = np.diff(y)
    Y1, Y2 = p["R1"]**2/2, p["R2"]**2/2
    e1, e2 = np.exp(-ym/Y1), np.exp(-ym/Y2)
    u = p["U0"] + p["U1"]*e1 + p["U2"]*e2
    u2 = p["U1"]/Y1**2*e1 + p["U2"]/Y2**2*e2
    K = 2*p["W0"]*ym + p["W1"]*p["R1"]**2*(1 - e1) + p["W2"]*p["R2"]**2*(1 - e2)
    Kp = 2*p["W0"] + p["W1"]*p["R1"]**2/Y1*e1 + p["W2"]*p["R2"]**2/Y2*e2
    C = u2/u - K*Kp/(2*ym**2*u**2)
    # éléments finis P1, quadrature au milieu
    A = np.zeros((N + 2, N + 2)); B = np.zeros_like(A)
    for e in range(N + 1):
        i = np.ix_([e, e + 1], [e, e + 1])
        m = h[e]*np.array([[2, 1], [1, 2]])/6
        A[i] += -np.array([[1, -1], [-1, 1]])/h[e] - C[e]*m
        B[i] += m/(2*ym[e])
    w = eigh(A[1:-1, 1:-1], B[1:-1, 1:-1], eigvals_only=True, subset_by_index=[N - nb, N - 1])
    return w[::-1], u.min()


if __name__ == "__main__":
    phis = np.arange(0.348, 0.4101, 0.002)
    L = []
    for phi in phis:
        k2, um = valeurs_propres(E.TroisTourbillons(phi)); L.append([phi, *k2, um])
    L = np.array(L)
    f = lambda x: valeurs_propres(E.TroisTourbillons(x))[0][0]
    pc = brentq(f, 0.352, 0.40)
    pc2 = brentq(lambda x: valeurs_propres(E.TroisTourbillons(x), N=1200)[0][0], 0.352, 0.40)
    for l in L[::3]:
        print("phi = %.3f  kappa^2 = " % l[0] + "  ".join("%9.1f" % v for v in l[1:5]) + "   u min = %.3f" % l[5])
    print(f"phi critique = {pc:.4f} (N = 600), {pc2:.4f} (N = 1200) ; publié 0,365 ; S = {E.TroisTourbillons(pc).swirl():.3f}")
    json.dump(dict(phi=L[:, 0].tolist(), kappa2=L[:, 1:5].tolist(), phi_c=pc2, S_c=E.TroisTourbillons(pc2).swirl()),
              open(os.path.join(os.path.dirname(ICI), "donnees", "criticite.json"), "w"), indent=1)
