# -*- coding: utf-8 -*-
"""
Methode des anneaux tourbillonnaires (« vortex lattice ») pour une aile sous la surface de l'eau.

Fluide parfait, aile mince. La surface est a pression constante (grand nombre de Froude) : elle se comporte
comme une aile image de MEME circulation, symetrique par rapport a la surface. C'est l'hypothese du rapport
NACA TR 1232 et celle des calculs CFD de l'etude ; ici elle est resolue sans la simplifier a un seul tourbillon.

    pente, k, Gamma, y = aile(envergure, corde(y), x_quart(y), immersion)     k = trainee induite / CL^2
"""
import numpy as np


def segment(P, A, B):
    """vitesse induite en P (n,3) par les segments A->B (m,3) de circulation 1 -> (n,m,3)"""
    a, b = P[:, None] - A[None], P[:, None] - B[None]
    c = np.cross(a, b)
    na, nb = np.linalg.norm(a, axis=2), np.linalg.norm(b, axis=2)
    d = na * nb * (na * nb + (a * b).sum(2))
    return c * ((na + nb) / np.where(np.abs(d) < 1e-14, np.inf, d))[..., None] / (4 * np.pi)


def trefftz(Gy, y, ym, f=None):
    """trainee induite / (rho) et portance / (rho U) d'une circulation Gamma(ym), sillage et image compris"""
    dy = np.diff(y)
    g = np.diff(np.r_[0, Gy, 0])
    r = ym[:, None] - y[None]
    w = (g / (2 * np.pi * r)).sum(1)
    if f:
        w = w + (g * r / (2 * np.pi * (r ** 2 + (2 * f) ** 2))).sum(1)
    return 0.5 * abs(np.sum(Gy * w * dy)), np.sum(Gy * dy)


def aile(b, corde, x_quart, f=None, nx=10, ny=60, loin=200.0, incidence=None):
    """b : envergure ; corde(y), x_quart(y) ; f : immersion (None = eau infinie) ; incidence(y) en radians (1 partout par defaut).
    Rend dCL/dalpha [1/degre], k, Gamma(y) pour U = 1, y"""
    th = np.linspace(np.pi, 0, ny + 1)
    y = 0.5 * b * np.cos(th)                                                # serre aux bouts
    s = 0.5 * (1 - np.cos(np.linspace(0, np.pi, nx + 1)))
    X = lambda t, y: x_quart(y) - 0.25 * corde(y) + t * corde(y)
    s1 = s[:-1] + 0.25 * np.diff(s)                                         # tourbillon lie au quart de chaque panneau
    s2 = s[:-1] + 0.75 * np.diff(s)                                         # point de controle aux trois quarts
    ym = 0.5 * b * np.cos(0.5 * (th[1:] + th[:-1]))                          # au milieu de l'angle : exact pour une charge elliptique
    A = np.array([(X(t, y[j]), y[j], 0) for t in s1 for j in range(ny)])
    B = np.array([(X(t, y[j + 1]), y[j + 1], 0) for t in s1 for j in range(ny)])
    P = np.array([(X(t, ym[j]), ym[j], 0) for t in s2 for j in range(ny)])
    L = np.array([loin * b, 0, 0])
    fer = lambda dz: (segment(P, A + L + dz, A + dz) + segment(P, A + dz, B + dz) + segment(P, B + dz, B + L + dz))[..., 2]
    M = fer(np.zeros(3))
    if f:
        M = M + fer(np.array([0, 0, 2 * f]))
    G = np.linalg.solve(M, -(incidence(P[:, 1]) if incidence else np.ones(len(P))))              # U = 1
    Gy = G.reshape(nx, ny).sum(0)
    dy = np.diff(y)
    S = np.sum(corde(ym) * dy)
    CL = 2 * np.sum(Gy * dy) / S                                            # par radian
    Di, _ = trefftz(Gy, y, ym, f)
    CDi = 2 * Di / S
    return CL * np.pi / 180, CDi / CL ** 2, Gy, ym


if __name__ == "__main__":
    for A in (4.0, 7.0, 10.0):
        for f in (None, 3.09, 0.84, 0.59):
            p, k, _, _ = aile(A, lambda y: np.ones_like(y), lambda y: np.zeros_like(y), f)
            print("allongement %4.1f  immersion %-5s cordes : pente %.4f par degre, k = %.4f (elliptique : %.4f)" % (A, f or "inf.", p, k, 1 / (np.pi * A)))
