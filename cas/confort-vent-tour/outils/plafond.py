#!/usr/bin/env python3
"""
plafond.py -- bruit de mesure et score maximal accessible sur la classe de confort.

Chaque mesure du cas C moyenne 30 échantillons (30 s à 1 Hz). À 0° et à 45°, l'îlot a un plan de
symétrie : deux points images l'un de l'autre mesurent la même grandeur, et leur écart donne le
bruit. Un modèle parfait serait comparé à des mesures bruitées : le taux de classes exactes qu'il
obtiendrait est estimé en ajoutant ce bruit aux mesures (tirage aléatoire).
"""
import numpy as np

from climat import Climat, classe, seize_directions
from mesures import ANGLES, CONFIGS, mesures


def bruit():
    """Écart type du bruit de mesure sur R, par paires de points symétriques (0° et 45°)."""
    M, pts = mesures()
    q = np.round(pts[:, :2], 4)
    idx = {tuple(p + 0.0): i for i, p in enumerate(q)}
    e = {}
    for a, im in ((0.0, lambda p: (p[0], -p[1])), (45.0, lambda p: (-p[1], -p[0]))):
        for c in CONFIGS:
            j = np.array([idx[tuple(np.round(im(p), 4) + 0.0)] for p in q])
            m = j > np.arange(len(j))                           # chaque paire une seule fois, hors axe
            e[(c, a)] = (M[(c, a)] - M[(c, a)][j])[m]
    return {k: float(np.sqrt(np.mean(v**2)/2)) for k, v in e.items()}, float(np.sqrt(np.mean(np.concatenate(list(e.values()))**2)/2))


def plafond(sigma, n=400, graine=0):
    M, pts = mesures()
    rng = np.random.default_rng(graine)
    C = Climat()
    idx = {tuple(np.round(p[:2], 4) + 0.0): i for i, p in enumerate(pts)}
    res = {}
    for c in CONFIGS:
        def R16(M3):
            return seize_directions(lambda a, q: M3[a][[idx[tuple(np.round([x, -y], 4) + 0.0)] for x, y in q]], pts[:, :2])
        ref = classe(C.depassement(R16({a: M[(c, a)] for a in ANGLES})))
        t = []
        for _ in range(n):
            t.append(np.mean(classe(C.depassement(R16({a: M[(c, a)] + rng.normal(0, sigma, len(pts)) for a in ANGLES}))) == ref))
        res[c] = (float(np.mean(t)), float(np.quantile(t, 0.05)), float(np.quantile(t, 0.95)))
    return res


if __name__ == "__main__":
    par, s = bruit()
    for (c, a), v in par.items():
        print(f"{c:9s} {a:4.1f}° : bruit (1 écart type) {v:.3f}")
    print(f"ensemble : {s:.3f}")
    for c, (m, b, h) in plafond(s, 60).items():
        print(f"{c:9s} : un modèle parfait obtiendrait {100*m:.0f} % de classes exactes (5-95 % : {100*b:.0f} à {100*h:.0f} %)")
