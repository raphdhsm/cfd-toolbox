#!/usr/bin/env python3
"""test_symetries.py -- contrôle de la reconstruction des 16 directions et des dépassements sur
des champs synthétiques de réponse connue. F(b, x) est invariante par rotation/symétrie conjointe du
vent b et du point x : la reconstruction doit redonner F(b_n, x) à la précision machine."""
import numpy as np

from climat import Climat, mesures_seize, observations, seize_directions
from mesures import ANGLES, mesures


def F(b, x):
    s, t = x @ b, np.abs(x[:, 0]*b[1] - x[:, 1]*b[0])
    return 1 + 0.7*s - 0.3*s**3 + 0.5*t + 0.2*np.max(np.abs(x), 1)*s + 0.1*(b[0]*b[1])**2*s


vent = lambda a: np.array([np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))])
rng = np.random.default_rng(1)
q = rng.uniform(-1.5, 1.5, (500, 2))
R = seize_directions(lambda a, x: F(vent(a), x), q)
e = max(np.abs(R[n] - F(vent(22.5*n), q)).max() for n in range(16))
print(f"16 directions depuis 3 calculs : écart max {e:.1e}")
assert e < 1e-12

M, pts = mesures()
S = {("tour", a): F(vent(a)*[1, -1], pts[:, :2]) for a in ANGLES}          # vent de l'essai : sens horaire
R = mesures_seize(S, pts, "tour")
e = max(np.abs(R[n] - F(vent(22.5*n), pts[:, :2])).max() for n in range(16))
print(f"16 directions depuis 3 essais  : écart max {e:.1e}")
assert e < 1e-12

c = Climat()
ff, dd, _ = observations()
for r, seuil in ((1.0, 5.0), (0.8, 5.0), (1.3, 5.0), (1.0, 15.0)):
    P = c.depassement(np.full((16, 1), r), seuil)[0]
    u = seuil/(c.c*r)                       # FF est arrondi à 0,1 m/s : encadrement par les bords de la classe
    bas, haut = 100*np.mean(ff > u + 0.05), 100*np.mean(ff > u - 0.05)
    print(f"R = {r} partout, seuil {seuil} : {P:.3f} % ; comptage direct des heures : entre {bas:.3f} et {haut:.3f} %")
    assert bas - 1e-9 <= P <= haut + 1e-9
# rapport non nul pour un seul secteur : seules les heures de ce secteur comptent
R = np.zeros((16, 1)); R[2] = 1.2
to = (270 - dd) % 360
direct = 100*np.mean((dd > 0) & (np.abs((to - 45 + 180) % 360 - 180) < 11.25) & (ff*c.c*1.2 > 5))
print(f"vent de SO seul, R = 1,2 : {c.depassement(R)[0]:.3f} % ; comptage direct {direct:.3f} % (secteur 22,5° contre 20° observés)")
