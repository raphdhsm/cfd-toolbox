# -*- coding: utf-8 -*-
"""
Profil NACA 64(1)A412 de l'aile d'essai : passe des 51 cotes de la table I du rapport NACA TR 1232
a une courbe lisse et dense, ecrite dans profil_naca64A412.csv (corde 1, bord d'attaque en 0,0).

    python3 outils/validation/profil.py

Deux ajouts aux cotes publiees :
  - le cercle de bord d'attaque (rayon 0,083 pouce, pente 0,168), sans quoi la courbe serait trop pointue ;
  - un bord de fuite epaissi de 0,35 mm (0,45 mm au total) : la table donne 0,10 mm, impossible a mailler
    avec des couches prismatiques. L'epaisseur est repartie lineairement le long de la corde.
"""
import os
import numpy as np
from scipy.interpolate import CubicSpline

DONNEES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "donnees", "essais_naca")
CORDE, POUCE, AJOUT_BF = 8.0, 25.4, 0.35            # pouces, mm, mm
RAYON, PENTE = 0.083, 0.168

t = np.loadtxt(os.path.join(DONNEES, "ordonnees_naca64A412.csv"), delimiter=",", skiprows=3)
th = np.arctan(PENTE)
centre = RAYON * np.array([np.cos(th), np.sin(th)])
cercle = lambda deg: centre - RAYON * np.array([np.cos(th + np.radians(deg)), np.sin(th + np.radians(deg))])
nez = np.array([cercle(d) for d in (-45, -30, -15, 0, 15, 30, 45)])         # de l'extrados vers l'intrados
P = np.vstack([t[::-1, :2], nez, t[:, 2:]])
s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T) ** 0.5)]             # parametre centripete
s /= s[-1]
cx, cz = CubicSpline(s, P[:, 0]), CubicSpline(s, P[:, 1])
u = np.linspace(0, 1, 4001)
rayon = np.hypot(cx(u, 1), cz(u, 1)) ** 3 / np.abs(cx(u, 1) * cz(u, 2) - cz(u, 1) * cx(u, 2))
x, z = cx(u), cz(u)
i = np.argmin(x)
print("rayon au bord d'attaque : %.4f pouce (table : %.4f) ; ecart aux cotes : 0 par construction" % (rayon[i - 40:i + 40].mean(), RAYON))
# points reguliers en racine de l'abscisse curviligne depuis le nez : serres au bord d'attaque
arc = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(z)))]
n = 45
haut = arc[i] - arc[i] * (np.linspace(1, 0, n) ** 1.8)
bas = arc[i] + (arc[-1] - arc[i]) * (np.linspace(0, 1, n) ** 1.8)
a = np.r_[haut, bas[1:]]
X, Z = np.interp(a, arc, x), np.interp(a, arc, z)
Z += np.where(np.arange(len(X)) < n, 1, -1) * 0.5 * AJOUT_BF / POUCE * np.clip(X, 0, None) / CORDE
np.savetxt(os.path.join(DONNEES, "profil_naca64A412.csv"), np.c_[X, Z] / CORDE, fmt="%.7f", delimiter=",", header="x/c,z/c : bord de fuite extrados -> bord d'attaque -> bord de fuite intrados", comments="# ")
e = np.interp(np.linspace(0, 8, 400), X[:n][::-1], Z[:n][::-1]) - np.interp(np.linspace(0, 8, 400), X[n - 1:], Z[n - 1:])
print("%d points, epaisseur maxi %.2f %%, bord de fuite %.2f mm" % (len(X), 100 * e.max() / CORDE, (Z[0] - Z[-1]) * POUCE))
