#!/usr/bin/env python3
"""
releve_geometrie.py -- remonte de la vue isométrique de l'article (figure 1) aux cotes de la salle.

La figure est une projection orthographique isométrique : un point (x, y, z) y tombe en
    X = X0 + (y - x) cos30 S        Y = Y0 + (x + y)/2 S - z S
avec S en pixels par mètre. S, X0 et Y0 se calent sur les coins de la salle, dont les trois cotes
sont publiées (5,084 x 6,484 x 3,150 m). Les arêtes verticales sont détectées automatiquement :
une arête posée au sol donne x, y et la hauteur ; une arête d'ouverture, dont le plan y est connu,
donne x et les deux altitudes.

    python3 releve_geometrie.py figure1.png figure2.png
"""
import sys

import numpy as np
from PIL import Image

LX, LY, LZ = 5.084, 6.484, 3.150


def aretes(im, lmin=55):
    """Segments verticaux noirs : (X, Y haut, Y bas)."""
    N = np.asarray(im.convert("L")) < 110
    seg = []
    for j in range(N.shape[1]):
        col = np.r_[0, N[:, j].astype(int), 0]
        d = np.diff(col)
        a, b = np.where(d == 1)[0], np.where(d == -1)[0]
        # recolle les coupures de l'impression (pointillés de 1 à 6 px)
        i = 0
        while i < len(a):
            k = i
            while k + 1 < len(a) and a[k+1] - b[k] <= 6:
                k += 1
            if b[k] - a[i] >= lmin:
                seg.append([j, a[i], b[k] - 1])
            i = k + 1
    # regroupe les colonnes voisines (trait de 2 à 3 px)
    seg.sort()
    g = []
    for s in seg:
        for h in g:
            if abs(h[-1][0] - s[0]) <= 1 and abs(h[-1][1] - s[1]) < 12 and abs(h[-1][2] - s[2]) < 12:
                h.append(s)
                break
        else:
            g.append([s])
    return [(np.mean([s[0] for s in h]), min(s[1] for s in h), max(s[2] for s in h)) for h in g]


if __name__ == "__main__":
    A = aretes(Image.open(sys.argv[1]))
    # calage : arêtes du coin arrière (x=y=0), gauche (x=LX, y=0) et droite (x=0, y=LY)
    c30 = np.cos(np.pi/6)
    ar = min(A, key=lambda a: abs(a[0] - 937) + abs(a[1] - 68))
    ga = min(A, key=lambda a: abs(a[0] - 266) + abs(a[1] - 456))
    dr = min(A, key=lambda a: abs(a[0] - 1792) + abs(a[1] - 562))
    Sx, Sy = (ar[0] - ga[0])/(LX*c30), (dr[0] - ar[0])/(LY*c30)
    Sz = np.mean([(a[2] - a[1])/LZ for a in (ar, ga, dr)])
    S = np.mean([Sx, Sy])
    X0, Y0 = ar[0], ar[2]
    print(f"échelle : {Sx:.2f} (x)  {Sy:.2f} (y)  {Sz:.2f} (z) px/m ; coin arrière ({X0:.1f}, {Y0:.1f})")
    print("arêtes supposées posées au sol :   x      y      h")
    for X, Yh, Yb in sorted(A):
        dif, som = (X - X0)/(c30*S), 2*(Yb - Y0)/S
        x, y, h = (som - dif)/2, (som + dif)/2, (Yb - Yh)/S
        print(f"  X={X:7.1f}  Y={Yh:5d}..{Yb:5d}   y-x={dif:+.3f}   {x:6.3f} {y:6.3f} {h:6.3f}")
