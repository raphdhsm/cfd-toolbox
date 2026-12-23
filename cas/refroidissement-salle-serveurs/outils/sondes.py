#!/usr/bin/env python3
"""sondes.py -- lecture des signaux temporels des sondes ; statistiques (moyenne, écart-type, incertitude)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cas as K                                         # noqa: E402
import champs                                           # noqa: E402


def lire(nom, champ):
    """(temps, tableau (nt, nsondes) ou (nt, nsondes, 3)), fichiers successifs réunis."""
    d = os.path.join(champs.CALCULS, nom, "postProcessing", "sondes")
    blocs = []
    for t in sorted(os.listdir(d), key=float):
        f = os.path.join(d, t, champ)
        L = [l.replace("(", " ").replace(")", " ").split() for l in open(f) if not l.startswith("#")]
        n = max(len(l) for l in L)
        a = np.array([l for l in L if len(l) == n], float)
        if blocs and len(a):
            blocs[-1] = blocs[-1][blocs[-1][:, 0] < a[0, 0] - 1e-9]
        blocs.append(a)
    A = np.concatenate(blocs)
    v = A[:, 1:]
    if champ == "U":
        v = v.reshape(len(v), -1, 3)
    return A[:, 0], v


def incertitude(t, x):
    """Incertitude type sur la moyenne temporelle d'un signal corrélé : moyennes par blocs."""
    n = 8
    b = np.array([q.mean() for q in np.array_split(x, n)])
    return b.std(ddof=1)/np.sqrt(n)


if __name__ == "__main__":
    nom, t0 = sys.argv[1], float(sys.argv[2])
    noms = [p[0] for p in K.sondes()]
    t, U = lire(nom, "U")
    _, T = lire(nom, "T")
    V = np.linalg.norm(U, axis=2)
    m = t >= t0
    print(f"{nom} : t = {t[0]:g} à {t[-1]:g} s ; statistiques depuis {t0:g} s")
    for i, n in enumerate(noms):
        print(f"{n:14s} V {V[m, i].mean():.3f} ± {V[m, i].std():.3f}   T {T[m, i].mean() - 273.15:6.2f} ± {T[m, i].std():.2f}")
