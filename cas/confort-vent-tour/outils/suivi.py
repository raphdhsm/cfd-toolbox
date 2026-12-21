#!/usr/bin/env python3
"""suivi.py -- convergence itérative aux points de mesure (sondes) et résidus.

    python3 suivi.py <nom> [<nom> ...]
"""
import glob
import os
import re
import sys

import numpy as np

CALCULS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calculs")


def sondes(case, champ):
    """(iterations, valeurs) : valeurs (nt, npts) ou (nt, npts, 3), reprises comprises."""
    it, va = [], []
    for d in sorted(glob.glob(os.path.join(case, "postProcessing", "sondes", "*")), key=lambda s: float(os.path.basename(s))):
        f = os.path.join(d, champ)
        if not os.path.isfile(f):
            continue
        for l in open(f):
            if l.startswith("#") or not l.strip():
                continue
            v = np.array(re.sub(r"[()]", " ", l).split(), float)
            it.append(v[0])
            va.append(v[1:])
    it, va = np.array(it), np.array(va)
    _, u = np.unique(it, return_index=True)
    it, va = it[u], va[u]
    return it, va.reshape(len(it), -1, 3) if champ == "U" else va


def residus(case):
    """Dernier résidu initial de chaque grandeur."""
    r = {}
    for f in sorted(glob.glob(os.path.join(case, "log.foamRun*"))):
        for m in re.finditer(r"Solving for (\w+), Initial residual = ([\d.e+-]+)", open(f, errors="ignore").read()):
            r[m.group(1)] = float(m.group(2))
    return r


def convergence(nom, uref=2.434, fen=200):
    """Variation du rapport de vitesse aux points sur les `fen` dernières itérations : plus grand écart RMS et
    plus grand écart local à l'état final rencontrés dans la fenêtre, et amplitude de l'oscillation. Les
    sondes au bord du socle, qui ne tombent dans aucune maille, sont écartées."""
    case = os.path.join(CALCULS, nom)
    it, U = sondes(case, "U")
    with np.errstate(over="ignore", invalid="ignore"):
        R = np.linalg.norm(U, axis=2)/uref
    R = R[:, np.isfinite(R).all(0) & (np.abs(R) < 100).all(0)]
    m = it >= it[-1] - fen
    d = R[m] - R[-1]
    return dict(it=it[-1], rms=float(np.sqrt(np.mean(d**2, axis=1)).max()), max=float(np.max(np.abs(d))),
                moy=float(R[-1].mean()), derive_moy=float(R[-1].mean() - R[m][0].mean()),
                oscillation=float(np.sqrt(np.mean(R[m].std(0)**2))), R=R, iters=it)


if __name__ == "__main__":
    for nom in sys.argv[1:]:
        c = convergence(nom)
        print(f"{nom:28s} it {c['it']:.0f}  R moyen {c['moy']:.4f} (dérive {c['derive_moy']:+.5f})  "
              f"variation 200 it : rms {c['rms']:.5f} max {c['max']:.4f}  oscillation {c['oscillation']:.5f}  "
              + " ".join(f"{k}:{v:.1e}" for k, v in residus(os.path.join(CALCULS, nom)).items()))
