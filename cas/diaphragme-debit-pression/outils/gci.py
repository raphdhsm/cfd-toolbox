#!/usr/bin/env python3
"""
gci.py -- convergence en maillage et incertitude numérique.

    phi(h) = phi0 + a h^p

est ajusté par moindres carrés sur les maillages emboîtés disponibles (Eça et Hoekstra, 2014) ; avec
trois maillages seulement, c'est la méthode de Roache/Celik (GCI). h vaut 1/f. L'incertitude à 95 %
d'un niveau est Fs |phi - phi0| avec Fs = 1,25 quand l'ordre observé est plausible (0,5 <= p <= 2,1),
et 3 fois l'étendue des trois maillages les plus fins sinon.
"""
import json
import os

import numpy as np

CALC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "calculs")
NIV = {"g": 0.5, "i": 0.5**0.5, "m": 1.0, "h": 2**0.5, "f": 2.0}


def resultat(nom):
    f = os.path.join(CALC, nom, "resultats.json")
    return json.load(open(f)) if os.path.exists(f) else None


def ajuste(h, v, p=None):
    """(phi0, a, p, écart-type des résidus) ; ordre p libre dans [0,3 ; 3] ou imposé."""
    h, v = np.asarray(h, float), np.asarray(v, float)

    def lin(q):
        A = np.c_[np.ones_like(h), h**q]; c, *_ = np.linalg.lstsq(A, v, rcond=None)
        return c, float(np.sqrt(((A @ c - v)**2).sum()/max(1, len(h) - 3)))
    if p is None:
        qs = np.linspace(0.3, 3.0, 541); p = float(qs[int(np.argmin([lin(q)[1] for q in qs]))])
    c, s = lin(p)
    return float(c[0]), float(c[1]), p, s


def famille(base, cle, niveaux="gimhf"):
    """Convergence d'une grandeur sur la famille base_g, base_i... ; None s'il y a moins de trois maillages."""
    L = [(1/NIV[n], resultat(f"{base}_{n}"), n) for n in niveaux]; L = [(h, r[cle], n) for h, r, n in L if r]
    if len(L) < 3:
        return None
    h, v = np.array([l[0] for l in L]), np.array([l[1] for l in L]); fin = v[np.argsort(h)[:3]]
    f0, a, p, s = ajuste(h, v); fiable = 0.5 <= p <= 2.1
    if not fiable:                                                     # ordre hors bornes : ordre 1 ou 2 imposé
        f0, a, p, s = ajuste(h, v, 1.0 if p < 0.5 else 2.0)
    u = {n: (1.25*abs(x - f0) + s if fiable else max(3*np.ptp(fin), 1.25*abs(x - f0) + s)) for _, x, n in L}
    return dict(cle=cle, niveaux=[l[2] for l in L], h=h.tolist(), valeurs=v.tolist(), phi0=f0, a=a, p=p, fiable=bool(fiable),
                residu=s, U={k: float(w) for k, w in u.items()}, U_rel={k: float(w/abs(f0)) for k, w in u.items()})


if __name__ == "__main__":
    for base in ("R3B_1e5", "V_limlin", "T3B_1e4", "T3B_1e6", "T1B_4p06e4", "T6B_3p17e5", "L3B_10", "L3B_200"):
        for cle in ("C_DD2", "C_bride", "C_coin", "K", "Cc", "x_recol"):
            g = famille(base, cle)
            if g:
                print("%-11s %-8s p=%.2f%s phi0=%.5f  " % (base, cle, g["p"], "" if g["fiable"] else "*", g["phi0"])
                      + "  ".join("%s %.5f (±%.2f %%)" % (n, v, 100*g["U_rel"][n]) for n, v in zip(g["niveaux"], g["valeurs"])))
