#!/usr/bin/env python3
"""
debit.py -- débit d'un diaphragme à arête vive pour une pression différentielle lue, ou l'inverse (liquide).

    python3 debit.py --beta 0.5 --D 0.1 --dp 8000 --rho 970 --nu 380e-6     dp en Pa, nu en m2/s, D en m
    python3 debit.py --beta 0.5 --D 0.1 --q 20 --rho 970 --nu 380e-6        q en m3/h
    options : --prises DD2 | bride | coin

Dans le domaine de l'ISO 5167-2, le coefficient de décharge vient de la norme. En dessous, il est interpolé dans la table
calculée resultats/coefficients.csv, selon Re_d et beta ; les deux se raccordent entre Re_min et 2 Re_min.
"""
import argparse
import csv
import os

import numpy as np
from scipy.interpolate import PchipInterpolator

import reference as R

TABLE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resultats", "coefficients.csv")


class Table:
    """Interpolation des coefficients calculés. C/racine(1 - beta^4) dépend surtout de Re_d : la plaque 3B donne la forme, les autres un rapport."""

    def __init__(self, prises="DD2", fichier=TABLE):
        L = list(csv.DictReader(l for l in open(fichier) if l[0] != "#")); self.b = sorted({float(l["beta"]) for l in L}); self.f, self.g = {}, {}
        lire = lambda b, c: np.array([(np.log(float(l["Re_d"])), float(l[c])) for l in sorted(L, key=lambda l: float(l["Re_d"])) if float(l["beta"]) == b and l[c]]).T
        ref = min(self.b, key=lambda b: abs(b - 0.495)); x, C = lire(ref, "C_" + prises); self.x0 = x[0]; self.F0 = PchipInterpolator(x, C/np.sqrt(1 - ref**4), extrapolate=False); self.bornes = (x[0], x[-1])
        for b in self.b:
            x, C = lire(b, "C_" + prises); self.f[b] = (x, C/np.sqrt(1 - b**4)/self.forme(x))
            y, K = lire(b, "K_iso"); D = np.interp(y, *lire(b, "C_DD2")); self.g[b] = (y, K*D**2*b**4/(1 - b**4))     # part de dp perdue

    def forme(self, x):
        x = np.asarray(x, float); a, z = self.bornes; return self.F0(np.clip(x, a, z))*np.where(x < a, np.exp(0.5*(x - a)), 1.0)     # régime rampant : C en racine de Re

    def _beta(self, d, beta, x):
        return float(np.interp(beta, self.b, [np.interp(x, *d[b]) for b in self.b]))

    def C(self, beta, Re):
        x = np.log(Re/beta); return float(self.forme(x))*self._beta(self.f, beta, x)*np.sqrt(1 - beta**4)

    def perdue(self, beta, Re):
        return self._beta(self.g, beta, np.log(Re/beta))


def coefficient(t, beta, Re, prises, D):
    """(C, part de dp perdue, source) au nombre de Reynolds Re de la conduite."""
    m = float(R.re_min_iso(beta)); w = float(np.clip(np.log(Re/m)/np.log(2), 0, 1)); L = {"DD2": (1.0, 0.47), "bride": (0.0254/D, 0.0254/D), "coin": (0.0, 0.0)}[prises]
    iso = float(R.rhg(beta, max(Re, m), L, D)) if w > 0 else 0.0; C = w*iso + (1 - w)*t.C(beta, Re) if w < 1 else iso
    p = w*float(R.perte_iso(beta, iso)[0]) + (1 - w)*t.perdue(beta, Re) if w > 0 else t.perdue(beta, Re)
    return C, p, "norme" if w == 1 else "table calculée" if w == 0 else "raccord table-norme"


def resoudre(beta, D, rho, nu, dp=None, q=None, prises="DD2"):
    """Débit volumique (m3/s) pour dp, ou dp (Pa) pour q ; renvoie un dictionnaire."""
    if not 0.2 <= beta <= 0.75:
        raise SystemExit("beta doit être compris entre 0,2 et 0,75")
    t = Table(prises); A = np.pi*D**2/4; v = lambda C, dp: C*beta**2/np.sqrt(1 - beta**4)*np.sqrt(2*dp/rho)
    if dp is not None:
        V = v(0.65, dp)
        for _ in range(200):
            C, p, s = coefficient(t, beta, V*D/nu, prises, D); W = v(C, dp)
            if abs(W/V - 1) < 1e-10:
                break
            V = W
    else:
        V = q/A; C, p, s = coefficient(t, beta, V*D/nu, prises, D); dp = rho/2*(V*np.sqrt(1 - beta**4)/(C*beta**2))**2
    return dict(q=V*A, dp=dp, C=C, Re=V*D/nu, Re_d=V*D/nu/beta, perte=p*dp, source=s)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k, h in (("beta", "rapport d'ouverture d/D"), ("D", "diamètre de la conduite (m)"), ("rho", "masse volumique (kg/m3)"), ("nu", "viscosité cinématique (m2/s)")):
        a.add_argument("--" + k, type=float, required=True, help=h)
    g = a.add_mutually_exclusive_group(required=True); g.add_argument("--dp", type=float, help="pression différentielle (Pa)"); g.add_argument("--q", type=float, help="débit (m3/h)")
    a.add_argument("--prises", choices=("DD2", "bride", "coin"), default="DD2"); o = a.parse_args()
    r = resoudre(o.beta, o.D, o.rho, o.nu, o.dp, None if o.q is None else o.q/3600, o.prises)
    print(f"débit                    {3600*r['q']:.4g} m3/h  ({o.rho*r['q']:.4g} kg/s)\npression différentielle  {r['dp']:.5g} Pa\ncoefficient C            {r['C']:.4f}  ({r['source']})\nRe_D ; Re_d              {r['Re']:.4g} ; {r['Re_d']:.4g}\nperte permanente         {r['perte']:.4g} Pa (de D en amont à 6 D en aval)")
