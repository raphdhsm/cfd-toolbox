#!/usr/bin/env python3
"""
profils.py -- trainee des profils 2D, couche limite naturelle ou turbulente des le bord d'attaque.

NeuralFoil (reseau de neurones entraine sur XFOIL) donne la polaire d'un profil avec ou sans transition imposee.
Ce n'est ni une mesure ni de la CFD : l'ecart entre les deux regimes sert a chiffrer ce qu'un calcul tout
turbulent ajoute a la trainee d'une surface lisse. Resultats ranges dans donnees/profils.json.

    pip install neuralfoil ; python3 outils/etude/profils.py
"""
import json
import os
import warnings

import numpy as np

warnings.filterwarnings("ignore")
RACINE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REGIMES = {"turbulent": dict(n_crit=9, xtr_upper=0.05, xtr_lower=0.05), "eau agitee": dict(n_crit=1),
           "bassin": dict(n_crit=4), "eau calme": dict(n_crit=9)}


def main():
    import aerosandbox as asb
    al = np.arange(-6, 12.01, 0.5)
    essai = asb.Airfoil(coordinates=np.loadtxt(os.path.join(RACINE, "donnees", "essais_naca", "profil_naca64A412.csv"), delimiter=","))
    cas = {"essai": (essai, [1.74e6]), "aile": (asb.Airfoil("naca2412"), [5.3e5, 8.5e5, 1.06e6]),
           "stab": (asb.Airfoil("naca0012"), [2.2e5, 3.5e5, 4.4e5]), "mat": (asb.Airfoil("naca0013"), [5.5e5, 8.7e5, 1.09e6])}
    d = {}
    for nom, (a, RR) in cas.items():
        d[nom] = {}
        for Re in RR:
            d[nom]["%g" % Re] = {}
            for r, k in REGIMES.items():
                q = a.get_aero_from_neuralfoil(alpha=al, Re=Re, model_size="xxxlarge", **k)
                d[nom]["%g" % Re][r] = dict(alpha=al.tolist(), CL=np.round(q["CL"], 4).tolist(), CD=np.round(q["CD"], 6).tolist())
    with open(os.path.join(RACINE, "donnees", "profils.json"), "w") as f:
        json.dump(d, f)
    for nom, p in d.items():
        for Re, q in p.items():
            print("%-6s Re %-8s" % (nom, Re), " | ".join("%s : CD(CL=0,3) %.4f" % (r, np.interp(0.3 if nom in ("essai", "aile") else 0.0, v["CL"], v["CD"])) for r, v in q.items()))


if __name__ == "__main__":
    main()
