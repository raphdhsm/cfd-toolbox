#!/usr/bin/env python3
"""
figures.py -- toutes les figures, en PDF pour le rapport et en PNG pour la page GitHub.

    python3 outils/etude/synthese.py ; python3 outils/etude/figures.py [nom ...]
"""
import json
import os
import sys

import fig_cas
import fig_foil
import fig_valid
import peau as pe
import style

S = json.load(open(os.path.join(style.RACINE, "donnees", "synthese.json")))
SCHEMAS = [pe.cas("naca_h3.09_a+4.0", dossier=d) for d in ("calcul_V", "calcul")]
FIGURES = dict(geometrie=lambda: fig_cas.geometrie(), maillage=lambda: fig_cas.maillage(), pertes=lambda: fig_cas.pertes(*SCHEMAS),
               bande=lambda: fig_valid.bande(S), convergence=lambda: fig_valid.convergence(S), essais=lambda: fig_valid.essais(S),
               polaire=lambda: fig_foil.polaire(S), charge=lambda: fig_foil.charge(S), pression=lambda: fig_foil.pression(S),
               vol=lambda: fig_foil.vol(S), appuis=lambda: fig_foil.appuis(S), cavitation=lambda: fig_foil.cavitation(S))

if __name__ == "__main__":
    noms = [n for n in sys.argv[1:] if n in FIGURES] or list(FIGURES)
    for style.PNG in ((True,) if "--png" in sys.argv else (False, True)):
        for n in noms:
            FIGURES[n]()
