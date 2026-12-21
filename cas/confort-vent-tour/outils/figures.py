#!/usr/bin/env python3
"""
figures.py -- toutes les figures du rapport (rapport_latex/figures), à partir des calculs terminés.

    python3 figures.py [nom ...]        (sans argument : toutes)
"""
import json
import os
import sys

import fig_cas
import fig_confort
import fig_valid
import validation as va
from analyse import PROTECTIONS, SUF, MOD, MOD2, N, complet
from style import RACINE

CONF = ("tour",) + PROTECTIONS


def synthese():
    return json.load(open(os.path.join(RACINE, "donnees", "synthese.json")))


FIGURES = {
    "geometrie": lambda: fig_cas.geometrie(),
    "rose": lambda: fig_cas.rose(),
    "profil": lambda: fig_cas.profil(),
    "maillage": lambda: fig_cas.maillage(),
    "casA": lambda: fig_valid.cas_a(18),
    "cartes": lambda: fig_valid.cartes(SUF),
    "nuages": lambda: fig_valid.nuages(SUF),
    "effet": lambda: fig_valid.effet(va.bilan(SUF, verbeux=False)[1]),
    "classes": lambda: fig_confort.classes_mesurees(SUF),
    "protections": lambda: fig_confort.protections(SUF, CONF),
    "surfaces": lambda: fig_confort.surfaces({c: synthese()["confort"][c]["commune"] for c in ("vide", "immeuble") + CONF},
                                             synthese()["incidences"]),
    "mecanisme": lambda: fig_confort.mecanisme(SUF),
    "robustesse": lambda: fig_confort.robustesse(synthese()["robustesse"], (SUF, f"N8_{MOD}", f"N8_{MOD2}"),
                                                  ("k-ε RNG, N = 12 (référence)", "k-ε RNG, N = 8", "k-ε standard, N = 8")),
}

if __name__ == "__main__":
    for n in sys.argv[1:] or FIGURES:
        FIGURES[n]()
