# -*- coding: utf-8 -*-
"""
bande.py -- tranche du mat entre deux plans glissants : un ecoulement 2D sur le maillage du foil complet.

    salome shell -- python3 outils/validation/bande.py <dossier> <epaisseur du bord de fuite en mm>     geometrie
    python3 outils/validation/bande.py bilan <dossier de calcul> <cle>                                  ajoute au bilan

Profil NACA 0013 de 120 mm de corde, tranche de 40 mm. La geometrie est lancee par bande.sh, qui enchaine tout.
"""
import json
import math
import os
import re
import sys

RACINE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
C, E, L, U, NU = 120.0, 0.13, 40.0, 8.0, 1.1e-6                   # corde [mm], epaisseur relative, largeur [mm], vitesse, viscosite


def geometrie(dossier, bf):
    import salome
    if hasattr(salome, "standalone"):
        salome.standalone()
    salome.salome_init()
    import GEOM
    from salome.geom import geomBuilder
    g = geomBuilder.New()
    n = 45
    demi = lambda x: 5 * E * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4) * C + 0.5 * bf * x
    X = [1 - math.cos(0.5 * math.pi * i / (n - 1)) for i in range(n)]
    V = [g.MakeVertex((x - 0.25) * C, -20.0, demi(x)) for x in X[::-1]] + [g.MakeVertex((x - 0.25) * C, -20.0, -demi(x)) for x in X[1:]]
    courbe = g.MakeInterpol(V, False, False)
    moities = g.SubShapeAll(g.DivideEdgeByPoint(courbe, courbe, [V[n - 1]]), g.ShapeType["EDGE"])
    section = g.MakeFaceWires([g.MakeWire(moities + [g.MakeEdge(V[-1], V[0])], 1e-5)], True)
    solide = g.MakePrismVecH(section, g.MakeVectorDXDYDZ(0, 1, 0), L + 40)
    if not g.CheckShape(solide):
        raise SystemExit("ERREUR : solide invalide")
    for nom in ("aile", "foil_complet"):
        g.ExportSTEP(solide, os.path.join(dossier, "cao", nom + ".step"), GEOM.LU_METER)
    P = dict(vitesse=U, nu=NU, aile_S=C * 2 * L / 100, aile_b=2 * L, aile_cma=C, stab_calage=0.0, immersion=1300.0, fond=1300.0,
             cote=L, amont=1200.0, aval=3000.0, echelle=1.0, aire_bout=1.0, bassin=1)
    with open(os.path.join(dossier, "cao", "parametres.json"), "w") as f:
        json.dump(P, f, indent=1, sort_keys=True)


def bilan(cas, cle):
    """trainee moyenne des 50 dernieres iterations, pression et frottement separes, dans donnees/bande.json"""
    nombre = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")
    d = os.path.join(cas, "postProcessing", "forces_aile")
    if os.path.isdir(d):                                                             # tranche de 40 mm
        q = 0.5 * 1000 * U * U * C * L * 1e-6
    else:                                                                            # reference 2D adimensionnee : corde et vitesse 1, largeur 0,1
        d, q = os.path.join(cas, "postProcessing", "forces"), 0.5 * 0.1
    f = os.path.join(d, max(os.listdir(d), key=float), "forces.dat")
    v = [[float(x) for x in nombre.findall(l)] for l in open(f) if not l.startswith("#")][-10:]
    p, t = [sum(l[i] for l in v) / len(v) / q for i in (1, 4)]
    sortie = os.path.join(RACINE, "donnees", "bande.json")
    b = json.load(open(sortie)) if os.path.exists(sortie) else {}
    b[cle] = dict(CD=round(p + t, 6), CDp=round(p, 6), CDf=round(t, 6), iterations=int(v[-1][0]))
    with open(sortie, "w") as g:
        json.dump(b, g, indent=1, sort_keys=True)
    print("%-14s CD %.5f = pression %.5f + frottement %.5f" % (cle, p + t, p, t))


if __name__ == "__main__":
    if sys.argv[1] == "bilan":
        bilan(sys.argv[2], sys.argv[3])
    else:
        geometrie(sys.argv[1], float(sys.argv[2]))
