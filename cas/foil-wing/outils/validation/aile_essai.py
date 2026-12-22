# -*- coding: utf-8 -*-
"""
Aile rectangulaire d'allongement 4 des essais NACA TR 1232, pour maillage/mailler.py.

    salome shell -- python3 outils/validation/aile_essai.py <dossier> <immersion en cordes> <incidence en degres>

Ecrit <dossier>/cao/{aile,foil_complet}.step et parametres.json. L'aile tourne autour de son quart de corde,
qui definit l'immersion dans le rapport ; la surface, le fond et les murs du bassin restent horizontaux et fixes.
"""
import json
import math
import os
import sys

import salome
if hasattr(salome, "standalone"):
    salome.standalone()
salome.salome_init()
import GEOM
from salome.geom import geomBuilder
geompy = geomBuilder.New()

ICI = os.path.dirname(os.path.abspath(__file__))
dossier, immersion, alpha = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
C, B = 203.2, 812.8                                             # corde et envergure [mm] : 8 et 32 pouces
sortie = os.path.join(dossier, "cao")
if not os.path.isdir(sortie):
    os.makedirs(sortie)

pts = [tuple(float(v) for v in l.split(",")) for l in open(os.path.join(ICI, "..", "..", "donnees", "essais_naca", "profil_naca64A412.csv")) if not l.startswith("#")]
sommets = [geompy.MakeVertex((x - 0.25) * C, -40.0, z * C) for x, z in pts]
nez = min(range(len(pts)), key=lambda i: pts[i][0])
courbe = geompy.MakeInterpol(sommets, False, False)             # une seule courbe, puis coupee au nez en extrados et intrados
moities = geompy.SubShapeAll(geompy.DivideEdgeByPoint(courbe, courbe, [sommets[nez]]), geompy.ShapeType["EDGE"])
if len(moities) != 2 or geompy.BasicProperties(courbe)[0] > 2.1 * C:
    raise SystemExit("ERREUR : la courbe du profil est mauvaise")
section = geompy.MakeFaceWires([geompy.MakeWire(moities + [geompy.MakeEdge(sommets[-1], sommets[0])], 1e-5)], True)
aile = geompy.MakePrismVecH(section, geompy.MakeVectorDXDYDZ(0, 1, 0), B / 2 + 40.0)
aile = geompy.MakeRotation(aile, geompy.MakeVectorDXDYDZ(0, 1, 0), math.radians(alpha))     # autour de l'axe y : nez vers le haut
if not geompy.CheckShape(aile):
    raise SystemExit("ERREUR : solide invalide")
x0, x1, y0, y1, z0, z1 = geompy.BoundingBox(aile)
print("aile : x %.1f a %.1f, z %.1f a %.1f mm, aire de la section %.0f mm2" % (x0, x1, z0, z1, geompy.BasicProperties(section)[1]))
for nom in ("aile", "foil_complet"):
    geompy.ExportSTEP(aile, os.path.join(sortie, nom + ".step"), GEOM.LU_METER)     # sans conversion : on compte en mm partout

PIED = 304.8
P = dict(vitesse=30 * 0.3048,                                   # 30 pieds par seconde
         nu=1.15e-5 * 0.3048 ** 2,                              # eau a 70 F
         aile_S=C * B / 100, aile_b=B, aile_cma=C, stab_calage=0.0, alpha_geometrie=alpha,
         immersion=immersion * C, fond=6 * PIED - immersion * C, cote=9 * PIED,      # bassin no 2 : 18 x 6 pieds
         amont=2100.0, aval=5250.0, echelle=1.75, aire_bout=6000.0, bassin=1)
with open(os.path.join(sortie, "parametres.json"), "w") as f:
    json.dump(P, f, indent=1, sort_keys=True)
