# -*- coding: utf-8 -*-
"""
Etape 1 bis : relit foil.FCStd (modifiable a la main dans FreeCAD),
recalcule, controle les solides, puis exporte ce dont SALOME a besoin :
    calculs/foil_moyen/cao/{aile,stab,fuselage,mat}.step  et  parametres.json

    freecadcmd cao/exporter.py
Surcharges possibles sans ouvrir FreeCAD : FOIL_SET="stab_calage=-2.5;aile_AR=8"
"""
import json
import os
import sys

import FreeCAD as App
import Part

ICI = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.environ.get("FOIL_FCSTD", os.path.join(ICI, "foil.FCStd"))
SORTIE = os.environ.get("FOIL_CAO", os.path.join(os.path.dirname(os.path.dirname(ICI)), "calculs", "foil_moyen", "cao"))
if not os.path.isdir(SORTIE):
    os.makedirs(SORTIE)

bilan = open(os.path.join(SORTIE, "bilan.txt"), "w", encoding="utf-8")


def dire(texte, fatal=False):
    print(texte); bilan.write(texte + "\n"); bilan.flush()
    if fatal:
        bilan.close(); sys.stdout.flush(); os._exit(1)


doc = App.openDocument(SOURCE)
P, R = doc.getObject("Parametres"), doc.getObject("Resultats")


def volume(s):
    """Volume en mm3 a partir des triangles. La propriete Shape.Volume de FreeCAD se trompe
    de 1 a 20 % sur ces surfaces (integration trop grossiere sur les longues faces du mat)."""
    v, t = s.tessellate(0.05)
    return abs(sum(v[a].dot(v[b].cross(v[c])) for a, b, c in t)) / 6.0


def epaisseur(solide, y):
    """epaisseur maximale de l'aile a l'abscisse y, mesuree sur le solide [mm] (vrillage neglige)"""
    c = solide.slice(App.Vector(0, 1, 0), y)
    pts = [p for w in c for p in w.discretize(Number=400)]
    n = 60
    x0, x1 = min(p.x for p in pts), max(p.x for p in pts)
    e = 0
    for i in range(3, n - 3):
        a, b = x0 + (x1 - x0) * i / n, x0 + (x1 - x0) * (i + 1) / n
        z = [p.z for p in pts if a <= p.x <= b]
        if len(z) > 1:
            e = max(e, max(z) - min(z))
    return e, x1 - x0


def alias(feuille):
    d = {}
    for i in range(1, 120):
        a = feuille.getAlias("B%d" % i)
        if a:
            d[a] = "B%d" % i
    return d


cases = alias(P)
for affectation in filter(None, os.environ.get("FOIL_SET", "").replace(",", ";").split(";")):
    nom, valeur = [t.strip() for t in affectation.split("=")]
    if nom not in cases:
        dire("ERREUR : paramètre inconnu : %s. Connus : %s" % (nom, ", ".join(sorted(cases))), True)
    P.set(cases[nom], valeur)
    dire("   %s = %s" % (nom, valeur))
for o in doc.Objects:
    o.touch()
doc.recompute()

erreurs = [o.Label for o in doc.Objects if not o.isValid()]
if erreurs:
    dire("ERREUR : FreeCAD n'arrive pas à recalculer : " + ", ".join(erreurs), True)
for nom, fichier in (("Aile", "aile"), ("Stab", "stab"), ("Fuselage", "fuselage"), ("Mat", "mat")):
    s = doc.getObject(nom).Shape
    if not s.isValid() or len(s.Solids) != 1:
        dire("ERREUR : %s n'est pas un solide unique et valide" % nom, True)
    s.Solids[0].exportStep(os.path.join(SORTIE, fichier + ".step"))
    dire("   %-9s %8.1f cm³  %8.1f cm² de surface" % (nom, volume(s) / 1000, s.Area / 100))
f = doc.getObject("Foil").Shape
if not f.isValid() or len(f.Solids) != 1:
    dire("ERREUR : l'assemblage n'est pas un solide unique", True)
f.exportStep(os.path.join(SORTIE, "foil_complet.step"))
dire("   %-9s %8.1f cm³  %8.1f cm²" % ("Foil", volume(f) / 1000, f.Area / 100))

val = {a: float(getattr(P, a)) for a in cases}
# le solide suit-il vraiment le tableur ? on mesure son epaisseur relative a 30 % de la demi-envergure
e, corde = epaisseur(doc.getObject("Aile").Shape, 0.15 * float(R.aile_b))
dire("   contrôle : épaisseur mesurée sur l'aile %.1f %% (tableur : %g %%)" % (100 * e / corde, val["aile_t"]))
if abs(100 * e / corde - val["aile_t"]) > 0.08 * val["aile_t"] + 0.3:
    dire("ERREUR : l'aile ne suit pas le tableur", True)
val.update({a: float(getattr(R, a)) for a in alias(R)})
with open(os.path.join(SORTIE, "parametres.json"), "w") as g:
    json.dump(val, g, indent=1, sort_keys=True)
if os.environ.get("FOIL_SAUVE"):
    doc.saveAs(os.environ["FOIL_SAUVE"])
dire("   envergure %.1f cm, CMA %.1f cm, V_H %.2f, CL de vol %.3f à %g m/s" % (val["aile_b"] / 10, val["aile_cma"] / 10, val["vh"], val["cl_vol"], val["vitesse"]))
bilan.close()
