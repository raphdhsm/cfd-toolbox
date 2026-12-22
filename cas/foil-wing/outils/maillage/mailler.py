# -*- coding: utf-8 -*-
"""
Etape 2 : maillage volumique du demi-foil dans SALOME (GEOM + SMESH).

    ./foilforge.sh maillage                              (le plus simple)
    salome shell -- python3 maillage/mailler.py          (la meme chose a la main)
    ou, dans l'interface : Fichier > Charger un script   (pour voir chaque etape)

Entrees : calculs/<config>/cao/*.step et parametres.json (ecrits par cao/exporter.py)
Sorties : calculs/<config>/maillage/foil.med et bilan.json
          (vers_openfoam.py transforme ensuite le .med en constant/polyMesh)

Ce que fait le script, dans l'ordre :
  1. domaine = boite d'eau - foil, coupe par le plan de symetrie y = 0 ;
  2. les faces sont reconnues par leur position, puis rangees dans des groupes
     nommes : ce sont eux qui deviendront les patchs OpenFOAM ;
  3. surface en triangles (NETGEN), raffinee par la courbure au bord d'attaque ;
  4. couches prismatiques dimensionnees par le y+ vise ;
  5. tetraedres, raffines dans le sillage par un fichier de tailles ;
  6. controle : si les couches n'ont pas pu pousser, ou s'il reste trop de tetraedres
     ecrases, le script recommence avec des reglages legerement differents.

Unites : millimetres (la conversion en metres se fait a l'export OpenFOAM).
"""
import json
import math
import os
import re
import sys
import time

import salome
INTERFACE = bool(salome.hasDesktop())       # script charge depuis l'interface de SALOME
if not INTERFACE and hasattr(salome, "standalone"):
    salome.standalone()                     # SALOME >= 9.9 : pas besoin de lancer les serveurs
salome.salome_init()
import GEOM
from salome.geom import geomBuilder
import SMESH
from salome.smesh import smeshBuilder
from salome.StdMeshers import StdMeshersBuilder
import StdMeshers

geompy = geomBuilder.New()
smesh = smeshBuilder.New()

ICI = os.path.abspath(sys._getframe().f_code.co_filename)       # marche aussi avec « Charger un script », ou __file__ n'existe pas
RACINE = os.environ.get("FOIL_RACINE") or os.path.dirname(os.path.dirname(ICI))
TRAVAIL = os.environ.get("FOIL_TRAVAIL") or os.path.join(os.path.dirname(RACINE), "calculs", "foil_moyen")
SORTIE = os.path.join(TRAVAIL, "maillage")
if not os.path.isdir(SORTIE):
    os.makedirs(SORTIE)
t0 = time.time()


def dire(*a):
    print("[%6.1f s]" % (time.time() - t0), *a); sys.stdout.flush()


def arreter(message):
    raise (RuntimeError if INTERFACE else SystemExit)("ERREUR : " + message)


# ------------------------------------------------------------------ REGLAGES
# tailles en mm ; "sillage" = taille des tetraedres dans le sillage proche
REGLAGES = {
    "grossier": dict(aile=7.0, stab=4.5, fuselage=6.0, mat=8.0, bord_fuite=3.0, bout=1.3, mini=0.35, courbure=1.5, elancement=4.0,
                     champ=220.0, sillage=24.0, croissance=0.30, yplus=50.0, couches=5, ratio=1.35),
    "moyen": dict(aile=5.0, stab=3.2, fuselage=4.5, mat=6.0, bord_fuite=2.6, bout=1.1, mini=0.35, courbure=2.0, elancement=4.0,
                  champ=170.0, sillage=16.0, croissance=0.25, yplus=35.0, couches=7, ratio=1.28),
    "fin": dict(aile=3.6, stab=2.3, fuselage=3.2, mat=4.3, bord_fuite=1.9, bout=0.8, mini=0.30, courbure=3.0, elancement=4.0,
                champ=140.0, sillage=11.0, croissance=0.20, yplus=30.0, couches=9, ratio=1.20),
}
NIVEAU = os.environ.get("FOIL_MAILLAGE", "moyen")
M = dict(REGLAGES[NIVEAU])
for a in filter(None, os.environ.get("FOIL_MAILLAGE_SET", "").replace(",", ";").split(";")):
    k, v = a.split("="); M[k.strip()] = float(v)

with open(os.path.join(TRAVAIL, "cao", "parametres.json")) as f:
    P = json.load(f)

NU = P.get("nu", 1.1e-6)
U, CMA = P["vitesse"], P["aile_cma"] / 1000.0
AMONT, AVAL, COTE, FOND = [P.get(k, v) for k, v in (("amont", 1200.0), ("aval", 3000.0), ("cote", 1500.0), ("fond", 1300.0))]   # etendue du domaine [mm]
SURFACE = P["immersion"]                                        # cote de la surface de l'eau

# premiere maille : y+ vise -> frottement -> vitesse de frottement -> hauteur
Re = U * CMA / NU
Cf = 0.058 * Re ** -0.2
u_tau = U * math.sqrt(Cf / 2)
h1 = 2 * M["yplus"] * NU / u_tau * 1000.0                       # le y+ se lit au centre : hauteur = 2 y
n, r = int(M["couches"]), M["ratio"]
EPAISSEUR = h1 * (r ** n - 1) / (r - 1)
dire("maillage %s | Re = %.3g, u_tau = %.3f m/s, 1re maille = %.3f mm (y+ ~ %g), %d couches, épaisseur %.2f mm"
     % (NIVEAU, Re, u_tau, h1, M["yplus"], n, EPAISSEUR))

# ------------------------------------------------------------------ 1. GEOMETRIE
cao = os.path.join(TRAVAIL, "cao")
PAROIS = tuple(k for k in ("aile", "stab", "fuselage", "mat") if os.path.exists(os.path.join(cao, k + ".step")))   # l'aile seule suffit
pieces = {}
for nom in PAROIS:
    pieces[nom] = geompy.ImportSTEP(os.path.join(cao, nom + ".step"), True)     # True : on reste en mm
foil = geompy.ImportSTEP(os.path.join(cao, "foil_complet.step"), True)
boite = geompy.MakeBox(-AMONT, 0, -FOND, AVAL, COTE, SURFACE)
fluide = geompy.MakeCut(boite, foil)
solides = geompy.SubShapeAll(fluide, geompy.ShapeType["SOLID"])
if len(solides) != 1 or not geompy.CheckShape(fluide):
    arreter("le domaine fluide n'est pas un solide unique et valide (%d solides)" % len(solides))
fluide = solides[0]
geompy.addToStudy(fluide, "Fluide")
faces = geompy.SubShapeAllSorted(fluide, geompy.ShapeType["FACE"])
dire("domaine fluide : %d faces" % len(faces))

# ------------------------------------------------------------------ 2. RECONNAISSANCE DES FACES
groupes = {k: [] for k in PAROIS + ("entree", "sortie", "symetrie", "lointain", "surface")}
bandes, bouts = [], []
for f in faces:
    x, y, z = geompy.PointCoordinates(geompy.MakeVertexInsideFace(f))
    if abs(x + AMONT) < 1e-3: nom = "entree"
    elif abs(x - AVAL) < 1e-3: nom = "sortie"
    elif abs(y) < 1e-3: nom = "symetrie"
    elif abs(y - COTE) < 1e-3 or abs(z + FOND) < 1e-3: nom = "lointain"
    elif abs(z - SURFACE) < 1e-3: nom = "surface"
    else:
        # sur le foil : la piece dont la peau passe par ce point
        p = geompy.MakeVertexInsideFace(f)
        nom = min(PAROIS, key=lambda k: geompy.MinDistance(p, pieces[k]))
        perim, aire, _ = geompy.BasicProperties(f)
        x0, x1, y0, y1, z0, z1 = geompy.BoundingBox(f)
        largeur, longueur = 2 * aire / perim, max(x1 - x0, y1 - y0, z1 - z0)
        if largeur < 2.5 and longueur > 40: bandes.append(f)       # bord de fuite epais
        elif aire < P.get("aire_bout", 80): bouts.append(f)                            # bout d'aile, nez, queue
    groupes[nom].append(f)
gg = {}
for nom, liste in groupes.items():
    if not liste:
        arreter("aucune face trouvée pour " + nom)
    g = geompy.CreateGroup(fluide, geompy.ShapeType["FACE"])
    geompy.UnionList(g, liste)
    geompy.addToStudyInFather(fluide, g, nom)
    gg[nom] = g
dire("groupes : " + ", ".join("%s %d" % (k, len(v)) for k, v in groupes.items())
     + " | bords de fuite %d, petits bouts %d" % (len(bandes), len(bouts)))

# ------------------------------------------------------------------ 3. CHAMP DE TAILLES (fichier NETGEN)
demi_b, ech = P["aile_b"] / 2, P.get("echelle", 1.0)              # echelle : corde / celle du foil de depart
zones = [   # (xmin, xmax, ymin, ymax, zmin, zmax, taille / sillage)
    (-90 * ech, 260 * ech, 0, demi_b + 30 * ech, -60 * ech, 70 * ech, 0.80),                      # autour de l'aile
    (120 * ech, 1100 * ech, 0, demi_b + 20 * ech, -60 * ech, 70 * ech, 1.00),                     # sillage de l'aile
    (0, 1000 * ech, demi_b - 70 * ech, demi_b + 30 * ech, -40 * ech, 50 * ech, 0.60),             # tourbillon de bout d'aile
]
if "stab" in PAROIS:
    xs, demi_s = P["stab_xcma"], P["stab_b"] / 2
    zones.append((xs - 60, xs + 260, 0, demi_s + 25, -45, 45, 0.62))                              # autour du stab
if "mat" in PAROIS:
    zones.append((P["mat_x"] - 40, P["mat_x"] + 3.5 * P["mat_corde"], 0, 45, 0, SURFACE, 1.00))   # sillage du mat
points = []
for (a, b, c, d, e, g, k) in zones:
    h = M["sillage"] * k
    pas = 1.6 * h
    nx, ny, nz = [max(2, int(math.ceil((v1 - v0) / pas)) + 1) for v0, v1 in ((a, b), (c, d), (e, g))]
    for i in range(nx):
        for j in range(ny):
            for l in range(nz):
                points.append((a + (b - a) * i / (nx - 1), c + (d - c) * j / (ny - 1), e + (g - e) * l / (nz - 1), h))


def ecrire_tailles(fichier, points):
    """fichier .msz de NETGEN : nombre de points, puis x y z taille ; ensuite les segments (aucun ici)"""
    with open(fichier, "w") as f:
        f.write("%d\n" % len(points))
        f.writelines("%.3f %.3f %.3f %.3f\n" % p for p in points)
        f.write("0\n")


fichier_tailles = os.path.join(SORTIE, "tailles.msz")
ecrire_tailles(fichier_tailles, points)
dire("champ de tailles : %d points" % len(points))

# ------------------------------------------------------------------ 4. BORDS DE FUITE
# Le ruban du bord de fuite s'amincit vers le bout d'aile (0,7 mm -> 0,1 mm). Les triangles
# doivent retrecir avec lui : sinon ce sont des aiguilles, et l'extrusion des couches s'y bloque.
rubans = []                                                     # (x, y, z, largeur du ruban)
for nom in PAROIS:                                              # une taille locale exige une forme publiee dans l'etude
    for i, f in enumerate(groupes[nom]):
        geompy.addToStudyInFather(fluide, f, "%s_face%d" % (nom, i + 1))
aretes_bf = []
for i, f in enumerate(bandes):
    longues = [e for e in geompy.SubShapeAll(f, geompy.ShapeType["EDGE"]) if geompy.BasicProperties(e)[0] > 40]
    for j, e in enumerate(longues):
        geompy.addToStudyInFather(fluide, e, "bord_fuite%d_arete%d" % (i + 1, j + 1)); aretes_bf.append(e)
        autres = [o for o in longues if o is not e]
        pas = int(geompy.BasicProperties(e)[0] / 2.0)
        for k in range(pas + 1 if autres else 0):
            v = geompy.MakeVertexOnCurve(e, k / float(pas))
            rubans.append(tuple(geompy.PointCoordinates(v)) + (min(geompy.MinDistance(v, o) for o in autres),))


# ------------------------------------------------------------------ 5. UN ESSAI DE MAILLAGE
sans_couche = [geompy.GetSubShapeID(fluide, f) for k in groupes if k not in PAROIS for f in groupes[k]]
noms_faces = {geompy.GetSubShapeID(fluide, f): "%s (face %d)" % (k, i + 1) for k in groupes for i, f in enumerate(groupes[k])}
METHODES = {"face": StdMeshers.FACE_OFFSET, "noeud": StdMeshers.NODE_OFFSET, "lisse": StdMeshers.SURF_OFFSET_SMOOTH}


def essayer(T, methode):
    """maille avec les tailles T ; rend le maillage, la fraction d'epaisseur de couches obtenue
    (0 = echec) et la proportion de tetraedres ecrases"""
    mesh = smesh.Mesh(fluide, "Foil")
    # --- surface
    h2 = mesh.Triangle(algo=smeshBuilder.NETGEN_1D2D).Parameters()
    h2.SetMaxSize(T["champ"]); h2.SetMinSize(T["mini"])
    h2.SetSecondOrder(0); h2.SetOptimize(1)
    h2.SetFineness(5)                                           # 5 = reglage manuel
    h2.SetGrowthRate(0.8 * T["croissance"])
    h2.SetNbSegPerEdge(1); h2.SetNbSegPerRadius(T["courbure"])
    h2.SetUseSurfaceCurvature(1); h2.SetFuseEdges(1); h2.SetQuadAllowed(0)
    for nom in PAROIS:
        for f in groupes[nom]:
            h2.SetLocalSizeOnShape(f, T["bout" if f in bouts else ("bord_fuite" if f in bandes else nom)])
    for e in aretes_bf:
        h2.SetLocalSizeOnShape(e, T["bord_fuite"])
    fins = [(x, y, z, max(T["mini"], T["elancement"] * w)) for x, y, z, w in rubans]
    ecrire_tailles(os.path.join(SORTIE, "tailles_bord_fuite.msz"), [p for p in fins if p[3] < T["bord_fuite"]])
    h2.SetMeshSizeFile(os.path.join(SORTIE, "tailles_bord_fuite.msz"))
    # --- volume et couches prismatiques
    algo3d = mesh.Tetrahedron(smeshBuilder.NETGEN_3D)
    h3 = algo3d.Parameters()
    h3.SetMaxSize(T["champ"]); h3.SetMinSize(T["mini"]); h3.SetFineness(5); h3.SetGrowthRate(T["croissance"] * T["variante"])
    h3.SetOptimize(1); h3.SetMeshSizeFile(fichier_tailles)
    algo3d.ViscousLayers(EPAISSEUR, n, r, sans_couche, True, METHODES[methode])
    # --- calcul
    fraction = 1.0 if mesh.Compute() and mesh.NbTetras() else 0.0
    for e in mesh.GetComputeErrors():
        dire("   %s : %s %s" % (noms_faces.get(e.subShapeID, "volume"), e.algoName, e.comment))
        m = re.search(r"average reached thickness is ([0-9.eE+-]+)", e.comment)
        if m:
            fraction *= float(m.group(1)) / EPAISSEUR
    ecrases = smesh.GetFilterFromCriteria([
        smesh.GetCriterion(SMESH.VOLUME, SMESH.FT_ElemGeomType, '=', SMESH.Geom_TETRA, SMESH.FT_Undefined, SMESH.FT_LogicalAND),
        smesh.GetCriterion(SMESH.VOLUME, SMESH.FT_AspectRatio3D, '>', 8)])
    return mesh, fraction, len(mesh.GetIdsFromFilter(ecrases)) / float(max(1, mesh.NbTetras()))


# ------------------------------------------------------------------ 6. RECOMMENCER JUSQU'A UN BON MAILLAGE
# Deux accidents possibles, qu'une petite variation suffit a eviter :
#   - une facette mal tombee arrete les couches sur tout le foil -> on resserre les zones fines ;
#   - NETGEN se coince, recolle les morceaux et laisse beaucoup de tetraedres ecrases
#     -> on change un peu la croissance des tailles dans le volume. Le convertisseur sait
#     les retoucher : on ne recommence donc que si l'essai a dure moins de 7 minutes.
methode = os.environ.get("FOIL_COUCHES", "face")
SERRAGES = [(1.0, 1.0, methode), (0.8, 0.8, methode), (0.65, 1.0, "noeud"), (0.65, 0.65, "lisse")]
VARIANTES = [1.0, 0.95, 1.06]
mesh, retenu, essai, i, j = None, (False, 0.0, 0.0), 0, 0, 0
while i < len(SERRAGES):
    essai += 1
    debut = time.time()
    serre, bf, methode = SERRAGES[i]
    dire("calcul du maillage, essai %d (couches : méthode %s)..." % (essai, methode))
    candidat, f, e = essayer(dict(M, mini=M["mini"] * serre, bout=M["bout"] * serre, bord_fuite=M["bord_fuite"] * bf,
                                  variante=VARIANTES[j]), methode)
    dire("   épaisseur des couches : %.0f %% de celle voulue ; tétraèdres écrasés : %.2f %%" % (100 * f, 100 * e))
    resultat = (f > 0.85, -e if f > 0.85 else f, f)
    if f > 0 and (mesh is None or resultat > retenu):
        mesh, candidat, retenu = candidat, mesh, resultat
    if candidat:
        candidat.Clear()
    if f <= 0.85:
        i += 1
    elif e > 0.0008 and j + 1 < len(VARIANTES) and time.time() - debut < 420:
        j += 1
    else:
        break
if not mesh:
    arreter("aucun essai n'a donné de maillage volumique. Essaie FOIL_MAILLAGE_SET=\"couches=5;ratio=1.35\" (couches plus fines) ou un autre niveau.")
if not retenu[0]:
    dire("ATTENTION : les couches n'atteignent que %.0f %% de l'épaisseur voulue ; la traînée sera moins fiable." % (100 * retenu[2]))

# ------------------------------------------------------------------ 7. GROUPES ET EXPORT
for nom, g in gg.items():
    mesh.GroupOnGeom(g, nom, SMESH.FACE)
bilan = dict(niveau=NIVEAU, noeuds=mesh.NbNodes(), triangles=mesh.NbTriangles(), quadrangles=mesh.NbQuadrangles(),
             tetraedres=mesh.NbTetras(), prismes=mesh.NbPrisms(), pyramides=mesh.NbPyramids(), hexaedres=mesh.NbHexas(),
             volumes=mesh.NbVolumes(), essais=essai, fraction_couches=retenu[2], h1_mm=h1, couches=n, ratio=r, epaisseur_mm=EPAISSEUR, yplus_vise=M["yplus"],
             duree_s=time.time() - t0, reglages=M,
             domaine=dict(amont=AMONT, aval=AVAL, cote=COTE, fond=FOND, surface=SURFACE))
mesh.ExportMED(os.path.join(SORTIE, "foil.med"))
with open(os.path.join(SORTIE, "bilan.json"), "w") as f:
    json.dump(bilan, f, indent=1)
dire("%d mailles : %d prismes, %d tétraèdres, %d pyramides" % (bilan["volumes"], bilan["prismes"], bilan["tetraedres"], bilan["pyramides"]))
if INTERFACE:
    salome.sg.updateObjBrowser()
elif os.environ.get("FOIL_ETUDE"):
    try:
        salome.myStudy.SaveAs(os.path.join(SORTIE, "foil.hdf"), False, False)       # pour rouvrir dans l'interface
    except Exception as ex:
        dire("étude non enregistrée :", ex)
dire("écrit :", SORTIE)
