"""
Maillage d'un diaphragme dans une conduite, en 2D axisymétrique (wedge), avec classy_blocks.

Ce script écrit le fichier system/blockMeshDict d'un cas OpenFOAM.
Il sait générer deux maillages, avec EXACTEMENT les mêmes mailles là où ils se recouvrent :

    A : conduite AVEC le diaphragme
    B : conduite VIDE (même géométrie, plaque retirée), pour soustraire le frottement

Utilisation (dans WSL), à partir du dossier "modele" (champs 0/, constant/, system/) :
    cp -r modele cas_A && python3 maillage_diaphragme.py A cas_A
    cp -r modele cas_B && python3 maillage_diaphragme.py B cas_B
    python3 maillage_diaphragme.py A cas_A_fin 1.5   # 3e argument optionnel : facteur de raffinement

Puis, dans le dossier du cas :
    ./Allrun
"""

import sys
from pathlib import Path

import numpy as np
import classy_blocks as cb

# =============================================================================
# 1. GÉOMÉTRIE (en mètres)
# =============================================================================
D = 0.100          # diamètre de la conduite
R = D / 2          # rayon de la conduite
BETA = 0.5         # rapport des diamètres d/D
r_o = BETA * R     # rayon de l'orifice (d = 50 mm)
E = 0.02 * D       # épaisseur de la plaque (2 mm, arête vive, sans chanfrein)

X_ENTREE = -10 * D       # entrée : 10D en amont de la face amont de la plaque
X_PROCHE = 10 * D        # fin de la zone aval "fine" (jet, recirculation, récupération)
X_SORTIE = 25 * D        # sortie : 25D en aval, pour que le palier p_A - p_B existe

# Plan d'échantillonnage de l'entrée recyclée : 5D en aval de l'entrée, donc 5D avant la plaque
DECALAGE_MAPPED = 5 * D

# Axisymétrique : on maille une tranche de "camembert" de 5° (±2,5° autour du plan xy).
# L'axe de la conduite est l'axe x ; la coordonnée radiale r est portée par y.
ANGLE_WEDGE = 5.0

# =============================================================================
# 2. PARAMÈTRES DE MAILLAGE (tailles en mètres)
# =============================================================================
#   paroi      : première maille contre la paroi de la conduite (r = R).
#                y+ ~ 1 au plus grand débit (Re = 1e5, V = 15 m/s -> u_tau ~ 0,7 m/s)
#   arete      : première maille de part et d'autre du rayon de l'orifice (r = r_o).
#                Plus fine que "paroi" : la vitesse dans l'orifice est 1/beta^2 = 4 fois plus grande
#   plaque     : première maille contre les faces amont et aval de la plaque (direction x)
#   coeur_r    : taille maximale des mailles dans la direction radiale
#   amont      : taille maximale des mailles dans la conduite amont (direction x)
#   proche     : taille maximale dans la zone aval fine (jusqu'à 10D)
#   loin       : taille des mailles à la sortie
#   expansion  : rapport de taille maximal entre deux mailles voisines (règle : <= 1,2)
PARAMETRES = {
    "paroi": 2e-5,
    "arete": 1e-5,
    "plaque": 2e-5,
    "coeur_r": 1e-3,
    "amont": 5e-3,
    "proche": 2e-3,
    "loin": 6e-3,
    "expansion": 1.15,
}


def decouper_avec_progression(bloc, axe, longueur, taille_debut, taille_fin, taille_max, expansion):
    """Découpe un côté de bloc en mailles qui grandissent depuis chaque extrémité.

    Même fonction que dans le cas de Nielsen : on part de 'taille_debut' à une extrémité et de
    'taille_fin' à l'autre, les mailles grandissent avec le taux 'expansion' jusqu'à 'taille_max',
    puis restent constantes au milieu si la place le permet.
    """
    r = expansion

    def longueur_croissance(a, s):
        return max(0.0, (s * r - a) / (r - 1)) if s > a else 0.0

    l_debut = longueur_croissance(taille_debut, taille_max)
    l_fin = longueur_croissance(taille_fin, taille_max)

    if l_debut + l_fin < longueur:
        zones = [
            (l_debut, taille_debut, taille_max),
            (longueur - l_debut - l_fin, taille_max, taille_max),
            (l_fin, taille_max, taille_fin),
        ]
    else:
        s = (longueur * (r - 1) + taille_debut + taille_fin) / (2 * r)
        if s <= max(taille_debut, taille_fin):
            zones = [(longueur, taille_debut, taille_fin)]
        else:
            l_d = longueur_croissance(taille_debut, s)
            zones = [(l_d, taille_debut, s), (longueur - l_d, s, taille_fin)]

    for longueur_zone, t_debut, t_fin in zones:
        if longueur_zone > 1e-9:
            bloc.chop(axe, length_ratio=longueur_zone / longueur, start_size=t_debut, end_size=t_fin)


def bloc_wedge(x0, x1, r0, r1):
    """Crée un bloc de la tranche axisymétrique, défini par son rectangle (x0..x1, r0..r1).

    Le rectangle est placé deux fois, tourné de -2,5° puis de +2,5° autour de l'axe x, et
    classy_blocks relie les deux faces (Loft). Si r0 = 0, les deux faces se touchent sur l'axe :
    le bloc devient un prisme, c'est normal en axisymétrique.

    Noms des côtés du bloc :
        axe 0 (x) : left = amont,       right = aval
        axe 1 (r) : front = côté axe,   back = côté paroi
        axe 2 (θ) : bottom = wedge -2,5°, top = wedge +2,5°
    """
    a = np.radians(ANGLE_WEDGE / 2)

    def face(signe):
        return cb.Face([
            [x0, r0 * np.cos(a), signe * r0 * np.sin(a)],
            [x1, r0 * np.cos(a), signe * r0 * np.sin(a)],
            [x1, r1 * np.cos(a), signe * r1 * np.sin(a)],
            [x0, r1 * np.cos(a), signe * r1 * np.sin(a)],
        ])

    return cb.Loft(face(-1), face(+1))


def construire_maillage(version, facteur=1.0):
    """Construit le maillage A (avec plaque) ou B (conduite vide).

    facteur : coefficient de raffinement pour l'étude de convergence en maillage.
      Comme pour Nielsen, les tailles de première maille (paroi, arête, plaque) ne bougent pas,
      pour garder le même y+ : seules les tailles maximales et l'expansion changent.
    """
    p = dict(PARAMETRES)
    for cle in ("coeur_r", "amont", "proche", "loin"):
        p[cle] /= facteur
    p["expansion"] = p["expansion"] ** (1.0 / facteur)
    exp = p["expansion"]

    mesh = cb.Mesh()

    # -------------------------------------------------------------------------
    # 3. LES BLOCS : 4 tronçons en x, découpés en 2 bandes radiales
    #    bande "coeur" : de l'axe (r = 0) au rayon de l'orifice (r = r_o)
    #    bande "anneau" : de r_o à la paroi (r = R)
    #    Dans le tronçon de la plaque, la bande "anneau" EST la plaque : pas de bloc (version A).
    # -------------------------------------------------------------------------
    troncons = [
        ("amont", X_ENTREE, 0.0),
        ("plaque", 0.0, E),
        ("proche", E, X_PROCHE),
        ("loin", X_PROCHE, X_SORTIE),
    ]
    coeur, anneau = {}, {}
    for nom, x0, x1 in troncons:
        coeur[nom] = bloc_wedge(x0, x1, 0.0, r_o)
        if not (version == "A" and nom == "plaque"):
            anneau[nom] = bloc_wedge(x0, x1, r_o, R)

    # -------------------------------------------------------------------------
    # 4. DÉCOUPAGE EN MAILLES
    # -------------------------------------------------------------------------
    # Direction x (axe 0) : un découpage par tronçon, propagé aux blocs voisins en r.
    #  - amont : grossier à l'entrée, très fin contre la face amont de la plaque
    decouper_avec_progression(coeur["amont"], 0, -X_ENTREE, p["amont"], p["plaque"], p["amont"], exp)
    #  - plaque : fin aux deux faces
    decouper_avec_progression(coeur["plaque"], 0, E, p["plaque"], p["plaque"], 10 * p["plaque"], exp)
    #  - aval proche : très fin contre la face aval, puis "proche" jusqu'à 10D
    decouper_avec_progression(coeur["proche"], 0, X_PROCHE - E, p["plaque"], p["proche"], p["proche"], exp)
    #  - aval loin : on grossit doucement jusqu'à la sortie
    decouper_avec_progression(coeur["loin"], 0, X_SORTIE - X_PROCHE, p["proche"], p["loin"], p["loin"], exp)

    # Direction r (axe 1) : bande coeur (axe -> r_o) et bande anneau (r_o -> R).
    # Fin à r_o (arête de l'orifice, couche de cisaillement du jet) et à r = R (paroi).
    decouper_avec_progression(coeur["amont"], 1, r_o, p["coeur_r"], p["arete"], p["coeur_r"], exp)
    # En version A, les anneaux amont et aval ne se touchent pas (la plaque est entre les deux) :
    # le découpage ne se propage pas, on le donne aux deux.
    for nom in ("amont", "proche"):
        decouper_avec_progression(anneau[nom], 1, R - r_o, p["arete"], p["paroi"], p["coeur_r"], exp)

    # Direction θ (axe 2) : une seule maille, c'est un cas axisymétrique
    for bloc in list(coeur.values()) + list(anneau.values()):
        bloc.chop(2, count=1)

    # -------------------------------------------------------------------------
    # 5. CONDITIONS LIMITES (patches)
    # -------------------------------------------------------------------------
    coeur["amont"].set_patch("left", "inlet")
    anneau["amont"].set_patch("left", "inlet")
    coeur["loin"].set_patch("right", "outlet")
    anneau["loin"].set_patch("right", "outlet")
    for bloc in coeur.values():
        bloc.set_patch("front", "axis")              # côté r = 0 (faces écrasées sur l'axe)
    for bloc in list(coeur.values()) + list(anneau.values()):
        bloc.set_patch("bottom", "wedge0")
        bloc.set_patch("top", "wedge1")
    if version == "A":
        # Faces de la plaque : face amont, face aval, et l'alésage de l'orifice (r = r_o)
        anneau["amont"].set_patch("right", "plaque")
        anneau["proche"].set_patch("left", "plaque")
        coeur["plaque"].set_patch("back", "plaque")

    for bloc in list(coeur.values()) + list(anneau.values()):
        mesh.add(bloc)

    # Les faces extérieures restantes (r = R) -> paroi de la conduite
    mesh.set_default_patch("paroi", "wall")
    # Entrée "recyclée" : le patch inlet va lire les champs dans les mailles situées
    # DECALAGE_MAPPED plus loin en aval (voir 0/U et 0/k : conditions mappedInternalValue)
    mesh.modify_patch("inlet", "mappedInternal", [f"offset ({DECALAGE_MAPPED} 0 0)"])
    mesh.modify_patch("outlet", "patch")
    mesh.modify_patch("axis", "empty")
    mesh.modify_patch("wedge0", "wedge")
    mesh.modify_patch("wedge1", "wedge")
    if version == "A":
        mesh.modify_patch("plaque", "wall")
    return mesh


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4) or sys.argv[1] not in ("A", "B"):
        print(__doc__)
        sys.exit(1)

    version, dossier_cas = sys.argv[1], Path(sys.argv[2])
    facteur = float(sys.argv[3]) if len(sys.argv) == 4 else 1.0
    (dossier_cas / "system").mkdir(parents=True, exist_ok=True)

    mesh = construire_maillage(version, facteur)
    sortie = dossier_cas / "system" / "blockMeshDict"
    mesh.write(str(sortie))
    print(f"Maillage {version} écrit dans {sortie}")

    # blockMesh a besoin d'un controlDict pour se lancer : on en écrit un minimal s'il manque.
    control = dossier_cas / "system" / "controlDict"
    if not control.exists():
        control.write_text(
            "FoamFile\n{\n    format      ascii;\n    class       dictionary;\n"
            "    object      controlDict;\n}\n\n"
            "application     foamRun;\nsolver          incompressibleFluid;\n\n"
            "startFrom       startTime;\nstartTime       0;\nstopAt          endTime;\n"
            "endTime         3000;\ndeltaT          1;\n"
            "writeControl    timeStep;\nwriteInterval   500;\n"
        )
        print(f"controlDict minimal écrit dans {control}")
