# Foil de wing complet : de la CAO au comportement sur l'eau

Étude CFD sous **OpenFOAM 13** (module `incompressibleFluid`, 3D RANS stationnaire) d'un foil de wing entier : aile avant,
stab, fuselage et mât. Une chaîne automatique part d'un tableur FreeCAD et finit sur les grandeurs qui comptent sur l'eau :
vitesse de décollage, traînée, position des appuis, début de cavitation. Elle est d'abord validée sur les essais d'une aile
en bassin de traction publiés par la NACA en 1955.

**tableur FreeCAD → solides → maillage SALOME (couches prismatiques, trois finesses) → polaire OpenFOAM → équilibre du
pratiquant, de 5 à 12 m/s**

Rapport complet (article de 9 pages) : [rapport_foil_wing.pdf](rapport_foil_wing.pdf), sources LaTeX dans
[`rapport_latex/`](rapport_latex).

![Pression sur le foil et trajectoires de l'eau à 8° d'incidence](figures/foil.gif)

*Calcul à 8 m/s et 8° d'incidence. Couleur du foil : pression (bleu, aspiration ; rouge, surpression). Traits : trajectoires
de l'eau, très ralenties ; en orange, celles qui passent aux bouts de l'aile.*

## Résultats en bref

| Grandeur | Résultat |
| --- | --- |
| Portance de l'aile d'essai (NACA, 1955) | pente à 3,4 % des mesures à 3,09 cordes d'immersion et à 0,1 % à 0,59 corde ; la surface de l'eau en retire 15,7 %, contre 18,4 % mesurés |
| Traînée de l'aile d'essai | surestimée de 22 à 56 % : le calcul est turbulent partout, l'aile polie ne l'est pas ; l'effet retiré, l'écart tombe entre +3 et +22 % |
| Décollage du foil | dès **4,7 m/s** (9 nœuds) pour 81,5 kg équipé, à 10° d'incidence |
| Traînée à 8 m/s | **83 N** en turbulent, environ 62 N si le foil est lisse et l'eau calme ; le mât en fait 30 % |
| Position des appuis | de 16 à 6 cm devant le mât entre 5 et 12 m/s, stab à −1,5° ; entre 15 et 19 cm à −3,5° |
| Cavitation | vers 17,1 m/s (33 nœuds) |
| Critères fixés avant calcul | 5 tenus sur 7 ; manqués : les deux critères de traînée |

> La traînée calculée est haute pour un foil lisse : la couche limite y est turbulente dès le bord d'attaque. La valeur
> « foil lisse » est une estimation, tirée d'une méthode de profil (NeuralFoil) ; sur l'aile d'essai, elle reste
> 12 % au-dessus des mesures en moyenne. Les vagues, la ventilation et la souplesse du foil ne sont pas calculées.

## Le cas

Le foil est dessiné pour un pratiquant confirmé de 70 kg (81,5 kg avec le matériel), en vent moyen et sur eau plate. Aile
avant de 800 cm², allongement 7, profil NACA 2412 ; stab de 143 cm² à 65 cm derrière, profil NACA 0012 ; mât de 12 cm de
corde, profil NACA 0013. L'aile est à 50 cm sous la surface.

Le modèle FreeCAD n'est pas publié. L'aile d'essai, elle, est décrite point par point dans le rapport de la NACA : toute la
validation se rejoue à partir de ce dossier.

![Le foil étudié](figures/geometrie.png)

## Modèle numérique

| | |
| --- | --- |
| Solveur | OpenFOAM 13 (Foundation), `foamRun`, module `incompressibleFluid`, SIMPLEC |
| Turbulence | k-ω SST partout, sans transition ; loi de paroi de Spalding, y⁺ moyen de 37 sur l'aile |
| Schémas | ordre 2 : `linearUpwind` pour la vitesse avec un gradient non limité, `limitedLinear` pour la turbulence |
| Maillage | SALOME 9.16 (NETGEN) : triangles, 7 couches de prismes, tétraèdres ; 0,54, 1,12 et 3,2 millions de mailles pour le demi-foil |
| Surface de l'eau | plan fixe à pression imposée : la limite des grands nombres de Froude, sans vagues |
| Incidence | donnée en inclinant l'eau : un seul maillage pour toute la polaire |

![Maillage de production autour de l'aile avant](figures/maillage.png)

## Vérification

- **Choix du schéma.** Le premier calcul de validation donnait trop de traînée. La cause a été cherchée sur une tranche du mât
  entre deux plans glissants, un écoulement 2D dont la réponse est connue. Passer de `linearUpwindV` à `linearUpwind`
  y retire 9 % de traînée, libérer aussi le gradient 12 % en tout. Tous les calculs ont été refaits.
- **Bord de fuite du mât.** Sur la même tranche, passer de 1,2 à 0,3 mm d'épaisseur retire 16 % de traînée.
- **Convergence en maillage.** Trois maillages sur trois points. Du maillage de production au plus fin, la portance change de
  1,7 % au plus et la traînée de 3,9 %. La convergence est irrégulière : l'incertitude retenue, trois fois l'étendue des
  valeurs, atteint 5,4 % en portance et 13,3 % en traînée.

![Traînée d'une tranche du mât selon le schéma et le bord de fuite](figures/bande.png)

## Validation

L'aile d'essai est rectangulaire, d'allongement 4 et de 20,3 cm de corde, en acier poli, tractée à 9,14 m/s (Reynolds de
1,74 × 10⁶). Le calcul reprend les mêmes tailles de maille, le même modèle et les mêmes schémas que le foil.

![Portance et traînée de l'aile d'essai, calculées et mesurées](figures/essais.png)

La pente de portance est juste aux deux immersions. La traînée calculée suit la théorie d'une couche limite turbulente, la traînée
mesurée celle d'une transition naturelle : l'aile polie est en partie laminaire. Retirer au calcul la différence entre les
deux (losanges creux) ramène l'écart entre +3 et +22 %.

| Critère fixé avant calcul | Seuil | Résultat |
| --- | --- | --- |
| pente de portance à 3,09 cordes d'immersion | ≤ 5 % | −3,4 % : tenu |
| pente de portance à 0,59 corde | ≤ 10 % | −0,1 % : tenu |
| perte de pente entre les deux | à 5 points près | 15,7 % contre 18,4 % mesurés : tenu |
| écart quadratique moyen sur C_L | ≤ 0,02 | 0,015 : tenu |
| traînée aux points C_L ≥ 0,3 | ≤ 10 % | +22 % et +32 % : **manqué** |
| traînée minimale | ≤ 10 % | +50 % et +59 % : **manqué** |
| incidence donnée par l'eau au lieu de l'aile | ≤ 3 % | +0,2 % et +0,1 % : tenu |

## Le foil complet

![Polaire du foil et traînée par pièce](figures/polaire.png)

![Pression sur le dessus et le dessous du foil à 4°](figures/pression.png)

Équilibre d'un pratiquant de 81,5 kg équipé, stab à −1,5° :

| Vitesse | Incidence | Traînée calculée | Traînée, foil lisse (estimation) | Finesse | Appuis devant le mât |
| --- | --- | --- | --- | --- | --- |
| 5 m/s (10 nœuds) | 8,7° | 67 N | 58 N | 11,9 | 16 cm |
| 6 m/s (12 nœuds) | 5,9° | 66 N | 52 N | 12,1 | 13 cm |
| 7 m/s (14 nœuds) | 4,1° | 72 N | 55 N | 11,1 | 11 cm |
| 8 m/s (16 nœuds) | 3,0° | 83 N | 62 N | 9,6 | 10 cm |
| 9 m/s (17 nœuds) | 2,3° | 97 N | 72 N | 8,2 | 8 cm |
| 10 m/s (19 nœuds) | 1,7° | 114 N | 84 N | 7,0 | 7 cm |
| 12 m/s (23 nœuds) | 1,0° | 154 N | 111 N | 5,2 | 6 cm |

![Incidence et traînée en vol](figures/vol.png)

- **Décollage.** Le foil porte son pratiquant dès 4,7 m/s, sous les 5 m/s du cahier des charges, sans décollement.
- **Traînée.** Elle reste presque constante jusqu'à 6 m/s, puis croît avec la vitesse. À 8 m/s, le mât en fait 30 % et l'aile
  56 %. La valeur « foil lisse » suppose une eau calme et une surface soignée.
- **Appuis.** Avec un stab à −1,5°, leur position recule de 11 cm entre 5 et 12 m/s ; à −3,5°, elle ne varie que de
  4 cm, pour 1 N de plus à 8 m/s.
- **Cavitation.** L'aile l'atteint vers 17,1 m/s. Avec un stab à −3,5°, c'est le stab, dès 14,4 m/s.
- **Où gagner.** Un foil lisse vaut jusqu'à 21 N à 8 m/s ; affiner le bord de fuite du mât, environ 4 N.

![Position des appuis selon le calage du stab](figures/appuis.png)

![Pression minimale et nombre de cavitation](figures/cavitation.png)

## Limites

| Limite | Piste |
| --- | --- |
| Couche limite turbulente partout : traînée surestimée sur une surface lisse | modèle de transition, maillage résolu jusqu'à la paroi |
| Traînée de profil 14 à 21 % au-dessus de deux estimations turbulentes sur l'aile d'essai, quelle que soit la finesse du maillage | couche limite résolue jusqu'à la paroi, sans loi de paroi |
| Surface plane : ni vagues, ni embruns, ni ventilation le long du mât | calcul à deux fluides (VOF) avec le mât |
| Foil rigide, en ligne droite | calcul de structure sous ces pressions, polaires en dérapage |
| Une seule aile d'essai, sans mât ni stab ; le moment n'y est pas mesuré | seconde validation sur un foil complet |

## Reproduire

OpenFOAM 13 (Foundation), SALOME 9.16 et Python 3 (NumPy, SciPy, Matplotlib, PyVista ; NeuralFoil pour `profils.py`). Les
résultats des calculs (environ 4 Go) ne sont pas versionnés. Les chemins de SALOME et d'OpenFOAM se règlent dans
`outils/outils.conf`, à copier depuis `outils/outils.conf.exemple`.

```bash
outils/validation/bande.sh              # choix du schéma : tranche de mât, 7 calculs 2D
outils/validation/campagne.sh           # aile d'essai : géométrie, maillage et calcul de chaque point
python3 outils/etude/profils.py         # traînée des profils, turbulente et naturelle
python3 outils/etude/synthese.py        # donnees/synthese.json, tableaux et nombres du rapport
python3 outils/etude/figures.py         # figures du rapport et de cette page
cd rapport_latex && latexmk -pdf rapport.tex
```

La chaîne complète part d'un modèle FreeCAD, à placer dans `outils/cao/foil.FCStd` : un tableur `Parametres`, un tableur
`Resultats` et cinq corps (`Aile`, `Stab`, `Fuselage`, `Mat`, `Foil`).

```bash
outils/foilforge.sh tout                        # CAO, maillage, polaire, équilibre
outils/foilforge.sh etude stab_calage -1.5 -3.5 # la même chaîne pour chaque valeur d'une case du tableur
```

## Fichiers

| Dossier ou fichier | Contenu |
| --- | --- |
| [`rapport_foil_wing.pdf`](rapport_foil_wing.pdf) | rapport complet |
| [`outils/foilforge.sh`](outils/foilforge.sh) | toute la chaîne en une commande |
| [`outils/maillage/`](outils/maillage) | maillage SALOME, conversion en `polyMesh` et réparation des mailles écrasées |
| [`outils/calcul/lancer.py`](outils/calcul/lancer.py) | polaire OpenFOAM, arrêt quand portance et traînée sont stables |
| [`outils/validation/`](outils/validation) | aile d'essai, tranche de mât, référence 2D (maillage du cas [naca0012](../naca0012)) |
| [`outils/analyse/equilibre.py`](outils/analyse/equilibre.py) | des coefficients au vol : incidence, traînée, appuis |
| [`outils/etude/`](outils/etude) | théorie potentielle avec surface libre, traînée des profils, synthèse, figures, animation |
| [`modele/`](modele) | cas OpenFOAM de départ |
| [`donnees/`](donnees) | efforts de tous les calculs, mesures de la NACA relevées sur les figures, critères, synthèse |

## Références

- Wadlin, K.L., Shuford, C.L. et McGehee, J.R. (1955). *A theoretical and experimental investigation of the lift and drag
  characteristics of hydrofoils at subcritical and supercritical speeds*. NACA Report 1232.
- Sharpe, P. et Hansman, R.J. (2025). NeuralFoil: an airfoil aerodynamics analysis tool using physics-informed machine
  learning. arXiv:2503.16323.
- Day, A.H., Cocard, M. et Troll, M. (2019). Experimental measurement and simplified prediction of T-foil performance for
  monohull dinghies. *23rd Chesapeake Sailing Yacht Symposium*, Annapolis.
