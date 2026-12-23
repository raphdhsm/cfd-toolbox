# Refroidissement d'une salle de serveurs : confinement, débit d'air et pannes

Étude CFD sous **OpenFOAM 13** (module `fluid`) et **Python** d'une salle de serveurs réelle de 43 kW : le « Module 1 » du
centre de recherche SICS ICE, à Luleå (Suède). Le calcul est d'abord validé sur les 17 vitesses et les 15 températures
mesurées dans la salle. Il sert ensuite à choisir le confinement, le débit d'air et la température de soufflage, puis à voir
ce qui se passe quand le froid tombe en panne.

**mesures publiées → géométrie et maillage en Python → validation → 4 confinements × 5 débits → panne d'un climatiseur →
perte de l'eau glacée → énergie annuelle sous trois climats**

Rapport complet (article de 12 pages) : [rapport_refroidissement_salle_serveurs.pdf](rapport_refroidissement_salle_serveurs.pdf),
sources LaTeX dans [`rapport_latex/`](rapport_latex).

![Perte de l'eau glacée dans deux salles : température de l'air pendant les 90 premières secondes](figures/perte_eau.gif)

## Résultats en bref

| Question | Résultat |
| --- | --- |
| Le calcul est-il juste ? | 17 vitesses à 0,15 m/s des mesures (écart quadratique ; 0,13 à 0,14 dans les calculs publiés), températures devant les baies à 0,3 K en moyenne |
| Combien d'air en trop ? | la salle souffle 1,8 fois l'air utile ; 44 % revient aux climatiseurs sans avoir servi |
| Jusqu'où baisser le débit ? | à 1,2 fois l'air utile avec la porte existante (soufflage à 24,9 °C), à 1,0 fois en confinement complet (26,3 °C) |
| Et un confinement partiel ? | des rideaux arrêtés à 50 cm du plafond font **moins bien que la porte seule** : 4,0 K d'échauffement contre 2,1 K |
| Un climatiseur s'arrête ? | au fond de la salle, +13,9 K devant une baie, et +15 K au réglage économe même si les autres accélèrent ; aucun effet en confinement complet |
| Tout le froid s'arrête ? | 32 °C dépassés en 12 s au réglage actuel, en 4 s à débit réduit ; 210 à 330 L d'eau glacée tiennent 5 min |
| Quelle économie ? | énergie du froid à Paris : **−54 %** avec la porte existante, **−64 %** en confinement complet |

> Ces seuils valent pour cette salle, ses quatre climatiseurs en façade et sa charge. Les baies sont des boîtes noires étanches, à
> débit constant, et l'énergie vient d'un modèle simple, pas d'une mesure.

## Le cas

Dix baies de serveurs forment deux rangées dos à dos. Elles rejettent l'air chaud dans un couloir de 0,90 m, fermé par une
porte. Quatre climatiseurs soufflent l'air froid devant les baies et reprennent l'air chaud par le dessus. L'article de
Wibron, Ljung et Lundström (2018) donne les débits, les puissances, 17 vitesses et 15 températures.

![Plan et coupe de la salle](figures/salle.png)

Quatre degrés de confinement sont comparés, avec le même maillage :

![Les quatre configurations : sans confinement, porte seule, porte et rideaux, confinement complet](figures/configurations.png)

## Modèle numérique

| | |
| --- | --- |
| Solveur | OpenFOAM 13 (Foundation), `foamRun`, module `fluid` : gaz parfait à faible nombre de Mach, gravité, instationnaire |
| Turbulence | k-ε standard avec lois de paroi ; cinq autres modèles comparés aux mesures |
| Maillage | mailles cubiques écrites directement par un script Python ; pas de 7,5 cm (188 360 mailles) ; 10 et 5 cm pour la convergence |
| Baies | boîtes noires : débit imposé, air rejeté à la température aspirée + P/(ṁ cp), rangée par rangée ; inertie des serveurs pour les pannes |
| Aspirations | débit imposé, vitesse tangentielle libre : condition écrite pour l'étude (`modele/bibliotheque`) |
| Traceur | scalaire passif : part de l'air aspiré qui vient directement d'un climatiseur |

## Vérification

| Contrôle | Résultat |
| --- | --- |
| Maillage, vitesses | pas de 10, 7,5 et 5 cm (86 546, 188 360 et 653 316 mailles) : écart quadratique aux mesures de 0,152, 0,154 et 0,159 m/s |
| Maillage, échauffement maximal à *r* = 1,2 | 2,0, 2,1 et 2,4 K avec la porte seule ; 4,2, 4,0 et 4,2 K avec les rideaux : même classement, incertitude de 0,9 K (GCI) |
| Pas de temps, itérations, relaxation, Prandtl turbulent | 0,001 m/s au plus sur les vitesses |
| Turbulence et débits aux entrées | jusqu'à 0,04 m/s sur les vitesses : ce sont les conditions aux limites qui comptent |
| Bilans de chaleur | fermés à 0,8 % près en régime établi ; pendant les pannes, à 1,5 % près pour les serveurs et 0,4 % pour l'air |
| Modèle de turbulence | 0,148 à 0,156 m/s d'écart selon le modèle, avec la même erreur dans le couloir chaud ; SSG et LRR (tensions de Reynolds) ont divergé et sont écartés |

**Un piège en transitoire.** Dans OpenFOAM, un facteur de relaxation de 1 n'est pas neutre : il renforce la diagonale des mailles où le
nombre de Courant dépasse 1, ce qui leur ajoute une inertie fictive. L'effet s'annule en régime établi, mais les premiers calculs de
panne y perdaient 4 à 12 % de la chaleur de l'air. Ils ont été refaits sans aucune relaxation (`"relaxation": 0`).

## Validation

![Vitesse sur les cinq verticales mesurées : calcul, mesures et calculs publiés](figures/profils.png)

Devant les baies, les températures sont à 0,3 K des mesures en moyenne, 0,4 K au plus. Les vitesses ont un écart
quadratique de 0,15 m/s. Il se concentre en deux endroits : le couloir chaud, où déplacer la sonde de 10 cm change la vitesse de
0,28 m/s, et le bord supérieur du jet des climatiseurs. L'explication avancée par l'article, un vide derrière les serveurs, a été
testée : elle ne comble que 19 % de l'écart.

## Confinement et débit d'air

![Échauffement maximal, air soufflé pour rien et soufflage admissible selon le débit](figures/indicateurs.png)

*r* est le rapport entre l'air soufflé par les climatiseurs et l'air aspiré par les baies. Au débit actuel (*r* = 1,8), confiner ne
change rien : l'air froid en excès tient l'air chaud au plafond. À *r* = 1, il faut un confinement complet : 0,7 K
d'échauffement, contre 8,5 à 10,1 K dans les autres cas.

![Température à r = 1 dans les quatre configurations](figures/confinements.png)

Les rideaux partiels accélèrent le jet chaud sous le plafond. Il plonge le long du mur entre deux climatiseurs et revient par le haut
des baies d'en face. Le modèle k-ω SST donne le même classement.

## Pannes

![Un climatiseur arrêté : température à la hauteur des serveurs les plus hauts](figures/arret_plan.png)

Avec la porte seule, perdre C2 ou C4 crée une poche d'air chaud au fond de la salle. Le confinement complet la supprime.

![Perte de l'eau glacée : température de l'air aspiré, calcul CFD et modèle à deux zones](figures/perte.png)

Quand l'eau glacée s'arrête, les climatiseurs soufflent l'air chaud qu'ils reprennent : une marche de 8 K en 3 s au débit
actuel, 12 K à *r* = 1,2. La masse des serveurs freine ensuite la montée. Un modèle à deux zones (`outils/panne.py`), calé sur
la CFD à 0,8 K près, sert à dimensionner la réserve d'eau glacée.

## Énergie

![Énergie annuelle du froid selon le débit et dans trois climats](figures/energie.png)

Le réglage fait l'essentiel du gain : −50 % même sans porte. En changeant dix hypothèses du modèle une à une, dans trois
climats, le gain va de 40 à 61 % avec la porte et de 48 à 72 % en confinement
complet. Dans les 33 combinaisons, le confinement complet reste premier et la porte seule deuxième.

## Limites

| Limite | Piste |
| --- | --- |
| Une seule salle, une seule charge | refaire la campagne sur la salle visée |
| Baies vues comme des boîtes noires étanches, à débit constant | mesurer débit et fuites de chaque baie, loi de débit du constructeur |
| Parois adiabatiques, sans inertie : perte du froid un peu trop rapide | parois et structure des baies dans le modèle |
| Position des sondes connue à quelques centimètres | relevé sur place |
| Turbulence modélisée (URANS) : jet du climatiseur trop épais | simulation des grandes échelles |
| Énergie : modèle simple, sans humidité ni charge partielle | courbes des machines installées |

## Reproduire

OpenFOAM 13 (Foundation) et Python 3 (NumPy, SciPy, Matplotlib). Les résultats des calculs (11 Go)
ne sont pas versionnés : chaque calcul est décrit par son `calculs/<nom>/parametres.json`, et `outils/cas.py` écrit tout le
cas OpenFOAM.

```bash
source /opt/openfoam13/etc/bashrc
(cd modele/bibliotheque && wmake libso)             # conditions aux limites et bilans de l'étude
python3 outils/plan.py                              # liste des calculs : calculs/plan.json
echo "4 4" > calculs/_budget                        # quatre calculs à la fois
python3 outils/ordonnanceur.py calculs/plan.json    # file de calculs
python3 outils/synthese.py                          # resultats/synthese.json et tableaux CSV
python3 outils/figures.py                           # figures du rapport
python3 outils/nombres.py                           # chiffres du rapport, lus dans la synthèse
cd rapport_latex && latexmk -pdf rapport.tex
```

Un calcul isolé, puis ses indicateurs :

```bash
python3 outils/cas.py creer essai '{"h": 0.10, "config": "complet", "f_clim": 0.67, "T_soufflage": 24}'
python3 outils/cas.py lancer essai
python3 outils/analyse.py essai
```

## Fichiers

| Dossier ou fichier | Contenu |
| --- | --- |
| `rapport_refroidissement_salle_serveurs.pdf` | rapport complet (article, 12 pages) |
| `rapport_latex/` | sources LaTeX ; `nombres.tex`, écrit par `outils/nombres.py`, et figures vectorielles |
| `modele/` | modèle de cas OpenFOAM et bibliothèque C++ (aspiration, baie avec inertie, bilans) |
| `outils/` | scripts : géométrie, maillage, création et lancement des cas, file de calculs, dépouillement, validation, énergie, figures |
| `calculs/` | liste des calculs (`plan.json`) et paramètres de chacun (`parametres.json`) |
| `donnees/` | mesures de la salle, climats horaires, sources (`SOURCES.md`) |
| `resultats/` | `synthese.json` (tous les résultats chiffrés), `configurations.csv` et `vitesses.csv` |
| `figures/` | figures et animation de cette page |

Campagne : 65 calculs, 37 heures de cœur sur un ordinateur portable à 8 cœurs (WSL2).

## Sources des données

- Salle et mesures : Wibron, Ljung et Lundström (2018), *Energies* 11(3), 644,
  [10.3390/en11030644](https://doi.org/10.3390/en11030644), CC BY 4.0.
- Climats : Météo-France (Licence Ouverte 2.0) et SMHI (CC BY 4.0).
- Groupe froid : Rahmani, Moser et Seyedmahmoudian (2018), [arXiv:1804.00703](https://arxiv.org/abs/1804.00703).

Détail des fichiers et des licences : [`donnees/SOURCES.md`](donnees/SOURCES.md).
