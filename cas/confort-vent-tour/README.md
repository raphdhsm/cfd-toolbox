# Confort au vent au pied d'une tour : du calcul RANS à la classe de confort

Étude CFD sous **OpenFOAM 13** (module `incompressibleFluid`, 3D RANS stationnaire) et **Python** du confort au vent
des piétons autour d'une tour de 40 m, au centre d'un îlot de 3 × 3 immeubles de 20 m. Le calcul est validé contre
les 1080 mesures en soufflerie du cas C de l'Institut d'architecture du Japon (AIJ), jusqu'à la classe de confort
NEN 8100, puis appliqué à quatre protections du pied de la tour dans le climat de Lille.

**essais AIJ (parcelle libre, immeuble de 20 m, tour de 40 m ; 0°, 22,5°, 45°) → symétries du carré : 16 directions
→ climat de Lille-Lesquin 2010–2024 → classes de confort → validation de la vitesse, de l'effet de la tour et de la
décision → quatre protections**

Rapport complet (article de 13 pages) : [rapport_confort_vent_tour.pdf](rapport_confort_vent_tour.pdf), sources LaTeX
dans [`rapport_latex/`](rapport_latex).

![Des 16 directions de vent à la classe de confort](figures/seize_directions.gif)

## Résultats en bref

| Grandeur | Résultat |
| --- | --- |
| Classe de confort autour de la tour | exacte en **77 %** des 120 points de mesure, jamais plus d'une classe d'écart (un calcul parfait en retrouverait 93 %, à cause du bruit de mesure) |
| Vitesse, 1080 mesures | sous-estimée de 9,5 % ; FB = 0,10 ; NMSE = 0,048 ; FAC2 = 0,96 ; q = 73 % ; r = 0,88 : les quatre critères usuels sont tenus |
| Effet de la tour sur la vitesse | corrélation de 0,85 entre calcul et mesure, amplitude majorée d'environ un quart |
| Protection la plus efficace | abaisser la tour à 30 m : le temps passé au-dessus de 5 m/s tombe de 5,9 à 3,3 % |
| Auvent ou socle de 5 m | 4,5 et 4,3 % : ils agissent par vent de face, qui ne cause que 13 % du temps de dépassement |
| Critères fixés avant calcul | 9 tenus sur 11 ; manqués : longueur du sillage de la tour isolée, et GCI de 7,4 % pour un seuil de 5 % |

> L'effet des protections n'est pas mesuré : il est validé indirectement, par l'effet de la tour et par la stabilité
> du classement entre deux modèles de turbulence et deux maillages. Un calcul RANS stationnaire penche vers
> l'optimisme : une classe limite mérite d'être lue comme la classe suivante.

## Le cas

Huit immeubles cubiques de 20 m entourent une parcelle centrale mesurée dans trois états : libre, immeuble de 20 m,
tour de 40 m. Des thermistances mesurent la vitesse à 2 m du sol en 120 points, pour trois directions de vent.
L'îlot est inchangé par les huit symétries du carré : trois directions suffisent à en reconstruire seize, pour les
mesures comme pour les calculs. La climatologie d'un site s'applique donc aux deux, et la classe de confort se valide
comme une vitesse.

![L'îlot et les quatre protections](figures/geometrie.png)

La norme NEN 8100 classe chaque point selon le temps passé chaque année au-dessus de 5 m/s : A sous 2,5 %, B jusqu'à
5 %, C jusqu'à 10 %, D jusqu'à 20 %, E au-delà. Le vent vient de quinze années d'observations horaires de la station
de Lille-Lesquin, transportées au site par la hauteur de mélange.

## Modèle numérique

| | |
| --- | --- |
| Solveur | OpenFOAM 13 (Foundation), `foamRun`, module `incompressibleFluid`, SIMPLEC |
| Turbulence | quatre modèles comparés sur la tour ; k-ε RNG retenu, k-ε standard conservé comme second modèle |
| Schémas | ordre 2 : `linearUpwind` pour la vitesse, `limitedLinear` pour la turbulence |
| Maillage | hexaèdres orthogonaux écrits par un générateur Python ; 8, 12 et 16 mailles par côté d'immeuble (24 à 0°) ; 470 000 mailles en production |
| Entrée | profils mesurés de U et k ; rugosité du sol réglée en domaine vide (écart de 1,3 % à 2 m du sol) |
| Vitesse comparée | la thermistance mesure la moyenne de la norme, turbulence comprise : elle est reconstruite à partir de U et k |

## Vérification

- **Tour isolée (cas A de l'AIJ).** Le k-ε standard place le recollement à 3,05 b, au-delà des huit calculs publiés
  (1,66 à 2,70 b) : critère manqué. Un schéma d'ordre 1 comble plus de la moitié de l'écart, en raccourcissant le
  sillage par diffusion numérique.
- **Convergence en maillage.** De 12 à 16 mailles par côté, la vitesse moyenne ne change que de 0,5 %, et 93 % des
  points gardent leur classe. Mais l'ordre observé est irrégulier : avec le coefficient de sécurité prudent, le GCI
  vaut 7,4 %, au-dessus du seuil de 5 %.
- **Convergence itérative.** Elle est jugée sur la vitesse aux points de mesure, et non sur les résidus.

![Tour isolée : profils de vitesse et longueur de recirculation](figures/casA.png)

## Validation

Vitesse à 2 m du sol, calculée (fond) et mesurée (pastilles), pour les trois directions de vent :

![Vitesse calculée et mesurée autour de la tour](figures/cartes.png)

![Vitesse calculée et mesurée aux 1080 points](figures/nuages.png)

Classes de confort sur l'année, calculées (fond) et déduites des mesures (points) :

![Classes de confort calculées et mesurées](figures/classes.png)

La parcelle libre et l'immeuble de 20 m, qui n'ont pas servi à choisir le modèle, donnent la classe mesurée en 79 et
77 % des points. Les erreurs y penchent vers l'optimisme.

Le modèle qui suit le mieux les variations d'un point à l'autre n'est pas celui qui décide le mieux. Le k-ε standard
est mieux corrélé au temps de dépassement mesuré (0,89 contre 0,84), mais il ne retrouve la classe qu'en 62 % des
points : le temps de dépassement varie comme la puissance 4 de la vitesse, et amplifie d'autant son biais.

## Quatre protections

| Zone commune (2700 m² de rues) | Temps au-dessus de 5 m/s | Surface en classes A–B |
| --- | --- | --- |
| Immeuble de 20 m | 2,3 % | 90 % |
| **Tour de 40 m** | **5,9 %** | **36 %** |
| Tour abaissée à 30 m | 3,3 % | 82 % |
| Tour + auvent de 5 m | 4,5 % | 69 % |
| Tour + socle de 5 m | 4,3 % | 66 % |
| Tour + écrans d'angle | 5,6 % | 38 % |

![Classes de confort de chaque protection](figures/protections.png)

L'auvent et le socle arrêtent le courant qui descend le long de la façade par vent de face. Par vent oblique, l'excès
de vitesse se déplace le long des façades sous le vent, puis en aval, en grande partie hors de leur portée. Or les
vents obliques causent 87 % du temps de dépassement : une protection jugée sur le seul vent de face serait nettement
surestimée. Les écrans d'angle ne protègent que le pied même de la tour, où le temps de dépassement passe de 5,0 à
0,9 % : ils conviennent à une entrée ou à une terrasse, pas à une rue.

![Surface des rues par classe et temps de dépassement selon l'incidence du vent](figures/surfaces.png)

![Pourquoi l'auvent protège par vent de face et peu par vent d'angle](figures/mecanisme.png)

Le classement est le même avec les deux modèles de turbulence et les deux maillages. L'écart entre auvent et socle est
trop faible pour les départager.

![Robustesse du classement](figures/robustesse.png)

## Limites

| Limite | Piste |
| --- | --- |
| RANS stationnaire : sillage trop long, vitesse sous-estimée dans les zones abritées | simulation des grandes échelles sur les configurations retenues |
| Îlot idéalisé, un seul essai | reprendre la chaîne sur un quartier réel mesuré |
| Protections non mesurées | essais en soufflerie des variantes |
| Rugosité de la station : −13 à +23 % sur le temps de dépassement, autant que le modèle de turbulence | rugosité tirée des mesures de rafales, mât sur le site |
| Vitesse moyenne seule, sans rafales | facteur de rafale tiré de k, à valider |

## Reproduire

OpenFOAM 13 (Foundation) et Python 3 (NumPy, SciPy, Matplotlib, Pillow). Les résultats des calculs (6 Go) ne sont pas
versionnés : chaque calcul est décrit par son `calculs/<nom>/parametres.json`, à partir du modèle de cas `modele/`.

```bash
python3 outils/plan.py                              # liste des 98 calculs : calculs/plan.json
python3 outils/ordonnanceur.py calculs/plan.json    # file de calculs sous budget de cœurs et de mémoire
python3 outils/analyse.py                           # donnees/synthese.json et tableaux du rapport
python3 outils/figures.py                           # figures du rapport
python3 outils/images.py                            # figures et animation de cette page
python3 outils/controle_texte.py                    # chiffres du rapport comparés à la synthèse
cd rapport_latex && pdflatex rapport.tex && pdflatex rapport.tex
```

Un calcul isolé :

```bash
python3 outils/cas.py creer essai '{"config": "auvent", "N": 12, "angle": 45, "modele": "RNGkEpsilon"}'
python3 outils/cas.py lancer essai
```

## Fichiers

| Dossier ou fichier | Contenu |
| --- | --- |
| `rapport_confort_vent_tour.pdf` | rapport complet (article, 13 pages) |
| `rapport_latex/` | sources LaTeX du rapport, tableaux et figures vectorielles |
| `outils/` | scripts : maillage, profil d'approche, création et lancement des cas, climat, confort, validation, figures |
| `modele/` | modèle de cas OpenFOAM (`constant/`, `system/`) ; `cas.py` écrit les champs initiaux et le maillage |
| `calculs/` | liste des calculs (`plan.json`) et paramètres de chacun (`parametres.json`) |
| `donnees/` | mesures de l'AIJ, vent horaire de Lille-Lesquin, critères fixés avant calcul, `synthese.json` (tous les résultats chiffrés) |
| `figures/` | figures et animation de cette page |

Campagne : 98 calculs, 56 heures de cœur sur un ordinateur portable à 8 cœurs (WSL2).

## Sources des données

- Essais : AIJ, cas C (Nonomura et al., 2003 ; jeu de données Zenodo
  [10.5281/zenodo.15401791](https://doi.org/10.5281/zenodo.15401791), CC BY 4.0) et cas A (Meng et Hibi, 1998 ;
  [10.5281/zenodo.15050147](https://doi.org/10.5281/zenodo.15050147), CC BY 4.0).
- Climat : Météo-France, données horaires de la station 59343001 Lille-Lesquin,
  [data.gouv.fr](https://www.data.gouv.fr), Licence Ouverte 2.0.

Détail des fichiers et des licences : [`donnees/SOURCES.md`](donnees/SOURCES.md).
