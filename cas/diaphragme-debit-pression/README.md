# Courbe débit-pression d'un diaphragme : du régime rampant à Re = 10⁶

Étude CFD sous **OpenFOAM 13** (modules `incompressibleFluid` et `fluid`, axisymétrique) et **Python** de la courbe
débit-pression d'un diaphragme à arête vive, de Re_D = 1 à 10⁶. Le calcul est validé contre les 30 essais à l'eau du
NIST (six plaques, β = 0,217 à 0,742) et contre la norme ISO 5167-2. Il est ensuite prolongé là où la norme ne dit
plus rien : bas nombre de Reynolds, arête usée, alésage long, gaz.

**régime rampant → jet laminaire → régime turbulent → validation (NIST, ISO 5167-2, essai à l'huile) → perte de
charge → arête usée, alésage, modèles de turbulence → air → abaque pour un fluide visqueux**

Rapport complet (article de 11 pages) : [rapport_diaphragme_debit_pression.pdf](rapport_diaphragme_debit_pression.pdf),
sources LaTeX dans [`rapport_latex/`](rapport_latex).

![Le coefficient de décharge de Re = 1 à 10⁶, avec le champ de vitesse de chaque calcul](figures/regimes.gif)

## Résultats en bref

| Grandeur | Résultat |
| --- | --- |
| Coefficient de décharge, 30 essais du NIST (Re_D = 8 200 à 920 000) | écart quadratique moyen 0,24 %, au plus −0,48 % : les 30 points tombent dans l'incertitude de la norme ; débit trop bas de 0,18 % en moyenne |
| Plaque β = 0,495 contre l'ISO 5167-2, Re_D = 5 000 à 10⁶ | −0,16 à +0,18 %, pour une incertitude annoncée de 0,5 % ; incertitude numérique ±0,18 % |
| Sous le domaine de la norme | C monte jusqu'à 0,707 vers Re_D = 200 (+17 %), puis tombe comme √Re_D ; prolongée, la formule de la norme surestime C de 5 % à Re_D = 500 et de 26 % à 200 |
| Laminaire, orifice essayé à l'huile | +0,5 à +1,2 % des mesures, pour une tolérance des essais de 2 % |
| Perte de charge permanente | formule de la norme suivie à 1,1 % près jusqu'à β = 0,649 ; +2,5 à +3,2 % à β = 0,742 |
| Arête émoussée | +0,5 % sur C pour un rayon de 0,001 d, +4,5 à +5,9 % pour 0,01 d : la règle de l'ISO/TR 12767 est retrouvée sur trois plaques |
| Longueur de l'alésage | moins de 0,25 % dans le domaine de la norme ; +0,90 % pour un alésage de 0,1 D, contre +0,80 % mesurés |
| Modèles de turbulence | au point de référence, six des onze autres modèles convergent : quatre restent à 0,3 % des essais ; le k-ε standard et le k-ω 1998 surestiment C de 4,4 et 3,6 %, faute de borner la turbulence produite en amont de l'arête |
| Air | facteur de détente à 0,35 % de la norme jusqu'à Δp/p₁ = 0,25, pour une incertitude de 0,63 % |

> Le calcul est axisymétrique, avec un écoulement amont établi : il ne dit rien d'un coude ou d'une vanne placés en
> amont. De Re_D ≈ 2 000 à 5 000, où l'écoulement transite, les branches laminaire et turbulente s'écartent de
> 5 % : c'est l'incertitude sur C dans cette plage.

## Le cas

Le NIST a essayé six diaphragmes à l'eau, dans une conduite de 102,67 mm (série PE-5 de la note technique 1264). Les
plaques ont l'épaisseur de 3,175 mm, avec une arête amont vive. Le calcul relève la pression aux trois montages de la
norme : prises à D et D/2, à la bride (25,4 mm) et d'angle. Les essais, eux, n'ont que les prises à la bride.

![Le diaphragme de référence, β = 0,495 : vitesse, lignes de courant, prises et maillage à l'arête](figures/configuration.png)

## Modèle numérique

| | |
| --- | --- |
| Solveur | OpenFOAM 13 (Foundation), `foamRun` ; `incompressibleFluid` en SIMPLEC, ou en PIMPLE pour les jets laminaires ; `fluid` pour l'air, en pas de temps local |
| Géométrie | axisymétrique, secteur de 5° ; entrée à 4 D en amont, sortie de 25 à 250 D en aval |
| Turbulence | laminaire de Re_D = 1 à 2 000 ; k-ω SST résolu jusqu'à la paroi (y⁺ ≈ 0,5) de 3 000 à 10⁶ ; onze autres modèles comparés au point de référence |
| Maillage | blocs structurés écrits par un générateur Python ; cinq niveaux emboîtés, de 14 656 à 234 496 mailles pour la plaque de référence à Re_D = 10⁵ ; maille de 2·10⁻⁴ D à l'arête |
| Entrée | profil établi, calculé à part en conduite périodique avec le même modèle |
| Grandeurs | coefficient de décharge aux trois montages de prises ; perte permanente de D en amont à 6 D en aval, frottement de la conduite compris |

Les calculs sont faits en variables réduites (D = V = ρ = 1, ν = 1/Re_D) : un même calcul vaut pour tout fluide et
tout diamètre au même Re_D et au même β.

## Vérification

- **Convergence en maillage.** Au point de référence, l'incertitude vaut ±0,18 % sur C et ±0,28 % sur la perte de
  charge (méthode d'Eça et Hoekstra, cinq maillages). Six autres points repris sur le maillage le plus fin changent de
  0,14 % au plus.
- **Maille d'arête.** C'est le réglage qui pèse le plus : une maille d'arête cinq fois plus petite ne change C que de
  +0,07 %.
- **Régime rampant.** À Re_D = 1, C est à 4 % de la solution analytique du trou dans une paroi mince.
- **Jets laminaires.** De Re_D = 300 à 2 000, le calcul stationnaire oscille sans converger. Repris en instationnaire, le
  même écoulement devient stationnaire : l'oscillation venait de la méthode itérative.

![Sensibilité au maillage du coefficient de décharge](figures/maillage.png)

## Validation

![Courbe débit-pression et écart à la norme, plaque de référence](figures/courbe_debit_pression.png)

![Coefficient de décharge selon le nombre de Reynolds, six plaques](figures/coefficient_reynolds.png)

Sous Re_D ≈ 5, la viscosité domine et C varie comme √Re_D. Un jet laminaire long et peu contracté se forme ensuite, et
C culmine vers Re_D = 200, 17 % au-dessus de sa valeur turbulente. Le calcul laminaire est validé sur un orifice
cylindrique essayé à l'huile (Golijanek-Jędrzejczyk et Mrowiec, 2023), à +0,5 à +1,2 % des mesures.

![Validation du calcul laminaire sur l'essai à l'huile](figures/validation_laminaire.png)

## Sensibilités

![Effet du rayon de l'arête amont](figures/arete_usee.png)

![Effet de la longueur de l'alésage droit](figures/epaisseur.png)

![Écart aux essais et à la norme selon le modèle de turbulence, au point de référence](figures/modeles.png)

Au point de référence, onze autres modèles de turbulence ont été essayés. Six convergent. Spalart-Allmaras, k-ε RNG et
réalisable, et SST à lois de paroi restent à 0,3 % des essais, comme le SST de l'étude. Le k-ε standard et le k-ω de
1998 surestiment C de 4,4 et 3,6 % : là où le courant accélère vers l'arête, leur viscosité turbulente vaut 1 700 et
1 300 fois la viscosité moléculaire, contre 9 avec le SST. Le k-ω 2006 oscille, le k-ε de Launder-Sharma et le v²-f
divergent ; pour les deux modèles aux tensions de Reynolds (SSG, LRR), le calcul de conduite périodique qui donne le
profil d'entrée ne converge pas lui-même.

## De l'eau à l'air

![Facteur de détente calculé et formule de la norme](figures/detente.png)

Le facteur de détente est le rapport de deux calculs faits sur le même maillage (f = 1/2), l'un dans l'air, l'autre en
incompressible. Contrôlé sur le maillage deux fois plus fin à Δp/p₁ = 0,2, il ne change que de 0,02 % ; ce calcul-là
oscille de ±1,5 % sur Δp et l'on en prend la moyenne. Pour β = 0,742, la marche en pas de temps local n'a convergé avec aucun des trois réglages essayés : ce point est
écarté.

## Utilisation

![Courbes débit-pression des six plaques et abaque](figures/abaque.png)

Le nombre Re_Δ = Re_D/C ne dépend que de la pression lue : on lit C sur l'abaque sans itération. Le script
`outils/debit.py` enchaîne le calcul. Exemple du rapport : un fioul lourd à 50 °C traverse la plaque de référence. Le débit
réel dépasse de 17 % celui qu'on annonce avec le coefficient de l'eau ; la formule de la norme, prolongée, donne au
contraire 20 % de trop.

## Limites

| Limite | Piste |
| --- | --- |
| Écoulement amont établi et axisymétrique : rien sur un coude, une vanne ou une plaque décentrée | calcul 3D avec la tuyauterie amont |
| Jet laminaire axisymétrique, sans perturbation non axisymétrique ni transition | calcul 3D instationnaire, ou essai, de Re_D = 2 000 à 5 000 |
| Modèle SST près de la transition : +1,4 % sur la norme à Re_D = 10⁴ pour β = 0,742 | simulation des grandes échelles |
| Arête parfaitement vive ; longueur de l'alésage des plaques du NIST inconnue | rayon et cote mesurés sur les plaques |
| Air : maillage f = 1/2 (contrôlé à f = 1 en un point : 0,02 %), gaz parfait, paroi adiabatique ; β = 0,742 non convergé | maillage plus fin sur toute la série, autre algorithme |
| Cavitation, rugosité, encrassement non traités | calcul diphasique, essai |

## Reproduire

OpenFOAM 13 (Foundation) et Python 3 (NumPy, SciPy, Matplotlib, Pillow). Les résultats des calculs (5 Go) ne sont pas
versionnés : chaque calcul est décrit par son `calculs/<nom>/parametres.json`, et `outils/cas.py` écrit tout le cas
OpenFOAM (maillage, champs initiaux, dictionnaires).

```bash
python3 outils/plan.py                              # liste des calculs : calculs/plan.json (et abandons.json)
python3 outils/ordonnanceur.py calculs/plan.json    # file de calculs sous budget de cœurs
python3 outils/analyse.py                           # resultats/synthese.json et resultats/coefficients.csv
python3 outils/figures.py                           # figures du rapport
python3 outils/animation.py                         # animation de cette page
python3 outils/nombres.py                           # chiffres du rapport, lus dans la synthèse
cd rapport_latex && latexmk -pdf rapport.tex
```

Un calcul isolé, puis le débit d'un fluide quelconque :

```bash
python3 outils/cas.py creer essai '{"beta": 0.49468, "Re": 1e5, "e": 0.02, "Lam": 4.0, "Lav": 25.0, "modele": "kOmegaSST", "f": 0.5}'
python3 outils/cas.py lancer essai
python3 outils/debit.py --beta 0.4947 --D 0.10267 --dp 8000 --rho 970 --nu 380e-6   # exemple du rapport : 21,6 m³/h
```

## Fichiers

| Dossier ou fichier | Contenu |
| --- | --- |
| `rapport_diaphragme_debit_pression.pdf` | rapport complet (article, 11 pages) |
| `rapport_latex/` | sources LaTeX du rapport ; `nombres.tex`, écrit par `outils/nombres.py`, et figures vectorielles |
| `outils/` | scripts : maillage, création et lancement des cas, file de calculs, dépouillement, incertitude de maillage, formules de la norme, figures, abaque |
| `calculs/` | liste des calculs (`plan.json`) et paramètres de chacun (`parametres.json`) |
| `donnees/` | essais du NIST et de l'orifice à l'huile, points relevés dans l'ISO/TR 12767, sources (`SOURCES.md`) |
| `resultats/` | `synthese.json` (tous les résultats chiffrés) et `coefficients.csv` (coefficient de décharge de chaque calcul) |
| `figures/` | figures et animation de cette page |

Campagne : 237 calculs, 65 heures de cœur sur un ordinateur portable à 8 cœurs (WSL2).

## Sources des données

- Essais à l'eau : Whetstone, Cleveland, Baumgarten, Woo et Croarkin (1989), *NIST Technical Note 1264*,
  [nvlpubs.nist.gov](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1264.pdf), publication du
  gouvernement fédéral des États-Unis.
- Essais à l'huile : Golijanek-Jędrzejczyk et Mrowiec (2023), *Scientific Reports* 13, 15411,
  [10.1038/s41598-023-42451-0](https://doi.org/10.1038/s41598-023-42451-0), CC BY 4.0.
- Longueur de l'alésage : points relevés sur la figure 2 de l'ISO/TR 12767:1998.

Détail des fichiers et des licences : [`donnees/SOURCES.md`](donnees/SOURCES.md).
