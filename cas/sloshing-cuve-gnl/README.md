# Ballottement dans une cuve de GNL : de la houle à la statistique des impacts

Étude CFD sous **OpenFOAM 13** (solveur VOF `incompressibleVoF`) et **Python** qui reproduit, sur un cas simplifié, la chaîne complète d'une étude de ballottement (*sloshing*) dans une cuve de méthanier :

**houle JONSWAP → roulis du navire → mouvement de cuve → ballottement (VOF) → pressions aux parois → détection d'impacts → statistique des extrêmes**

## Résultats en bref

| Étape | Résultat |
| --- | --- |
| Validation | Pic de résonance du balayage en fréquence sur la période propre théorique : **8,84 s** |
| Non-linéarités | Crêtes asymétriques (+18 m / −6 m), 2e harmonique, saturation et battements à la résonance |
| Mer irrégulière (30 min, Hs = 6 m, Tp = 9 s) | **86 impacts** au coin du plafond, maximum observé **7,4 bar** |
| Extrapolation 3 h (Weibull + bootstrap) | Maximum le plus probable **9,0 bar**, intervalle à 90 % **7,0 – 11,5 bar** |

> Le maillage (0,5 m) ne résout pas les pics d'impact : les pressions sont **indicatives**. L'objet de l'étude est la **méthode**, pas une valeur de dimensionnement.

## Le cas

![Schéma du cas](figures/schema_cas.png)

![État initial et maillage](figures/etat_initial_maillage.png)

## 1. Validation : fréquence propre de la cuve

Cuve 2D rectangulaire de 40 m × 30 m remplie à 33 % (10 m d'eau). Fréquence propre du premier mode (théorie linéaire) :

$$\omega_n^2 = g\,k_n \tanh(k_n h), \qquad k_n = \frac{n\pi}{L} \quad\Rightarrow\quad T_1 = 8{,}84\ \text{s}$$

Une cuve excitée à une période imposée oscille à cette période : un seul calcul ne valide donc rien. On fait un **balayage en fréquence** (9 calculs de 100 s, de 6 à 12 s, amplitude 0,1 m) : le pic de réponse tombe sur 8,84 s.

![Courbe de réponse](figures/courbe_reponse.png)

À la résonance, sur 220 s, la théorie linéaire atteint ses limites : la vague monte jusqu'au plafond (18,8 m), les crêtes dépassent largement les creux, une deuxième harmonique apparaît (4,4 s), puis l'amplitude sature et bat.

![Excitation à la résonance](figures/analyse_hauteur.png)

Premier mode de ballottement : la surface bascule d'une paroi à l'autre autour d'un nœud au centre de la cuve.

![Séquence de ballottement](figures/sequence_resonance.png)

## 2. Excitation irrégulière

Cas volontairement défavorable : houle (Tp = 9 s), roulis du navire (période propre 9 s, navire « raide ») et ballottement de la cuve (8,84 s) sont accordés.

- Spectre JONSWAP (Hs = 6 m, Tp = 9 s, γ = 3,3), 2 000 composantes à phases aléatoires (graine fixée, pas de répétition sur la durée simulée).
- RAO de roulis à 1 ddl (amortissement 5 %), **illustratif** : amplitude calibrée sur un roulis réaliste (4° d'écart-type, 11,5° max).
- Roulis appliqué autour d'un centre de rotation situé 20 m sous le centre de la cuve (`sixDoFMotion`) : inclinaison **et** déplacement latéral.

![Excitation irrégulière](figures/excitation_irreguliere.png)

## 3. Traitement du signal de pression

Cinq sondes (`probes`, enregistrement à chaque pas de temps, `fixedLocations false` pour suivre les parois). Traitement en 5 étapes (`scripts/traitement_pression.py`) :

1. **Contrôle** : instants en double retirés, pas de temps variable (0,1 ms à 200 ms) → PSD sur signal rééchantillonné, pics détectés sur le signal **brut**.
2. **Indicateurs** : moyenne, écart-type, RMS. Contrôle de cohérence : la sonde du fond mesure 0,94 bar ≈ ρgh.
3. **PSD de Welch** : segments de 200 s, pic à 9,1 s et harmoniques.
4. **Détection d'impacts** : seuil 0,5 bar, proéminence 0,2 bar, séparation 3 s (127 → 86 impacts : double comptage évité). Sensibilité au seuil documentée (100 impacts à 0,3 bar, 34 à 2 bar).
5. **Statistique** : Weibull sur les excès, extrapolation à 3 h, incertitude par bootstrap.

![Traitement du signal de pression](figures/traitement_pression.png)

**L'impact le plus fort** (t ≈ 439 s) : la vague remonte la paroi et frappe le coin du plafond, en piégeant des poches d'air. Vue depuis +x (l'axe y pointe vers la gauche) : le coin de la sonde 3 apparaît en haut à droite. Les champs ne sont écrits que toutes les 10 s : le pic de 7,4 bar, qui dure moins d'une seconde, n'est visible que sur la sonde.

![Impact le plus fort](figures/impact_439s.png)

**Lien avec le roulis** : 67 % des impacts (74 % des impacts de plus de 2 bar) surviennent quand l'enveloppe du roulis dépasse sa médiane. Les impacts arrivent pendant les paquets de grands roulis : c'est le lien concret entre tenue à la mer et ballottement.

![Roulis et pression](figures/roulis_pression.png)

**Lecture critique** : les impacts les plus forts sont au-dessus de la loi ajustée. L'ajustement, dominé par les impacts faibles, sous-estime la queue : l'extrapolation est probablement **non conservative**. Piste : ajuster uniquement la queue (loi de Pareto généralisée) et multiplier les réalisations.

## Limites

| Limite | Piste |
| --- | --- |
| Maillage de 0,5 m, pics non résolus | Raffinement local près des parois et du plafond |
| Phases incompressibles (pas de coussin de gaz) | Solveur compressible |
| Cuve 2D rectangulaire | Chanfreins, puis 3D |
| Roulis seul, RAO illustratif | RAO 6 ddl issus d'un calcul de radiation-diffraction |
| Eau et air | Propriétés du GNL et de sa vapeur |
| Une réalisation de 30 min | Plusieurs graines, durée de 3 h |

## Contenu du dossier

```
cas/sloshingRect/     Cas de validation (cuve rectangulaire, translation sinusoïdale)
cas/sloshingIrreg/    Cas en mer irrégulière (roulis tabulé, sondes de pression)
scripts/
  balayage.sh             Lance les 9 calculs du balayage en parallèle
  analyse_balayage.py     Courbe de réponse du balayage
  analyse_hauteur.py      Hauteur de surface libre, période, spectre
  houle_jonswap.py        JONSWAP → houle → roulis (exercice de compréhension)
  generer_mouvement.py    Écrit constant/mouvement (table de roulis pour sixDoFMotion)
  traitement_pression.py  Contrôle, indicateurs, PSD, impacts, statistique
  roulis_pression.py      Roulis et pression sur le même graphique, lien impacts / paquets
figures/              Figures du rapport (courbes Python, captures ParaView)
rapport_ballottement_cuve_GNL.pdf   Rapport complet
```

## Reproduire

Prérequis : OpenFOAM 13 (Foundation), Python 3 avec NumPy, SciPy et Matplotlib.

**Validation** (depuis un dossier de travail contenant `sloshingRect`) :

```bash
cd sloshingRect && blockMesh && setFields && cd ..
bash balayage.sh
python3 analyse_balayage.py
```

**Mer irrégulière** :

```bash
cd sloshingIrreg
blockMesh && setFields
python3 ../../scripts/generer_mouvement.py     # écrit constant/mouvement
foamRun > log.foamRun 2>&1
python3 ../../scripts/traitement_pression.py postProcessing/probes/0/p
```

La graine du tirage aléatoire est fixée : le script redonne exactement la même mer à chaque exécution.
