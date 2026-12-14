# Hydrolienne à aile oscillante : rendement et bilan d'incertitude numérique

Étude CFD sous **OpenFOAM 13** (module `incompressibleFluid`, 2D laminaire) et **Python** du rendement d'une
hydrolienne à aile oscillante, sur le cas de référence de Kinsey & Dumas (2008). Le profil, un NACA 0015, est en
pilonnement (H₀ = c) et en tangage (θ₀ = 76,33°) autour d'un axe situé au tiers de la corde, à la fréquence réduite
f* = 0,14 et à Re = 1100.

**cinématique imposée → maillage O-grid entier en mouvement de corps rigide → 32 calculs → quatre erreurs
numériques mesurées puis corrigées → bilan d'incertitude → comparaison à la référence → physique et balayages**

Rapport complet (article de 12 pages) : [rapport_hydrolienne_aile_oscillante.pdf](rapport_hydrolienne_aile_oscillante.pdf),
sources LaTeX dans [`rapport_latex/`](rapport_latex).

## Résultats en bref

| Grandeur | Résultat |
| --- | --- |
| Rendement au point de référence | **η = 33,6 % ± 1,4 pt** (C̄P = 0,862 ± 0,035) |
| Comparaison à Kinsey & Dumas (2008) | ≈ 34 % publié : écart de −0,4 pt, à l'intérieur de la barre d'incertitude |
| Calcul brut le plus fin | η = 34,42 % (93 150 mailles, 3000 pas par cycle, cycles 7–8) |
| Incertitude dominante | taille du domaine (1,27 pt) : le blocage ne décroît qu'en 1/R et surestime encore la puissance de 2,9 % à R = 40c |
| Piège de vérification | à une boucle PIMPLE, l'erreur en temps suit le pas de temps et non le nombre de Courant : raffinée à Courant constant, la série de maillages affiche un faux ordre de 4,5 |
| Optimum et régimes | rendement maximal vers θ₀ ≈ 80° et f* ≈ 0,14 ; passage de la propulsion à l'extraction à χ = 1 |

> Le cas est 2D, laminaire, à Re = 1100 : c'est un banc d'essai code-à-code, pas une hydrolienne réelle
> (Re ~ 10⁵–10⁶, écoulement turbulent et 3D). La valeur de 34 % est relevée de seconde main, dans les mémoires
> d'Iverson (2018) et de Mann (2022), qui citent l'article.

## Le cas

Le profil combine un pilonnement et un tangage déphasés de 90° :

$$h(t) = H_0 \sin(\omega t + \pi/2), \qquad \theta(t) = \theta_0 \sin(\omega t), \qquad \chi = \frac{\theta_0}{\arctan(2\pi f^* H_0/c)} = 1{,}85$$

Le paramètre de « feathering » χ compare l'amplitude de tangage à l'angle induit par le pilonnement. Pour χ > 1,
l'incidence effective α = arctan(−ḣ/U∞) − θ prend le signe opposé à celui de l'angle induit : la portance agit dans
le sens du pilonnement et le profil extrait de l'énergie. Au point de référence, α culmine à 35°.

![Cinématique de référence](figures/cinematique.png)

La puissance reçue du fluide combine pilonnement et tangage ; le rendement la rapporte à la puissance du courant
qui traverse la fenêtre balayée par le profil (excursion totale d = 2,562 c) :

$$P = F_y\,\dot h + M\,\dot\theta, \qquad \eta = \overline{C}_P\,\frac{c}{d}$$

## Modèle numérique

| | |
| --- | --- |
| Solveur | OpenFOAM 13 (Foundation), `foamRun`, module `incompressibleFluid`, laminaire |
| Couplage | PIMPLE en mode PISO : 1 boucle externe (3 pour les calculs de contrôle), 2 corrections de pression |
| Schémas | `backward` en temps, `Gauss LUST grad(U)` en convection |
| Mouvement | maillage entier en corps rigide (`solidBody`, `sixDoFMotion`) : ni déformation ni interpolation |
| Maillage | O-grid généré en Python et écrit directement en `polyMesh` ; 3 niveaux emboîtés (rapport 1,5) de 18 400, 41 400 et 93 150 mailles |
| Domaine | circulaire, R = 40c ; `movingWallVelocity` sur le profil, `freestreamVelocity` / `freestreamPressure` à l'extérieur |

![Les trois niveaux de maillage](figures/maillages_famille.png)

## Vérification : quatre erreurs mesurées puis corrigées

| Source | Méthode | Correction δ (pt) | Incertitude U (pt) |
| --- | --- | --- | --- |
| Maillage | 3 niveaux ramenés à Δt → 0, GCI (F_s = 3) | 0 | 0,49 |
| Pas de temps | contrôle à 3 boucles PIMPLE sur le maillage fin | +0,22 | 0,09 |
| Cycles | dérive des cycles 7–8, modèle de queue | 0 | 0,09 |
| Domaine | R = 20, 40 et 80c, extrapolation en 1/R | −1,01 | 1,27 |
| **Total** | | **−0,79** | **1,36** |

**Cycles.** Le régime périodique ne s'établit que lentement : la limite n'est atteinte à 0,1 % près qu'au cycle 10.
L'extrapolation d'Aitken se trompait jusqu'à 0,36 % ; un modèle de queue L = W + τD, calibré sur trois calculs
longs, la remplace.

![Convergence en cycles](figures/convergence_cycles.png)

**Pas de temps et maillage.** À une boucle PIMPLE, une série de trois pas de temps semble d'ordre 1 (p = 0,93),
alors qu'elle est pré-asymptotique. Des calculs de contrôle à trois boucles, presque insensibles à Δt, donnent la
référence à moindre coût. Raffinée à Courant constant, la série de maillages mêle erreur en temps et erreur
spatiale, et affiche un ordre apparent de 4,5. Ramenée à Δt → 0, elle converge de façon oscillante : GCI de
1,40 % avec F_s = 3, sans extrapolation.

![Convergence en maillage et en pas de temps](figures/convergence_espace_temps.png)

**Domaine.** Le profil, qui traîne fortement (C̄x ≈ 2), se comporte de loin comme une source : l'effet de blocage
ne décroît qu'en 1/R. Extrapolée à R → ∞, la puissance est inférieure de 2,9 % à celle obtenue à R = 40c.

![Influence de la frontière extérieure](figures/domaine.png)

**Bilan.** Les valeurs non corrigées s'étalent de 33,4 % à 34,6 % selon le maillage et le pas de temps : sans le
bilan d'incertitude, n'importe laquelle aurait pu passer pour validée.

![Bilan au point de référence](figures/bilan.png)

## Physique de l'écoulement

Le pilonnement apporte 92 % de la puissance moyenne, le tangage 8 %. Mais c'est le tangage qui règle l'incidence
effective : c'est lui qui transforme une aile qui consomme de l'énergie en une aile qui en produit.

![Un cycle du calcul de référence](figures/historiques_reference.png)

À chaque demi-cycle, un tourbillon de bord d'attaque se forme sur la face tournée vers le mouvement. Il grossit
pendant la seconde moitié de la course, le profil encore très incliné en récupère la dépression, puis il est lâché
au bord de fuite au retournement.

![Vorticité au point de référence](figures/vorticite_reference.gif)

## Balayages et régime propulsif

Balayages en amplitude de tangage et en fréquence sur le maillage grossier (17 calculs) : la puissance moyenne
change de signe à χ = 1, et le rendement culmine vers θ₀ ≈ 80° (35,3 % sur le maillage grossier) et f* ≈ 0,14,
sur un plateau qui va de 0,12 à 0,18.

![Balayages en amplitude et en fréquence](figures/balayages.png)

À χ < 1, le même mouvement fait du profil un propulseur, comme un foil que l'on « pompe ». En pilonnement seul
(θ₀ = 0°), le profil décroche à chaque course : rendement propulsif de 2 %. Avec 30° de tangage (χ = 0,73),
l'écoulement reste presque attaché : rendement propulsif de 44 %. C'est l'accord entre tangage et pilonnement,
mesuré par χ, qui fait la poussée, et non l'amplitude du mouvement.

| Pilonnement seul (θ₀ = 0°) | Avec 30° de tangage (χ = 0,73) |
| --- | --- |
| ![Pilonnement seul](figures/vorticite_pilonnement.gif) | ![Régime propulsif](figures/vorticite_propulsion.gif) |

## Limites

| Limite | Piste |
| --- | --- |
| 2D, laminaire, Re = 1100 | calcul turbulent à Re ~ 10⁵–10⁶, puis 3D |
| Une boucle PIMPLE en production | trois boucles d'emblée, ou contrôle systématique |
| Domaine à R = 40c (incertitude dominante) | R ≥ 100c, ou correction de champ lointain |
| Convergence en maillage oscillante | quatrième niveau, ou estimation par moindres carrés |
| Balayages sur le maillage grossier | reprendre les points clés au maillage moyen, à trois boucles |
| Référence de seconde main | comparer C̄P, C̄x et les historiques à ceux de l'article original |

## Reproduire

OpenFOAM 13 (Foundation) et Python 3 (NumPy, SciPy, Matplotlib, foamlib). Les résultats des calculs (5,5 Go) ne
sont pas versionnés : chaque calcul est décrit par son `calculs/<nom>/parametres.json`, à partir du modèle de cas
`modele/`.

```bash
python3 outils/maillage_ogrid.py <cas> --scale 1.5|1|0.6667 [--R 40]
python3 outils/cas.py creer <nom> --scale 1 --nsteps 2000 --ncycles 8 [--depuis <cas> --cycle 3] [--nouter 3]
python3 outils/cas.py lancer <nom> --np 2
python3 outils/cas.py prolonger <nom> --ncycles 16 [--np 4]
python3 outils/ordonnanceur.py plan.json --coeurs 8     # file de calculs sous budget de cœurs
python3 outils/puissance.py calculs/<nom>              # efforts -> puissance, cycle par cycle
python3 outils/banc_cout.py                            # coût par cycle à une et trois boucles
python3 outils/analyse.py                              # vérification, figures, donnees/synthese.json
python3 outils/champs.py calculs/<nom> figures/<préfixe> [--cycle 7]
```

Rapport : figures vectorielles, puis compilation (pdfLaTeX).

```bash
python3 outils/analyse.py --article
python3 outils/champs.py calculs/V1_moyen_n2000 rapport_latex/figures/vorticite_reference --article --cycle 7
python3 outils/champs.py calculs/G_th00_f0.14 rapport_latex/figures/vorticite_pilonnement --article --phases 0.25 --grille 1,1 --sans-barre
python3 outils/champs.py calculs/G_th30_f0.14 rapport_latex/figures/vorticite_propulsion --article --phases 0.25 --grille 1,1
cd rapport_latex && latexmk -pdf rapport.tex
```

## Fichiers

| Dossier ou fichier | Contenu |
| --- | --- |
| `rapport_hydrolienne_aile_oscillante.pdf` | rapport complet (article, 12 pages) |
| `rapport_latex/` | sources LaTeX du rapport et ses figures vectorielles |
| `outils/` | scripts : maillage O-grid, création et lancement des cas, ordonnanceur, puissance, GCI, analyse, champs de vorticité, banc de coût |
| `modele/` | modèle de cas OpenFOAM (`0/`, `constant/`, `system/`) |
| `calculs/` | paramètres des 32 calculs (`parametres.json`) |
| `donnees/` | `synthese.json` (tous les résultats chiffrés) et `banc_cout.json` |
| `figures/` | figures et animations de cette page |

Campagne : 32 calculs, 44 h de CPU sur un ordinateur portable à 8 cœurs (WSL2).
