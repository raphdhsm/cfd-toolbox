# Aspirateur de turbine Francis : récupération d'énergie, torche de charge partielle et jet axial

Étude CFD sous **OpenFOAM 13** (module `incompressibleFluid`, RANS 2D axisymétrique et SST-SAS 3D instationnaire)
et **Python** de l'aspirateur du modèle réduit FLINDT (EPFL), du rendement optimal à la charge partielle.

**validation sur le diffuseur ERCOFTAC 60 → plage du rendement optimal et état critique → torche de charge
partielle en 3D, comparée aux mesures LDV, PIV et de pression pariétale → jet axial par le moyeu, son effet sur la
torche et son bilan énergétique**

Rapport complet (article de 14 pages) : [rapport_aspirateur_francis.pdf](rapport_aspirateur_francis.pdf), sources LaTeX
dans [`rapport_latex/`](rapport_latex).

![Cœur de basse pression sous la roue, sans jet et avec un jet axial](figures/torche_jet.gif)

*À charge partielle, le cœur de basse pression sous la roue s'enroule en hélice : c'est la torche, qui tourne à
environ un tiers de la vitesse de la roue (à gauche, dans la phase la plus forte de son cycle). Un jet d'eau axial de
8 % du débit la supprime (à droite).*

## Résultats en bref

| Question | Résultat |
| --- | --- |
| Quel modèle pour un diffuseur tourbillonnaire ? | k-ε standard : récupération pariétale de 0,882 pour 0,887 mesurée, GCI de maillage de 0,3 % |
| Pourquoi le k-ω SST à lois de paroi décolle-t-il à tort ? | son limiteur de viscosité s'enclenche dans la maille de paroi, où le gradient de vitesse est surestimé d'un facteur 3,2 ; sans limiteur, l'écoulement reste attaché (0,864 au lieu de 0,694) |
| Que récupère le cône autour de l'optimum (φ = 0,34 à 0,41) ? | 4,0 à 5,6 % de la chute, sans la chute brutale mesurée à φ ≈ 0,372 : celle-ci naît dans le coude |
| Où apparaît la zone morte ? | sous φ ≈ 0,35, près de l'état critique calculé (φc = 0,362 ; publié : 0,365) |
| Que vaut la torche calculée à φ = 0,26 ? | hélice à 0,06 R de la trajectoire mesurée par PIV, fréquence de 0,33 n (essai : 0,30 n) ; pulsations pariétales 2 à 3 fois trop faibles en moyenne, en partie parce que la torche calculée faiblit et se renforce tous les 15 tours |
| Cette torche est-elle robuste ? | pas sur le maillage de 195 000 mailles : un pas de temps plus court, ou une seconde boucle PIMPLE par pas, l'éteint. Avec 389 000 mailles, elle tient et confirme ces chiffres |
| Un jet d'eau dans l'axe supprime-t-il la torche ? | oui à 8 % du débit, sur les deux maillages : pulsations divisées par 6 à 9. À 6 %, elles ne baissent que de moitié en bas du cône ; à 4 %, pas du tout |
| Ce jet améliore-t-il le rendement ? | non : la charge qu'exige la buse dépasse ce que le jet récupère, de 0,4 à 1,7 point de rendement (6 et 8 % du débit) |

> Le coude réel est remplacé par un conduit de révolution de même loi d'aire, et la roue n'est pas calculée : les
> grandeurs propres au coude (chute de récupération, conversion de la torche en pulsation synchrone) ne sont pas
> comparées à l'essai.

## Le cas

L'aspirateur est le diffuseur placé sous la roue d'une turbine Francis. Il reconvertit en pression l'énergie
cinétique que la roue laisse à l'eau, de l'ordre de 10 % de la chute. À charge partielle, l'eau sort de la roue avec
une forte rotation : une zone morte se forme sur l'axe, et un tourbillon hélicoïdal, la torche, s'enroule autour
d'elle. Il impose à la machine des pulsations de pression.

Le modèle réduit FLINDT (rayon de col R = 0,2 m) est l'un des rares aspirateurs dont la géométrie et les mesures
sont publiées. Le calcul commence en sortie de roue.

![Domaine, maillage et sections de mesure](figures/geometrie.png)

| | Autour de l'optimum | Charge partielle |
| --- | --- | --- |
| Coefficient de débit φ | 0,34 à 0,41 | 0,26 (environ 70 % du débit optimal) |
| Vitesse de rotation | 1000 tr/min | 750 tr/min |
| Entrée | section S1, profils à trois tourbillons ajustés sur la LDV | sortie de roue, profils publiés |
| Calculs | 2D axisymétrique | 2D et 3D instationnaire |

## Modèle numérique

| | |
| --- | --- |
| Solveur | OpenFOAM 13 (Foundation), `foamRun`, module `incompressibleFluid` |
| 2D | secteur de 5° (`wedge`), SIMPLE « consistent », k-ε standard ; RNG, réalisable et k-ω SST en contrôle |
| 3D | O-grid de 195 000 mailles (contrôle : 389 000), PIMPLE à une boucle (contrôle : deux), `backward`, LUST, SST-SAS (contrôles : SST, DES), pas de temps de 6° de rotation de roue (contrôle : 3°) |
| Maillage | générateur Python qui écrit directement le `polyMesh` |

## Validation : diffuseur ERCOFTAC 60

Cône de 10° de demi-angle, avec juste assez de rotation pour rester attaché (Clausen, Koh & Wood, 1993).

![Récupération de pression et frottement](figures/validation_cp.png)

Le k-ε standard retrouve la récupération mesurée. Le k-ω SST à lois de paroi, souvent pris par défaut, décolle dès
28 mm. La cause est son limiteur, qui borne la viscosité turbulente à a₁k/(F₂S). Dans la maille de paroi, le solveur
évalue le taux de déformation S à partir de la vitesse nulle de la paroi, et le surestime d'un facteur 3,2 : le
limiteur s'enclenche là où il ne devrait pas. Le test est direct : avec `b1 = 0`, l'écoulement ne décolle plus.

Avec le limiteur d'OpenFOAM 1.4.1, plus faible d'un facteur √2 (une erreur
[corrigée en novembre 2010](https://github.com/OpenCFD/OpenFOAM-1.7.x/commit/b7ffdd037)), le même calcul ne décolle pas
non plus : c'est pourquoi une étude de 2008 menée sur ce cas avec cette version ne signalait rien.

## Autour du rendement optimal

La récupération mesurée sur l'aspirateur complet chute brutalement vers φ = 0,372. Le cône seul ne montre rien de
tel : la chute naît dans le coude. La vitesse sur l'axe s'effondre, elle, sous l'état critique de Benjamin.

| Plage de fonctionnement | Jusqu'où ouvrir le cône ? |
| --- | --- |
| ![Récupération et vitesse sur l'axe](figures/debit.png) | ![Récupération selon l'ouverture du cône](figures/carte.png) |

Au-delà d'une dizaine de degrés, la partie haute de la carte est optimiste : les deux modèles RANS, même à sous-couche
résolue, manquent le décrochage observé dans ces cônes.

## Charge partielle : la torche

En moyenne temporelle, la vitesse axiale du calcul 3D se rapproche des mesures LDV : l'écart quadratique tombe de 7,0 à
5,1 % de √(2gH). La vitesse tangentielle, elle, y perd un peu (3,7 % contre 2,5 %), car la torche calculée tourne trop
près de l'axe sous la roue.

![Vitesses moyennes en S1 et S2](figures/ldv.png)

![Torche vue de côté et de dessus](figures/torche_3d.gif)

![Torche et vitesse axiale moyenne](figures/torche3d.png)

La torche calculée respire : tous les 15 tours de roue environ, l'hélice s'étire vers l'aval, se rompt sous la roue, puis se
reforme. Sa période fluctue ainsi de 30 %, contre 3 % dans l'essai. C'est un défaut du calcul, et l'une des causes des
pulsations trop faibles : au plus fort du cycle, les creux de pression du bas du cône montent aux deux tiers de ceux de
l'essai. Sans le terme SAS, le même k-ω SST amortit la torche : sa viscosité turbulente est dix fois plus forte dans le cône, et l'amplitude de la
torche est divisée par 3.

![Pressions pariétales](figures/pression.png)

### Peut-on se fier à cette torche ?

Sur le maillage de référence, elle ne survit pas à une intégration en temps plus précise. Avec un pas deux fois plus court,
elle ne se reforme pas après un creux : l'hélice se referme sous le moyeu, et le tourbillon file tout droit sur l'axe. Deux
calculs partis d'instants différents finissent ainsi, un DES aussi, et même un calcul au pas d'origine avec deux boucles
PIMPLE par pas. Cet état éteint est stable : repris avec les réglages d'origine, il ne redonne pas de torche.

Sur un maillage deux fois plus fin, la torche tient au pas court pendant les 60 tours calculés, et confirme la référence :
même fréquence (0,33 n), même amplitude au bas du cône (0,26 contre 0,27), même énergie laissée par la roue. La respiration et
le manque d'intensité demeurent : ils ne viennent ni du pas de temps ni, à cette finesse, du maillage.

![Amplitude de la torche au cours du temps](figures/chronologie.png)

![Cœur de basse pression à la fin de chaque calcul](figures/etats_iso.png)

Deux règles en découlent. Contrôler le pas de temps, et pas seulement le maillage : au pas d'origine, un maillage deux fois plus
fin changeait peu la torche. Et prolonger ce contrôle sur une trentaine de tours de roue : arrêté à 20 tours, le calcul au pas court semblait
sain.

## Jet axial par le moyeu

Injecter de l'eau dans l'axe remplit la zone morte autour de laquelle la torche s'enroule. Le calcul axisymétrique
donne le bilan énergétique pour deux buses et huit débits.

![Jet axial : bilan 2D](figures/jet.png)

En 3D, un jet de 4 % du débit laisse la torche intacte, un jet de 6 % l'affaiblit sans l'éteindre, et il en faut 8 % pour la
supprimer. Le calcul axisymétrique place le seuil trop bas, à 4,6 % : il ignore la torche, qui brasse le jet et l'épuise
plus vite. Le petit gain de rendement qu'il annonce à 6 % (+0,4 point) devient une perte en 3D (−0,4 point).

Le jet de 8 % a été recalculé là où la torche est robuste, sur le maillage de 389 000 mailles au pas de 3°. Il l'y supprime aussi,
en deux tours de roue, et elle ne revient pas pendant les 30 tours calculés. L'amplitude est divisée par 6 en haut du cône et par
9 en bas, contre 6 et 7 sur le maillage de référence.

![Cœur de basse pression selon le débit du jet](figures/jet_iso.png)

![Jet axial : effet sur la torche](figures/jet3d.png)

## Un réglage ignoré sans avertissement

Dans OpenFOAM 13, le k-ω SST ne lit pas ses coefficients dans le sous-dictionnaire `kOmegaSSTCoeffs` : un bloc de ce
nom est ignoré, sans message. Il faut les écrire directement dans le bloc `RAS` de `momentumTransport`, ce que fait
`outils/cas.py`. Le contrôle est facile : avec `b1 = 0`, le rapport ν_t ω/k doit valoir 1 partout.

## Limites

| Limite | Piste |
| --- | --- |
| Coude remplacé par un conduit de révolution | géométrie 3D du coude et du diffuseur |
| Roue absente, entrée stationnaire et de révolution | calcul couplé roue-aspirateur |
| Modèles à deux équations en 2D : décrochage des cônes très ouverts manqué | modèle à tensions de Reynolds, ou calcul qui résout les grandes échelles |
| Torche 3D : amplitudes moyennes 2 à 3,5 fois trop faibles, respiration absente de l'essai, extinction sur le maillage de référence si l'intégration en temps est plus précise | géométrie réelle, au moins 400 000 mailles et un pas de 3°, une centaine de tours |
| Jet : débit nécessaire situé seulement entre 6 et 8 %, la borne basse sur le seul maillage de référence | débits intermédiaires sur le maillage fin, buse dimensionnée, coude réel |
| Cavitation non modélisée | modèle diphasique et circuit hydraulique |

## Reproduire

OpenFOAM 13 (Foundation) et Python 3 (NumPy, SciPy, Matplotlib, PyVista). Les résultats des calculs (7 Go) ne sont
pas versionnés : chaque calcul est décrit par son `calculs/<nom>/parametres.json` et recréé par les scripts.

```bash
bash donnees/reference/ercoftac60.sh                # mesures ERCOFTAC (licence CC BY-NC-SA), non versionnées
python3 outils/campagne.py --liste                  # lots de calculs et état
python3 outils/campagne.py validation --coeurs 1    # diffuseur ERCOFTAC
python3 outils/campagne.py diagnosticSST --coeurs 1 # k-ω SST sans limiteur, puis avec l'ancien limiteur
python3 outils/validation.py                        # écarts aux mesures, GCI
python3 outils/validation.py limiteur V_kOmegaSST   # action du limiteur du SST près de la paroi
python3 outils/campagne.py debit --coeurs 1         # plage du rendement optimal
python3 outils/exploitation.py debit
python3 outils/campagne.py torche --coeurs 4        # calculs 3D instationnaires
python3 outils/torche.py T_SAS                      # signaux, spectres, profils moyens
python3 outils/analyse3d.py respiration             # chiffres de la comparaison 3D : mesures, turbulence, jets...
python3 outils/iteration.py D_0.360 P_kEpsilon      # erreur d'itération, sur des copies prolongées
python3 outils/figures.py                           # toutes les figures
python3 outils/animation.py T_SAS                   # coupes animées ; vues 3D : voir l'en-tête du script
cd rapport_latex && latexmk -pdf rapport.tex
```

Les calculs tournent en priorité basse (`nice -n 10`). `bash calculs/arreter.sh` n'arrête que les calculs de cette
étude (`--liste` pour les voir).

## Fichiers

| Dossier ou fichier | Contenu |
| --- | --- |
| `rapport_aspirateur_francis.pdf` | rapport complet (article, 14 pages) |
| `rapport_latex/` | sources LaTeX du rapport et ses figures vectorielles |
| `outils/` | mailleur, conditions d'entrée, création et lancement des calculs, dépouillement, figures, animation |
| `modele/` | gabarits OpenFOAM (stationnaire, instationnaire) |
| `calculs/` | paramètres des 112 calculs (`parametres.json`) |
| `donnees/` | résultats dépouillés (`*.json`) ; `reference/` : mesures et calculs FLINDT publiés, numérisés, avec leur source |
| `figures/` | figures et animation de cette page |

La campagne compte 112 calculs, 98 en 2D et 14 en 3D, soit environ 97 heures de processeur (83 pour la 3D) sur un ordinateur
portable à 8 cœurs. Deux d'entre eux divergent, avec les modèles à tensions de Reynolds SSG et LRR sur le diffuseur de
validation ; ils sont conservés comme tels.

## Principales références

- Clausen, Koh & Wood (1993), *Exp. Therm. Fluid Sci.* 6(1), 39–48 : diffuseur ERCOFTAC 60.
- Susan-Resiga, Ciocan, Anton & Avellan (2006), *J. Fluids Eng.* 128(1) : profils à trois tourbillons, état critique.
- Ciocan, Iliescu, Vu, Nennemann & Avellan (2007), *J. Fluids Eng.* 129(2), 146–158 : torche FLINDT, pressions pariétales.
- Susan-Resiga, Muntean, Stein & Avellan (2008), 24e symposium IAHR : sortie de roue, LDV et PIV à φ = 0,26.
- Foroutan & Yavuzkurt (2014), *J. Appl. Mech.* 81(6), 061010 et 061011 : torche et jet dans l'aspirateur simplifié.
