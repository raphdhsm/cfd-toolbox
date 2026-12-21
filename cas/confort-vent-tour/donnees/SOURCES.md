# Sources des données

## Essais en soufflerie : `aij/`

Jeux de données de référence de l'Institut d'architecture du Japon (AIJ), distribués sur Zenodo sous licence
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Les fichiers sont ceux du dépôt d'origine, sans
modification.

| Fichiers | Contenu | Origine |
| --- | --- | --- |
| `AF_caseC.csv`, `RS_caseC.csv` | cas C : profil d'approche (z, U, u_rms) ; vitesse scalaire aux 120 points, 3 directions, 3 états de la parcelle centrale (0D, 1D, 2D) | mesures : Y. Nonomura (Fujita Corporation, 1:100, D = 0,20 m) ; édition : Y. Tominaga, H. Kikumoto, T. Okaze ; [10.5281/zenodo.15401791](https://doi.org/10.5281/zenodo.15401791) |
| `AF_caseA.csv`, `RS-caseA.csv` | cas A : profil d'approche ; vitesses et fluctuations en 186 points autour d'une tour isolée 1:1:2 | mesures : T. Ishihara, K. Hibi (Shimizu Corporation, b = 0,08 m) ; édition : Y. Tominaga, H. Kikumoto, T. Okaze ; [10.5281/zenodo.15050147](https://doi.org/10.5281/zenodo.15050147) |

Articles à citer :

- Nonomura, Y., Kobayashi, N., Tominaga, Y., Mochida, A. (2003). The cross comparison of CFD results for flow field
  around building models (part 3). *Japan Association for Wind Engineering*, 95, 83-84 (en japonais).
- Meng, Y., Hibi, K. (1998). Turbulent measurements of the flow field around a high-rise building. *Journal of Wind
  Engineering, JAWE*, 76, 55-64 (en japonais).

## Climat : `meteo/lesquin_2010_2024_brut.csv.gz`

Météo-France, « Données climatologiques de base – horaires », département du Nord, publiées sur
[data.gouv.fr](https://www.data.gouv.fr) sous
[Licence Ouverte 2.0](https://www.etalab.gouv.fr/licence-ouverte-open-licence/). Extrait de la station 59343001
Lille-Lesquin, de 2010 à 2024 : seules les colonnes du vent sont gardées, sans autre modification.

Colonnes, sans ligne d'en-tête, séparées par des points-virgules :

| Colonne | Contenu |
| --- | --- |
| 1. `AAAAMMJJHH` | date et heure |
| 2. `FF` | vitesse du vent à 10 m (m/s) |
| 3. `QFF` | code qualité de FF |
| 4. `DD` | direction d'où vient le vent, par pas de 10° (360 = nord, 0 = calme) |
| 5. `QDD` | code qualité de DD |
| 6. `FXI` | vitesse maximale instantanée de l'heure (m/s) |

## Critères et résultats

- `criteres.json` : les onze critères d'acceptation, écrits avant le premier calcul.
- `synthese.json` : tous les résultats chiffrés, écrits par `outils/analyse.py`.
