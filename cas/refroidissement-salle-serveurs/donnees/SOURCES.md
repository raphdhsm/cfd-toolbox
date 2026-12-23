# Sources des données

## Salle et mesures : `lulea/`

Wibron, E., Ljung, A.-L., Lundström, T.S. (2018). Computational Fluid Dynamics Modeling and Validating Experiments of
Airflow in a Data Center. *Energies*, 11(3), 644. [10.3390/en11030644](https://doi.org/10.3390/en11030644), article en
accès libre sous licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Les tableaux de l'article sont recopiés ; les courbes sont relevées sur ses figures vectorielles
(`outils/releve_article.py`), les cotes de la salle sur sa figure 1 (`outils/releve_geometrie.py`).

| Fichier | Contenu | Origine dans l'article |
| --- | --- | --- |
| `vitesses.csv` | 17 vitesses mesurées et leur incertitude | points de la figure 7 ; incertitude du capteur (§ 3.5) |
| `temperatures.csv` | 15 températures mesurées à l'avant et à l'arrière des baies ; valeurs calculées par les auteurs (CFX, RSM) | figure 6 |
| `profils_publies.csv` | profils de vitesse calculés par les auteurs avec CFX : k-ε, RSM, DES | figure 7 |
| `profils_decales.csv` | profils L1 et L2 rapprochés de 5, 10 et 15 cm du milieu du couloir | figure 8 |
| `maillages_publies.csv` | profil L1 calculé par les auteurs sur trois maillages (RSM) | figure 3a |

Les débits et les puissances (tableaux 1 et 2 de l'article) sont dans `outils/salle.py`.

## Climat : `meteo/`

Températures horaires de l'air sous abri, de 2010 à 2024. Une ligne par heure, sans en-tête : `AAAAMMJJHH;température`
(heure UTC, °C). Seules ces deux colonnes sont gardées, sans autre modification ; les heures sans mesure sont absentes.

| Fichier | Station | Heures | Moyenne |
| --- | --- | --- | --- |
| `paris_montsouris_2010_2024.csv.gz` | Paris-Montsouris (75114001) | 131 495 | 13,1 °C |
| `marignane_2010_2024.csv.gz` | Marignane (13054001) | 131 495 | 16,1 °C |
| `lulea_kallax_2010_2024.csv.gz` | Luleå-Kallax Flygplats (162860) | 131 023 | 3,3 °C |

- Paris et Marignane : Météo-France,
  [« Données climatologiques de base – horaires »](https://www.data.gouv.fr/datasets/donnees-climatologiques-de-base-horaires),
  [Licence Ouverte 2.0](https://www.etalab.gouv.fr/licence-ouverte-open-licence/).
- Luleå : SMHI, [données ouvertes](https://opendata.smhi.se), série corrigée de la température de l'air,
  [CC BY 4.0](https://www.smhi.se/data/om-smhis-data/villkor-for-anvandning).

## Groupe froid

Le rendement du groupe froid est calé sur le tableau I de Rahmani et al. (2018),
[arXiv:1804.00703](https://arxiv.org/abs/1804.00703) ; les neuf valeurs sont recopiées dans `outils/energie.py`.
