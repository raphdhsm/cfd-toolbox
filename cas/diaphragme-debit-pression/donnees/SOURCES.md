# Données de référence

| Fichier | Contenu | Source | Conditions de reprise |
| --- | --- | --- | --- |
| `nist_tn1264_PE5.csv` | 64 essais à l'eau de six diaphragmes à prises à la bride (conduite PE-5, D = 102,67 mm) : débit pesé, pression différentielle, coefficient de décharge, nombre de Reynolds | Whetstone, Cleveland, Baumgarten, Woo et Croarkin (1989), *NIST Technical Note 1264*, tableaux 42A à 42G, <https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1264.pdf> | Publication du gouvernement fédéral des États-Unis |
| `orifice_laminaire_2023.csv` | 36 essais à l'huile d'un orifice cylindrique (bêta = 0,5, longueur égale au diamètre, prises d'angle), Re de 120 à 920 | Golijanek-Jędrzejczyk et Mrowiec (2023), *Scientific Reports* 13, 15411, tableau 1, <https://doi.org/10.1038/s41598-023-42451-0> | Article en accès libre, licence CC BY 4.0 |
| `isotr12767_epaisseur.csv` | 7 points relevés sur une figure : variation de C avec la longueur de l'alésage droit, bêta = 0,5, conduite de 150 mm | ISO/TR 12767:1998, figure 2 (essais de Husain et Teyssandier), d'après l'extrait public du rapport technique | Valeurs relevées à la main (faits chiffrés) ; la figure n'est pas reproduite |

## Contrôle de la transcription

- NIST : le coefficient de décharge recalculé à partir du débit, de la pression et de la température redonne la valeur
  publiée à 0,05 % près, et le nombre de Reynolds à 0,01 % près (`python3 outils/reference.py`). Un essai par triplet est
  retenu, celui du milieu.
- Essai à l'huile : le coefficient recalculé redonne la valeur publiée à 0,06 % près en moyenne, 0,55 % au plus.
  Le nombre de Reynolds recalculé avec la viscosité moyenne de chaque série s'écarte jusqu'à 10 % de la valeur publiée
  pour l'huile la plus froide : la température y a dérivé. Les Reynolds publiés sont conservés.

## Règles tirées de la littérature

- Arête émoussée (ISO/TR 12767:1998, § 5.1, d'après Hobbs et Humphreys) : C augmente de 0,5 % pour r/d = 0,001 et d'environ
  5 % pour r/d = 0,01, à peu près linéairement, surtout valable pour Re_d > 300 000 et bêta < 0,7 ; l'arête est vive si r <= 0,0004 d.

## Formules

L'équation de Reader-Harris/Gallagher, le facteur de détente et la perte de charge de l'ISO 5167-2 sont codés dans
`outils/reference.py`. La norme n'est pas reproduite ici.
