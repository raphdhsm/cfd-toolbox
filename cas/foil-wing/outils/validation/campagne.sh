#!/usr/bin/env bash
# campagne.sh -- tous les points de la validation. Interrompue, on la relance : ce qui est fini est garde.
V="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; E="$V/essai.sh"; O="--mini 100"
c() { echo "$V/../../calculs/naca_$1/calcul/a+0.00"; }                     # chaque point part du champ d'un point voisin
"$E" 3.09  4 0 $O
"$E" 0.59  4 0 $O --depart "$(c h3.09_a+4.0)"
"$E" 3.09  1 0 $O --depart "$(c h3.09_a+4.0)"
"$E" 0.59  1 0 $O --depart "$(c h0.59_a+4.0)"
"$E" 3.09 -2 0 $O --depart "$(c h3.09_a+1.0)"
"$E" 0.59 -2 0 $O --depart "$(c h0.59_a+1.0)"
# incidence donnee en inclinant l'eau de 3 degres, sans fond ni murs : la methode employee pour le foil
"$E" 3.09  1 3 $O --eau-libre --suffixe _eau --depart "$(c h3.09_a+1.0)"
# finesse du maillage
MAILLAGE=grossier "$E" 3.09 4 0 $O --depart "$(c h3.09_a+4.0)"
MAILLAGE=fin      "$E" 3.09 4 0 $O --depart "$(c h3.09_a+4.0)"
echo CAMPAGNE TERMINEE
