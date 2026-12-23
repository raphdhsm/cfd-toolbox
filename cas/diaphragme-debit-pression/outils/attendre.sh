#!/bin/bash
# attendre.sh <minutes> <calcul...> : rend la main quand tous les calculs cités sont finis, au premier échec ou au bout du délai.
cd "$(dirname "$0")/.." || exit 1
fin=$(( $(date +%s) + 60*$1 )); shift; e0=$(grep -c ECHEC calculs/ordonnanceur.log)
while [ "$(date +%s)" -lt "$fin" ]; do
  reste=0; for n in "$@"; do [ -f "calculs/$n/resultats.json" ] || reste=$((reste+1)); done
  [ "$reste" = 0 ] && { echo "jalon atteint : $*"; break; }
  [ "$(grep -c ECHEC calculs/ordonnanceur.log)" -gt "$e0" ] && { echo "échec signalé"; break; }
  pgrep -f "outils/ordonnanceur.py calculs/plan.json" > /dev/null || { echo "ordonnanceur arrêté"; break; }
  sleep 20
done
date; tail -5 calculs/ordonnanceur.log; echo "finis : $(ls calculs/*/resultats.json 2>/dev/null | wc -l)"
