#!/bin/bash
# Lance l'ordonnanceur détaché de la session s'il ne tourne pas déjà ; les calculs continuent sans surveillance.
cd "$(dirname "$0")/.." || exit 1
if pgrep -f "outils/ordonnanceur.py calculs/plan.json" > /dev/null; then echo "ordonnanceur déjà actif"; exit 0; fi
nohup setsid python3 outils/ordonnanceur.py calculs/plan.json >> calculs/ordonnanceur.log 2>&1 < /dev/null &
echo "ordonnanceur lancé"
