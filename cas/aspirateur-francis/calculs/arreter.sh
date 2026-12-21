#!/bin/bash
# Arrête les calculs de cette étude, et eux seuls (reconnus à leur dossier de travail). --liste : montre sans arrêter.
D=$(cd "$(dirname "$0")/.." && pwd)
for p in $(pgrep -f "calculs/_suite.*\.sh|outils/campagne.py") $(pgrep -x "mpirun|foamRun"); do
    d=$(readlink /proc/$p/cwd) || continue
    case $d in "$D"|"$D"/*) echo "$p $(ps -o args= -p $p | cut -c1-60) [${d#$D}]"; [ "$1" = "--liste" ] || kill $p ;; esac
done
