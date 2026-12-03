#!/bin/bash
# J3 - Balayage en fréquence de la cuve rectangulaire
# A lancer depuis ~/OpenFOAM/raphd-13/run (le cas de base "sloshingRect" doit y être)
# Usage : bash balayage.sh

BASE=sloshingRect
AMPLITUDE=0.1      # amplitude d'excitation [m]
DUREE=100          # durée simulée [s]
PERIODES="6 7 8 8.5 8.84 9.2 10 11 12"

mkdir -p balayage

for T in $PERIODES; do
    CAS=balayage/T_$T
    echo "Préparation de $CAS"
    rm -rf $CAS
    cp -r $BASE $CAS

    # On repart propre : on garde maillage et 0/ (remplissage), on enlève les anciens résultats
    (cd $CAS && foamListTimes -rm > /dev/null 2>&1; rm -rf postProcessing log.*)

    # Pulsation omega = 2*pi/T
    OMEGA=$(python3 -c "import math; print(2*math.pi/$T)")

    foamDictionary $CAS/constant/dynamicMeshDict -entry mover/omega -set $OMEGA > /dev/null
    foamDictionary $CAS/constant/dynamicMeshDict -entry mover/amplitude -set "(0 $AMPLITUDE 0)" > /dev/null
    foamDictionary $CAS/system/controlDict -entry endTime -set $DUREE > /dev/null
    foamDictionary $CAS/system/controlDict -entry writeInterval -set 5 > /dev/null

    # Lancement en arrière-plan
    (cd $CAS && foamRun > log.foamRun 2>&1) &
done

echo "9 calculs lancés en parallèle. Attente de la fin..."
wait
echo "Terminé. Vérification :"
for T in $PERIODES; do
    if tail -n 3 balayage/T_$T/log.foamRun | grep -q "^End"; then
        echo "  T = $T s : OK"
    else
        echo "  T = $T s : PROBLÈME, voir balayage/T_$T/log.foamRun"
    fi
done
