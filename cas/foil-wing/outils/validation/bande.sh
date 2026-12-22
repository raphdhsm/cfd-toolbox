#!/usr/bin/env bash
# bande.sh -- ce que changent le schema de convection et l'epaisseur du bord de fuite, sur une tranche du mat (ecoulement 2D).
#
#   outils/validation/bande.sh
#
# Deux bords de fuite (1,2 et 0,3 mm), trois schemas, sur le maillage de production ; puis la reference : le meme profil,
# bord de fuite pointu, sur le maillage structure en C du cas naca0012 de ce depot. Bilan : donnees/bande.json.
set -euo pipefail
V="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; O="$(dirname "$V")"; E="$(dirname "$O")"      # validation/, outils/, etude
[ -f "$O/outils.conf" ] && . "$O/outils.conf"
set +eu; . "${OPENFOAM:-/opt/openfoam13/etc/bashrc}" > /dev/null 2>&1; set -eu
REF="${REF:-$E/../naca0012}"
export FOIL_RACINE="$O" FOIL_MAILLAGE=moyen FOIL_MAILLAGE_SET="aile=6;bord_fuite=2.6"            # les tailles du mat
for BF in 1.2 0.3; do
    T="$E/calculs/bande_$BF"; export FOIL_TRAVAIL="$T"; mkdir -p "$T/cao" "$T/maillage"
    if [ ! -f "$T/maillage/log.checkMesh" ]; then
        ${SALOME:-salome} shell -- python3 "$V/bande.py" "$T" $BF < /dev/null > "$T/cao/log.salome" 2>&1
        ${SALOME:-salome} shell -- python3 "$O/maillage/mailler.py" < /dev/null > "$T/maillage/log.salome" 2>&1 || true
        ${SALOME:-salome} shell -- python3 "$O/maillage/vers_openfoam.py" "$T/maillage/foil.med" "$T/maillage" < /dev/null
        cp -r "$E/modele/system" "$T/maillage/"
        ( cd "$T/maillage"; sed -i '/forces_\|yPlus\|wallShear\|peau/,$d' system/functions
          renumberMesh -overwrite > log.renumberMesh 2>&1 || true; checkMesh > log.checkMesh 2>&1 || true )
    fi
    python3 "$O/calcul/lancer.py" --resultats "$E/calculs/_bande.csv" --config "bande_$BF" --coeurs 1 --incidences 0 --mini 250 --seuil 0.001
    python3 "$V/bande.py" bilan "$T/calcul/a+0.00" "lu_$BF"
    # deux variantes, reprises depuis le champ precedent : V, le schema d'origine (linearUpwindV, gradient limite) ;
    # L, linearUpwind avec le meme gradient limite
    for X in V L; do
        A="$T/calcul_$X/a+0.00"; rm -rf "$A"; mkdir -p "$T/calcul_$X"; cp -r "$T/calcul/a+0.00" "$A"; rm -rf "$A/postProcessing"
        ( cd "$A"; t=$(ls | grep -E '^[1-9][0-9]*$' | sort -n | tail -1); rm -rf 0; mv "$t" 0; rm -rf 0/uniform 0/yPlus 0/wallShearStress 0/phi
          sed -i 's/^\( *grad(U) *\)Gauss linear;/\1cellLimited Gauss linear 1;/' system/fvSchemes
          [ $X = V ] && sed -i 's/linearUpwind grad(U)/linearUpwindV grad(U)/' system/fvSchemes
          sed -i 's/stopAt .*/stopAt          endTime;/; s/^endTime .*/endTime         300;/' system/controlDict; foamRun > log.foamRun 2>&1 )
        python3 "$V/bande.py" bilan "$A" "${X}_$BF"
    done
done
# --- reference : maillage structure en C, meme Reynolds, meme loi de paroi
R="$E/calculs/bande_ref"; rm -rf "$R"; cp -r "$REF/cas_base" "$R"
python3 "$V/reference2d.py" "$REF" "$R"
( cd "$R"; foamRun > log.foamRun 2>&1 )
python3 "$V/bande.py" bilan "$R" 2d
