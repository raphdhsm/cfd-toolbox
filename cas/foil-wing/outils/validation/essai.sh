#!/usr/bin/env bash
# essai.sh <immersion en cordes> <incidence de l'aile> [incidence de l'eau] [options de lancer.py]
# Un point d'essai : geometrie, maillage (le meme script que pour le foil), calcul.
set -euo pipefail
V="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; O="$(dirname "$V")"; E="$(dirname "$O")"      # validation/, outils/, etude
[ -f "$O/outils.conf" ] && . "$O/outils.conf"
H=$1; A=$2; EAU=${3:-0}; shift; shift; [ $# -gt 0 ] && shift || true
NOM=$(printf "naca_h%.2f_a%+.1f" "$H" "$A"); [ "${MAILLAGE:-moyen}" = moyen ] || NOM=${NOM}_$MAILLAGE; NOM=$NOM${ETIQUETTE:-}; T="$E/calculs/$NOM"; mkdir -p "$T/cao" "$T/maillage"
export FOIL_RACINE="$O" FOIL_TRAVAIL="$T" FOIL_MAILLAGE=${MAILLAGE:-moyen}
# tailles des trois niveaux du foil, multipliees par le rapport des cordes (1,75)
case "$FOIL_MAILLAGE" in
    grossier) export FOIL_MAILLAGE_SET="aile=12.25;bord_fuite=5.25;bout=4.0;mini=0.6;champ=385;sillage=42" ;;
    moyen)    export FOIL_MAILLAGE_SET="aile=8.75;bord_fuite=4.5;bout=3;mini=0.6;champ=300;sillage=28" ;;
    fin)      export FOIL_MAILLAGE_SET="aile=6.3;bord_fuite=3.3;bout=2.2;mini=0.5;champ=245;sillage=19.3" ;;
esac
export FOIL_MAILLAGE_SET="$FOIL_MAILLAGE_SET${REGLAGES:+;$REGLAGES}"                             # essai de sensibilite : REGLAGES="courbure=5" ETIQUETTE=_ba
set +eu; . "${OPENFOAM:-/opt/openfoam13/etc/bashrc}" > /dev/null 2>&1; set -eu
if [ ! -f "$T/maillage/log.checkMesh" ]; then
    ${SALOME:-salome} shell -- python3 "$V/aile_essai.py" "$T" "$H" "$A" < /dev/null > "$T/cao/log.salome" 2>&1; grep "^aile" "$T/cao/log.salome"
    ${SALOME:-salome} shell -- python3 "$O/maillage/mailler.py" < /dev/null > "$T/maillage/log.salome" 2>&1 || true; grep -E "^\[|ERREUR" "$T/maillage/log.salome"
    ${SALOME:-salome} shell -- python3 "$O/maillage/vers_openfoam.py" "$T/maillage/foil.med" "$T/maillage" < /dev/null
    cp -r "$E/modele/system" "$T/maillage/"
    ( cd "$T/maillage"; sed -i '/forces_\|yPlus\|wallShear\|peau/,$d' system/functions; renumberMesh -overwrite > log.renumberMesh 2>&1 || true; checkMesh > log.checkMesh 2>&1 || true
      grep -E "^ +(cells|tetrahedra|prisms):|non-orthogonality Max|Max skewness|Mesh OK|Failed" log.checkMesh )
fi
python3 "$O/calcul/lancer.py" --resultats "$E/donnees/efforts_naca.csv" --config "$NOM" --coeurs "${COEURS:-6}" --incidences "$EAU" "$@"
