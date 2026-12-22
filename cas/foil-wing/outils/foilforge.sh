#!/usr/bin/env bash
# =====================================================================
#  Chaine complete du foil : FreeCAD -> SALOME -> OpenFOAM, en une commande
#
#    ./foilforge.sh tout                       toute la chaine sur cao/foil.FCStd
#    ./foilforge.sh etude stab_calage -1.5 -3  la chaine complete pour chaque valeur
#    ./foilforge.sh cao | maillage | calcul | analyse     une seule etape
#    ./foilforge.sh outils                     ou sont FreeCAD, SALOME, OpenFOAM ?
#
#  Reglages (a mettre devant la commande, ou dans outils.conf) :
#    COEURS=6  MAILLAGE=grossier|moyen|fin  INCIDENCES="0 2 4 6 8"  VITESSE=8
#    CONFIG=foil_moyen  FOIL_SET="aile_AR=8;aile_S=900"
# =====================================================================
set -euo pipefail
R="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; E="$(dirname "$R")"; cd "$R"        # R : outils/   E : dossier de l'etude
[ -f outils.conf ] && . ./outils.conf
COEURS=${COEURS:-6}; MAILLAGE=${MAILLAGE:-moyen}; INCIDENCES=${INCIDENCES:-"0 2 4 6 8"}; CONFIG=${CONFIG:-foil_moyen}
VITESSE=${VITESSE:-}; OPTIONS_CALCUL=${OPTIONS_CALCUL:-}

dire()   { printf '\n\033[1;36m== %s\033[0m\n' "$*"; }
erreur() { printf '\033[1;31mERREUR : %s\033[0m\n' "$*" >&2; exit 1; }
premier() { for f in "$@"; do [ -e "$f" ] && { echo "$f"; return 0; }; done; return 1; }

# ---------------------------------------------------------------- outils
trouver_freecad() {
    [ -n "${FREECAD:-}" ] && { echo "$FREECAD"; return; }
    command -v freecadcmd || command -v FreeCADCmd || premier "$HOME"/*FreeCAD*.AppImage "$HOME"/Applications/*FreeCAD*.AppImage \
        /opt/*FreeCAD*.AppImage /mnt/c/Program\ Files/FreeCAD*/bin/freecadcmd.exe || true
}
trouver_salome() {
    [ -n "${SALOME:-}" ] && { echo "$SALOME"; return; }
    command -v salome || premier "$HOME"/SALOME-*/salome "$HOME"/salome*/salome /opt/SALOME-*/salome /mnt/c/SALOME-*/run_salome.bat || true
}
charger_openfoam() {
    command -v foamRun >/dev/null && return 0
    local rc; rc=$(premier "${OPENFOAM:-/inexistant}" /opt/openfoam13/etc/bashrc /opt/openfoam14/etc/bashrc) || return 1
    set +eu; . "$rc" >/dev/null 2>&1; set -eu
    command -v foamRun >/dev/null
}
# programmes Windows appeles depuis WSL : chemins et variables a traduire
export WSLENV="${WSLENV:-}:FOIL_FCSTD/p:FOIL_CAO/p:FOIL_TRAVAIL/p:FOIL_RACINE/p:FOIL_SET:FOIL_MAILLAGE:FOIL_MAILLAGE_SET:FOIL_COUCHES:FOIL_ETUDE"
freecad() {     # < /dev/null : apres le script, freecadcmd ouvre sinon une console qui attend le clavier
    local fc; fc=$(trouver_freecad); [ -n "$fc" ] || erreur "FreeCAD introuvable. Son chemin se règle dans outils.conf (FREECAD=...)"
    case "$fc" in
        *.exe)      "$fc" "$(wslpath -w "$1")" ;;
        # sans libfuse2 (frequent sous WSL), l'AppImage se decompresse a chaque lancement : plus lent, mais ca marche
        *.AppImage) if ldconfig -p 2>/dev/null | grep -q libfuse.so.2; then "$fc" freecadcmd "$1"
                    else APPIMAGE_EXTRACT_AND_RUN=1 "$fc" freecadcmd "$1"; fi ;;
        *)          $fc "$1" ;;
    esac < /dev/null
}
salome_python() {
    local s; s=$(trouver_salome); [ -n "$s" ] || erreur "SALOME introuvable. Son chemin se règle dans outils.conf (SALOME=...)"
    case "$s" in
        *.bat) local a=(); for x in "$@"; do [ -e "$x" ] && x=$(wslpath -w "$x"); a+=("$x"); done
               cmd.exe /c "$(wslpath -w "$s")" shell -- python "${a[@]}" ;;
        *)     $s shell -- python3 "$@" ;;
    esac
}

# ---------------------------------------------------------------- etapes
preparer() { T="$E/calculs/$CONFIG"; mkdir -p "$T/cao" "$T/maillage"; export FOIL_RACINE="$R" FOIL_TRAVAIL="$T" FOIL_CAO="$T/cao" FOIL_FCSTD="$R/cao/foil.FCStd" FOIL_MAILLAGE="$MAILLAGE"; }
cao() {
    preparer; dire "CAO : FreeCAD ($CONFIG)"
    if [ ! -f cao/foil.FCStd ] && [ -f cao/construire_foil.py ]; then freecad "$R/cao/construire_foil.py" > "$T/cao/log.construction" 2>&1; fi
    [ -f cao/foil.FCStd ] || erreur "le modele FreeCAD du foil n'est pas publie : un autre modele peut le remplacer dans outils/cao/foil.FCStd (voir le README)"
    rm -f "$T/cao/parametres.json"
    freecad "$R/cao/exporter.py" > "$T/cao/log.freecad" 2>&1 || true
    cat "$T/cao/bilan.txt" 2>/dev/null || true
    [ -f "$T/cao/parametres.json" ] || erreur "l'export FreeCAD a echoue, voir $T/cao/log.freecad"
}
maillage() {
    preparer; dire "Maillage : SALOME, niveau $MAILLAGE ($CONFIG)"
    [ -f "$T/cao/parametres.json" ] || erreur "il faut d'abord lancer : ./foilforge.sh cao"
    rm -f "$T/maillage/foil.med"
    # un nouveau maillage perime les calculs faits sur l'ancien : on les met de cote
    if [ -d "$T/calcul" ]; then rm -rf "$T/calcul.ancien"; mv "$T/calcul" "$T/calcul.ancien"; fi
    if [ -f "$E/donnees/efforts_foil.csv" ]; then awk -F, -v c="$CONFIG" '$1 != c' "$E/donnees/efforts_foil.csv" > "$T/.tri" && mv "$T/.tri" "$E/donnees/efforts_foil.csv"; fi
    salome_python "$R/maillage/mailler.py" 2>&1 | tee "$T/maillage/log.salome" | grep --line-buffered -E "^\[|ERREUR|Error" || true
    [ -f "$T/maillage/foil.med" ] || erreur "SALOME n'a pas produit de maillage, voir $T/maillage/log.salome"
    salome_python "$R/maillage/vers_openfoam.py" "$T/maillage/foil.med" "$T/maillage"
    charger_openfoam || erreur "OpenFOAM introuvable. Son bashrc se règle dans outils.conf (OPENFOAM=...)"
    rm -rf "$T/maillage/system" "$T/maillage/0"; cp -r "$E/modele/system" "$T/maillage/"
    ( cd "$T/maillage"; renumberMesh -overwrite > log.renumberMesh 2>&1 || true; checkMesh > log.checkMesh 2>&1 || true
      grep -E "^ +(cells|tetrahedra|prisms):|non-orthogonality Max|Max skewness|Max aspect|Mesh OK|Failed" log.checkMesh || true
      grep -q "Mesh OK" log.checkMesh || printf '\033[1;33m   Attention : checkMesh signale un défaut (voir %s). Le calcul peut passer, mais surveille-le.\033[0m\n' "$PWD/log.checkMesh" )
}
calcul() {
    preparer; dire "Calcul : OpenFOAM, $COEURS coeurs ($CONFIG)"
    charger_openfoam || erreur "OpenFOAM introuvable. Son bashrc se règle dans outils.conf (OPENFOAM=...)"
    python3 calcul/lancer.py --config "$CONFIG" --coeurs "$COEURS" ${VITESSE:+--vitesse $VITESSE} $OPTIONS_CALCUL --incidences $INCIDENCES
}
analyse() { dire "Analyse"; python3 analyse/equilibre.py; }

case "${1:-aide}" in
    cao) cao ;; maillage) maillage ;; calcul) calcul ;; analyse) analyse ;;
    tout) cao; maillage; calcul; analyse ;;
    etude)
        [ $# -ge 3 ] || erreur "usage : ./foilforge.sh etude <parametre> <valeur1> [valeur2 ...]"
        p=$2; shift 2; base="${FOIL_SET:-}"
        for v in "$@"; do export FOIL_SET="${base:+$base;}$p=$v"; CONFIG="$p=$v"; cao; maillage; calcul; done
        analyse ;;
    outils)
        echo "FreeCAD  : $(trouver_freecad)"; echo "SALOME   : $(trouver_salome)"
        if charger_openfoam; then echo "OpenFOAM : $(command -v foamRun)"; else echo "OpenFOAM : introuvable"; fi ;;
    *) sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//' ;;
esac
