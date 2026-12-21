#!/bin/bash
# Télécharge les mesures du cas 60 de la base ERCOFTAC (Clausen, Koh et Wood, 1993) dans ercoftac60/.
# Elles ne sont pas versionnées ici : la base les diffuse sous licence CC BY-NC-SA 4.0.
# Source : http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case060
set -e
D="${1:-$(cd "$(dirname "$0")" && pwd)/ercoftac60}"; mkdir -p "$D"; A=$(mktemp); trap 'rm -f "$A"' EXIT
curl -sSfL -o "$A" "http://cfd.mace.manchester.ac.uk/ercoftac/lib/exe/fetch.php?media=cdata:case060:sbld-allfiles.tar.gz"
tar -xzf "$A" -C "$D" --no-same-owner
echo "$(ls "$D" | wc -l) fichiers dans $D"
