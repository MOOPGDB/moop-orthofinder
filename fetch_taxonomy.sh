#!/usr/bin/bash
# Download the NCBI taxonomy (nodes.dmp, names.dmp, merged.dmp) into $OF_ROOT/taxonomy, which
# make_clade_set.py uses to find a clade's members and build_clade_homologs.py to label tree nodes.
# Rerun now and then to pick up new taxa.
#
#   fetch_taxonomy.sh [-c orthofinder.conf]     # settings: -c/--conf FILE, else ./orthofinder.conf
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$HERE/lib/conf.sh"
find_conf orthofinder.conf "$@"
# shellcheck disable=SC1090
source "$CONF"
URL=https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
DEST=$OF_ROOT/taxonomy
mkdir -p "$DEST"
tmp=$(mktemp -d "$DEST/.download.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
curl -sS --fail -o "$tmp/taxdump.tar.gz" "$URL"
tar -xzf "$tmp/taxdump.tar.gz" -C "$tmp" nodes.dmp names.dmp merged.dmp
mv "$tmp"/{nodes,names,merged}.dmp "$DEST/"
echo "downloaded $(date +%F) from $URL (nodes.dmp, names.dmp, merged.dmp)" > "$DEST/SOURCE.txt"
echo "taxonomy updated in $DEST"
