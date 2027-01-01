#!/bin/bash
# Builds the cooling table for self-shielding runs: the high-density HM2012 table used by the other runs, plus the
# photoionisation cross sections from Grackle's "shielded" table. The two have identical UV background rates; the
# shielded table alone would be no substitute, as its densities stop at 1e4 cm^-3 rather than 1e10.
#
# Usage, from a run directory after get_tables.sh:   bash /path/to/get_shielding_table.sh
# Needs h5copy (on Setonix: module load hdf5/1.14.5-parallel-api-v112).
set -euo pipefail

BASE="grackle_data/CloudyData_UVB=HM2012_high_density.h5"
OUT="grackle_data/CloudyData_UVB=HM2012_high_density_shielding.h5"
URL="https://raw.githubusercontent.com/grackle-project/grackle_data_files/928696482fbe15d9bac4382de6134d95568f099c/input/CloudyData_UVB%3DHM2012_shielded.h5"

[ -f "$OUT" ] && { echo "$OUT already exists, nothing to do."; exit 0; }
[ -f "$BASE" ] || { echo "$BASE not found: run get_tables.sh first" >&2; exit 1; }
command -v h5copy > /dev/null || { echo "h5copy not found: load the hdf5 module" >&2; exit 1; }

SRC="$(mktemp)"
trap 'rm -f "$SRC" "$OUT.tmp"' EXIT
curl -fsSL "$URL" -o "$SRC"
cp "$BASE" "$OUT.tmp"
h5copy -i "$SRC" -o "$OUT.tmp" -s /UVBRates/CrossSections -d /UVBRates/CrossSections
mv "$OUT.tmp" "$OUT"
echo "wrote $OUT"
