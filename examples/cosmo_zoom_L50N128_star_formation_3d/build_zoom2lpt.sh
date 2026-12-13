#!/bin/bash
# Builds Arepo-ZOOM2LPT (dark matter only, second-order ICs, Config_dwarf_2lpt.sh) on Setonix with -O2, from an
# existing arepo_solas checkout, into its own build directory. Not yet run on Setonix.
#
# Usage, from the run directory holding Config_dwarf_2lpt.sh:
#   bash build_zoom2lpt.sh /path/to/your/arepo_solas
# Override: OPT="-std=c11 -g -O2"
#
# The Makefile's Setonix block compiles with -O0, so OPTIMIZE has to be passed on the make line.
set -euo pipefail

REPO="${1:?usage: bash build_zoom2lpt.sh /path/to/arepo_solas}"
RUNDIR="$PWD"
OPT="${OPT:--std=c11 -g -O2 -Wall -Wno-format-security -Wno-unknown-pragmas -Wno-unused-function}"
CONFIG="$RUNDIR/Config_dwarf_2lpt.sh"
EXEC="$RUNDIR/Arepo-ZOOM2LPT"

[ -f "$CONFIG" ] || { echo "run from the directory holding Config_dwarf_2lpt.sh" >&2; exit 1; }
echo "building commit $(git -C "$REPO" rev-parse --short HEAD) of $REPO"

set +u   # the module system reads unset variables
module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
set -u

# a new build directory each time, so that every file is compiled with the flags given here
BUILD="$REPO/build_zoom2lpt_$(date +%Y%m%d_%H%M%S)"
make -C "$REPO" -j16 CONFIG="$CONFIG" BUILD_DIR="$BUILD" EXEC="$EXEC" SYSTYPE=Setonix OPTIMIZE="$OPT"

echo "compiler flags recorded in $EXEC (C files):"
readelf -wi "$EXEC" | grep DW_AT_producer | grep -- '-std=c11' | sed 's/.*): //' | sort | uniq -c
