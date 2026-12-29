#!/bin/bash
# Builds Arepo-ZOOMHYDRO (Config_dwarf_hydro.sh) on Setonix with -O2, from an existing arepo_solas checkout, into its
# own build directory. Not yet run on Setonix.
#
# Usage, from the run directory holding Config_dwarf_hydro.sh:
#   bash build_zoomhydro.sh /path/to/your/arepo_solas
# Overrides: GRACKLE_DIR=/path  OPT="-std=c11 -g -O2"
#            STAR_DT=0.01  builds Arepo-ZOOMHYDRO-dt001 with that star timestep limit (Myr), for the comparison run;
#                          the config used is written to Config_dwarf_hydro-dt001.sh
#            ZOOM_CONFIG=Config_dwarf_phys.sh ZOOM_EXEC=Arepo-ZOOMPHYS  builds another config and executable name
#                          (both files in the run directory)
#
# The Makefile's Setonix block compiles with -O0, so OPTIMIZE has to be passed on the make line.
set -euo pipefail

REPO="$(cd "${1:?usage: bash build_zoomhydro.sh /path/to/arepo_solas}" && pwd)"
RUNDIR="$PWD"
GRACKLE_DIR="${GRACKLE_DIR:-$HOME/software/grackle_solas}"
OPT="${OPT:--std=c11 -g -O2 -Wall -Wno-format-security -Wno-unknown-pragmas -Wno-unused-function}"
CONFIG="$RUNDIR/${ZOOM_CONFIG:-Config_dwarf_hydro.sh}"
EXEC="$RUNDIR/${ZOOM_EXEC:-Arepo-ZOOMHYDRO}"

[ -f "$CONFIG" ] || { echo "run from the directory holding the config" >&2; exit 1; }
if [ -n "${STAR_DT:-}" ]; then
  TAG="dt${STAR_DT//./}"
  sed "s/^STAR_MAX_TIMESTEP_MYR=.*/STAR_MAX_TIMESTEP_MYR=$STAR_DT/" "$CONFIG" > "${CONFIG%.sh}-$TAG.sh"
  CONFIG="${CONFIG%.sh}-$TAG.sh"
  EXEC="$EXEC-$TAG"
fi
# The star timestep limit belongs to the feedback: a build without winds or supernovae must not set it.
FLAG_LINE=""
if grep -qE '^(WINDS|SUPERNOVAE)' "$CONFIG"; then
  FLAG_LINE=$(grep '^STAR_MAX_TIMESTEP_MYR=' "$CONFIG") || { echo "$CONFIG sets no STAR_MAX_TIMESTEP_MYR" >&2; exit 1; }
fi
echo "building commit $(git -C "$REPO" rev-parse --short HEAD) of $REPO"

set +u   # the module system reads unset variables
module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
set -u
# the MPI library needs xpmem.pc, which is not on the default search path (as in ../cosmo_calib_box_3d/build.sh)
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:-}:/usr/lib64/pkgconfig"

# a new build directory each time and no old executable left behind, so a run cannot pick up an earlier build
BUILD="$REPO/build_zoomhydro_$(date +%Y%m%d_%H%M%S)"
rm -f "$EXEC"
make -C "$REPO" -j16 CONFIG="$CONFIG" BUILD_DIR="$BUILD" EXEC="$EXEC" SYSTYPE=Setonix GRACKLE_DIR="$GRACKLE_DIR" OPTIMIZE="$OPT"
[ -z "$FLAG_LINE" ] || grep -a -q -- "$FLAG_LINE" "$EXEC" || { echo "$EXEC does not record $FLAG_LINE" >&2; exit 1; }

mkdir -p "$RUNDIR/data"
cp "$REPO/data/TREECOOL_ep" "$RUNDIR/data/"
echo "built $EXEC with ${FLAG_LINE:-no stellar feedback}"
