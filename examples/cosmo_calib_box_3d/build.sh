#!/bin/bash
# Builds Arepo-CALIB (Config.sh) with -O2 from an existing arepo_solas checkout.
#
# Usage, from the run directory:   bash /path/to/arepo_solas/examples/cosmo_calib_box_3d/build.sh /path/to/arepo_solas
# Overrides: SYSTYPE=Setonix  GRACKLE_DIR=/path  OPT="-std=c11 -g -O2"
set -euo pipefail

REPO="$(cd "${1:?usage: bash build.sh /path/to/arepo_solas}" && pwd)"
RUNDIR="$PWD"
SYSTYPE="${SYSTYPE:-Setonix}"
GRACKLE_DIR="${GRACKLE_DIR:-$HOME/software/grackle_solas}"
OPT="${OPT:--std=c11 -g -O2}"
EXEC="$RUNDIR/Arepo-CALIB"

if [ "$SYSTYPE" = Setonix ]; then
  set +u
  module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
  set -u
  export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:-}:/usr/lib64/pkgconfig"
fi

[ -f "$RUNDIR/Config.sh" ] || cp "$REPO/examples/cosmo_calib_box_3d/Config.sh" "$RUNDIR/"
BUILD="$REPO/build_calib_$(date +%Y%m%d_%H%M%S)"
rm -f "$EXEC"
make -C "$REPO" -j16 CONFIG="$RUNDIR/Config.sh" BUILD_DIR="$BUILD" EXEC="$EXEC" SYSTYPE="$SYSTYPE" GRACKLE_DIR="$GRACKLE_DIR" OPTIMIZE="$OPT"
mkdir -p "$RUNDIR/data"
cp "$REPO/data/TREECOOL_ep" "$RUNDIR/data/"
echo "built $EXEC from commit $(git -C "$REPO" rev-parse --short HEAD)"
