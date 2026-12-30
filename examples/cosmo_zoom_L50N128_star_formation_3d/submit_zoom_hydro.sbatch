#!/bin/bash
# Hydrodynamic dwarf zoom on Setonix (Pawsey), CPU "work" partition. Adapted from the L10N128 box job script.
# Not yet run on Setonix.
#
# Usage, from the run directory:
#   sbatch --account=<project> --ntasks-per-node=T submit_zoom_hydro.sbatch <param file> [stop redshift]
# With a stop redshift the job ends cleanly after the snapshot at that redshift (it must be in the output list);
# without one the run continues to TimeMax. To continue a stopped run, resubmit without the redshift, with the same
# number of tasks and the same executable.
# Task counts: L11 and L12 32 tasks on one node; L13 256 tasks, 64 on each of 4 nodes (--nodes=4); L14 the same (not yet run).
# Keep the total at 256 tasks or fewer (PMGRID=256).
# MaxMemSize x tasks per node must stay below the ~230 GB of a node: 224 GB for 128 tasks at 1750 MB.
#
# Restarts: starts from the ICs unless <OutputDir>/restartfiles/restart.0 exists, then restarts from the restart
# files. Arepo stops and writes them after 85% of TimeLimitCPU (90000 s), inside the 24 h wall time. Chain jobs with
#   sbatch --dependency=afterany:<jobid> ...
#
# The run directory needs grackle_data/, star_tables/ (see get_tables.sh) and data/TREECOOL_ep.

#SBATCH --job-name=dwarf_hydro
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=logs/arepo_%j.out
#SBATCH --error=logs/arepo_%j.err
# The account is not set here; pass --account=<project> on the sbatch line.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

EXEC="${EXEC:-$PWD/Arepo-ZOOMHYDRO}"      # override with --export=ALL,EXEC=/path
PARAM="${1:-${PARAM:-}}"
STOP_Z="${2:-${STOP_Z:-}}"

set +u   # the module system reads unset variables
module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
set -u
export LD_LIBRARY_PATH="$HOME/software/grackle_solas/lib:$HOME/software/gmp-6.3.0/lib64:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1

: "${PAWSEY_HDF5_HOME:?PAWSEY_HDF5_HOME is not set: load the same hdf5/gsl/fftw modules as for the build}"
[ -n "$PARAM" ] && [ -f "$PARAM" ] || { echo "parameter file not given or not found: '$PARAM'" >&2; exit 1; }
[ -x "$EXEC" ] || { echo "executable not found or not executable: $EXEC" >&2; exit 1; }

value() { awk -v k="$1" '$1 == k {print $2}' "$PARAM"; }
OUTDIR=$(value OutputDir)
ICFILE="$(value InitCondFile).hdf5"
STARTABLES="$(value StarTablesFile)"   # absent from runs built without stellar feedback
for f in "$(value GrackleDataFile)" ${STARTABLES:+"$STARTABLES"} "$(value TreecoolFile)" "$(value OutputListFilename)"; do
  [ -f "$f" ] || { echo "input file not found: $f" >&2; exit 1; }
done

if [ -e "$OUTDIR/restartfiles/restart.0" ]; then
  FLAG="1"
else
  FLAG=""
  [ -f "$ICFILE" ] || { echo "initial conditions not found: $ICFILE" >&2; exit 1; }
fi

mkdir -p "$OUTDIR"

# Stop redshift: find its snapshot number in the output list, then watch for that file and give Arepo its stop file.
TARGET=""
if [ -n "$STOP_Z" ]; then
  NUM=$(awk -v z="$STOP_Z" 'BEGIN {a = 1 / (1 + z); n = 0; hit = 0}
    $2 == 1 && $1 <= a * 1.000001 {n++; if ($1 >= a * 0.999999) hit = 1}
    END {if (hit) printf "%03d", n - 1}' "$(value OutputListFilename)")
  [ -n "$NUM" ] || { echo "redshift $STOP_Z is not in $(value OutputListFilename)" >&2; exit 1; }
  TARGET="${OUTDIR%/}/snap_${NUM}.hdf5"
  if [ -e "$TARGET" ]; then
    echo "$TARGET exists: the run has reached z = $STOP_Z, nothing to do"
    exit 0
  fi
fi
STOPFILE="${OUTDIR%/}/stop"
rm -f "$STOPFILE"

echo "Arepo run: ${SLURM_NTASKS} MPI tasks on ${SLURM_JOB_NUM_NODES} node(s), restart flag: '${FLAG:-0 (fresh start)}'"
echo "exec=$EXEC param=$PARAM host=$(hostname) started $(date)"
echo "executable records: $(grep -a -o 'STAR_MAX_TIMESTEP_MYR=[0-9.]*' "$EXEC" | sort -u | tr '\n' ' ')"
[ -z "$TARGET" ] || echo "will stop after $TARGET (z = $STOP_Z)"
module list 2>&1 || true

if [ -n "$TARGET" ]; then
  ( while [ ! -e "$TARGET" ]; do sleep "${WATCH_SECONDS:-60}"; done; touch "$STOPFILE" ) &
  WATCHER=$!
  trap 'kill "$WATCHER" 2> /dev/null || true' EXIT
fi

STATUS=0
srun -n "$SLURM_NTASKS" "$EXEC" "$PARAM" $FLAG || STATUS=$?
[ -z "$TARGET" ] || rm -f "$STOPFILE"

echo "Arepo exited with status ${STATUS} at $(date)"
exit $STATUS
