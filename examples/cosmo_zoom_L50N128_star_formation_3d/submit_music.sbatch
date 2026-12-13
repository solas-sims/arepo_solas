#!/bin/bash
# MUSIC2 initial conditions on Setonix (Pawsey), CPU "work" partition.
#
# Usage, from the run directory (paths inside the .conf are relative to it):
#   sbatch --account=<project> submit_music.sbatch MUSIC2_conf/halo0_L10.conf
#
# Overrides:
#   sbatch --account=<project> --cpus-per-task=16 --mem=200G submit_music.sbatch <file.conf>
#   sbatch --account=<project> --export=ALL,EXEC=/path/to/MUSIC submit_music.sbatch <file.conf>
#
# MUSIC2 is threaded and runs as ONE process: keep --ntasks=1. Several tasks would start independent copies
# that all write the same output file.
#
# Threads: MUSIC2 reads [execution] NumThreads from the .conf and otherwise counts every hardware thread on the
# node (256). Its Poisson solver reports the OMP_NUM_THREADS count (about 41 s per solve with 247 threads,
# under 1 s with 8). The script sets both to --cpus-per-task, using a copy of the .conf kept in logs/, next to
# the MUSIC2 log. An existing NumThreads line in the .conf is left as it is.
#
# Memory: with levelmin_TF = 10 MUSIC2 works on a 1024^3 grid (8 GB per double-precision array), and a level-10
# run exhausted a 16 GB machine. The 100G requested below is a margin that has not been measured; check MaxRSS
# afterwards with  sacct -j <jobid> --format=JobID,MaxRSS,Elapsed
#
# Do not run two of these jobs at once from the same directory: MUSIC may write noise files there.

#SBATCH --job-name=music2
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=04:00:00
#SBATCH --output=music2_%j.out
#SBATCH --error=music2_%j.err
# The account is not set here; pass --account=<project> on the sbatch line.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

# ---- settings ----------------------------------------------------------------------------------------------
EXEC="${EXEC:-${HOME}/software/MUSIC2/build/MUSIC}"    # path to the compiled executable
CONF="${1:-${CONF:-}}"                                 # MUSIC2 config: first argument, or CONF=...
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# ---- environment: use the same modules as at build time ----------------------------------------------------
set +u   # the module system reads unset variables
module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
set -u
export OMP_NUM_THREADS="$THREADS"

: "${PAWSEY_HDF5_HOME:?PAWSEY_HDF5_HOME is not set: load the same hdf5/gsl/fftw modules as for the build}"
[ -n "$CONF" ] || { echo "no config file given: sbatch ... submit_music.sbatch <file.conf>" >&2; exit 1; }
[ -f "$CONF" ] || { echo "config file not found: $CONF" >&2; exit 1; }
[ -x "$EXEC" ] || { echo "executable not found or not executable: $EXEC" >&2; exit 1; }

# ---- config as run -----------------------------------------------------------------------------------------
RUNCONF="logs/$(basename "$CONF" .conf)_${SLURM_JOB_ID:-manual}.conf"
cp "$CONF" "$RUNCONF"
if ! grep -qE '^[[:space:]]*NumThreads[[:space:]]*=' "$RUNCONF"; then
  printf '\n[execution]\nNumThreads = %s\n' "$THREADS" >> "$RUNCONF"
fi

ICFILE=$(sed -nE 's/^[[:space:]]*filename[[:space:]]*=[[:space:]]*([^#;[:space:]]+).*/\1/p' "$RUNCONF" | tail -n 1)
[ -n "$ICFILE" ] || { echo "no output filename found in $CONF" >&2; exit 1; }
mkdir -p "$(dirname "$ICFILE")"

# ---- run ---------------------------------------------------------------------------------------------------
echo "MUSIC2: 1 process, ${THREADS} threads"
echo "exec=$EXEC conf=$CONF output=$ICFILE host=$(hostname) started $(date)"
module list 2>&1 || true

STATUS=0
srun --nodes=1 --ntasks=1 --cpus-per-task="$THREADS" "$EXEC" "$RUNCONF" || STATUS=$?
echo "MUSIC2 exited with status ${STATUS} at $(date)"

# ---- checks ------------------------------------------------------------------------------------------------
LOG="${RUNCONF}_log.txt"
if [ -f "$LOG" ]; then
  echo "--- convergence and domain-shift lines from $LOG ---"
  grep -iE "no convergence|shift" "$LOG" || echo "(none found)"
fi
if [ "$STATUS" -eq 0 ] && [ ! "$ICFILE" -nt "$RUNCONF" ]; then
  echo "MUSIC2 returned success but did not write $ICFILE" >&2
  STATUS=1
fi
if [ "$STATUS" -eq 0 ]; then
  h5dump -a /Header/NumPart_Total "$ICFILE" || echo "h5dump failed; check $ICFILE by hand" >&2
fi
exit "$STATUS"
