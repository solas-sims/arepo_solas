#!/bin/bash
# Dark-matter-only dwarf zoom on Setonix (Pawsey), CPU "work" partition. Not yet run on Setonix.
#
# Usage, from the run directory:
#   sbatch --account=<project> --ntasks-per-node=32 submit_zoom_dmo.sbatch param_void1_g4_2lpt_L12.txt
#   sbatch --account=<project> --ntasks-per-node=64 submit_zoom_dmo.sbatch param_void1_g4_2lpt_L13.txt
# Keep the total at 128 tasks or fewer (PMGRID=128). MaxMemSize x tasks per node must stay below the ~230 GB of a
# node: 160 GB for 64 tasks at 2500 MB.
#
# Restarts: starts from the ICs unless <OutputDir>/restartfiles/restart.0 exists, then restarts from the restart
# files. Arepo stops and writes them after 85% of TimeLimitCPU (93000 s), inside the 24 h wall time.

#SBATCH --job-name=dwarf_dmo
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=logs/arepo_%j.out
#SBATCH --error=logs/arepo_%j.err
# The account is not set here; pass --account=<project> on the sbatch line. Create logs/ before submitting.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

EXEC="${EXEC:-$PWD/Arepo-ZOOM2LPT}"      # override with --export=ALL,EXEC=/path
PARAM="${1:-${PARAM:-}}"

set +u   # the module system reads unset variables
module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
set -u
export LD_LIBRARY_PATH="$HOME/software/gmp-6.3.0/lib64:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1

: "${PAWSEY_HDF5_HOME:?PAWSEY_HDF5_HOME is not set: load the same hdf5/gsl/fftw modules as for the build}"
[ -n "$PARAM" ] && [ -f "$PARAM" ] || { echo "parameter file not given or not found: '$PARAM'" >&2; exit 1; }
[ -x "$EXEC" ] || { echo "executable not found or not executable: $EXEC" >&2; exit 1; }

value() { awk -v k="$1" '$1 == k {print $2}' "$PARAM"; }
OUTDIR=$(value OutputDir)
ICFILE="$(value InitCondFile).hdf5"

if [ -e "$OUTDIR/restartfiles/restart.0" ]; then
  FLAG="1"
else
  FLAG=""
  [ -f "$ICFILE" ] || { echo "initial conditions not found: $ICFILE" >&2; exit 1; }
fi

mkdir -p "$OUTDIR"
echo "Arepo run: ${SLURM_NTASKS} MPI tasks on ${SLURM_JOB_NUM_NODES} node(s), restart flag: '${FLAG:-0 (fresh start)}'"
echo "exec=$EXEC param=$PARAM host=$(hostname) started $(date)"
ls -l "$EXEC"
echo "compiler flags recorded in the executable (C files):"
{ readelf -wi "$EXEC" | grep DW_AT_producer | grep -- '-std=c11' | sed 's/.*): //' | sort | uniq -c; } ||
  echo "(could not read them)"
module list 2>&1 || true

STATUS=0
srun -n "$SLURM_NTASKS" "$EXEC" "$PARAM" $FLAG || STATUS=$?

echo "Arepo exited with status ${STATUS} at $(date)"
exit $STATUS
