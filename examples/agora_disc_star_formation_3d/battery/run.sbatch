#!/bin/bash
# One battery run on Setonix (Pawsey), "work" partition. Submitted by battery.sh from the run directory.
# Starts from the ICs unless output/restartfiles/restart.0 exists, then restarts; resubmit to continue.
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=arepo_%j.out
#SBATCH --error=arepo_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
set +u
module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
set -u
export LD_LIBRARY_PATH="$HOME/software/grackle_solas/lib:$HOME/software/gmp-6.3.0/lib64:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1

FLAG=""
[ -e output/restartfiles/restart.0 ] && FLAG=1
mkdir -p output
echo "started $(date), ${SLURM_NTASKS} tasks, restart flag '${FLAG:-0}'"
srun -n "$SLURM_NTASKS" ./Arepo param.txt $FLAG
echo "finished $(date)"
