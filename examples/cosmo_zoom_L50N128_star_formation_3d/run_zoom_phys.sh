#!/bin/bash
# Sets up and submits the dwarf zooms with physical values (phys_runs.md) on Setonix in one go.
#
# Run on a login node, from a new run directory on scratch:
#   ACCOUNT=<project> bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
#
# It copies the run files here, downloads any missing tables, builds Arepo-ZOOMPHYS, submits MUSIC2 for any missing
# initial conditions and submits one chain of jobs per level to z = 2, held until its initial conditions exist.
#
# Options (environment variables):
#   LEVELS="11 12"  finest levels to run
#   ICDIR=/path     directory already holding L50_z99_void1_g4_2lpt_L*.hdf5, linked as ./ICs
#   NTASKS=32       MPI tasks per run
#   JOBS=2          chained 24 h jobs per run (run time not yet measured); a job that finds z = 2 written exits at once
#   DRY_RUN=1       build and set up as usual, but only print the sbatch commands
#   REBUILD=1       rebuild the executable if it exists (not while its runs are active)
#
# Safe to run again: a run that already has a job in the queue is skipped, and one with restart files continues.
set -euo pipefail

ZOOM="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$ZOOM/../.." && pwd)"
RUNDIR="$PWD"

: "${ACCOUNT:?set ACCOUNT=<project> to the Pawsey project to charge}"
LEVELS="${LEVELS:-11 12}"
NTASKS="${NTASKS:-32}"
JOBS="${JOBS:-2}"
DRY_RUN="${DRY_RUN:-}"
ICDIR="${ICDIR:-}"

[ "$RUNDIR" != "$ZOOM" ] || { echo "run from a separate run directory, not the example directory" >&2; exit 1; }

# Job id of a queued or running job of this name, empty if there is none.
queued() { squeue -h -u "$USER" -n "$1" -o %i | tail -n 1; }

# Submits and prints the job id. With DRY_RUN, prints the command to stderr instead.
submit() {
  if [ -n "$DRY_RUN" ]; then
    echo "  [dry run] sbatch $*" >&2
    echo DRYRUN
  else
    local id
    # "|| return 1": set -e does not reach inside $(...), so a refused job would otherwise pass unnoticed.
    id=$(sbatch --parsable --account="$ACCOUNT" "$@") || return 1
    echo "${id%%;*}"
  fi
}

for level in $LEVELS; do
  [ -f "$ZOOM/param_void1_g4_phys_L$level.txt" ] || { echo "no parameter file for level $level" >&2; exit 1; }
done

echo "== Run files (in $RUNDIR)"
mkdir -p MUSIC2_conf logs
cp "$ZOOM/Config_dwarf_phys.sh" "$ZOOM/output_list_hydro.txt" .
cp "$ZOOM/MUSIC2_conf/void1_g4_region.txt" MUSIC2_conf/
for level in $LEVELS; do
  cp "$ZOOM/param_void1_g4_phys_L$level.txt" .
  cp "$ZOOM/MUSIC2_conf/void1_g4_2lpt_L$level.conf" MUSIC2_conf/
done
if [ -n "$ICDIR" ] && [ ! -e ICs ]; then
  ln -s "$(cd "$ICDIR" && pwd)" ICs
fi
mkdir -p ICs

echo "== Tables"
bash "$ZOOM/get_tables.sh"
if command -v module > /dev/null; then
  set +u
  module load hdf5/1.14.5-parallel-api-v112   # for h5copy
  set -u
fi
bash "$REPO/examples/cosmo_calib_box_3d/get_shielding_table.sh"

# The build happens before anything is submitted, so a failed build leaves the queue untouched.
echo "== Executable"
if [ -x Arepo-ZOOMPHYS ] && [ -z "${REBUILD:-}" ]; then
  echo "Arepo-ZOOMPHYS exists, not rebuilding"
else
  ZOOM_CONFIG=Config_dwarf_phys.sh ZOOM_EXEC=Arepo-ZOOMPHYS bash "$ZOOM/build_zoomhydro.sh" "$REPO" > build.log 2>&1 || {
    echo "build failed, nothing submitted; last lines of build.log:" >&2
    tail -n 30 build.log >&2
    exit 1
  }
fi
git -C "$REPO" rev-parse HEAD > commit.txt

# MUSIC2 jobs run one after another, as they share this directory.
echo "== Initial conditions and runs"
previous=""
for level in $LEVELS; do
  run="g4phys_L$level"
  if [ -n "$(queued "$run")" ]; then
    echo "$run: already in the queue, skipped"
    continue
  fi

  ic=""
  music="music_g4_L$level"
  if [ ! -f "ICs/L50_z99_void1_g4_2lpt_L$level.hdf5" ] || [ -n "$(queued "$music")" ]; then
    ic=$(queued "$music")
    if [ -z "$ic" ]; then
      ic=$(submit --job-name="$music" ${previous:+--dependency=afterany:$previous} \
        "$ZOOM/submit_music.sbatch" "MUSIC2_conf/void1_g4_2lpt_L$level.conf")
    fi
    previous="$ic"
    echo "L$level initial conditions: MUSIC2 job $ic"
  fi

  # The first job waits for MUSIC2 to succeed; each later one continues from the restart files of the one before.
  dependency="${ic:+afterok:$ic}"
  ids=""
  for ((i = 0; i < JOBS; i++)); do
    id=$(submit --job-name="$run" --ntasks-per-node="$NTASKS" --export=ALL,EXEC="$RUNDIR/Arepo-ZOOMPHYS" \
      ${dependency:+--dependency=$dependency} "$ZOOM/submit_zoom_hydro.sbatch" "param_void1_g4_phys_L$level.txt" 2)
    ids="$ids $id"
    dependency="afterany:$id"
  done
  echo "$run: jobs$ids"
done

echo "Outputs: $RUNDIR/output_phys_L<level>. Job logs: $RUNDIR/logs."
