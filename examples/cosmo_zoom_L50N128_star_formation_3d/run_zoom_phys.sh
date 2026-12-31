#!/bin/bash
# Sets up and submits the dwarf zooms with physical values (phys_runs.md) on Setonix in one go.
#
# Run on a login node, from a new run directory on scratch:
#   ACCOUNT=<project> bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
#
# It copies the run files here, downloads any missing tables, builds Arepo-ZOOMPHYS, submits MUSIC2 for any missing
# initial conditions and submits one chain of jobs per level to z = STOPZ, held until its initial conditions exist.
#
# Options (environment variables):
#   LEVELS="11 12"  finest levels to run
#   VARIANTS=base   which physics: base (the physical values), or runs with one thing changed (phys_runs.md):
#                   nofb nohii sfbox sffire sfdyn boost floor
#   ICDIR=/path     directory already holding L50_z99_void1_g4_2lpt_L*.hdf5, linked as ./ICs
#   NTASKS=32       MPI tasks per node
#   NODES=1         nodes per run; NODES x NTASKS at most 256 (PMGRID=256)
#   JOBS=2          chained 24 h jobs per run; a job that finds the STOPZ snapshot written exits at once
#   STOPZ=2         stop redshift, which must be in output_list_hydro.txt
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
NODES="${NODES:-1}"
JOBS="${JOBS:-2}"
STOPZ="${STOPZ:-2}"
VARIANTS="${VARIANTS:-base}"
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

# A variant is the physical set-up with one thing changed, in the build, in the parameters or both.
config_for() {  # variant -> Config file on stdout
  local base="$ZOOM/Config_dwarf_phys.sh"
  case "$1" in
    nofb)  grep -vE '^(WINDS|SUPERNOVAE|SN_|STAR_FEEDBACK_DIAGNOSTIC|STAR_MAX_TIMESTEP_MYR|STAR_HII_HEATING)' "$base" ;;
    nohii) grep -v '^STAR_HII_HEATING' "$base" ;;
    sfdyn) cat "$base"; echo SF_VIRIAL_CRITERION; echo SF_CONVERGING_FLOW ;;
    floor) cat "$base"; echo REFINEMENT_VOLUME_MIN_MASS_FRAC=0.5 ;;
    boost) sed 's/^SN_TERMINAL_MOMENTUM_BOOST=.*/SN_TERMINAL_MOMENTUM_BOOST=3/' "$base" ;;
    *)     cat "$base" ;;
  esac
}
param_for() {  # variant level -> parameter file on stdout
  local base="$ZOOM/param_void1_g4_phys_L$2.txt" edit=""
  case "$1" in
    base)   cat "$base"; return ;;
    # Arepo stops on parameters that its build does not register
    nofb)   edit='$1 == "StarTablesFile" || $1 == "SN_LeadTime" || $1 == "SN_HostShellSweepFrac" {next}' ;;
    sfbox)  edit='$1 == "NumberDensThreshold" {$2 = "0.1"} $1 == "StarFormationEfficiency" {$2 = "0.001"}' ;;
    sffire) edit='$1 == "NumberDensThreshold" {$2 = "1000"} $1 == "StarFormationEfficiency" {$2 = "1.0"}' ;;
  esac
  echo "% $1 variant of param_void1_g4_phys_L$2.txt, written by run_zoom_phys.sh"
  awk "$edit"' $1 == "OutputDir" {sub(/\/$/, "", $2); $2 = $2 "_'"$1"'/"} {print}' "$base"
}
# sfbox and sffire change only parameters, so they run the base executable
build_of() { case "$1" in base|sfbox|sffire) echo base ;; *) echo "$1" ;; esac; }
suffix() { [ "$1" = base ] || echo "$2$1"; }

for level in $LEVELS; do
  [ -f "$ZOOM/param_void1_g4_phys_L$level.txt" ] || { echo "no parameter file for level $level" >&2; exit 1; }
done
for variant in $VARIANTS; do
  case "$variant" in base|nofb|nohii|sfbox|sffire|sfdyn|boost|floor) ;; *) echo "unknown variant $variant" >&2; exit 1 ;; esac
done

echo "== Run files (in $RUNDIR)"
mkdir -p MUSIC2_conf logs
cp "$ZOOM/output_list_hydro.txt" .
cp "$ZOOM/MUSIC2_conf/void1_g4_region.txt" MUSIC2_conf/
for level in $LEVELS; do
  for variant in $VARIANTS; do
    param_for "$variant" "$level" > "param_void1_g4_phys_L$level$(suffix "$variant" _).txt"
  done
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

# The builds happen before anything is submitted, so a failed build leaves the queue untouched.
echo "== Executables"
for build in $(for v in $VARIANTS; do build_of "$v"; done | sort -u); do
  exe="Arepo-ZOOMPHYS$(suffix "$build" -)"
  config="Config_dwarf_phys$(suffix "$build" _).sh"
  log="build$(suffix "$build" _).log"
  if [ -x "$exe" ] && [ -z "${REBUILD:-}" ]; then
    echo "$exe exists, not rebuilding"
    continue
  fi
  config_for "$build" > "$config"
  ZOOM_CONFIG="$config" ZOOM_EXEC="$exe" bash "$ZOOM/build_zoomhydro.sh" "$REPO" > "$log" 2>&1 || {
    echo "build of $exe failed, nothing submitted; last lines of $log:" >&2
    tail -n 30 "$log" >&2
    exit 1
  }
  git -C "$REPO" rev-parse HEAD > "commit$(suffix "$build" _).txt"
done

# MUSIC2 jobs run one after another, as they share this directory.
echo "== Initial conditions and runs"
previous=""
for level in $LEVELS; do
  for variant in $VARIANTS; do
    run="g4phys_L$level$(suffix "$variant" _)"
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
      id=$(submit --job-name="$run" --nodes="$NODES" --ntasks-per-node="$NTASKS" \
        --export=ALL,EXEC="$RUNDIR/Arepo-ZOOMPHYS$(suffix "$(build_of "$variant")" -)" \
        ${dependency:+--dependency=$dependency} "$ZOOM/submit_zoom_hydro.sbatch" \
        "param_void1_g4_phys_L$level$(suffix "$variant" _).txt" "$STOPZ")
      ids="$ids $id"
      dependency="afterany:$id"
    done
    echo "$run: jobs$ids"
  done
done

echo "Outputs: $RUNDIR/output_phys_L<level>[_<variant>]. Job logs: $RUNDIR/logs."
