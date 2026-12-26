#!/bin/bash
# Sets up and submits the parameter runs M to U on Setonix in one go (README, "Formulating the parameters").
#
# Run on a login node, from the directory that holds the earlier calibration runs ("calib"):
#   ACCOUNT=<project> bash /path/to/arepo_solas/examples/cosmo_calib_box_3d/run_batch.sh
#
# It downloads any missing tables, builds the four executables, submits MUSIC2 for any missing initial conditions
# and submits one chain of jobs per run, held until its initial conditions exist. The run directories go in
# ../batch_MU, so nothing belonging to runs A to L is touched.
#
# Options (environment variables):
#   RUNS="M N Q"   runs to submit (default: all of M to U; V and W, the metallicity-dependent boost, only if named)
#   DRY_RUN=1      build and set up as usual, but only print the sbatch commands
#   JOBS_128=2     chained jobs per 64^3 or 128^3 run
#   JOBS_256=4     chained jobs per 256^3 run (run time not measured)
#   REBUILD=1      rebuild executables that already exist (not while their runs are active)
#
# Safe to run again: a run that already has a job in the queue is skipped, and one with restart files continues
# from them. A chained job that finds the z = 2 snapshot already written exits at once.
set -euo pipefail

SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$SCRIPTS/../.." && pwd)"
ZOOM="$REPO/examples/cosmo_zoom_L50N128_star_formation_3d"
CALIB="$PWD"
BATCH="$(dirname "$CALIB")/batch_MU"

: "${ACCOUNT:?set ACCOUNT=<project> to the Pawsey project to charge}"
RUNS="${RUNS:-M N O P Q R S T U}"
DRY_RUN="${DRY_RUN:-}"
JOBS_128="${JOBS_128:-2}"
JOBS_256="${JOBS_256:-4}"

# Which executable (Config_L6N128_<variant>.sh) and how many particles per side each run uses.
variant() {
  case "$1" in
    M) echo boost_shield ;;
    N | O | P | R | T) echo boost2 ;;
    Q) echo onedump ;;
    S | U) echo boost ;;
    V | W) echo zboost ;;
    *) echo "unknown run '$1': choose from M to W" >&2; return 1 ;;
  esac
}
side() {
  case "$1" in
    Q | R | S) echo 64 ;;
    T | U) echo 256 ;;
    *) echo 128 ;;
  esac
}

# Job id of a queued or running job of this name, empty if there is none.
queued() { squeue -h -u "$USER" -n "$1" -o %i | tail -n 1; }

# Submits from the current directory and prints the job id. With DRY_RUN, prints the command to stderr instead.
submit() {
  if [ -n "$DRY_RUN" ]; then
    echo "  [dry run] (in $PWD) sbatch $*" >&2
    echo DRYRUN
  else
    local id
    # "|| return 1": set -e does not reach inside $(...), so a refused job would otherwise pass unnoticed.
    id=$(sbatch --parsable --account="$ACCOUNT" "$@") || return 1
    echo "${id%%;*}"
  fi
}

# Check every requested run before doing anything slow.
VARIANTS=""
SIDES=""
for run in $RUNS; do
  v=$(variant "$run")
  n=$(side "$run")
  case " $VARIANTS " in *" $v "*) ;; *) VARIANTS="$VARIANTS $v" ;; esac
  case " $SIDES " in *" $n "*) ;; *) SIDES="$SIDES $n" ;; esac
done

echo "== Tables (in $CALIB)"
bash "$ZOOM/get_tables.sh"
case " $VARIANTS " in
  *" boost_shield "*)
    if command -v module > /dev/null; then
      set +u
      module load hdf5/1.14.5-parallel-api-v112
      set -u
    fi
    bash "$SCRIPTS/get_shielding_table.sh"
    ;;
esac

# All builds happen before anything is submitted, so a failed build leaves the queue untouched.
echo "== Executables"
for v in $VARIANTS; do
  dir="$BATCH/$v"
  mkdir -p "$dir"
  [ -e "$dir/grackle_data" ] || ln -s "$CALIB/grackle_data" "$dir/grackle_data"
  [ -e "$dir/star_tables" ] || ln -s "$CALIB/star_tables" "$dir/star_tables"
  mkdir -p "$CALIB/ICs"
  [ -e "$dir/ICs" ] || ln -s "$CALIB/ICs" "$dir/ICs"
  if [ -x "$dir/Arepo-CALIB" ] && [ -z "${REBUILD:-}" ]; then
    echo "$dir/Arepo-CALIB exists, not rebuilding"
  else
    cp "$SCRIPTS/Config_L6N128_$v.sh" "$dir/Config.sh"
    echo "building $v (log: $dir/build.log)"
    (cd "$dir" && bash "$SCRIPTS/build.sh" "$REPO" > build.log 2>&1) || {
      echo "build of $v failed, nothing submitted; last lines of the log:" >&2
      tail -n 30 "$dir/build.log" >&2
      exit 1
    }
  fi
done

# Initial conditions. The MUSIC2 jobs run one after another, as they share this directory.
echo "== Initial conditions"
IC_64=""
IC_128=""
IC_256=""
previous=""
mkdir -p "$CALIB/MUSIC2_conf"
for n in $SIDES; do
  if [ -f "$CALIB/ICs/calib_L6N$n.hdf5" ] && [ -z "$(queued "music_L6N$n")" ]; then
    echo "$n^3: present"
    continue
  fi
  id=$(queued "music_L6N$n")
  if [ -z "$id" ]; then
    cp "$SCRIPTS/MUSIC2_conf/box_L6N$n.conf" "$CALIB/MUSIC2_conf/"
    id=$(submit --job-name="music_L6N$n" ${previous:+--dependency=afterany:$previous} \
      "$ZOOM/submit_music.sbatch" "MUSIC2_conf/box_L6N$n.conf")
    echo "$n^3: MUSIC2 job $id"
  else
    echo "$n^3: MUSIC2 job $id is already queued"
  fi
  previous="$id"
  eval "IC_$n=$id"
done

echo "== Runs"
for run in $RUNS; do
  v=$(variant "$run")
  n=$(side "$run")
  dir="$BATCH/$v"
  param="param_L6N${n}_$run.txt"
  if [ -n "$(queued "calib_$run")" ]; then
    echo "$run: already in the queue, skipped"
    continue
  fi
  cp "$SCRIPTS/$param" "$SCRIPTS/output_list_z2.txt" "$dir/"
  mkdir -p "$dir/logs"   # Slurm does not create the directory for its own output files
  cd "$dir"
  script="$ZOOM/submit_zoom_hydro.sbatch"
  if [ "$n" = 256 ]; then
    # A full node. Setonix can refuse --ntasks-per-node at this size ("Requested node configuration is not
    # available", see Pawsey's known issues), so ask for total tasks, with a copy of the job script that has no
    # --ntasks-per-node line of its own.
    script="$dir/submit_full_node.sbatch"
    sed '/^#SBATCH --ntasks-per-node/d' "$ZOOM/submit_zoom_hydro.sbatch" > "$script"
    request="--nodes=1 --ntasks=128 --cpus-per-task=1 --exclusive"
    jobs=$JOBS_256
  else
    request="--ntasks-per-node=64"
    jobs=$JOBS_128
  fi
  # The first job waits for MUSIC2 to succeed; each later one continues from the restart files of the one before.
  eval "ic=\$IC_$n"
  dependency="${ic:+afterok:$ic}"
  ids=""
  for ((i = 0; i < jobs; i++)); do
    # $request is left unquoted on purpose: it holds several options.
    id=$(submit --job-name="calib_$run" $request --export=ALL,EXEC="$dir/Arepo-CALIB" \
      ${dependency:+--dependency=$dependency} "$script" "$param" 2)
    ids="$ids $id"
    dependency="afterany:$id"
  done
  echo "$run ($n^3, $v): jobs$ids"
  cd "$CALIB"
done

echo "Outputs: $BATCH/<executable>/output_L6_<run>. Job logs: $BATCH/<executable>/logs."
