#!/bin/bash
# AGORA isolated-disc feedback battery. Run from an empty directory on scratch (the "battery root"):
#
#   bash <repo>/examples/agora_disc_star_formation_3d/battery/battery.sh setup
#   bash <repo>/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
#
# setup   downloads the ICs and tables, builds one executable per build variant, writes runs/<name>/
# submit  submits one job per run; names after the sbatch options restrict it (e.g. submit --account=X box box_m36k)
# Environment: NTASKS (default 64), SYSTYPE (default Setonix), GRACKLE_DIR, RUNLIST (default battery.txt;
#              battery_bh.txt for the black hole runs)
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
EXAMPLE="$(dirname "$HERE")"
REPO="$(cd "$EXAMPLE/../.." && pwd)"
ROOT="$PWD"
SYSTYPE="${SYSTYPE:-Setonix}"
GRACKLE_DIR="${GRACKLE_DIR:-}"      # empty: the Makefile default, ~/software/grackle_solas
NTASKS="${NTASKS:-64}"

# settings of the cosmological box and dwarf zoom, applied to every run except "ref"
BOX="StarFormationEfficiency=0.001 TemperatureThreshold=20000 NumberDensThreshold=0.1 IMF=1 SN_HostShellSweepFrac=0.1 SN_LeadTime=40 GrackleDataFile=./grackle_data/CloudyData_UVB=HM2012_high_density.h5"

RUNLIST="${RUNLIST:-battery.txt}"
runs() { grep -vE '^[[:space:]]*(#|$)' "$HERE/$RUNLIST"; }

config_for() {  # build variant -> Config file on stdout
  case "$1" in
    ref)     cat "$EXAMPLE/Config.sh" ;;
    boxfb)   cat "$HERE/Config_boxfb.sh" ;;
    nostoch) grep -v '^SN_STOCHASTIC' "$HERE/Config_boxfb.sh" ;;
    immed)   cat "$HERE/Config_boxfb.sh"; echo STAR_FEEDBACK_IMMEDIATE_DEPOSIT ;;
    nofb)    grep -vE '^(WINDS|SUPERNOVAE|SN_|STAR_FEEDBACK_DIAGNOSTIC|STAR_MAX_TIMESTEP_MYR)' "$HERE/Config_boxfb.sh" ;;
    bh_bondi)  cat "$HERE/Config_boxfb.sh"; printf 'BLACKHOLES\nBONDI_ACCRETION\nBH_THERMAL_FEEDBACK\n' ;;
    bh_torque) cat "$HERE/Config_boxfb.sh"; printf 'BLACKHOLES\nTORQUE_ACCRETION\nBH_THERMAL_FEEDBACK\n' ;;
    bh_adp)    cat "$HERE/Config_boxfb.sh"; printf 'BLACKHOLES\nADP_ACCRETION\nBH_THERMAL_FEEDBACK\n' ;;
    *) echo "unknown build variant $1" >&2; exit 1 ;;
  esac
}

build() {  # $1 = variant
  local exe="$ROOT/bin/Arepo-$1"
  [ -x "$exe" ] && { echo "$exe exists, not rebuilt"; return; }
  config_for "$1" > "$ROOT/bin/Config_$1.sh"
  echo "building $1 (log: bin/build_$1.log)"
  make -C "$REPO" -j16 CONFIG="$ROOT/bin/Config_$1.sh" BUILD_DIR="$ROOT/bin/build_$1" EXEC="$exe" \
    SYSTYPE="$SYSTYPE" ${GRACKLE_DIR:+GRACKLE_DIR="$GRACKLE_DIR"} OPTIMIZE="-std=c11 -g -O2" > "$ROOT/bin/build_$1.log" 2>&1 ||
    { tail -20 "$ROOT/bin/build_$1.log" >&2; exit 1; }
}

set_param() {  # file key value
  awk -v k="$2" -v v="$3" '$1 == k {print k, v; found = 1; next} {print} END {if (!found) print k, v}' "$1" > "$1.tmp"
  mv "$1.tmp" "$1"
}

setup() {
  mkdir -p inputs/data bin runs
  (cd inputs && bash "$EXAMPLE/get_ics.sh" && bash "$EXAMPLE/get_tables.sh" &&
    bash "$REPO/examples/cosmo_zoom_L50N128_star_formation_3d/get_tables.sh")
  cp "$REPO/data/TREECOOL_ep" inputs/data/
  if [ "$SYSTYPE" = Setonix ]; then
    set +u
    module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
    set -u
    export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:-}:/usr/lib64/pkgconfig"
  fi
  runs | while read -r name variant overrides; do
    build "$variant" < /dev/null
    dir="runs/$name"
    mkdir -p "$dir/output"
    cp "bin/Arepo-$variant" "$dir/Arepo"
    for f in ICs grackle_data star_tables data; do ln -sfn "$ROOT/inputs/$f" "$dir/$f"; done
    cp "$EXAMPLE/param.txt" "$dir/param.txt"
    local_box=""; [ "$name" = ref ] || local_box="$BOX"
    # black hole runs: parameters for the build, and initial conditions with the black hole added
    bh_mass=""
    case "$variant" in
      bh_*)
        while read -r k v _; do
          [ -z "$k" ] || [ "${k#%}" != "$k" ] || set_param "$dir/param.txt" "$k" "$v"
        done < <(cat "$HERE/param_bh.txt"; [ "$variant" != bh_torque ] || cat "$HERE/param_bh_torque.txt";
                 [ "$variant" != bh_adp ] || cat "$HERE/param_bh_adp.txt")
        bh_mass="$(printf '%s\n' $overrides | sed -n 's/^BhMass=//p')"
        overrides="$(printf '%s\n' $overrides | grep -v '^BhMass=' | tr '\n' ' ')"
        ic="ICs/agora_lowres_bh_$bh_mass"
        [ -f "inputs/$ic.hdf5" ] ||
          python3 "$HERE/add_central_bh.py" inputs/ICs/agora_lowres_arepo_ic_without_u-with-grid.hdf5 "inputs/$ic.hdf5" --mass-msun "$bh_mass" < /dev/null
        set_param "$dir/param.txt" InitCondFile "./$ic"
        ;;
    esac
    for kv in TreecoolFile=./data/TREECOOL_ep TimeLimitCPU=86000 MaxMemSize=1750 MinVolume=1e-9 $local_box $overrides; do
      set_param "$dir/param.txt" "${kv%%=*}" "${kv#*=}"
    done
    # Arepo stops on parameters that its build does not register
    [ "$variant" != nofb ] ||
      { grep -vE '^(SN_LeadTime|SN_HostShellSweepFrac|StarTablesFile)[[:space:]]' "$dir/param.txt" > "$dir/param.tmp" && mv "$dir/param.tmp" "$dir/param.txt"; }
  done
  git -C "$REPO" rev-parse HEAD > runs/commit.txt
  echo "set up $(runs | wc -l | tr -d ' ') runs in $ROOT/runs from commit $(cut -c1-8 runs/commit.txt)"
}

submit() {
  local opts=() names=()
  for a in "$@"; do case "$a" in -*) opts+=("$a") ;; *) names+=("$a") ;; esac; done
  [ ${#names[@]} -gt 0 ] || while read -r name _; do names+=("$name"); done < <(runs)
  for n in "${names[@]}"; do
    (cd "runs/$n" && sbatch ${opts[@]+"${opts[@]}"} --job-name="agora_$n" --ntasks-per-node="$NTASKS" "$HERE/run.sbatch")
  done
}

case "${1:-}" in
  setup)  setup ;;
  submit) shift; submit "$@" ;;
  *) sed -n '2,10p' "$0"; exit 1 ;;
esac
