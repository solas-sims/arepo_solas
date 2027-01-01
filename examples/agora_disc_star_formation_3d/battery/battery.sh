#!/bin/bash
# AGORA isolated-disc feedback battery. Run from an empty directory on scratch (the "battery root"):
#
#   bash <repo>/examples/agora_disc_star_formation_3d/battery/battery.sh setup
#   bash <repo>/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
#
# setup   downloads the ICs and tables, builds one executable per build variant, writes runs/<name>/
# submit  submits one job per run; names after the sbatch options restrict it (e.g. submit --account=X box box_m36k)
# Environment: NTASKS (default 64), SYSTYPE (default Setonix), GRACKLE_DIR,
#              LIST (run list in this directory: battery.txt by default, battery_calib.txt,
#              battery_physical.txt, battery_sfcrit.txt, battery_gaps.txt or battery_bh.txt; give it to setup only)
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

# setup records the list it used, so that submit does not need to be told again
LIST="${LIST:-$(cat list.txt 2> /dev/null || echo battery.txt)}"

runs() { grep -vE '^[[:space:]]*(#|$)' "$HERE/$LIST"; }

# no tuned feedback: supernovae at each star's lifetime at 1x energy, ionising photons from young stars, and
# self-shielding of dense gas against the UV background
physical_config() { cat "$HERE/Config_boxfb.sh"; echo STAR_HII_HEATING; echo GRACKLE_UVB_SELF_SHIELDING=3; }

# tests added to the physical build one at a time (battery_sfcrit.txt): bound and collapsing gas, H2, and both
sf_dynamics() { echo SF_VIRIAL_CRITERION; echo SF_CONVERGING_FLOW; }
sf_h2() { echo SF_H2_DEPENDENT; echo GRACKLE_H2_ON_DUST; }
# the chemistry of sfh2 (H2 formation on dust, dust cooling) with the ordinary star formation law
h2_on_dust() { echo GRACKLE_H2_ON_DUST; }
# H2 formation and dust cooling follow the dust module's evolved dust, starting at 0.4 of the metal mass
sf_dust() { echo DUST; echo GRACKLE_DUST_FIELD; echo DUST_INIT_DTM=0.4; }

# the physical build with one thing changed (battery_gaps.txt)
phys_nofb() { physical_config | grep -vE '^(WINDS|SUPERNOVAE|SN_|STAR_FEEDBACK_DIAGNOSTIC|STAR_MAX_TIMESTEP_MYR|STAR_HII_HEATING)'; }
phys_nohii() { physical_config | grep -v '^STAR_HII_HEATING'; }
phys_noshield() { physical_config | grep -v '^GRACKLE_UVB_SELF_SHIELDING'; }
# the dwarf zoom's gate: gas held at the Jeans floor may form stars although it is hotter than the temperature limit
phys_gate() { physical_config | sed 's/^JEANS_FLOOR_SF_GATE=0/JEANS_FLOOR_SF_GATE=1/'; }

# the cosmological calibration runs from I on: star-forming gas may sit on the Jeans floor, supernovae released together
calib_config() { sed 's/^JEANS_FLOOR_SF_GATE=0/JEANS_FLOOR_SF_GATE=1/' "$HERE/Config_boxfb.sh"; echo SN_SINGLE_RELEASE; }

config_for() {  # build variant -> Config file on stdout
  case "$1" in
    ref)     cat "$EXAMPLE/Config.sh" ;;
    boxfb)   cat "$HERE/Config_boxfb.sh" ;;
    nostoch) grep -v '^SN_STOCHASTIC' "$HERE/Config_boxfb.sh" ;;
    immed)   cat "$HERE/Config_boxfb.sh"; echo STAR_FEEDBACK_IMMEDIATE_DEPOSIT ;;
    nofb)    grep -vE '^(WINDS|SUPERNOVAE|SN_|STAR_FEEDBACK_DIAGNOSTIC|STAR_MAX_TIMESTEP_MYR)' "$HERE/Config_boxfb.sh" ;;
    onedump)    calib_config ;;
    physical)   physical_config ;;
    physnofb)   phys_nofb ;;
    nohii)      phys_nohii ;;
    noshield)   phys_noshield ;;
    gate)       phys_gate ;;
    sfdyn)      physical_config; sf_dynamics ;;
    h2dust)     physical_config; h2_on_dust ;;
    sfh2)       physical_config; sf_h2 ;;
    sfboth)     physical_config; sf_dynamics; sf_h2 ;;
    sfdust)     physical_config; sf_dynamics; sf_h2; sf_dust ;;
    onedump_e2) calib_config; echo SN_ENERGY_BOOST=2 ;;
    onedump_e4) calib_config; echo SN_ENERGY_BOOST=4 ;;
    onedump_z)  calib_config; echo SN_ENERGY_BOOST_METALLICITY ;;
    bh_bondi)   physical_config; sf_h2; printf 'BLACKHOLES\nBONDI_ACCRETION\nBH_THERMAL_FEEDBACK\n' ;;
    bh_torque)  physical_config; sf_h2; printf 'BLACKHOLES\nTORQUE_ACCRETION\nBH_THERMAL_FEEDBACK\n' ;;
    bh_adp)     physical_config; sf_h2; printf 'BLACKHOLES\nADP_ACCRETION\nBH_THERMAL_FEEDBACK\n' ;;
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
  [ -f "$HERE/$LIST" ] || { echo "run list $HERE/$LIST not found" >&2; exit 1; }
  mkdir -p inputs/data bin runs
  echo "$LIST" > list.txt
  (cd inputs && bash "$EXAMPLE/get_ics.sh" && bash "$EXAMPLE/get_tables.sh" &&
    bash "$REPO/examples/cosmo_zoom_L50N128_star_formation_3d/get_tables.sh")
  cp "$REPO/data/TREECOOL_ep" inputs/data/
  if [ "$SYSTYPE" = Setonix ]; then
    set +u
    module load gsl/2.8 fftw/3.3.10 hdf5/1.14.5-parallel-api-v112
    set -u
    export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:-}:/usr/lib64/pkgconfig"
  fi
  # self-shielding needs a table with photoionisation cross sections (uses h5copy, hence after the modules)
  if runs | grep -q '_shielding\.h5'; then
    (cd inputs && bash "$REPO/examples/cosmo_calib_box_3d/get_shielding_table.sh")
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
    [[ "$variant" != *nofb ]] ||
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
