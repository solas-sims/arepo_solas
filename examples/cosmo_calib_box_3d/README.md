# Calibration boxes at the dwarf zoom's mass resolution

Uniform boxes for tuning star formation and feedback, with the cell mass (3.6e4 Msun in gas), softenings and physics of
the level-12 zoom in `../cosmo_zoom_L50N128_star_formation_3d`, run to z = 4.

| Box | Side (Mpc/h) | Haloes > 5e8 / 2e9 / 1e10 Msun at z = 4 (analytic estimate) | Use |
|---|---|---|---|
| 128^3 | 1.5625 | 25 / 6 / 1 | quick parameter trials |
| 256^3 | 3.125 | 200 / 48 / 8 | confirming the chosen values |
| 256^3 (`_hires`) | 1.5625 | 25 / 6 / 1 | the 128^3 box at 8 times the mass resolution (gas 4.5e3 Msun, dark matter 2.5e4 Msun), same large-scale modes: `param_N256_hires.txt`, `MUSIC2_conf/box_N256_hires.conf`. Not yet run |

The counts are for a region of mean density; a single small box can differ a lot, mostly at high mass.

**Status:** the config builds and a 32^3 stand-in run with `param_N128.txt` reached z = 12 without forming stars. The
initial-condition files have not been run through MUSIC2, and neither box has been run. Time the first 128^3 run before
planning a parameter study.

## Running on Setonix

From a run directory, with `REPO` the path of the checkout:

```bash
cp -r $REPO/examples/cosmo_calib_box_3d/{Config.sh,param_N128.txt,param_N256.txt,output_list.txt,MUSIC2_conf} .
bash $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/get_tables.sh
bash $REPO/examples/cosmo_calib_box_3d/build.sh $REPO
sbatch --account=<project> $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_music.sbatch MUSIC2_conf/box_N128.conf
```

When the initial conditions are written:

```bash
sbatch --account=<project> --ntasks-per-node=64 --export=ALL,EXEC=$PWD/Arepo-CALIB \
  $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_zoom_hydro.sbatch param_N128.txt
```

## Comparing with UniverseMachine

```bash
python $REPO/examples/cosmo_calib_box_3d/smhm.py --plot smhm.png output_N128 [other runs ...]
```

This prints stellar mass against halo mass at the last output (`--snap N` for another), next to Behroozi et al. (2019).
That relation was fitted for halo masses above 10^10.5 Msun. Almost every halo in these boxes is smaller, so the
comparison is with an extrapolation.

To vary a feedback or star formation setting, copy the parameter file, change the value and `OutputDir`, and keep the
initial conditions. UV self-shielding is off (`self_shielding_method = 0` in `src/cooling/grackle.c`); values calibrated
here may need revisiting if it is turned on.
