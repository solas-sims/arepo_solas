# Calibration boxes at the dwarf zoom's mass resolution

Uniform boxes for tuning star formation and feedback, with the cell mass (3.6e4 Msun in gas), softenings and physics of
the level-12 zoom in `../cosmo_zoom_L50N128_star_formation_3d`, run to z = 4.

| Box | Side (Mpc/h) | Haloes > 5e8 / 2e9 / 1e10 Msun at z = 4 (analytic estimate) | Use |
|---|---|---|---|
| 128^3 | 1.5625 | 25 / 6 / 1 | quick parameter trials |
| 256^3 | 3.125 | 200 / 48 / 8 | confirming the chosen values |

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

## Calibration to z = 2 for a z = 0 run

Six runs of one 6.25 Mpc/h, 128^3 box, at the particle masses of a planned 12.5 Mpc/h, 256^3 run to z = 0 (gas
2.3e6 Msun, dark matter 1.3e7 Msun). One executable does A to D, built with `Config_L6N128.sh`. It differs from `Config.sh` only in
`JEANS_FLOOR_SF_GATE=1`: with cells this massive the Jeans floor is hotter than the star formation temperature limit
above about 100 cm^-3, and without the gate that gas never forms stars.

| Run | Threshold (cm^-3) | Efficiency per free-fall time | Tests |
|---|---|---|---|
| A | 0.13 | 0.05 | baseline |
| B | 0.13 | 0.01 | efficiency |
| C | 1 | 0.05 | threshold |
| D | 0.13 | 0.001 | efficiency of the AGORA disc `box` runs |
| E | 0.13 | 0.05 | A without stellar winds or supernovae |
| F | 0.13 | 0.05 | A with each star particle's supernovae released together at 40 Myr |
| G | 0.13 | 0.05 | A with Stromgren heating by young stars |
| H | 0.13 | 0.05 | F and G together |
| I | 100 | 1.0 | F with star formation only in dense gas |
| J | 100 | 1.0 | I with four times the supernova energy |
| K | 100 | 1.0 | J without the Jeans floor |
| L | 100 | 1.0 | K with Stromgren heating by young stars |

E needs its own executable, from `Config_L6N128_nofb.sh`. `build.sh` always writes `Arepo-CALIB` in the current
directory, so build E in a directory of its own. Its stars return no mass, so compare the mass of stars formed (last
column of `sfr.txt`) with A, not the surviving stellar mass.

From a run directory, with `REPO` the path of the checkout:

```bash
cp -r $REPO/examples/cosmo_calib_box_3d/{param_L6N128_*.txt,output_list_z2.txt,MUSIC2_conf} .
cp $REPO/examples/cosmo_calib_box_3d/Config_L6N128.sh Config.sh
bash $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/get_tables.sh
bash $REPO/examples/cosmo_calib_box_3d/build.sh $REPO
sbatch --account=<project> $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_music.sbatch MUSIC2_conf/box_L6N128.conf
```

When the initial conditions are written, once for each of A, B, C and D (E is below):

```bash
sbatch --account=<project> --ntasks-per-node=64 --export=ALL,EXEC=$PWD/Arepo-CALIB \
  $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_zoom_hydro.sbatch param_L6N128_A.txt
```

For E, from a directory beside the one above (here `calib`), sharing its initial conditions and tables:

```bash
mkdir ../nofb && cd ../nofb
ln -s ../calib/ICs ../calib/grackle_data .
cp $REPO/examples/cosmo_calib_box_3d/{param_L6N128_E.txt,output_list_z2.txt} .
cp $REPO/examples/cosmo_calib_box_3d/Config_L6N128_nofb.sh Config.sh
bash $REPO/examples/cosmo_calib_box_3d/build.sh $REPO
sbatch --account=<project> --ntasks-per-node=64 --export=ALL,EXEC=$PWD/Arepo-CALIB \
  $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_zoom_hydro.sbatch param_L6N128_E.txt
```

F also needs its own executable, from `Config_L6N128_onedump.sh` (`SN_SINGLE_RELEASE`), in the same way:

```bash
mkdir ../onedump && cd ../onedump
ln -s ../calib/ICs ../calib/grackle_data ../calib/star_tables .
cp $REPO/examples/cosmo_calib_box_3d/{param_L6N128_F.txt,output_list_z2.txt} .
cp $REPO/examples/cosmo_calib_box_3d/Config_L6N128_onedump.sh Config.sh
bash $REPO/examples/cosmo_calib_box_3d/build.sh $REPO
sbatch --account=<project> --ntasks-per-node=64 --export=ALL,EXEC=$PWD/Arepo-CALIB \
  $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_zoom_hydro.sbatch param_L6N128_F.txt
```

F delays all supernovae from a particle to 40 Myr, so compare both the mass formed and its history with A. A particle's
held supernovae survive a restart from restart files (not tested), but not a restart from a snapshot.

G also needs its own executable, from `Config_L6N128_hii.sh` (`STAR_HII_HEATING`), in the same way:

```bash
mkdir ../hii && cd ../hii
ln -s ../calib/ICs ../calib/grackle_data ../calib/star_tables .
cp $REPO/examples/cosmo_calib_box_3d/{param_L6N128_G.txt,output_list_z2.txt} .
cp $REPO/examples/cosmo_calib_box_3d/Config_L6N128_hii.sh Config.sh
bash $REPO/examples/cosmo_calib_box_3d/build.sh $REPO
sbatch --account=<project> --ntasks-per-node=64 --export=ALL,EXEC=$PWD/Arepo-CALIB \
  $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_zoom_hydro.sbatch param_L6N128_G.txt
```

The `STAR_HII:` lines in the log give the ionising photons emitted and the share spent; the rest are dropped.

H, F and G together, needs its own executable from `Config_L6N128_hii_onedump.sh` (both flags), built and submitted as
above in a directory `../hii_onedump`, with `param_L6N128_H.txt`. Compare H with F, to see what the heating adds when
nothing but winds has disturbed the gas before the single release.

I uses F's executable: run it from `../onedump` with `param_L6N128_I.txt` (no new build). Compare it with F. Gas has to
reach a much higher density before it forms stars, so expect shorter time steps and a longer run.

J needs its own executable, from `Config_L6N128_boost.sh` (`SN_ENERGY_BOOST=4`), built and submitted as F's is in a
directory `../boost`, with `param_L6N128_J.txt`. Compare it with I. A factor of 4 is the top of the range COLIBRE adopts;
it is here to show how star formation responds to supernova strength.

K and L remove the Jeans floor, so each needs its own executable: `Config_L6N128_nofloor.sh` in a directory `../nofloor`
with `param_L6N128_K.txt`, and `Config_L6N128_nofloor_hii.sh` in `../nofloor_hii` with `param_L6N128_L.txt`, built and
submitted as F's is. Compare K with J, and L with K. Without the floor the cells cannot resolve the Jeans length of cold
dense gas: expect some artificial fragmentation and possibly much shorter time steps.

### Formulating the parameters (runs M to U)

Runs built from J (Jeans floor on, threshold 100 cm^-3, efficiency 100%, single supernova release, no HII heating),
changing one thing at a time. Run I is the 1x supernova energy point and J the 4x point.

| Run | Particles per side | SN energy | Differs from J / N | Executable (`Config_L6N128_*.sh`) | Directory |
|---|---|---|---|---|---|
| M | 128 | 4x | J with UV self-shielding | `boost_shield` | `../shield` |
| N | 128 | 2x | - | `boost2` | `../boost2` |
| O | 128 | 2x | N with threshold 10 cm^-3 | `boost2` | `../boost2` |
| P | 128 | 2x | N with efficiency 10% | `boost2` | `../boost2` |
| Q | 64 | 1x | resolution (cell mass x8) | `onedump` | `../onedump` |
| R | 64 | 2x | resolution (cell mass x8) | `boost2` | `../boost2` |
| S | 64 | 4x | resolution (cell mass x8) | `boost` | `../boost` |
| T | 256 | 2x | resolution (cell mass / 8) | `boost2` | `../boost2` |
| U | 256 | 4x | resolution (cell mass / 8) | `boost` | `../boost` |

**All at once.** `run_batch.sh` does the steps below for every run: tables, the four executables, initial conditions for
64^3 and 256^3, and the job chains, each held until its initial conditions exist. From the `calib` directory, after
pulling the branch:

```bash
ACCOUNT=<project> bash $REPO/examples/cosmo_calib_box_3d/run_batch.sh
```

It works in `../batch_MU`, leaving the directories of runs A to L alone. `RUNS="M N"` limits it to some runs (for
example, M before the rest), and `DRY_RUN=1` builds and sets up but only prints the `sbatch` commands. The script has
been tried here with stand-ins for `make` and Slurm, not on Setonix.

**Order.** Run M first and compare it with J: if self-shielding changes the answer, I and J need repeating with it
before the others are built on them. N comes next. O and P are set at 2x; if another boost fits better, change
`Config_L6N128_boost2.sh`'s value for them. Likewise move T and U if the best boost at 64 and 128 is not between 2x and 4x.

**Targets.** Fit to central stellar mass at M200 = 10^10.5 to 10^11.5 Msun at z = 3 and 2, against UniverseMachine.
Check, without tuning to them, the star formation history, halo gas fractions and the Kennicutt-Schmidt relation.
The aim is the energy boost that fits at each resolution, then its dependence on gas cell mass (about 1.8e7, 2.3e6 and
2.8e5 Msun).

**Caveat for the resolution series.** The Jeans floor scales as m^(2/3), so at 64^3 it is four times hotter than at
128^3 (of order 4e4 K at 100 cm^-3). Gas may rarely reach the threshold there for numerical reasons; if Q to S form few
stars, that is a limit of a fixed threshold, not a measure of feedback.

Initial conditions for 64^3 and 256^3 have the same large-scale modes as the 128^3 box. In the `calib` directory
(MUSIC2 builds them; 256^3 has not been tried):

```bash
for n in 64 256; do sbatch --account=<project> $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_music.sbatch MUSIC2_conf/box_L6N$n.conf; done
```

(copy `MUSIC2_conf/box_L6N64.conf` and `box_L6N256.conf` there first). Each new executable is built as F's is, for
example for N:

```bash
mkdir ../boost2 && cd ../boost2
ln -s ../calib/ICs ../calib/grackle_data ../calib/star_tables .
cp $REPO/examples/cosmo_calib_box_3d/{param_L6N128_[NOP].txt,param_L6N64_R.txt,param_L6N256_T.txt,output_list_z2.txt} .
cp $REPO/examples/cosmo_calib_box_3d/Config_L6N128_boost2.sh Config.sh
bash $REPO/examples/cosmo_calib_box_3d/build.sh $REPO
sbatch --account=<project> --ntasks-per-node=64 --export=ALL,EXEC=$PWD/Arepo-CALIB \
  $REPO/examples/cosmo_zoom_L50N128_star_formation_3d/submit_zoom_hydro.sbatch param_L6N128_N.txt
```

M also needs the cooling table with cross sections. In `../shield`, before submitting:

```bash
module load hdf5/1.14.5-parallel-api-v112
bash $REPO/examples/cosmo_calib_box_3d/get_shielding_table.sh
```

`grackle_data` there is a link to `../calib/grackle_data`, so the new table is written beside the original, which is not
changed. For 256^3 use a full node (`run_batch.sh` shows how: `--ntasks-per-node=128` was refused on Setonix) and expect to resubmit from restart files
(`sbatch --dependency=afterany:<jobid> ...`); its run time and memory use have not been measured. The 64^3 and 256^3
runs keep `PMGRID=256`.

### Supernova boost that depends on metallicity (runs V and W)

At z = 2 run M matches the few most massive galaxies, but those in haloes of 10^10.5 to 10^11 Msun are still several
times too massive. Their stars are more metal-poor, so `SN_ENERGY_BOOST_METALLICITY` multiplies each star particle's
supernova energy by a factor set by the metallicity Z it was born with:

    factor = rich + (poor - rich) / (1 + (Z / pivot)^slope)

| Run | `SN_BoostMetalPoor` | `SN_BoostMetalRich` | `SN_BoostPivotZsun` | `SN_BoostSlope` |
|---|---|---|---|---|
| V | 8 | 2 | 0.02 | 1 |
| W | 16 | 2 | 0.02 | 1 |

Both are N otherwise, built with `Config_L6N128_zboost.sh`, so one executable serves them and other values:

```bash
ACCOUNT=<project> RUNS="V W" bash $REPO/examples/cosmo_calib_box_3d/run_batch.sh
```

The pivot is set from the metallicities in these runs (median birth metallicity of stars in the most massive haloes a few
hundredths to 0.2 solar), so it is not a value to carry to a code or resolution with different enrichment. Stronger
feedback also lowers metallicity, which raises the factor again; compare the metallicities as well as the masses.

Compare with `python smhm.py --plot smhm_z2.png output_L6_A output_L6_B output_L6_C output_L6_D output_L6_E output_L6_F output_L6_G output_L6_H output_L6_I output_L6_J output_L6_K output_L6_L`, looking at haloes above
10^10.5 Msun, where UniverseMachine is fitted. A box this small has few massive haloes.

### Low efficiency at a threshold of 1 cm^-3 (run X)

Run X is run I with `NumberDensThreshold` 1 and `StarFormationEfficiency` 0.01. It follows the AGORA disc with its gas
cells merged to the 128^3 box's mass (`examples/agora_disc_star_formation_3d/battery`, `disc_I_m2m3_n1_sfe01`). There,
at 1x energy, stars formed steadily at about 2 M_sun/yr with no early burst, 0.6 of the Kennicutt (1998) prediction
at 489 Myr. This has not been run in a box.

```
ACCOUNT=<project> RUNS="X" REBUILD=1 bash $REPO/examples/cosmo_calib_box_3d/run_batch.sh
```

`REBUILD=1` matters: an `onedump` executable already built in `batch_MU` (for run Q) would otherwise be reused,
without later fixes to the code. Do not rebuild while run Q is queued or running.
