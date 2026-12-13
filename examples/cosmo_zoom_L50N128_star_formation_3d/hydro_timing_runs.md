# Hydrodynamic timing runs: levels 12 and 13 to z = 6

Build from a checkout of `main` that includes the zoom code. Two errors in builds made before 30 November 2026 (Grackle
densities 1/h^4 = 4.8 times too high, and `grackle_guard` stopping a run on correct heating) are fixed there, so results
from earlier builds should not be used for physics. `main` also has other changes since the builds used for earlier
tests, so do not compare results between the two directly. Submit step 4 only once the level-11 test agrees with the
values in step 3.

Purpose: replace the guesses in `hydro_resolution_estimate.md` with measured costs. The earlier cost estimates came
from a box run with the density error.

## 0. If earlier output exists on Setonix

The submit script restarts from any restart files it finds, so move earlier output aside:

```bash
for d in output_hydro_L11_test output_hydro_L12 output_hydro_L12_dt001 output_hydro_L13; do [ -d "$d" ] && mv "$d" "${d}_densbug"; done
```

## 1. Copy to the run directory (from this folder, on the Mac)

```bash
rsync -av Config_dwarf_hydro.sh build_zoomhydro.sh submit_zoom_hydro.sbatch get_tables.sh param_void1_g4_hydro_L11_test.txt param_void1_g4_hydro_L12.txt param_void1_g4_hydro_L12_dt001.txt param_void1_g4_hydro_L13.txt output_list_hydro.txt output_list_hydro_test.txt check_hydro_start.py analyse_hydro_timing.py <username>@setonix.pawsey.org.au:/scratch/<project>/<username>/CosmoZoom/
```

The commands below run in that directory on Setonix.

## 2. Tables, ICs and both executables

```bash
bash get_tables.sh
```

The test needs the level-11 second-order ICs, `ICs/L50_z99_void1_g4_2lpt_L11.hdf5`. If that file is absent:

```bash
sbatch --account=<project> submit_music.sbatch MUSIC2_conf/void1_g4_2lpt_L11.conf
```

Build with the 0.1 Myr star step limit (`Arepo-ZOOMHYDRO`), then the 0.01 Myr comparison
(`Arepo-ZOOMHYDRO-dt001`). Replace the repository path, and `<project>` and `<username>` in the commands here.

```bash
bash build_zoomhydro.sh /path/to/arepo_solas
```

```bash
STAR_DT=0.01 bash build_zoomhydro.sh /path/to/arepo_solas
```

## 3. Start-up test (level 11, z = 99 to 39, one-hour CPU limit)

```bash
mkdir -p logs && sbatch --account=<project> --ntasks-per-node=32 submit_zoom_hydro.sbatch param_void1_g4_hydro_L11_test.txt
```

```bash
python check_hydro_start.py output_hydro_L11_test/
```

The z = 98 checks should pass. The script does not check the later values, so compare the high-resolution ones by
eye before step 4:

| z | n_HII/n_H | n_H2/n_H |
|---|---|---|
| 60 | about 2.45e-4 | about 2.7e-6 |
| 40 | about 2.3e-4 | about 2.9e-6 |

The z = 60 values were reproduced by the new build in a small local run; those at z = 40 come from a single-cell
Grackle calculation. The earlier build on Setonix gave an ionised fraction (2.65e-4 at z = 60) unlike the same build
on the Mac (1.80e-4); the cause is unknown, so a mismatch here should be investigated and not run past.

## 4. Level 12, both executables

```bash
sbatch --account=<project> --ntasks-per-node=32 submit_zoom_hydro.sbatch param_void1_g4_hydro_L12.txt 6
```

```bash
sbatch --account=<project> --ntasks-per-node=32 --export=ALL,EXEC=$PWD/Arepo-ZOOMHYDRO-dt001 submit_zoom_hydro.sbatch param_void1_g4_hydro_L12_dt001.txt 6
```

The final argument, 6, stops the run after the z = 6 snapshot (`snap_008`). Estimated 80 and 160 core-h.

```bash
python analyse_hydro_timing.py output_hydro_L12/ output_hydro_L12_dt001/
```

## 5. Level 13, after looking at level 12

Estimated 1,600 core-h, 13 h on 128 tasks, and possibly three times that. If level 12 costs far more than estimated,
revise before submitting. The second job restarts the first if it runs out of time, and exits at once if z = 6 has
been reached.

```bash
jid=$(sbatch --parsable --account=<project> --ntasks-per-node=128 submit_zoom_hydro.sbatch param_void1_g4_hydro_L13.txt 6) && sbatch --account=<project> --ntasks-per-node=128 --dependency=afterany:$jid submit_zoom_hydro.sbatch param_void1_g4_hydro_L13.txt 6
```

```bash
python analyse_hydro_timing.py output_hydro_L12/ output_hydro_L13/
```

## Continuing past z = 6

Resubmit with the same executable and number of tasks and without the final argument. The parameter files already have
`TimeMax 1`, so the timestep hierarchy is that of a run to z = 0.

## Limits of these runs

- Little star formation is expected in a small halo by z = 6 (not estimated). With few star particles, the 0.1 against
  0.01 Myr comparison cannot separate a real difference from chance.
- Costs to z = 6 say little about how often short steps occur at low redshift.

## What to copy back

For each output directory: `cpu.txt`, `timebins.txt`, `memory.txt`, `sfr.txt`, `parameters-usedvalues`, the snapshots
and `fof_subhalo_tab_*` files, and the job logs from `logs/`.
