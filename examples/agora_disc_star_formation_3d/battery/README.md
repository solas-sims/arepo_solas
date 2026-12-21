# AGORA disc feedback battery

Tests the star formation and feedback settings of the cosmological box and dwarf zoom on the AGORA isolated disc,
where the Kennicutt-Schmidt relation gives something to compare against. Written for Setonix.

## Runs (`battery.txt`)

| run | differs from `box` in |
|---|---|
| `ref` | the AGORA example as committed (its own build options and parameters) |
| `box` | box and zoom settings, the IC's cell mass (8.6e4 M_sun target) |
| `box_m36k` | target cell mass 3.6e4 M_sun, as in the box |
| `box_m7k` | target cell mass 7.1e3 M_sun, about FIRE-2 Milky Way resolution |
| `box_sfe01` | efficiency per free-fall time 0.01 |
| `box_dense` | density threshold 5 cm^-3, temperature limit 1e4 K |
| `box_lead3` | `SN_LeadTime` 3 Myr |
| `box_nostoch` | no `SN_STOCHASTIC_THERMAL` |
| `box_immed` | `STAR_FEEDBACK_IMMEDIATE_DEPOSIT` |
| `box_nofb` | no winds or supernovae |
| `box_sfe01_nofb` | efficiency 0.01 and no winds or supernovae; the partner of `box_sfe01` |
| `box_fire` | FIRE-like star formation: density threshold 1000 cm^-3, efficiency 1 per free-fall time |
| `box_m36k_fire` | `box_fire` at target cell mass 3.6e4 M_sun |
| `box_m7k_fire` | `box_fire` at 7.1e3 M_sun, near the 4.5e3 M_sun of the 8x calibration box; as slow as `box_m7k` |
| `box_fire_nofb` | `box_fire` with no winds or supernovae |

The example sets `ActivePartFracForNewDomainDecomp` to 0.2 rather than the code default of 0.01. With 0.01, `box`
decomposed on about 15% of steps and the decompositions took 17% of the run time. In tests of `box` to 489 Myr, 0.2
reduced wall time by 14% (0.1 by 17%). Stars formed, the Kennicutt-Schmidt relation, the gas images and mass
conservation agreed within the run-to-run scatter (stars formed differed by +1% at 0.2 and -15% at 0.1, with no trend).
Only `box` was tested at 0.2.

The IC's disc cells are finer than the example's target (median about 1e4 M_sun), so most runs merge cells towards
their target in the first tens of Myr. `box_m7k` has about 1.3 million active gas cells and is far slower than the
rest: allow two 24 h jobs.
Gas, stars and dark matter are all softened at the AGORA 80 pc (`MinimumComovingHydroSoftening 0.08` for the gas).
Runs set up before 2026-12-16 used a 1 kpc gas minimum, except `box_soft` and `box_sfe01_soft`, which are the present
`box` and `box_sfe01`: do not mix the two sets in one comparison. The disc starts at 0.1 solar metallicity, so the
battery says nothing about primordial gas.

## One change applied to every run, including `ref`

`MinVolume` is set to 1e-9 kpc^3 (1 pc^3). The example's `param.txt` has `MinVolume 1`, which is 1 kpc^3 in its units:
larger than any disc cell. In the code, cells below half of `MinVolume` are marked for derefinement and cells below
twice `MinVolume` are never split (`src/mesh/criterion_derefinement.c`, `criterion_refinement.c`). This has been read
from the code, not measured in a run.

## Running on Setonix

From an empty directory on scratch:

```bash
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
```

Each job asks for 64 tasks and 24 h. With the 1 kpc gas minimum, runs took 20 to 150 core hours to 489 Myr;
at 80 pc expect two to three times that or more (`box_sfe01` doubled). `box_m7k` takes far longer. To spend less first, submit a subset: `... submit --account=<project> box box_m36k ref`.
A job that runs out of time is continued by submitting that name again.

## Analysis

```bash
python $REPO/examples/agora_disc_star_formation_3d/battery/ks.py runs
```

Gives stellar mass, SFR, offset from Kennicutt-Schmidt, mass loading at 1 and 5 kpc and core hours, at 489 Myr or
the latest snapshot each run has reached (compare the `t_Myr` column before comparing runs).
