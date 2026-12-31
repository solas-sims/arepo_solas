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

## Black hole runs (`battery_bh.txt`)

A central black hole with accretion and thermal feedback, on the `box` settings at 1% star formation efficiency. The
control without a black hole, `box_sfe01`, is included. Use a new battery root (existing executables are
reused). Setting up needs `python3` with `h5py` and `numpy` (`add_central_bh.py` writes one initial-conditions file
per black hole mass).

```bash
RUNLIST=battery_bh.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
RUNLIST=battery_bh.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
```

| run | accretion | black hole mass [Msun] |
|---|---|---|
| `box_sfe01` | none (control) | none |
| `bh_bondi`, `_m1e6`, `_m1e7` | Bondi, capped at Eddington | 4e6, 1e6, 1e7 |
| `bh_torque`, `_m1e6`, `_m1e7` | gravitational torque, capped at 10 x Eddington | same |
| `bh_adp`, `_m1e6`, `_m1e7` | accretion disc particle, capped at Eddington | same |
| `bh_adp_tv10`, `_tv1000` | as `bh_adp` with a reservoir timescale of 10 Myr and 1 Gyr | 4e6 |
| `bh_bondi_nofb` | as `bh_bondi` with `Epsilon_f = 0` | 4e6 |
| `bh_bondi_cont` | as `bh_bondi` with feedback released every step (`BhThermalDeltaT = 0`) | 4e6 |

Parameters are in `param_bh.txt`, `param_bh_torque.txt` and `param_bh_adp.txt`. None of them is calibrated.

* **Position.** Each step the black hole moves to the centre of mass of all matter within `BhRepositionRadius`.
* **Feedback.** Thermal only. Energy is stored until it can heat the gas within the kernel by `BhThermalDeltaT`, then
  shared by mass.
* **Bondi** uses the kernel-averaged density, sound speed and relative velocity, with no boost factor. The Bondi
  radius is not resolved.
* **Torque** follows equation 1 of Angles-Alcazar et al. (2017): stars are types 2, 3 and 4 within the kernel, and the
  disc is the co-rotating minus the counter-rotating mass. `Epsilon_T = 0.1` should be checked against the literature.
* **Accretion disc particle** (Power, Nayakshin & King 2011). Gas within `ADP_Racc` leaves the mesh on its free-fall
  time there into a reservoir, which drains to the black hole on `ADP_tvisc` (100 Myr). `ADP_tcap = 0` passes gas
  straight through the optional capture stage, so `adp_reservoir` stays zero and the reservoir is logged as `adp_disc`.
  It is in `blackholes.txt` and restart files but not snapshots, so add it when checking mass conservation.

`output/blackholes.txt` has one line per active black hole per step, in code units:

```
time ID mass x y z kernel_radius kernel_gas_mass dt mdot mdot_eddington energy_released energy_stored adp_reservoir adp_disc torque_disc_fraction
```

(Mass excludes the accretion disc particle's reservoir and disc. `energy_stored` and `energy_released` include
`Epsilon_f`.) Jets are not part of these runs.
