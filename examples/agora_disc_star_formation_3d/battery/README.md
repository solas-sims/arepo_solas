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

## Box calibration settings on the disc (`battery_calib.txt`)

Puts the parameters being fitted in the cosmological box on a disc with far finer cells. From another empty directory:

```bash
LIST=battery_calib.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project> disc_I disc_N disc_J disc_V disc_W
```

| run | cell mass target (M_sun) | supernova energy |
|---|---|---|
| `disc_I`, `disc_N`, `disc_J` | 8.6e4 | 1x, 2x, 4x |
| `disc_V`, `disc_W` | 8.6e4 | metallicity-dependent, 8x or 16x falling to 2x |
| `disc_I_m7k`, `disc_J_m7k` | 7.1e3 | 1x, 4x |
| `disc_I_m290k`, `disc_J_m290k` | 2.9e5, as the 256^3 box | 1x, 4x |
| `disc_I_m2m3`, `disc_J_m2m3` | 2.3e6, as the 128^3 box | 1x, 4x |
| `disc_I_m2m3_n1`, `disc_J_m2m3_n1` | 2.3e6, threshold 1 cm^-3 | 1x, 4x |
| `disc_I_m2m3_n1_sfe01`, `disc_J_m2m3_n1_sfe01` | 2.3e6, threshold 1 cm^-3, efficiency 1% | 1x, 4x |

The coarse runs merge the IC's cells (median about 1e4 M_sun) over many steps: in a short test of `disc_J_m2m3` the
disc cells reached a median of about 1.6e6 M_sun after 30 Myr, so compare from then on. Only the gas is degraded: the disc, bulge and halo particles and the 80 pc softening are unchanged. At
2.3e6 M_sun the gas disc has a few thousand cells and its thickness is unresolved, so it shows what the box's resolution
does to these settings, not what the disc does.

The disc starts at 0.1 solar, five times the pivot of V and W, so they begin at about 3x and 4.3x and fall towards 2x as
it enriches: here they test little that the fixed boosts do not. No supernova explodes until star particles are 40 Myr
old, so compare after the first ~50 Myr. These settings have not been run on the disc.

In the first `disc_I_m2m3` and `disc_J_m2m3` runs all new stars formed within about 1 kpc of the centre: at 489 Myr no
gas beyond 2 kpc exceeded about 20 cm^-3, below the threshold of 100. The `_n1` runs test a threshold that the gas reaches.

The `_n1` runs, with 100% efficiency, then formed about 2.7e9 M_sun within 40 Myr, before the first supernovae, at
either energy; the supernovae then cleared the centre of the disc. The `_n1_sfe01` runs lower the efficiency to 1% per
free-fall time, as in the AGORA example.

## Physical values at four metallicities (`battery_physical.txt`)

No parameter here is fitted to galaxies. All four runs use the Chabrier IMF, 1e51 erg per supernova at each star's own
lifetime, stellar winds, ionising photons from young stars (`STAR_HII_HEATING`), the HM2012 UV background with
self-shielding, and, from the AGORA disc comparison (Kim et al. 2016), star formation above 10 cm^-3 at 1% per
free-fall time. The cells are the IC's (8.6e4 M_sun target). They differ only in the starting gas metallicity:

| run | `InitMetallicityinSolar` |
|---|---|
| `phys_Z1em6` | 1e-6 |
| `phys_Z1em2` | 0.01 |
| `phys_Z1em1` | 0.1 |
| `phys_Z1` | 1 |

From an empty directory:

```bash
LIST=battery_physical.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
```

Supernovae enrich the gas, so the runs' metallicities converge with time: record them when comparing. The terminal
momentum of a supernova remnant is held at its 0.01 solar value below that metallicity, so `phys_Z1em6` and
`phys_Z1em2` differ through cooling and the stellar tables but not through that term. The Jeans floor and the
stochastic thermal injection are numerical devices that remain on. When the momentum cap applies, the thermal energy is
not reduced to match; that has not been checked against resolved supernova remnants.

## Which gas forms stars (`battery_sfcrit.txt`)

The physical runs at 0.01 and 1 solar with tests added to the density and temperature gates:

| runs | build | added |
|---|---|---|
| `sfdyn_*` | `SF_VIRIAL_CRITERION`, `SF_CONVERGING_FLOW` | gas must be self-gravitating (virial parameter below 1) and collapsing |
| `sfh2_*` | `SF_H2_DEPENDENT`, `GRACKLE_H2_ON_DUST` | rate multiplied by the H2 fraction; H2 forms on dust |
| `sfboth_*` | all four | |
| `h2dust_*` | `GRACKLE_H2_ON_DUST` | the H2 chemistry and dust cooling of `sfh2_*`, without the H2 factor in the rate |
| `sfdust_*` | all four, `DUST`, `GRACKLE_DUST_FIELD`, `DUST_INIT_DTM=0.4` | H2 forms on the dust the dust module evolves |

The list includes its baselines, `phys_Z1em2` and `phys_Z1`, so that the first ten runs came from one commit; `h2dust_*` were added later. The `SF_TESTS:` log lines give the share of dense, cold cell-steps that
each test lets through and the mass-weighted H2 fraction of the gas that forms stars. The virial parameter uses the
resolved velocity gradients only. No young star emits Lyman-Werner radiation, so H2 near young stars is overestimated.
`GRACKLE_H2_ON_DUST` also turns on dust cooling, so `sfh2_*` differ from the baseline in cooling as well; `h2dust_*`
shows how much of the difference comes from that.

In `sfdust_*` dust starts at 0.4 of the metal mass at both metallicities (metal-poor galaxies are observed to have less),
is made by supernovae, grows in dense gas and is destroyed by shocks and sputtering (`DUST_PHASE1_IMPLEMENTATION.md`).
AGB stars make none, and the metal cooling tables take no account of metals locked in grains.

```bash
LIST=battery_sfcrit.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
```

## Gaps around the physical runs (`battery_gaps.txt`)

Each run changes one thing from the physical run at 0.01 solar (the no-feedback pair also at solar). The baselines are
`phys_Z1em2` and `phys_Z1` from `battery_sfcrit.txt`, which are not repeated.

| run | differs from the physical run in |
|---|---|
| `nofb_Z1em2`, `nofb_Z1` | no winds, supernovae or young-star heating |
| `nohii_Z1em2` | no young-star heating |
| `noshield_Z1em2` | no UV self-shielding |
| `gate_Z1em2` | `JEANS_FLOOR_SF_GATE=1`, as in the dwarf zooms (the disc's physical build has 0) |
| `m36k_Z1em2`, `m290k_Z1em2` | cell mass of the level-12 and level-11 zooms; with the zoom's gate |
| `sfbox_Z1em2` | threshold 0.1 cm^-3, 0.1% per free-fall time |
| `sffire_Z1em2` | threshold 1000 cm^-3, 100% per free-fall time |

Compare the two cell-mass runs with `gate_Z1em2`, not with `phys_Z1em2`, so that only the cell mass differs. The
softening stays at 80 pc. Set up in an empty directory, so that all nine come from one commit:

```bash
LIST=battery_gaps.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
```

## Analysis

```bash
python $REPO/examples/agora_disc_star_formation_3d/battery/ks.py runs
```

Gives stellar mass, SFR, offset from Kennicutt-Schmidt, mass loading at 1 and 5 kpc and core hours, at 489 Myr or
the latest snapshot each run has reached (compare the `t_Myr` column before comparing runs).

## Black hole runs (`battery_bh.txt`)

A central black hole with accretion and thermal feedback on the physical set-up with its H2 test (`sfh2` in
`battery_sfcrit.txt`): the star formation rate is multiplied by the H2 fraction and H2 forms on dust. Use a new, empty
battery root. Setting up needs `python3` with `h5py` and `numpy` (`add_central_bh.py` writes one initial-conditions
file per black hole mass).

```bash
LIST=battery_bh.txt bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh setup
bash $REPO/examples/agora_disc_star_formation_3d/battery/battery.sh submit --account=<project>
```

| runs | accretion | black hole mass [Msun] |
|---|---|---|
| `ctrl_Z1`, `ctrl_Z1em2` | none (controls) | none |
| `bh_bondi`, `bh_torque`, `bh_adp` at `_Z1` and `_Z1em2` | Bondi, gravitational torque (capped at 10 x Eddington), accretion disc particle (others capped at Eddington) | 4e6 |
| `bh_*_m1e6_Z1`, `bh_*_m1e7_Z1` | the same three | 1e6, 1e7 |
| `bh_adp_tv10_Z1`, `bh_adp_tv1000_Z1` | accretion disc particle with a reservoir timescale of 10 Myr and 1 Gyr | 4e6 |
| `bh_bondi_nofb_Z1` | Bondi with `Epsilon_f = 0` | 4e6 |
| `bh_bondi_cont_Z1` | Bondi with feedback released every step (`BhThermalDeltaT = 0`) | 4e6 |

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
