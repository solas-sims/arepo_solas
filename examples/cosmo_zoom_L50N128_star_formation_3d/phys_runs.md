# Dwarf zooms with physical values: levels 11 to 14

The calibration boxes form more stars than UniverseMachine infers, mostly in low-mass haloes. These runs ask what the
`void1_g4` dwarf (M200c = 1.6e10 Msun at z = 0 in the dark-matter runs) does when the star formation and feedback
values come from physics, or from the AGORA disc comparison, and none is fitted to galaxies.

| | These runs (`*_phys_*`) | Earlier hydro zooms (`*_hydro_*`) |
|---|---|---|
| Star formation threshold | 10 cm^-3 | 0.1 cm^-3 |
| Efficiency per free-fall time | 0.01 | 0.001 |
| Temperature threshold | 1e4 K | 2e4 K |
| Young-star (Stromgren) heating | yes | no |
| UV background self-shielding | yes | no |
| Stars may form on the Jeans floor | yes | no |

Supernovae go off at each star's table lifetime with the table energy, and the IMF is Chabrier. The build needs a
checkout that includes the continuous-IMF fix.

| Level | Gas cell (Msun) | Star particles for 3e6 Msun of stars | Jeans floor temperature at 10 cm^-3 |
|---|---|---|---|
| 11 | 2.9e5 | about 10 | about 2000 K |
| 12 | 3.6e4 | about 80 | about 600 K |

At level 11 the galaxy is at the limit of what can be resolved: use it to check the set-up and measure the cost. The
resolution comparison that matters is level 12 against level 13 (below).

## Run on Setonix

From a new directory on scratch, with an up-to-date checkout:

```bash
ACCOUNT=<project> bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

This fetches the tables, builds `Arepo-ZOOMPHYS`, makes any missing initial conditions with MUSIC2 and submits two
chained 24 h jobs of 32 tasks per level, stopping at z = 2. Add `ICDIR=/path/to/ICs` to reuse existing initial
conditions, `LEVELS=11` to run one level, or `DRY_RUN=1` to see the `sbatch` commands without submitting.

Neither the run time nor the memory use of these settings has been measured. A higher threshold lets gas reach higher
densities, and so shorter time steps, than in the earlier zooms. If a level has not reached z = 2 when its jobs end,
run the same command again: it continues from the restart files.

## A matched level 11

The level-11 initial conditions above refine a rectangular region about three times the volume of level 12's (it is
the run that `make_region_points.py` builds the region file from), and take in part of a neighbouring halo. `11m` is
level 11 in level 12's region, with the same seeds and the same physics. Use it for the level 11 against 12
comparison:

```bash
ACCOUNT=<project> LEVELS=11m bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

It writes to `output_phys_L11m`.

## Runs with one thing changed

`VARIANTS` sets up the physical run with one change, each in its own output directory (`output_phys_L12_<variant>`).
They are meant for level 12, compared with the physical run `output_phys_L12`.

| Variant | Change | Question |
|---|---|---|
| `nofb` | no winds, supernovae or young-star heating | what the feedback does |
| `nohii` | no young-star heating | how much of that is the heating |
| `sfbox` | threshold 0.1 cm^-3, 0.1% per free-fall time | the old star formation law, now with the continuous IMF |
| `sffire` | threshold 1000 cm^-3, 100% per free-fall time | FIRE-like star formation |
| `sfdyn` | gas must be self-gravitating and collapsing | whether that delays or reduces early star formation |
| `boost` | three times the terminal momentum of unresolved supernovae | whether the large halo is short of momentum |
| `floor` | cells below half the target mass are not split for their volume contrast | how much run time the very light hot cells cost, and whether removing them changes the galaxy |

```bash
ACCOUNT=<project> LEVELS=12 VARIANTS="nofb nohii sfbox sffire sfdyn" bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

Without feedback, dense gas accumulates, so `nofb` may need far shorter time steps and more jobs than the others.

`floor` is about run time. Cells are split when their volume is more than `MaxVolumeDiff` (10) times that of a
neighbour, whatever their mass. Supernova bubbles next to dense gas pass that test, and in the level-14 run at z = 7
most cells with the shortest time steps were hot and held under a twentieth of the target mass. The floor also
coarsens bubble interiors, so compare stellar mass as well as core-hours.

H2-dependent star formation is left out until the clumping it gives on the AGORA disc is understood.

### Momentum test in the large halo

The level-11 run with the rectangular region (`output_phys_L11`) contains a neighbour of M200c = 3.5e10 Msun that had
turned 58% of its baryons into stars by z = 2, while its supernovae delivered their momentum and heat as intended.
`boost` separates two explanations: if its stellar mass falls sharply, the momentum per supernova is the limit; if it
barely changes, the momentum cancels or the gas falls back. It is a test, not a proposed calibration.

```bash
ACCOUNT=<project> LEVELS=11 VARIANTS=boost bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

It writes to `output_phys_L11_boost`. The base run cost about 190 core-hours.

## Level 13

The level-12 dwarf forms four times more stars than the same region at level 11 (`11m`), so level 13 (gas cells of
about 4500 Msun) tests whether the result has converged.

```bash
ACCOUNT=<project> LEVELS=13 NODES=4 NTASKS=64 bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

It makes the initial conditions first and writes to `output_phys_L13`. Level 11 to 12 took the cost to z = 2 from
about 17 to 95 core-hours; expect at least 500 at level 13, perhaps several times that. Memory should fit: level 12
peaked near 720 MB per task on 32 tasks.

## Level 14

Gas cells of about 560 Msun, to see whether the changes from level 12 to 13 (stars, and the gas kept by the main halo)
carry on. **Run it to z = 5 first**, the last redshift with a finished level-13 comparison at the time of writing, and
decide from that whether to go further.

```bash
ACCOUNT=<project> LEVELS=14 NODES=4 NTASKS=64 STOPZ=5 JOBS=3 bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

- **Cost.** Level 13 took about 615 core-hours to z = 5, 18 times level 12. The same step again is about 11,000
  core-hours, or two chained 24 h jobs on 256 tasks. Reaching z = 2 would be 30,000 or more. These are rough.
- **Memory.** `MaxMemSize` is 3000 MB, so 64 tasks per node ask for 192 GB of the ~230 GB. Level 13 used about 850 MB
  per task; level 14 has about eight times the particles. If it runs out, use `NODES=8 NTASKS=32` and raise
  `MaxMemSize` to 6000.
- **Disk.** A level-13 snapshot is 0.7 GB, so expect about 6 GB each at level 14, plus restart files that are larger.
- To continue past z = 5, run the same command with a lower `STOPZ` once the jobs have finished. It restarts from the
  restart files, with the same number of tasks.

## What to compare

- Stellar mass of the central galaxy at z = 2 against UniverseMachine for its halo mass.
- Level 11 against level 12: stellar mass, cold gas mass and the redshift of first star formation.
- The run time and the peak memory, to size level 13.

One halo and one realisation: treat differences of a few tens of per cent as noise.
