# Dwarf zooms with physical values: levels 11 and 12 to z = 2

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
resolution comparison that matters is level 12 against level 13, which is not set up here.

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

```bash
ACCOUNT=<project> LEVELS=12 VARIANTS="nofb nohii sfbox sffire sfdyn" bash /path/to/arepo_solas/examples/cosmo_zoom_L50N128_star_formation_3d/run_zoom_phys.sh
```

Without feedback, dense gas accumulates, so `nofb` may need far shorter time steps and more jobs than the others.

H2-dependent star formation is left out until the clumping it gives on the AGORA disc is understood.
`param_void1_g4_phys_L13.txt` is ready for a level-13 run (`LEVELS=13 NTASKS=128`), which should wait until the
level-12 cost is known.

## What to compare

- Stellar mass of the central galaxy at z = 2 against UniverseMachine for its halo mass.
- Level 11 against level 12: stellar mass, cold gas mass and the redshift of first star formation.
- The run time and the peak memory, to size level 13.

One halo and one realisation: treat differences of a few tens of per cent as noise.
