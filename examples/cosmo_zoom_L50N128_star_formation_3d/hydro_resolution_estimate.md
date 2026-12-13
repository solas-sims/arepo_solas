# Which resolution can the dwarf zoom run with hydrodynamics?

30 November 2026. Extrapolation, not a measurement of a zoom: no hydrodynamic zoom has been timed.
Script: `estimate_hydro_cost.py`. Uncertainty a factor of about 3 either way, possibly more for levels 14 and 15.

## Measured (1 Mpc/h box `L1h_c3_jf8_fbstoch`, 9.5e3 Msun cells, 4.2 million elements, 64 tasks, to z = 9)

- 8,665 s, 154 core-h, 40,621 sync points.
- After z = 12, 64% of the time went on 25,298 sync points at timebin 11 (about 7,200 yr), 0.137 s each, with only
  about 800 particles and 12 gas cells in that bin at the end.
- A gas cell was in bin 11 or shorter at 95% of sync points, so gas cells as well as star particles demand these steps.
  Inferred cause (cells not checked individually): the shortened step of a star's host cell before each supernova
  (`SN_LeadTime` = 40 Myr).
- Star particles are held to `STAR_MAX_TIMESTEP_MYR` (default 0.01) while any star above 2 Msun is alive, which can be
  several hundred Myr. `Config_dwarf_hydro.sh` does not set it.

## Assumptions

- Pre-supernova step = 7,200 yr x (cell mass / 9.5e3 Msun)^(5/6) (signal speed ~ m^-1/2, cell radius ~ m^1/3, same
  density; higher densities at finer resolution would shorten it further).
- One such step active at all times from z = 20 (pessimistic if star formation is intermittent).
- Seconds per short step: 0.14 / 0.17 / 0.30 / 0.5 on 32 / 128 / 512 / 2048 tasks (only the first is near the measurement).
- All other work = 5 x the dark-matter-only cost (guess).

## Estimate (core-hours)

| Level | Gas cell (Msun) | Tasks | to z = 6 | to z = 0 |
|---|---|---|---|---|
| 12 | 3.7e4 | 32 | 80 - 160 | 900 - 2,500 |
| 13 | 4.6e3 | 128 | 1,600 | 2e4 |
| 14 | 580 | 512 | 5e4 | 8e5 |
| 15 | 72 | 2048 | 2e6 | 3e7 |

Level 12 range: star step limit raised above the pre-supernova step, or left at 0.01 Myr.
Check: the box rate after z = 12 (540 core-h per Gyr) gives about 7,000 core-h to z = 0, between levels 12 and 13.

## What each level resolves (stellar mass of 3e6 Msun assumed, uncertain by about 10x)

| Level | Star particles | DMO convergence radius (physical kpc) |
|---|---|---|
| 12 | 80 | 1.7 |
| 13 | 650 | 0.7 |
| 14 | 5,000 | 0.3 (extrapolated) |
| 15 | 40,000 | not estimated |

The feedback model has been run at 8.6e4 Msun (AGORA disc) and 9.5e3 Msun (box). Supernova remnants stay unresolved at
level 14 for densities above about 1 cm^-3 (shell-formation mass ~1,700 Msun at 1 cm^-3, Kim & Ostriker 2015, quoted from
memory). The build has no radiation feedback.

## To replace the estimate with measurements

Level 12 and level 13 to z = 6 with `STAR_MAX_TIMESTEP_MYR=0.1`; compare cpu.txt and timebins.txt with the table.
Compare star formation history against a 0.01 Myr run at level 12.
