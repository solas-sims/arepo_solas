# Jeans floor in the dwarf zooms: provisional choice, to be assessed

Status (29 November 2026): the hydro configs use the floor from the 1 Mpc/h box run (`JEANS_FLOOR_MODE=1`,
`JEANS_FLOOR_NCELLS=8`, `JEANS_FLOOR_NH_MIN=0.1`) restricted by `JEANS_FLOOR_COLLAPSED_ONLY`. Chris Power chose the
restriction on the condition that we come back and assess what is correct.

## What the floor does

The floor is the specific internal energy at which the Jeans mass equals `NCELLS` cell masses,
u_floor proportional to m_cell^(2/3) rho^(1/3). In mode 1 gas below it is raised to it and is not passed to the
cooling solver.

## What went wrong without the restriction

The mean hydrogen density is 0.19 cm^-3 at z = 99 and exceeds 0.1 cm^-3 above z of about 80. Floor temperature of
mean-density gas at z = 99:

| Cell | Gas mass (Msun/h) | Floor temperature |
|---|---|---|
| level 14 | 3.8e2 | 9 K |
| level 13 | 3.1e3 | 38 K |
| level 12 | 2.5e4 | 150 K |
| level 11 | 2.0e5 | 600 K |
| level 8 (background) | 1.0e8 | 4e4 K |
| level 6 (background) | 6.4e9 | 6e5 K |
| 1 Mpc/h box | 6.4e3 | 60 K |

The expected gas temperature at z = 99 is about 165 K. A level 5 to 7 test showed the floor setting the temperature of
the whole gas at the first output; without the floor the gas started at 163 K.

## What the restriction does

Floor only cells that (i) exceed 0.1 cm^-3, (ii) in comoving runs exceed `CritOverDensity` (57.7) times the mean
baryon density, the same threshold star formation uses, and (iii) are high-resolution cells
(`AllowRefinement != 0`).

## Open questions

1. **Minihaloes at high redshift.** At z = 30, 57.7 times the mean density is about 0.3 cm^-3, so collapsed gas in the
   first haloes is floored. The floor temperature depends on resolution (a factor of 4 per level), so it may delay H2
   cooling and the first star formation at levels 11 and 12 and not at 14.
2. **Convergence.** Because the floor changes by a factor of 4 per level, level-to-level differences mix resolution with
   the floor. A floor fixed in physical units across the ladder would separate the two, at the cost of leaving the
   Jeans mass unresolved at low levels.
3. **Heating versus pressure.** The floor adds real thermal energy, which the gas keeps after it leaves the floored
   regime. A pressure floor that does not enter the energy used for cooling, or the polytropic floor of mode 2, avoids
   that.
4. **Number of cells.** 8 cell masses is below the usual Truelove requirement of four cells per Jeans length (33 cell
   masses). It was set in the box tests and has not been assessed at these resolutions.
5. **Threshold.** 0.1 cm^-3 equals the star formation density threshold. For cells of 4e2 to 3e3 Msun/h a much higher
   density threshold may be appropriate for both.

## Tests that would decide it

- Level 11 and 12 hydro to z of about 6 with: this floor; no floor; mode 2; and 33 cells. Compare the cold gas mass,
  the redshift of first star formation, the stellar mass and the fraction of dense gas sitting on the floor.
- Level 11, 12 and 13 with the floor fixed to its level-12 value in physical units.
- Check the star formation and floor diagnostics in the log for how much energy the floor injects.
