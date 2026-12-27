/*
 * Checks the IMFs of src/stars/star_particle.c, using the code's own mass bins and integrals.
 *
 *   - each IMF is continuous at its break (1 Msun Chabrier, 0.5 Msun Kroupa);
 *   - the stars in the bins of one solar mass of stars add up to one solar mass;
 *   - the number of core-collapse supernova progenitors and the mass in stars above 8 Msun match the values for a
 *     continuous IMF from 0.1 to 120 Msun.
 *
 * Run with test_imf.sh, which builds this against star_particle.c.
 */
#include <math.h>
#include <stdio.h>

#include "../main/proto.h"
#include "../stars/star_particle.h"

struct test_globals All;

double get_random_number_aux(void) { return 0.5; } /* unused: nothing is sampled here */

static int Failures = 0;

static void check(const char *what, double value, double expected, double tolerance)
{
  const int ok = fabs(value - expected) <= tolerance;

  printf("  %-4s %-44s %10.5f  (expected %g +- %g)\n", ok ? "ok" : "FAIL", what, value, expected, tolerance);
  Failures += !ok;
}

int main(void)
{
  /* reference values: integrals of the continuous IMFs between 0.1 and 120 Msun, computed separately */
  const struct
  {
    const char *name;
    int type;
    double m_break, sn_per_100msun, fraction_above_8;
  } cases[] = {{"Kroupa", 0, 0.5, 1.111, 0.221}, {"Chabrier", 1, 1.0, 1.179, 0.234}};

  for(int c = 0; c < 2; c++)
    {
      All.IMF = cases[c].type;
      printf("%s\n", cases[c].name);

      check("jump at the break (above / below)",
            imf_popii(cases[c].m_break * (1 + 1e-9)) / imf_popii(cases[c].m_break * (1 - 1e-9)), 1.0, 1e-6);

      setup_mass_bins(POPII);
      setup_imf_integrals(POPII);

      double mass = 0, n_sn = 0, mass_above_8 = 0;

      for(int i = 0; i < NBINS; i++)
        {
          const double m = StarMeanMassInBins[POPII][i];

          mass += bin_imf[POPII][i] * m;

          if(StarMassBins[i] >= 8.0)
            {
              n_sn += bin_imf[POPII][i];
              mass_above_8 += bin_imf[POPII][i] * m;
            }
        }

      check("mass in all bins per Msun formed", mass, 1.0, 0.01);
      check("stars above 8 Msun per 100 Msun formed", 100 * n_sn, cases[c].sn_per_100msun, 0.015);
      check("mass fraction above 8 Msun", mass_above_8, cases[c].fraction_above_8, 0.004);
    }

  printf(Failures ? "%d check(s) FAILED\n" : "all checks passed\n", Failures);

  return Failures != 0;
}
