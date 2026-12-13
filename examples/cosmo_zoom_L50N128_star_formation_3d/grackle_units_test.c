/* Build (Setonix):
 *   cc grackle_units_test.c -o grackle_units_test -I$HOME/software/grackle_solas/include -L$HOME/software/grackle_solas/lib64 \
 *     -L$HOME/software/grackle_solas/lib -L$PAWSEY_HDF5_HOME/lib -lgrackle -lgfortran -lhdf5 -lm
 * Run:  ./grackle_units_test code|correct "grackle_data/CloudyData_UVB=HM2012_high_density.h5"
 */
/* One mean-density cell evolved with Grackle from z = 98.3 to 39, with the temperature held on the history measured in
 * the level-11 start-up test, for two choices of density_units:
 *   argument "code":    UnitDensity / h^2   (what src/cooling/grackle.c sets)
 *   argument "correct": UnitDensity * h^2   (what the rest of the code uses, cf_UnitDensity_in_cgs)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <grackle.h>

int main(int argc, char **argv)
{
  const int correct = argc > 1 && !strcmp(argv[1], "correct");
  const double h = 0.6751, Om = 0.3121, OL = 0.6879, Ob = 0.0486, XH = 0.76;
  const double UL = 3.085678e24, UM = 1.989e43, UV = 1e5, UD = UM / (UL * UL * UL), UT = UL / UV;
  const double kB = 1.380649e-16, mp = 1.6726219e-24;

  code_units units;
  units.comoving_coordinates = 0;
  units.density_units        = correct ? UD * h * h : UD / h / h;
  units.length_units         = UL / h;
  units.time_units           = UT / h;
  units.a_units              = 1.0;
  units.a_value              = 1.0 / 99.3;
  set_velocity_units(&units);

  chemistry_data *chem = malloc(sizeof(chemistry_data));
  set_default_chemistry_parameters(chem);
  chem->use_grackle = 1;
  chem->grackle_data_file = argv[2];
  chem->with_radiative_cooling = 1;
  chem->Gamma = 5. / 3.;
  chem->HydrogenFractionByMass = XH;
  chem->primordial_chemistry = 3;
  chem->metal_cooling = 1;
  chem->h2_on_dust = 0;
  chem->photoelectric_heating = 0;
  chem->three_body_rate = 0;
  chem->cmb_temperature_floor = 1;
  chem->UVbackground = 1;
  chem->Compton_xray_heating = 0;
  chem->cie_cooling = 0;
  chem->h2_optical_depth_approximation = 0;
  chem->LWbackground_intensity = 0;
  chem->LWbackground_sawtooth_suppression = 0;
  chem->H2_self_shielding = 3;
  chem->self_shielding_method = 0;
  chem->use_radiative_transfer = 0;
  chem->use_volumetric_heating_rate = 0;
  if(initialize_chemistry_data(&units) == 0)
    return 1;

  gr_float density, u, vx = 0, vy = 0, vz = 0, metal, e, HI, HII, HeI, HeII, HeIII, H2I, H2II, HM, DI, DII, HDI;
  int dim[3] = {1, 1, 1}, start[3] = {0, 0, 0}, end[3] = {0, 0, 0};
  grackle_field_data f;
  gr_initialize_field_data(&f);
  f.grid_rank = 3; f.grid_dimension = dim; f.grid_start = start; f.grid_end = end;
  f.density = &density; f.internal_energy = &u; f.x_velocity = &vx; f.y_velocity = &vy; f.z_velocity = &vz;
  f.metal_density = &metal; f.e_density = &e; f.HI_density = &HI; f.HII_density = &HII; f.HeI_density = &HeI;
  f.HeII_density = &HeII; f.HeIII_density = &HeIII; f.H2I_density = &H2I; f.H2II_density = &H2II; f.HM_density = &HM;
  f.DI_density = &DI; f.DII_density = &DII; f.HDI_density = &HDI;

  /* initial mass fractions, as COSMO_PRIMORDIAL_INIT sets them */
  const double tiny = 1e-20, xHII = 2.7e-4, fH2 = 1e-6, mD = 6.8e-5 * XH;
  double s[11] = {XH - xHII * XH - 2 * fH2 * XH, xHII * XH, 1 - XH, tiny, tiny, 2 * fH2 * XH, tiny, tiny,
                  (1 - xHII) * mD, xHII * mD, tiny};

  const double za[3] = {98.1, 60.0, 39.9}, Ta[3] = {163.0, 70.6, 34.1};
  double lna = log(1.0 / 99.3), dlna = 0.0045;
  const double targets[3] = {60.0, 39.9, 39.0};
  int next = 0;
  while(next < 3)
    {
      double step = dlna, goal = -log(1 + targets[next]);
      int hit = 0;
      if(lna + step >= goal) { step = goal - lna; hit = 1; }
      double a = exp(lna + 0.5 * step), z = 1 / a - 1;
      int k = z > za[1] ? 0 : 1;
      double T = Ta[k] * pow((1 + z) / (1 + za[k]), log(Ta[k + 1] / Ta[k]) / log((1 + za[k + 1]) / (1 + za[k])));
      units.a_value = a;
      density = Ob * 27.7537 / (a * a * a);
      metal = tiny * density;
      HI = s[0] * density; HII = s[1] * density; HeI = s[2] * density; HeII = s[3] * density; HeIII = s[4] * density;
      H2I = s[5] * density; H2II = s[6] * density; HM = s[7] * density; DI = s[8] * density; DII = s[9] * density;
      HDI = s[10] * density;
      e = HII + HeII / 4 + HeIII / 2 + H2II / 2 - HM + DII / 2;
      u = kB * T / ((5. / 3. - 1) * 1.22 * mp) / (UV * UV);
      double dt_code = step / (100.0 * sqrt(Om / (a * a * a) + OL));
      if(solve_chemistry(&units, &f, dt_code) == 0)
        return 2;
      gr_float out[11] = {HI, HII, HeI, HeII, HeIII, H2I, H2II, HM, DI, DII, HDI};
      for(int i = 0; i < 11; i++) s[i] = out[i] / density;
      lna += step;
      if(hit)
        {
          double hyd = s[0] + s[1] + s[5] + s[6] + s[7];
          printf("%-8s z = %5.1f   n_HII/n_H = %.3e   n_H2/n_H = %.2e\n", correct ? "correct" : "code",
                 exp(-lna) - 1, s[1] / hyd, s[5] / 2 / hyd);
          next++;
        }
    }
  return 0;
}
