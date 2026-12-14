/*!
 * \copyright   This file is part of the public version of the AREPO code.
 * \copyright   Copyright (C) 2009-2019, Max-Planck Institute for Astrophysics
 * \copyright   Developed by Volker Springel (vspringel@MPA-Garching.MPG.DE) and
 *              contributing authors.
 * \copyright   Arepo is free software: you can redistribute it and/or modify
 *              it under the terms of the GNU General Public License as published by
 *              the Free Software Foundation, either version 3 of the License, or
 *              (at your option) any later version.
 *
 *              Arepo is distributed in the hope that it will be useful,
 *              but WITHOUT ANY WARRANTY; without even the implied warranty of
 *              MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *              GNU General Public License for more details.
 *
 *              A copy of the GNU General Public License is available under
 *              LICENSE as part of this program.  See also
 *              <https://www.gnu.org/licenses/>.
 *
 * \file        src/star_formation/sfr_eEOS.c
 * \date        05/2018
 * \brief       Star formation rate routines for the effective multi-phase
 *              model.
 * \details     contains functions:
 *                void cooling_and_starformation(void)
 *                double get_starformation_rate(int i)
 *                void init_clouds(void)
 *                void integrate_sfr(void)
 *                void set_units_sfr(void)
 *                double calc_egyeff(int i, double gasdens, double *ne,
 *                  double *x, double *tsfr, double *factorEVP)
 *
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 */

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../main/allvars.h"
#include "../main/proto.h"

static void eeos_hot_phase(double gasdens, double *rho, double *tsfr, double *factorEVP, double *egyhot);
static double eeos_effective_energy(double egyhot, double tcool, double tsfr, double *x);

#include "../gravity/forcetree.h"

#ifdef EEOS_SF

/*! \brief Main driver for star formation and gas cooling.
 *
 *  This function loops over all the active gas cells. If a given cell
 *  meets the criteria for star formation to be active the multi-phase
 *  model is activated, the properties of the cell are updated according to
 *  the latter and the star formation rate computed. In the other case, the
 *  standard isochoric cooling is applied to the gas cell by calling the
 *  function cool_cell() and the star formation rate is set to 0.
 *
 *  \return void
 */
void cooling_and_starformation(void)
{
  TIMER_START(CPU_COOLINGSFR);

  int idx, i, bin, flag, k;
  double dt, dtime, ne;
  double unew, du;
  double cloudmass;
  double dens;

  /* note: assuming FULL ionization */
  double u_to_temp_fac =
      (4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC))) * PROTONMASS / BOLTZMANN * GAMMA_MINUS1 * All.UnitEnergy_in_cgs / All.UnitMass_in_g;

  /* clear the SFR stored in the active timebins */
  for(bin = 0; bin < TIMEBINS; bin++)
    if(TimeBinSynchronized[bin])
      TimeBinSfr[bin] = 0;

  /* The cooling decision for a cell depends on the effective equation of state (egyeff), which in turn needs the cooling time of
   * the hot phase. To let the cooling be done in batches (with Grackle, one array call per time bin) this is done in passes:
   *   1. temperature floor; for cells above the SF threshold, set up the hot phase
   *   2. cooling times of the hot phase for all those cells at once -> egyeff, x, tsfr
   *   3. cool all cells that are not sitting on/below the eEOS
   *   4. star formation
   * All quantities are per cell, so this is equivalent to the old cell-by-cell loop.
   */
  int nact = TimeBinsHydro.NActiveParticles;
  int nmax = nact + 1;

  double *a_thresh = mymalloc("eeos_thresh", nmax * sizeof(double)); /* < 0 marks a cell to be skipped */
  double *a_egyeff = mymalloc("eeos_egyeff", nmax * sizeof(double));
  double *a_x      = mymalloc("eeos_x", nmax * sizeof(double));
  double *a_tsfr   = mymalloc("eeos_tsfr", nmax * sizeof(double));
  int *eos_cell    = mymalloc("eeos_cell", nmax * sizeof(int));
  int *eos_idx     = mymalloc("eeos_idx", nmax * sizeof(int));
  double *eos_u    = mymalloc("eeos_u", nmax * sizeof(double));
  double *eos_rho  = mymalloc("eeos_rho", nmax * sizeof(double));
  double *eos_tc   = mymalloc("eeos_tc", nmax * sizeof(double));
  int *cool_list   = mymalloc("eeos_cool", nmax * sizeof(int));
  int neos = 0, ncool = 0;

  /* pass 1: temperature floor and hot-phase set-up */
  for(idx = 0; idx < nact; idx++)
    {
      a_thresh[idx] = -1;
      a_egyeff[idx] = 0.;
      a_x[idx]      = 0.;
      a_tsfr[idx]   = 0.;

      i = TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(P[i].Mass == 0 && P[i].ID == 0)
        continue; /* skip cells that have been swallowed or eliminated */

      dens = SphP[i].Density;

      double eos_dens_threshold = All.PhysDensThresh;
#ifdef SF_THRESHOLD_HALO_MASS_DEPENDENT
      /* only the SF/cooling-regime gate below is halo-mass-dependent; calc_egyeff()'s own
       * use of All.PhysDensThresh (the shape of the effective equation of state once a cell
       * is already in that regime) is deliberately left unmodified -- see
       * documentation/source/sf_threshold_halo_mass.md */
      eos_dens_threshold *= sf_threshold_halo_mass_factor(i);
#endif /* #ifdef SF_THRESHOLD_HALO_MASS_DEPENDENT */
      a_thresh[idx] = eos_dens_threshold;

      /* apply the temperature floor */

      unew = dmax(All.MinEgySpec, SphP[i].Utherm);

      if(unew < 0)
        terminate("Invalid Temperature: Task=%d i=%d unew=%g\n", ThisTask, i, unew);

      du = unew - SphP[i].Utherm;
      SphP[i].Utherm += du;
      SphP[i].Energy += All.cf_atime * All.cf_atime * du * P[i].Mass;

      /* effective equation of state for gas above the density threshold: first the hot phase */
      if(dens * All.cf_a3inv >= eos_dens_threshold)
        {
          double rho, factorEVP;
          eeos_hot_phase(dens * All.cf_a3inv, &rho, &a_tsfr[idx], &factorEVP, &eos_u[neos]);
          eos_rho[neos]  = rho;
          eos_cell[neos] = i;
          eos_idx[neos]  = idx;
          neos++;
        }
    }

  /* pass 2: cooling time of the hot phase of all above-threshold cells -> egyeff */
#ifdef USE_GRACKLE
  GrackleCoolingTimes(neos, eos_cell, eos_u, eos_rho, eos_tc);
#else
  for(k = 0; k < neos; k++)
    {
      ne        = SphP[eos_cell[k]].Ne; /* local copy: only used as a starting guess */
      eos_tc[k] = GetCoolingTime(eos_u[k], eos_rho[k], &ne, eos_cell[k]);
    }
#endif
  for(k = 0; k < neos; k++)
    a_egyeff[eos_idx[k]] = eeos_effective_energy(eos_u[k], eos_tc[k], a_tsfr[eos_idx[k]], &a_x[eos_idx[k]]);

  /* pass 3: do cooling, except for gas above the EOS density threshold that is colder than the eEOS */
  for(idx = 0; idx < nact; idx++)
    {
      if(a_thresh[idx] < 0)
        continue;

      i    = TimeBinsHydro.ActiveParticleList[idx];
      dens = SphP[i].Density;

      if(dens * All.cf_a3inv < a_thresh[idx] || SphP[i].Utherm > a_egyeff[idx])
        cool_list[ncool++] = i;
    }

  cool_cells(ncool, cool_list);

  /* pass 4: star formation */
  for(idx = 0; idx < nact; idx++)
    {
      if(a_thresh[idx] < 0)
        continue;

      i = TimeBinsHydro.ActiveParticleList[idx];

      double eos_dens_threshold = a_thresh[idx];
      double egyeff             = a_egyeff[idx];
      double x                  = a_x[idx];
      double tsfr               = a_tsfr[idx];

      dens = SphP[i].Density;

      dt    = (P[i].TimeBinHydro ? (((integertime)1) << P[i].TimeBinHydro) : 0) * All.Timebase_interval;
      dtime = All.cf_atime * dt / All.cf_time_hubble_a;

      /* check whether conditions for star formation are fulfilled.
       * f=1  normal cooling
       * f=0  star formation
       */

      flag = 1; /* default is normal cooling */

      /* enable star formation if gas is above SF density threshold */
      if(dens * All.cf_a3inv >= eos_dens_threshold)
        if(SphP[i].Utherm <= egyeff || u_to_temp_fac * SphP[i].Utherm <= All.TemperatureThresh)
          flag = 0;

      if(All.ComovingIntegrationOn)
        if(dens < All.OverDensThresh)
          flag = 1;

      if(P[i].Mass == 0) /* tracer particles don't form stars */
        flag = 1;

      if(flag == 1)
        SphP[i].Sfr = 0;

      /* active star formation */
      if(flag == 0)
        {
          SphP[i].Ne = (HYDROGEN_MASSFRAC + 1) / 2 / HYDROGEN_MASSFRAC; /* note: assuming FULL ionization */

          cloudmass = x * P[i].Mass;

          if(tsfr < dtime)
            tsfr = dtime;

          if(dt > 0)
            {
              if(P[i].TimeBinHydro) /* upon start-up, we need to protect against dt==0 */
                {
                  unew = SphP[i].Utherm;

                  // put (cold) star forming cells on the effective equation of state
                  if(SphP[i].Utherm < egyeff)
                    {
                      unew = egyeff;
                    }

                  du = unew - SphP[i].Utherm;
                  if(unew < All.MinEgySpec)
                    du = All.MinEgySpec - SphP[i].Utherm;

                  SphP[i].Utherm += du;
                  SphP[i].Energy += All.cf_atime * All.cf_atime * du * P[i].Mass;

#ifdef OUTPUT_COOLHEAT
                  if(dtime > 0)
                    SphP[i].CoolHeat = du * P[i].Mass / dtime;
#endif /* #ifdef OUTPUT_COOLHEAT */

                  set_pressure_of_cell(i);
                }
            }

          SphP[i].Sfr = (1 - All.FactorSN) * cloudmass / tsfr * (All.UnitMass_in_g / SOLAR_MASS) / (All.UnitTime_in_s / SEC_PER_YEAR);

          TimeBinSfr[P[i].TimeBinHydro] += SphP[i].Sfr;
        }
    } /* end of star formation loop over active particles */

  myfree(cool_list);
  myfree(eos_tc);
  myfree(eos_rho);
  myfree(eos_u);
  myfree(eos_idx);
  myfree(eos_cell);
  myfree(a_tsfr);
  myfree(a_x);
  myfree(a_egyeff);
  myfree(a_thresh);

  TIMER_STOP(CPU_COOLINGSFR);
}

/*! \brief Return the star formation rate associated with the gas cell i.
 *
 *  \param[in] i the index of the gas cell.
 *
 *  \return star formation rate in solar masses / yr.
 */
double get_starformation_rate(int i)
{
  if(RestartFlag == 3)
    return SphP[i].Sfr;

  if(!CELL_IS_HIGH_RES(i)) /* no star formation in the background gas of a zoom */
    return 0;

  double rateOfSF;
  int flag;
  double tsfr;
  double factorEVP, egyeff, ne, x, cloudmass;
  /* note: assuming FULL ionization */
  double u_to_temp_fac =
      (4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC))) * PROTONMASS / BOLTZMANN * GAMMA_MINUS1 * All.UnitEnergy_in_cgs / All.UnitMass_in_g;

  double eos_dens_threshold = All.PhysDensThresh;
#ifdef SF_THRESHOLD_HALO_MASS_DEPENDENT
  eos_dens_threshold *= sf_threshold_halo_mass_factor(i);
#endif /* #ifdef SF_THRESHOLD_HALO_MASS_DEPENDENT */

  flag   = 1; /* default is normal cooling */
  egyeff = 0.0;

  if(SphP[i].Density * All.cf_a3inv >= eos_dens_threshold)
    {
      ne     = SphP[i].Ne;
      egyeff = calc_egyeff(i, SphP[i].Density * All.cf_a3inv, &ne, &x, &tsfr, &factorEVP);
    }

  if(SphP[i].Density * All.cf_a3inv >= eos_dens_threshold)
    if(SphP[i].Utherm <= 1.01 * egyeff || u_to_temp_fac * SphP[i].Utherm <= All.TemperatureThresh)
      flag = 0;

  if(All.ComovingIntegrationOn)
    if(SphP[i].Density < All.OverDensThresh)
      flag = 1;

  if(flag == 1)
    return 0;

  cloudmass = x * P[i].Mass;

  rateOfSF = (1 - All.FactorSN) * cloudmass / tsfr;

  /* convert to solar masses per yr */
  rateOfSF *= (All.UnitMass_in_g / SOLAR_MASS) / (All.UnitTime_in_s / SEC_PER_YEAR);

  return rateOfSF;
}

/*! \brief Initialize the parameters of effective multi-phase model.
 *
 *   In particular this function computes the value of PhysDensThresh, that is
 *   the physical density threshold above which star formation is active, if
 *   its value was set to 0 in the parameter file.
 *
 *   \return void
 */
void init_clouds(void)
{
  double A0, dens, tcool, ne, coolrate, egyhot, x, u4, meanweight;
  double tsfr, peff, fac, neff, egyeff, factorEVP, sigma, thresholdStarburst;

  if(All.PhysDensThresh == 0)
    {
      A0 = All.FactorEVP;

      egyhot = All.EgySpecSN / A0;

      meanweight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC)); /* note: assuming FULL ionization */
      u4         = 1 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * 1.0e4;
      u4 *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;

      /* choose a high reference density to avoid that we pick up a compton cooling contribution */
      if(All.ComovingIntegrationOn)
        dens = 1.0e10 * 3 * All.Hubble * All.Hubble / (8 * M_PI * All.G);
      else
        dens = 1.0e10 * 3 * All.Hubble * All.Hubble / (8 * M_PI * All.G);

      if(All.ComovingIntegrationOn)
        {
          All.Time = 1.0; /* to be guaranteed to get z=0 rate */
          set_cosmo_factors_for_current_time();
          IonizeParams();
        }

      ne = 1.0;
      SetZeroIonization();
      
      /* the threshold is a property of the model, not of a cell, and no cell has Grackle species yet: use the primordial cooling */
      tcool = GetPrimordialCoolingTime(egyhot, dens, &ne);

      coolrate = egyhot / tcool / dens;

      x = (egyhot - u4) / (egyhot - All.EgySpecCold);

      All.PhysDensThresh =
          x / pow(1 - x, 2) * (All.FactorSN * All.EgySpecSN - (1 - All.FactorSN) * All.EgySpecCold) / (All.MaxSfrTimescale * coolrate);

      mpi_printf(
          "USE_SFR: A0=%g   PhysDensThresh=%g (int units) %g h^2 cm^-3   expected fraction of cold gas at threshold=%g   tcool=%g   "
          "dens=%g   egyhot=%g\n",
          A0, All.PhysDensThresh, All.PhysDensThresh / (PROTONMASS / HYDROGEN_MASSFRAC / All.UnitDensity_in_cgs), x, tcool, dens,
          egyhot);

      dens = All.PhysDensThresh;

      do
        {
          ne     = 0.5;
          egyeff = calc_egyeff(-1, dens, &ne, &x, &tsfr, &factorEVP);
          peff   = GAMMA_MINUS1 * dens * egyeff;

          fac = 1 / (log(dens * 1.025) - log(dens));
          dens *= 1.025;

          neff = -log(peff) * fac;

          ne     = 0.5;
          egyeff = calc_egyeff(-1, dens, &ne, &x, &tsfr, &factorEVP);
          peff   = GAMMA_MINUS1 * dens * egyeff;

          neff += log(peff) * fac;
        }
      while(neff > 4.0 / 3);

      thresholdStarburst = dens;

      mpi_printf("USE_SFR: run-away sets in for dens=%g   dynamic range for quiescent star formation=%g\n", thresholdStarburst,
                 thresholdStarburst / All.PhysDensThresh);

      integrate_sfr();

      if(ThisTask == 0)
        {
          sigma = 10.0 / All.Hubble * 1.0e-10 / pow(1.0e-3, 2);

          printf("USE_SFR: isotherm sheet central density=%g   z0=%g\n", M_PI * All.G * sigma * sigma / (2 * GAMMA_MINUS1) / u4,
                 GAMMA_MINUS1 * u4 / (2 * M_PI * All.G * sigma));
          myflush(stdout);
        }

      mpi_printf("USE_SFR: SNII energy=%g [internal units] = %g [erg/M_sun] = %g [1e51 erg/Msun]\n", All.FactorSN * All.EgySpecSN,
                 All.FactorSN * All.EgySpecSN / (1 - All.FactorSN) / (All.UnitMass_in_g / All.UnitEnergy_in_cgs) * SOLAR_MASS,
                 All.FactorSN * All.EgySpecSN / (1 - All.FactorSN) / (All.UnitMass_in_g / All.UnitEnergy_in_cgs) * SOLAR_MASS / 1e51);

      if(All.ComovingIntegrationOn)
        {
          All.Time = All.TimeBegin;
          set_cosmo_factors_for_current_time();
          IonizeParams();
        }
    }
}

/*! \brief Compute the effective equation of state for the gas and
 *         the integrated SFR per unit area.
 *
 *  This function computes the effective equation of state for the gas and
 *  the integrated SFR per unit area. It saves the results into two files:
 *  eos.txt for the equation of state and sfrrate.txt for the integrated SFR.
 *  In the latter case, the SFR is determined by integrating along the vertical
 *  direction the gas density of an infinite self-gravitating isothermal sheet.
 *  The integrated gas density is saved as well, so effectively sfrrate.txt
 *  contains the Kennicutt-Schmidt law of the star formation model.
 *
 *  \return void
 */
void integrate_sfr(void)
{
  double rho0, rho, rho2, q, dz, gam, sigma = 0, sigma_u4, sigmasfr = 0, ne, P1;
  double x = 0, P, P2, x2, tsfr2, factorEVP2, drho, dq;
  double meanweight, u4, tsfr, factorEVP, egyeff, egyeff2;
  FILE *fd;

  double eos_dens_threshold = All.PhysDensThresh;

  meanweight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC)); /* note: assuming FULL ionization */
  u4         = 1 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * 1.0e4;
  u4 *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;

  if(All.ComovingIntegrationOn)
    {
      All.Time = 1.0; /* to be guaranteed to get z=0 rate */
      set_cosmo_factors_for_current_time();
      IonizeParams();
    }

  if(WriteMiscFiles && (ThisTask == 0))
    fd = fopen("eos.txt", "w");
  else
    fd = 0;

  for(rho = eos_dens_threshold; rho <= 1000 * eos_dens_threshold; rho *= 1.1)
    {
      ne     = 1.0;
      egyeff = calc_egyeff(-1, rho, &ne, &x, &tsfr, &factorEVP);

      P = GAMMA_MINUS1 * rho * egyeff;

      if(WriteMiscFiles && (ThisTask == 0))
        {
          fprintf(fd, "%g %g %g\n", rho, P, x);
        }
    }

  if(WriteMiscFiles && (ThisTask == 0))
    fclose(fd);

  if(WriteMiscFiles && (ThisTask == 0))
    fd = fopen("sfrrate.txt", "w");
  else
    fd = 0;

  for(rho0 = eos_dens_threshold; rho0 <= 10000 * eos_dens_threshold; rho0 *= 1.02)
    {
      rho = rho0;
      q   = 0;
      dz  = 0.001;

      sigma = sigmasfr = sigma_u4 = 0;

      while(rho > 0.0001 * rho0)
        {
          if(rho > All.PhysDensThresh)
            {
              ne     = 1.0;
              egyeff = calc_egyeff(-1, rho, &ne, &x, &tsfr, &factorEVP);

              P = P1 = GAMMA_MINUS1 * rho * egyeff;

              rho2 = 1.1 * rho;

              egyeff2 = calc_egyeff(-1, rho2, &ne, &x2, &tsfr2, &factorEVP2);

              P2 = GAMMA_MINUS1 * rho2 * egyeff2;

              gam = log(P2 / P1) / log(rho2 / rho);
            }
          else
            {
              tsfr = 0;

              P   = GAMMA_MINUS1 * rho * u4;
              gam = 1.0;

              sigma_u4 += rho * dz;
            }

          drho = q;
          dq   = -(gam - 2) / rho * q * q - 4 * M_PI * All.G / (gam * P) * rho * rho * rho;

          sigma += rho * dz;
          if(tsfr > 0)
            {
              sigmasfr += (1 - All.FactorSN) * rho * x / tsfr * dz;
            }

          rho += drho * dz;
          q += dq * dz;
        }

      sigma *= 2; /* to include the other side */
      sigmasfr *= 2;
      sigma_u4 *= 2;

      sigma *= All.HubbleParam * (All.UnitMass_in_g / SOLAR_MASS) * PARSEC * PARSEC / (All.UnitLength_in_cm * All.UnitLength_in_cm);
      sigmasfr *= All.HubbleParam * All.HubbleParam * (All.UnitMass_in_g / SOLAR_MASS) * (SEC_PER_YEAR / All.UnitTime_in_s) * 1.0e6 *
                  PARSEC * PARSEC / (All.UnitLength_in_cm * All.UnitLength_in_cm);
      sigma_u4 *= All.HubbleParam * (All.UnitMass_in_g / SOLAR_MASS) * PARSEC * PARSEC / (All.UnitLength_in_cm * All.UnitLength_in_cm);

      if(WriteMiscFiles && (ThisTask == 0))
        {
          fprintf(fd, "%g %g %g %g\n", rho0, sigma, sigmasfr, sigma_u4);
        }
    }

  if(All.ComovingIntegrationOn)
    {
      All.Time = All.TimeBegin;
      set_cosmo_factors_for_current_time();
      IonizeParams();
    }

  if(WriteMiscFiles && (ThisTask == 0))
    fclose(fd);
}

/*! \brief Set the appropriate units for the parameters of the multi-phase
 *         model.
 *
 *  \return void
 */
void set_units_sfr(void)
{
  double meanweight;

  /* All.OverDensThresh is already set by set_overdens_thresh(), called from begrun.c
   * alongside this function for EEOS_SF -- not recomputed here to keep one source of truth
   * shared with AGORA_SF/JEANS_SF (see starformation.c). */

  All.PhysDensThresh = All.CritPhysDensity * PROTONMASS / HYDROGEN_MASSFRAC / All.UnitDensity_in_cgs;

  meanweight = 4 / (1 + 3 * HYDROGEN_MASSFRAC); /* note: assuming NEUTRAL GAS */

  All.EgySpecCold = 1 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * All.TempClouds;
  All.EgySpecCold *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;

  meanweight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC)); /* note: assuming FULL ionization */

  All.EgySpecSN = 1 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * All.TempSupernova;
  All.EgySpecSN *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;
}

/*! \brief Hot phase of the effective multi-phase model at a given density.
 *
 *  \param[in] gasdens gas density.
 *  \param[out] rho density used (gasdens, but at least All.PhysDensThresh).
 *  \param[out] tsfr Star formation timescale.
 *  \param[out] factorEVP Supernova evaporation factor for given density.
 *  \param[out] egyhot Specific energy of the hot phase.
 */
static void eeos_hot_phase(double gasdens, double *rho, double *tsfr, double *factorEVP, double *egyhot)
{
  *rho = dmax(gasdens, All.PhysDensThresh);

  *tsfr = sqrt(All.PhysDensThresh / *rho) * All.MaxSfrTimescale;

  *factorEVP = pow(*rho / All.PhysDensThresh, -0.8) * All.FactorEVP;

  *egyhot = All.EgySpecSN / (1 + *factorEVP) + All.EgySpecCold;
}

/*! \brief Effective energy of the multi-phase model, given the cooling time of the hot phase.
 *
 *  \param[in] egyhot Specific energy of the hot phase.
 *  \param[in] tcool Cooling time of the hot phase (0 for net heating). Only the magnitude is used, since Grackle returns negative
 *             cooling times for cooling.
 *  \param[in] tsfr Star formation timescale.
 *  \param[out] x Fraction cold gas within model.
 *
 *  \return The effective specific energy.
 */
static double eeos_effective_energy(double egyhot, double tcool, double tsfr, double *x)
{
  double y = tsfr / fabs(tcool) * egyhot / (All.FactorSN * All.EgySpecSN - (1 - All.FactorSN) * All.EgySpecCold);

  *x = 1 + 1 / (2 * y) - sqrt(1 / y + 1 / (4 * y * y));

  return egyhot * (1 - *x) + All.EgySpecCold * (*x);
}

/*! \brief Calculate the effective energy of the multi-phase model.
 *
 *  \param[in] i (unused)
 *  \param[in] gasdens gas density.
 *  \param[in, out] ne Fractional electron density.
 *  \param[out] x Fraction cold gas within model.
 *  \param[out] tsfr Star formation timescale.
 *  \param[out] factorEVP Supernova evaporation factor for given density.
 */
double calc_egyeff(int i, double gasdens, double *ne, double *x, double *tsfr, double *factorEVP)
{
  double rho, egyhot, tcool;

  eeos_hot_phase(gasdens, &rho, tsfr, factorEVP, &egyhot);

  /* the cooling time of the hot phase depends on the composition of the cell; calls that belong to no cell (i = -1, from
   * init_clouds() and integrate_sfr()) use the primordial cooling, as init_clouds() does for the threshold */
  tcool = (i >= 0) ? GetCoolingTime(egyhot, rho, ne, i) : GetPrimordialCoolingTime(egyhot, rho, ne);

  return eeos_effective_energy(egyhot, tcool, *tsfr, x);
}

#endif /* #ifdef EEOS_SF */
