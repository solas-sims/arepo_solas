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
 * \file        src/scalars.c
 * \date        05/2018
 * \brief       Routines to initialize passive scalars which are advected with
 *              the fluid.
 * \details     contains functions:
 *                void init_scalars()
 *                int scalar_init(MyFloat * addr, MyFloat * addr_mass, int
 *                  type)
 *
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 06.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../main/allvars.h"
#include "../main/proto.h"

#include "../mesh/voronoi/voronoi.h"

#ifdef MAXSCALARS
int N_Scalar = 0;
struct scalar_elements scalar_elements[MAXSCALARS];
struct scalar_index ScalarIndex;
#endif /* #ifdef MAXSCALARS */

/*! \brief Initialize a specific scalar property.
 *
 *  \param[in] addr Pointer to (primitive) scalar in SphP[0] struct.
 *  \param[in] addr_mass Pointer to conserved scalar quantity in SphP[0].
 *  \param[in] type Type of scalar (e.g. SCALAR_TYPE_PASSIVE for passive
 *             scalar)
 *
 *  \return Number of scalars - 1
 */
int scalar_init(MyFloat *addr, MyFloat *addr_mass, int type)
{
#ifdef MAXSCALARS
  if(N_Scalar == MAXSCALARS)
    {
      mpi_printf("Failed to register scalar, maximum of %d already reached\n", MAXSCALARS);
      terminate("MAXSCALARS reached");
    }

  /* save type and relative address */
  scalar_elements[N_Scalar].type        = type;
  scalar_elements[N_Scalar].offset      = ((char *)addr) - ((char *)&SphP[0]);
  scalar_elements[N_Scalar].offset_mass = ((char *)addr_mass) - ((char *)&SphP[0]);

  N_Scalar++;

  return N_Scalar - 1;
  /* note: gradients are initialized in init_gradients */
#else  /* #ifdef MAXSCALARS */
  return -1;
#endif /* #ifdef MAXSCALARS #else */
}

/*! \brief Main routine to initialize passive scalar quantities.
 *
 *  \return void
 */
void init_scalars(void)
{
#ifdef MAXSCALARS

#if defined(REFINEMENT_HIGH_RES_GAS)
  ScalarIndex.HighResMass = scalar_init(&SphP[0].HighResDensity, &SphP[0].HighResMass, SCALAR_TYPE_PASSIVE);
  if(ScalarIndex.HighResMass == -1)
    terminate("ScalarIndex.HighResMass initialized incorrectly\n");
#endif /* #if defined(REFINEMENT_HIGH_RES_GAS) */

#if PASSIVE_SCALARS > 0
  for(int i = 0; i < PASSIVE_SCALARS; i++)
    scalar_init(&SphP[0].PScalars[i], &SphP[0].PConservedScalars[i], SCALAR_TYPE_PASSIVE);
#endif

  mpi_printf("INIT: %d/%d Scalars used.\n", N_Scalar, MAXSCALARS);
#endif /* MAXSCALARS */
}

#ifdef COSMO_PRIMORDIAL_INIT
/* deuterium to hydrogen mass ratio: Grackle's default DeuteriumToHydrogenRatio */
#define PRIMORDIAL_D_TO_H_MASS (2.0 * 3.4e-5)
#endif /* #ifdef COSMO_PRIMORDIAL_INIT */

void init_passive_scalars(void)
{
  int i;

  for(i = 0; i < NumGas; i++)
    {
#ifdef METALS
      SphP[i].GasMetallicity = All.InitMetallicityinSolar * SOLAR_METALLICITY;
#endif /* #ifdef METALS */

#if defined(DUST) && defined(DUST_INIT_DTM)
      /* dust already present at the start, as a fraction of the metal mass: without it grains have nothing to grow on
       * until the first supernovae */
      SphP[i].GasDustMassFraction = DUST_INIT_DTM * SphP[i].GasMetallicity;
#endif /* #if defined(DUST) && defined(DUST_INIT_DTM) */

#ifdef USE_GRACKLE
      /* Fully neutral initial conditions */

#ifdef METALS
      const double Z0 = SphP[i].GasMetallicity;
#else
      const double Z0 = 0.0;
#endif

#if GRACKLE_CHEMISTRY >= 1
      SphP[i].GrackleSpecies(GRACKLE_HI) = (1.0 - Z0) * HYDROGEN_MASSFRAC;  /* all H is neutral */
      SphP[i].GrackleSpecies(GRACKLE_HII) = GRACKLE_TINY;
      SphP[i].GrackleSpecies(GRACKLE_HeI) = (1.0 - Z0) * (1.0 - HYDROGEN_MASSFRAC);  /* all He is neutral */
      SphP[i].GrackleSpecies(GRACKLE_HeII) = GRACKLE_TINY;
      SphP[i].GrackleSpecies(GRACKLE_HeIII) = GRACKLE_TINY;
#endif /* #if (GRACKLE_CHEMISTRY >= 1) */

#if GRACKLE_CHEMISTRY >= 2
      SphP[i].GrackleSpecies(GRACKLE_H2I) = GRACKLE_TINY;
      SphP[i].GrackleSpecies(GRACKLE_H2II) = GRACKLE_TINY;
      SphP[i].GrackleSpecies(GRACKLE_HM) = GRACKLE_TINY;
#endif /* #if (GRACKLE_CHEMISTRY >= 2) */

#if GRACKLE_CHEMISTRY >= 3
      SphP[i].GrackleSpecies(GRACKLE_DI) = GRACKLE_TINY;
      SphP[i].GrackleSpecies(GRACKLE_DII) = GRACKLE_TINY;
      SphP[i].GrackleSpecies(GRACKLE_HDI) = GRACKLE_TINY;
#endif /* #if (GRACKLE_CHEMISTRY >= 3) */

#if defined(COSMO_PRIMORDIAL_INIT) && GRACKLE_CHEMISTRY >= 1
      /* Residual ionisation and molecules left over from recombination, instead of fully neutral gas. InitHIIFraction is
       * n_HII / n_H and InitH2Fraction is n_H2 / n_H; species are stored as mass fractions of the gas. Helium stays neutral. */
      const double X_H    = (1.0 - Z0) * HYDROGEN_MASSFRAC;
      const double x_HII  = All.InitHIIFraction;
      double mass_H2      = 0.0;
#if GRACKLE_CHEMISTRY >= 2
      mass_H2 = 2.0 * All.InitH2Fraction * X_H;
      SphP[i].GrackleSpecies(GRACKLE_H2I) = mass_H2;
#endif /* #if GRACKLE_CHEMISTRY >= 2 */
      SphP[i].GrackleSpecies(GRACKLE_HII) = x_HII * X_H;
      SphP[i].GrackleSpecies(GRACKLE_HI)  = X_H - x_HII * X_H - mass_H2;
#if GRACKLE_CHEMISTRY >= 3
      /* Grackle rescales the D species to a fixed D mass, DI + DII + 2/3 HDI, keeping their proportions. With all three set to
       * the same tiny number a third of the deuterium would start in HD, so put it in D and D+ with HD negligible. */
      const double mass_D = PRIMORDIAL_D_TO_H_MASS * X_H;
      SphP[i].GrackleSpecies(GRACKLE_DI)  = (1.0 - x_HII) * mass_D;
      SphP[i].GrackleSpecies(GRACKLE_DII) = x_HII * mass_D;
#endif /* #if GRACKLE_CHEMISTRY >= 3 */
#endif /* #if defined(COSMO_PRIMORDIAL_INIT) && GRACKLE_CHEMISTRY >= 1 */
#endif /* #ifdef USE_GRACKLE */

#ifdef JET_TRACER
      SphP[i].JetTracer = 0.0;
#endif /* #ifdef JET_TRACER */

      /* Convert every primitive passive scalar to its conserved form */
      for(int j = 0; j < PASSIVE_SCALARS; j++)
        sync_conserved_from_primitive(i, j);
    }
}

void sync_conserved_from_primitive(int target, int idx)
{
  SphP[target].PConservedScalars[idx] = SphP[target].PScalars[idx] * P[target].Mass;
}

void sync_primitive_from_conserved(int target, int idx)
{
  SphP[target].PScalars[idx] = SphP[target].PConservedScalars[idx] / P[target].Mass;
}