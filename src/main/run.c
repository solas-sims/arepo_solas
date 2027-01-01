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
 * \file        src/main/run.c
 * \date        05/2018
 * \brief       The main simulation loop.
 * \details     contains functions:
 *                void run(void)
 *                void do_second_order_source_terms_first_half(void)
 *                void do_second_order_source_terms_second_half(void)
 *                void set_non_standard_physics_for_current_time(void)
 *                void calculate_non_standard_physics_with_valid_gravity_tree(void)
 *                void calculate_non_standard_physics_with_valid_gravity_tree_always(void)
 *                void calculate_non_standard_physics_prior_mesh_construction(void)
 *                void calculate_non_standard_physics_end_of_step(void)
 *                int check_for_interruption_of_run(void)
 *                int check_for_interruption_of_run(void)
 *                integertime find_next_outputtime(integertime ti_curr)
 *                void execute_resubmit_command(void)
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 06.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include <ctype.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "../main/allvars.h"
#include "../main/proto.h"

#include "../domain/domain.h"
#include "../mesh/voronoi/voronoi.h"

#include "../fof/fof.h"

#ifdef SIDM
#include "../sidm/sidm.h"
#include "../sidm/sidm_tree.h"
#endif

#ifdef HALO_SEEDING
#include "../fof/fof_seeding.h"
#define MAX_HALO_SEED 10000 /* maximum number of seed events per FOF pass */
#endif /* #ifdef HALO_SEEDING */

static void do_second_order_source_terms_first_half(void);
static void do_second_order_source_terms_second_half(void);
static void create_end_file(void);

/*! \brief Contains the main simulation loop that iterates over
 *  single timesteps.
 *
 *  The loop terminates when the cpu-time limit is
 *  reached, when a `stop' file is found in the output directory, or
 *  when the simulation ends because we arrived at TimeMax.
 *
 *  If the simulation is started from initial conditions, a domain
 *  decomposition performed, the gravitational forces are computed and the
 *  Voronoi mesh is constructed.
 *
 *  The main loop is structured as follow:
 *   - find new timesteps: find_timesteps()
 *   - first gravitational half kick: do_gravity_step_first_half()
 *   - gradients are calculated: calculate_gradients()
 *   - vertex velocities are assigned: set_vertex_velocities()
 *   - computation of the hydro flux: compute_interface_fluxes() (first half)
 *   - (de)refinement of hydro cells: do_derefinements_and_refinements()
 *   - drifting particles to next sync point: find_next_sync_point()
 *   (Afterwards the timebins are updated, so different particles might
 *   now be active then before)
 *   - (if needed) a new domain decomposition: domain_Decomposition()
 *   - construction of the Voronoi mesh: create_mesh()
 *   - computation of the hydro flux: compute_interface_fluxes() (second half)
 *   - update of primitive variables: update_primitive_variables()
 *   - computation of gravitational forces: in do_gravity_step_second_half()
 *   - second gravitational half kick: do_gravity_step_second_half()
 *
 *  \return void
 */
void run(void)
{   
  CPU_Step[CPU_MISC] += measure_time();

  if(RestartFlag != 1) /* if we have restarted from restart files, no need to do the setup sequence */
    {
      mark_active_timebins();

      output_log_messages();

      set_non_standard_physics_for_current_time();

      ngb_treefree();
#ifdef SIDM
        sidm_treefree();
#endif /* #ifdef SIDM */
      domain_free();
      domain_Decomposition(); /* do domain decomposition if needed */

      ngb_treeallocate();
#ifdef SIDM
        sidm_treeallocate();
#endif /* #ifdef SIDM */
      ngb_treebuild(NumGas);
#ifdef SIDM
        sidm_treebuild();
        sidm_density();
#endif /* #ifdef SIDM */
        
      calculate_non_standard_physics_prior_mesh_construction();

      create_mesh();

      mesh_setup_exchange();

      update_primitive_variables();

      calculate_non_standard_physics_end_of_step();

      exchange_primitive_variables();

      calculate_gradients();

      set_vertex_velocities(); /* determine the speed of the mesh-generating vertices */

      ngb_update_velocities(); /* update the neighbor tree with the new vertex and cell velocities */

      do_second_order_source_terms_second_half();

      do_gravity_step_second_half();
    }

#if defined(VORONOI_STATIC_MESH)
  if(RestartFlag == 1)
    {
      int n_hydro_backup   = TimeBinsHydro.NActiveParticles;
      int *time_bin_hydro  = (int *)malloc(NumGas * sizeof(int));
      int *hydro_particles = (int *)malloc(n_hydro_backup * sizeof(int));
      for(int j = 0; j < TimeBinsHydro.NActiveParticles; j++)
        hydro_particles[j] = TimeBinsHydro.ActiveParticleList[j];

      for(int j = 0; j < NumGas; j++)
        {
          time_bin_hydro[j]                   = P[j].TimeBinHydro;
          P[j].TimeBinHydro                   = All.HighestActiveTimeBin;
          TimeBinsHydro.ActiveParticleList[j] = j;
        }
      TimeBinsHydro.NActiveParticles = NumGas;

      create_mesh();
      mesh_setup_exchange();

      for(int j = 0; j < NumGas; j++)
        P[j].TimeBinHydro = time_bin_hydro[j];

      TimeBinsHydro.NActiveParticles = n_hydro_backup;
      for(int j = 0; j < TimeBinsHydro.NActiveParticles; j++)
        TimeBinsHydro.ActiveParticleList[j] = hydro_particles[j];

      free(time_bin_hydro);
      free(hydro_particles);
    }
#endif /* #if defined(VORONOI_STATIC_MESH) */

  while(1) /* main loop */
    {
      if(RestartFlag !=
         1) /* if we are starting from restart files, skip in the first iteration the parts until the restart files were written  */
        {
          TIMER_START(CPU_RUN_STATISTICS);
          compute_statistics();
          TIMER_STOP(CPU_RUN_STATISTICS);

          TIMER_START(CPU_RUN_STATISTICS);
          flush_everything();
          TIMER_STOP(CPU_RUN_STATISTICS);

          TIMER_START(CPU_RUN_STATISTICS);
          create_snapshot_if_desired();
          TIMER_STOP(CPU_RUN_STATISTICS);

          if(All.Ti_Current >= TIMEBASE) /* we reached the final time */
            {
              mpi_printf("\nFinal time=%g reached. Simulation ends.\n", All.TimeMax);

              if(All.Ti_lastoutput != All.Ti_Current) /* make a snapshot at the final time in case none has produced at this time */
                produce_dump(); /* this will be overwritten if All.TimeMax is increased and the run is continued */

              create_end_file();  // create empty file called end in output directory

              break;
            }

          TIMER_START(CPU_RUN_TIMESTEPS);
          find_timesteps_without_gravity(); /* find-timesteps */
          TIMER_STOP(CPU_RUN_TIMESTEPS);

          TIMER_START(CPU_RUN_GRAVITY);
          find_gravity_timesteps_and_do_gravity_step_first_half(); /* gravity half-step for hydrodynamics */
          TIMER_STOP(CPU_RUN_GRAVITY);
                                                                   /* kicks collisionless particles by half a step */

#if(defined(SELFGRAVITY) || defined(EXTERNALGRAVITY) || defined(EXACT_GRAVITY_FOR_PARTICLE_TYPE)) && !defined(MESHRELAX)
          TIMER_START(CPU_RUN_GRAVITY);
          update_timesteps_from_gravity();
          TIMER_STOP(CPU_RUN_GRAVITY);
#endif /* #if (defined(SELFGRAVITY) || defined(EXTERNALGRAVITY) || defined(EXACT_GRAVITY_FOR_PARTICLE_TYPE)) && !defined(MESHRELAX) \
        */

          TIMER_START(CPU_RUN_MESHVEL);
          do_second_order_source_terms_first_half();
          TIMER_STOP(CPU_RUN_MESHVEL);

          TIMER_START(CPU_RUN_EXCHANGE);
          exchange_primitive_variables();
          TIMER_STOP(CPU_RUN_EXCHANGE);

          /* let's reconstruct gradients for every cell using Green-Gauss gradient estimation */
          TIMER_START(CPU_RUN_FLUXES);
          calculate_gradients();
          TIMER_STOP(CPU_RUN_FLUXES);

          /* determine the speed of the mesh-generating vertices */
          TIMER_START(CPU_RUN_MESHVEL);
          set_vertex_velocities();
          TIMER_STOP(CPU_RUN_MESHVEL);

          /* update the neighbor tree with the new vertex and cell velocities */
          TIMER_START(CPU_RUN_MESHVEL);
          ngb_update_velocities();
          TIMER_STOP(CPU_RUN_MESHVEL);

          TIMER_START(CPU_RUN_EXCHANGE);
          exchange_primitive_variables_and_gradients();
          TIMER_STOP(CPU_RUN_EXCHANGE);

          /* compute intercell flux with Riemann solver and update the cells with the fluxes */
          TIMER_START(CPU_RUN_FLUXES);
          compute_interface_fluxes(&Mesh);
          TIMER_STOP(CPU_RUN_FLUXES);

#ifdef OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT
#ifndef VORONOI_STATIC_MESH
          TIMER_START(CPU_RUN_REFINE);
          free_mesh_structures_not_needed_for_derefinement_refinement();
          TIMER_STOP(CPU_RUN_REFINE);
#endif /* #ifndef VORONOI_STATIC_MESH */
#endif /* #ifdef OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT */

#ifdef REFINEMENT
          TIMER_START(CPU_RUN_REFINE);
          do_derefinements_and_refinements();
          TIMER_STOP(CPU_RUN_REFINE);
#endif /* #ifdef REFINEMENT */

          write_cpu_log(); /* output some CPU usage log-info (accounts for everything needed up to completion of the current
                              sync-point) */

          TIMER_START(CPU_RUN_TIMESTEPS);
          find_next_sync_point(); /* find next synchronization time */
          TIMER_STOP(CPU_RUN_TIMESTEPS);

          TIMER_START(CPU_RUN_TIMESTEPS);
          make_list_of_active_particles();
          TIMER_STOP(CPU_RUN_TIMESTEPS);

          TIMER_START(CPU_RUN_LOGMSG);
          output_log_messages(); /* write some info to log-files */
          TIMER_STOP(CPU_RUN_LOGMSG);

#if !defined(VORONOI_STATIC_MESH) 
#ifdef OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT
          TIMER_START(CPU_RUN_REFINE);
          free_all_remaining_mesh_structures();
          TIMER_STOP(CPU_RUN_REFINE);
#else  /* #ifdef OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT */
          TIMER_START(CPU_RUN_REFINE);
          free_mesh();
          TIMER_STOP(CPU_RUN_REFINE);
#endif /* #ifdef OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT #else */
#endif /* #if !defined(VORONOI_STATIC_MESH) */
          /* Check whether we should write a restart file.
           * Note that at this place we do not need to store the mesh, not the gravity tree.
           */
          TIMER_START(CPU_RUN_INTERRUPT);
          int run_interrupted = check_for_interruption_of_run();
          TIMER_STOP(CPU_RUN_INTERRUPT);
          if(run_interrupted)
            return;
        }
      else
        RestartFlag = 0;

      TIMER_START(CPU_RUN_SETPHYS);
      set_non_standard_physics_for_current_time();
      TIMER_STOP(CPU_RUN_SETPHYS);

#if defined(VORONOI_STATIC_MESH) && !defined(VORONOI_STATIC_MESH_DO_DOMAIN_DECOMPOSITION) /* may only be used if there is no gravity \
                                                                                           */
#else /* #if defined(VORONOI_STATIC_MESH) && !defined(VORONOI_STATIC_MESH_DO_DOMAIN_DECOMPOSITION) */

#ifdef STAR_RADIATION_ACTIVE
      if(1)
#else
      if(All.HighestActiveTimeBin >= All.SmallestTimeBinWithDomainDecomposition) /* only do this for sufficiently large steps */
#endif
        {
#ifdef VORONOI_STATIC_MESH
          TIMER_START(CPU_RUN_REFINE);
          free_mesh();
          TIMER_STOP(CPU_RUN_REFINE);
#endif /* #ifdef VORONOI_STATIC_MESH */

          TIMER_START(CPU_RUN_DOMAINGLUE);
          ngb_treefree();
          TIMER_STOP(CPU_RUN_DOMAINGLUE);
#ifdef SIDM
          sidm_treefree();
#endif /* #ifdef SIDM */
          TIMER_START(CPU_RUN_DOMAINGLUE);
          domain_free();
          TIMER_STOP(CPU_RUN_DOMAINGLUE);

          TIMER_START(CPU_RUN_DOMAINGLUE);
          drift_all_particles();
          TIMER_STOP(CPU_RUN_DOMAINGLUE);

          domain_Decomposition(); /* do new domain decomposition, will also make a new chained-list of synchronized particles */

          TIMER_START(CPU_RUN_DOMAINGLUE);
          ngb_treeallocate();
          TIMER_STOP(CPU_RUN_DOMAINGLUE);
#ifdef SIDM
          sidm_treeallocate();
#endif /* #ifdef SIDM */
          TIMER_START(CPU_RUN_DOMAINGLUE);
          ngb_treebuild(NumGas);
          TIMER_STOP(CPU_RUN_DOMAINGLUE);
#ifdef SIDM
          sidm_treebuild();
          sidm_density();
#endif /* #ifdef SIDM */

#if defined(VORONOI_STATIC_MESH)
          TIMER_START(CPU_RUN_MESHBUILD);
          create_mesh();
          TIMER_STOP(CPU_RUN_MESHBUILD);
          TIMER_START(CPU_RUN_MESHBUILD);
          mesh_setup_exchange();
          TIMER_STOP(CPU_RUN_MESHBUILD);
#endif /* #if defined(VORONOI_STATIC_MESH) */
        }
#endif /* #if defined(VORONOI_STATIC_MESH) && !defined(VORONOI_STATIC_MESH_DO_DOMAIN_DECOMPOSITION) #else */

#ifdef EXACT_GRAVITY_FOR_PARTICLE_TYPE
      TIMER_START(CPU_RUN_DOMAINGLUE);
      special_particle_update_list();
      TIMER_STOP(CPU_RUN_DOMAINGLUE);
#endif /* #ifdef EXACT_GRAVITY_FOR_PARTICLE_TYPE */

     TIMER_START(CPU_RUN_PREMESH);
     calculate_non_standard_physics_prior_mesh_construction();
     TIMER_STOP(CPU_RUN_PREMESH);

#if !defined(VORONOI_STATIC_MESH)
      TIMER_START(CPU_RUN_MESHBUILD);
      create_mesh();
      TIMER_STOP(CPU_RUN_MESHBUILD);
      TIMER_START(CPU_RUN_MESHBUILD);
      mesh_setup_exchange();
      TIMER_STOP(CPU_RUN_MESHBUILD);
#endif /* #if !defined(VORONOI_STATIC_MESH) */

      TIMER_START(CPU_RUN_EXCHANGE);
      exchange_primitive_variables_and_gradients();
      TIMER_STOP(CPU_RUN_EXCHANGE);

#if defined(WINDS) || defined(SUPERNOVAE)
      TIMER_START(CPU_RUN_STARFB);
      star_feedback();
      TIMER_STOP(CPU_RUN_STARFB);
#endif

      TIMER_START(CPU_RUN_FLUXES);
      compute_interface_fluxes(&Mesh);
      TIMER_STOP(CPU_RUN_FLUXES);

      TIMER_START(CPU_RUN_FLUXES);
      update_primitive_variables(); /* this effectively closes off the hydro step */
      TIMER_STOP(CPU_RUN_FLUXES);

      /* the masses and positions are updated, let's get new forces and potentials */

      TIMER_START(CPU_RUN_MESHVEL);
      do_second_order_source_terms_second_half();
      TIMER_STOP(CPU_RUN_MESHVEL);

      TIMER_START(CPU_RUN_GRAVITY);
      do_gravity_step_second_half(); /* this closes off the gravity half-step */
      TIMER_STOP(CPU_RUN_GRAVITY);

      /* do any extra physics, Strang-split (update both primitive and conserved variables as needed ) */
      calculate_non_standard_physics_end_of_step();

#ifdef HALO_SEEDING
#ifndef FOF
#error "HALO_SEEDING requires FOF to be defined"
#endif /* #ifndef FOF */
      /* On-the-fly FOF + seeding: run only when the halo finding is due AND
       * all particles are synchronized (so that a consistent FOF can be run
       * and new particles can be injected safely). Donor cell indices from
       * the FOF pass are only valid at this synchronisation point, so the
       * spawn must happen right here, before the next domain decomposition. */
      if(All.Time >= All.NextTimeOfHaloFinding && All.HighestActiveTimeBin == All.HighestOccupiedTimeBin)
        {
          static HaloSeedEvent halo_seed_events[MAX_HALO_SEED];

          mpi_printf("FOF_SEEDING: halo finding due at Time=%g (HighestActiveTimeBin=%d HighestOccupiedTimeBin=%d)\n", All.Time,
                     All.HighestActiveTimeBin, All.HighestOccupiedTimeBin);

          int num_seed_events = fof_seeding_list(halo_seed_events, MAX_HALO_SEED);

          mpi_printf("FOF_SEEDING: Found %d seed events at Time=%g\n", num_seed_events, All.Time);

#ifdef BLACKHOLE_SEEDING
          seed_black_holes_from_events(halo_seed_events, num_seed_events);
#endif /* #ifdef BLACKHOLE_SEEDING */

          All.NextTimeOfHaloFinding *= All.TimeBetweenHaloFinding;
        }
#endif /* #ifdef HALO_SEEDING */

    }

  restart(0); /* write a restart file at final time - can be used to continue simulation beyond final time */

#if !defined(PMGRID) && defined(SELFGRAVITY) && !defined(GRAVITY_NOT_PERIODIC) && !defined(ONEDIMS_SPHERICAL)
  ewald_clean();
#endif /* #if !defined(PMGRID) && defined(SELFGRAVITY) && !defined(GRAVITY_NOT_PERIODIC) && !defined(ONEDIMS_SPHERICAL) */

  write_cpu_log(); /* output final cpu measurements */
}

/*! \brief Source terms before hydrodynamics timestep.
 *
 *  \return void
 */
void do_second_order_source_terms_first_half(void)
{
#ifdef MHD
  do_mhd_source_terms_first_half();
#endif /* #ifdef MHD */
}

/* \brief Source terms after hydrodynamics timestep.
 *
 *  If there are multiple source terms, the order of the second half source
 *  terms should be applied inverse to the order of the source terms in
 *  do_second_order_source_terms_first_half().
 *
 *  \return void
 */
void do_second_order_source_terms_second_half(void)
{
#ifdef MHD
  do_mhd_source_terms_second_half();
#endif /* #ifdef MHD */
}

/*! \brief Calls extra modules after drift operator.
 *
 *  This routine is called after the active particles are drifted
 *  to the next syncpoint, but before a new domain decomposition
 *  is performed.
 *
 *  \return void
 */
void set_non_standard_physics_for_current_time(void)
{
#ifndef NOUVBACKGROUND
#if defined(COOLING) // TODO: && !defined(USE_GRACKLE)
    IonizeParams(); /* set UV background for the current time */
#endif            /* #if defined(COOLING) && !defined(USE_GRACKLE) */
#endif
}

/*! \brief calls extra modules after the gravitational force is recomputed.
 *
 *  Only called if full gravity tree is present.
 *  *** NOTICE *** if HIERARCHICAL_GRAVITY is adopted, this function is carried
 *  out once per synchronization time, with in general only a partial tree that
 *  does not necessarily contain all particles. The latter is the case only for
 *   steps where the highest timesteps are active ("full timesteps").
 *
 *  \return void
 */
void calculate_non_standard_physics_with_valid_gravity_tree(void) {}

/*! \brief Calls extra modules after the gravitational force is recomputed
 *
 *  This is for runs which have the full tree at each time step;
 *  no HIERARCHICAL_GRAVITY
 *
 *  \return void
 */
void calculate_non_standard_physics_with_valid_gravity_tree_always(void) {}

/*! \brief Calls extra modules before the Voronoi mesh is built.
 *
 *  \return void
 */
void calculate_non_standard_physics_prior_mesh_construction(void)
{
  if(All.Time > 0)
    {

#if defined(COOLING) && defined(USE_SFR) && !defined(INDIVIDUAL_STAR_BY_STAR_FORMATION)
      TIMER_START(CPU_RUN_SFRCREATE);
      sfr_create_star_particles();
      TIMER_STOP(CPU_RUN_SFRCREATE);
#endif

#ifdef INDIVIDUAL_STAR_BY_STAR_FORMATION
      individual_starbystar_formation();
#endif

#ifdef STAR_FEEDBACK_ACTIVE
      TIMER_START(CPU_RUN_STARINIT);
      star_in();

      star_update_timesteps();
      TIMER_STOP(CPU_RUN_STARINIT);
      
      star_prep();

      star_density();
#endif 

#ifdef BH_ACTIVE
      bh_update_timesteps();
      bh_reposition();
      bh_density();
#endif

#ifdef TORQUE_ACCRETION
      bh_torque_stars();
#endif

#ifdef BH_ACCRETION_ACTIVE
      bh_accretion();
      bh_swallow();
#endif
 
#ifdef BH_THERMAL_FEEDBACK
      bh_feedback();
#endif

#ifdef BH_JET_FEEDBACK
      bh_jet_density();
      bh_jet_feedback();
#endif
    }
}

/*! \brief Calls extra modules at the end of the run loop.
 *
 *  The second gravitational half kick is already applied to the
 *  particles and the voronoi mesh is updated.
 *
 * \return void
 */
void calculate_non_standard_physics_end_of_step(void)
{
  TIMER_START(CPU_RUN_ENDSTEP);
  if(All.Time > 0)
    { 
#ifdef STAR_RADIATION_ACTIVE
      star_radiation();
#endif

#if defined(WINDS) || defined(RADIATION_PRESSURE) || defined(SUPERNOVAE)
      star_perform_end_of_step_physics();
#endif

#ifdef BH_ACTIVE
      bh_perform_end_of_step_physics();
#endif

#ifdef BH_MERGER
      bh_merger();
#endif

#ifdef COOLING
#ifdef USE_SFR
      cooling_and_starformation();
#else  /* #ifdef USE_SFR */
      cooling_only();
#endif /* #ifdef USE_SFR #else */
#endif /* #ifdef COOLING */

#ifdef DUST
      dust_processes();
#endif

#ifdef STAR_FEEDBACK_ACTIVE
      star_exit();
#endif
    }
  TIMER_STOP(CPU_RUN_ENDSTEP);
}

/*! \brief Checks whether the run must interrupted.
 *
 *  The run is interrupted either if the stop file is present or,
 *  if 85% of the CPU time are up. This routine also handles the
 *  regular writing of restart files. The restart file is also
 *  written if the restart file is present.
 *
 *  \return 1 if the run has to be interrupted, 0 otherwise.
 */
int check_for_interruption_of_run(void)
{
  /* Check whether we need to interrupt the run */
  int stopflag = 0;
  if(ThisTask == 0)
    {
      FILE *fd;
      char stopfname[MAXLEN_PATH];

      sprintf(stopfname, "%sstop", All.OutputDir);
      if((fd = fopen(stopfname, "r"))) /* Is the stop-file present? If yes, interrupt the run. */
        {
          fclose(fd);
          printf("stop-file detected. stopping.\n");
          stopflag = 1;
          unlink(stopfname);
        }

      sprintf(stopfname, "%srestart", All.OutputDir);
      if((fd = fopen(stopfname, "r"))) /* Is the restart-file present? If yes, write a user-requested restart file. */
        {
          fclose(fd);
          printf("restart-file detected. writing restart files.\n");
          stopflag = 3;
          unlink(stopfname);
        }

      if(CPUThisRun > 0.85 * All.TimeLimitCPU) /* are we running out of CPU-time ? If yes, interrupt run. */
        {
          printf("reaching time-limit. stopping.\n");
          stopflag = 2;
        }
    }

  MPI_Bcast(&stopflag, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if(stopflag)
    {
      restart(0); /* write restart file */

      MPI_Barrier(MPI_COMM_WORLD);

      if(stopflag == 3)
        return 0;

      if(stopflag == 2 && ThisTask == 0)
        {
          FILE *fd;
          char contfname[MAXLEN_PATH];
          sprintf(contfname, "%scont", All.OutputDir);
          if((fd = fopen(contfname, "w")))
            fclose(fd);

          if(All.ResubmitOn)
            execute_resubmit_command();
        }
      return 1;
    }

  /* is it time to write a regular restart-file? (for security) */
  if(ThisTask == 0)
    {
      if((CPUThisRun - All.TimeLastRestartFile) >= All.CpuTimeBetRestartFile)
        {
          All.TimeLastRestartFile = CPUThisRun;
          stopflag                = 3;
        }
      else
        stopflag = 0;
    }

  MPI_Bcast(&stopflag, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if(stopflag == 3)
    {
      restart(0); /* write an occasional restart file */
      stopflag = 0;
    }
  return 0;
}

/*! \brief Returns the next output time that is equal or larger than
 *         ti_curr.
 *
 *  \param[in] ti_curr Current simulation time.
 *
 *  \return Next output time.
 */
integertime find_next_outputtime(integertime ti_curr)
{
  int i, iter = 0;
  integertime ti, ti_next;
  double next, time;

  DumpFlagNextSnap = 1;
  ti_next          = -1;

  if(All.OutputListOn)
    {
      for(i = 0; i < All.OutputListLength; i++)
        {
          time = All.OutputListTimes[i];

          if(time >= All.TimeBegin && time <= All.TimeMax)
            {
              if(All.ComovingIntegrationOn)
                ti = (integertime)(log(time / All.TimeBegin) / All.Timebase_interval);
              else
                ti = (integertime)((time - All.TimeBegin) / All.Timebase_interval);

#ifdef PROCESS_TIMES_OF_OUTPUTLIST
              /* first, determine maximum output interval based on All.MaxSizeTimestep */
              integertime timax = (integertime)(All.MaxSizeTimestep / All.Timebase_interval);

              /* make it a power 2 subdivision */
              integertime ti_min = TIMEBASE;
              while(ti_min > timax)
                ti_min >>= 1;
              timax = ti_min;

              double multiplier = ti / ((double)timax);

              /* now round this to the nearest multiple of timax */
              ti = ((integertime)(multiplier + 0.5)) * timax;
#endif /* #ifdef PROCESS_TIMES_OF_OUTPUTLIST */
              if(ti >= ti_curr)
                {
                  if(ti_next == -1)
                    {
                      ti_next          = ti;
                      DumpFlagNextSnap = All.OutputListFlag[i];
                    }

                  if(ti_next > ti)
                    {
                      ti_next          = ti;
                      DumpFlagNextSnap = All.OutputListFlag[i];
                    }
                }
            }
        }
    }
  else
    {
      if(All.ComovingIntegrationOn)
        {
          if(All.TimeBetSnapshot <= 1.0)
            terminate("TimeBetSnapshot > 1.0 required for your simulation.\n");
        }
      else
        {
          if(All.TimeBetSnapshot <= 0.0)
            terminate("TimeBetSnapshot > 0.0 required for your simulation.\n");
        }

      time = All.TimeOfFirstSnapshot;
      iter = 0;

      while(time < All.TimeBegin)
        {
          if(All.ComovingIntegrationOn)
            time *= All.TimeBetSnapshot;
          else
            time += All.TimeBetSnapshot;

          iter++;

          if(iter > 1000000)
            terminate("Can't determine next output time.\n");
        }

      while(time <= All.TimeMax)
        {
          if(All.ComovingIntegrationOn)
            ti = (integertime)(log(time / All.TimeBegin) / All.Timebase_interval);
          else
            ti = (integertime)((time - All.TimeBegin) / All.Timebase_interval);

          if(ti >= ti_curr)
            {
              ti_next = ti;
              break;
            }

          if(All.ComovingIntegrationOn)
            time *= All.TimeBetSnapshot;
          else
            time += All.TimeBetSnapshot;

          iter++;

          if(iter > 1000000)
            terminate("Can't determine next output time.\n");
        }
    }

  if(ti_next == -1)
    {
      ti_next = 2 * TIMEBASE; /* this will prevent any further output */

      mpi_printf("\nRUN: There is no valid time for a further snapshot file.\n");
    }
  else
    {
      if(All.ComovingIntegrationOn)
        next = All.TimeBegin * exp(ti_next * All.Timebase_interval);
      else
        next = All.TimeBegin + ti_next * All.Timebase_interval;

#ifdef TIMESTEP_OUTPUT_LIMIT
      mpi_printf("\nRUN: Limiting timestep to %g to fulfill output frequency", 0.1 * (next - All.Time));
      All.TimestepOutputLimit = 0.1 * (next - All.Time);
#endif /* #ifdef TIMESTEP_OUTPUT_LIMIT */

      mpi_printf("\nRUN: Setting next time for snapshot file to Time_next= %g  (DumpFlag=%d)\n\n", next, DumpFlagNextSnap);
    }

  return ti_next;
}

/*! \brief Creates an empty file called 'end' in the output directory.
 *
 *  The existence of this file can be used e.g. for analysis scripts to
 *  verify that the simulation has run up to its final time and ended without
 *  error. Note that the end-file is completely passive.
 *
 *  \return void
 */
static void create_end_file(void)
{
  FILE *fd;
  char contfname[MAXLEN_PATH];
  sprintf(contfname, "%send", All.OutputDir);
  if((fd = fopen(contfname, "w")))
    fclose(fd);
}

/*! \brief Executes the resubmit command.
 *
 *  \return void
 */
void execute_resubmit_command(void)
{
  char buf[1000];
  sprintf(buf, "%s", All.ResubmitCommand);
#ifndef NOCALLSOFSYSTEM
  system(buf);
#endif /* #ifndef NOCALLSOFSYSTEM */
}