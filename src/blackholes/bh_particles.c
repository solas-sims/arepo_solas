/*! \file blackholes/bh_particles.c
 *  \brief Black hole operations that need all particle types, not just gas cells
 *         (the neighbour tree only holds gas): repositioning, the stellar part of
 *         the torque accretion model, and the blackholes.txt log.
 *
 *  These loop over all local particles once per active black hole and reduce over
 *  tasks, which is cheap for the handful of black holes of an isolated galaxy but
 *  is not meant for cosmological volumes.
 */

#include <math.h>
#include <mpi.h>
#include <stdlib.h>

#include "../main/allvars.h"
#include "../main/proto.h"

#ifdef BH_ACTIVE

typedef struct
{
  double Pos[3], Vel[3];
  double H;
  double L[3];
  int Task, Index;
} bh_info;

/*! \brief Collect the active black holes of all tasks (same list, same order, on every task). */
static bh_info *bh_gather_active(int *ntot)
{
  int nloc    = TimeBinsBh.NActiveParticles;
  int *counts = (int *)mymalloc("bh_counts", NTask * sizeof(int));
  int *bytes  = (int *)mymalloc("bh_bytes", NTask * sizeof(int));
  int *offset = (int *)mymalloc("bh_offset", NTask * sizeof(int));

  MPI_Allgather(&nloc, 1, MPI_INT, counts, 1, MPI_INT, MPI_COMM_WORLD);

  *ntot = 0;
  for(int task = 0; task < NTask; task++)
    {
      offset[task] = *ntot * sizeof(bh_info);
      bytes[task]  = counts[task] * sizeof(bh_info);
      *ntot += counts[task];
    }

  bh_info *local = (bh_info *)mymalloc("bh_local", (nloc + 1) * sizeof(bh_info));
  for(int idx = 0; idx < nloc; idx++)
    {
      int i = TimeBinsBh.ActiveParticleList[idx];
      for(int k = 0; k < 3; k++)
        {
          local[idx].Pos[k] = PPB(i).Pos[k];
          local[idx].Vel[k] = PPB(i).Vel[k];
          local[idx].L[k]   = 0;
        }
      local[idx].H     = BhP[i].Hsml;
      local[idx].Task  = ThisTask;
      local[idx].Index = i;
    }

  /* freed out of allocation order below, so use plain malloc for the result */
  bh_info *all = (bh_info *)malloc((*ntot + 1) * sizeof(bh_info));
  MPI_Allgatherv(local, nloc * sizeof(bh_info), MPI_BYTE, all, bytes, offset, MPI_BYTE, MPI_COMM_WORLD);

  myfree(local);
  myfree(offset);
  myfree(bytes);
  myfree(counts);

  return all;
}

/*! \brief Separation vector from a black hole to particle n. */
static inline double bh_separation(int n, const double *pos, double *d)
{
  double xtmp, ytmp, ztmp;
  d[0] = NEAREST_X(P[n].Pos[0] - pos[0]);
  d[1] = NEAREST_Y(P[n].Pos[1] - pos[1]);
  d[2] = NEAREST_Z(P[n].Pos[2] - pos[2]);

  return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
}

/*! \brief Keep black holes at the local density peak.
 *
 *  Each active black hole moves to the centre of mass of all gas, star and dark matter
 *  particles within BhRepositionRadius and takes their mean velocity. Repeated every
 *  black hole step this is a mean-shift iteration, which converges on the density peak.
 *  Without it a black hole lighter than the halo particles is scattered out of the
 *  galaxy. The gravitational potential minimum (the usual choice) is not used because
 *  P[].Potential only holds a partial potential under HIERARCHICAL_GRAVITY.
 *  BhRepositionRadius = 0 switches this off.
 */
void bh_reposition(void)
{
  double radius = All.BhRepositionRadius;

  if(radius <= 0)
    return;

  int nbh;
  bh_info *bh = bh_gather_active(&nbh);

  for(int b = 0; b < nbh; b++)
    {
      double sum[7] = {0}; /* mass, mass * separation, mass * velocity */
      double d[3];

      for(int n = 0; n < NumPart; n++)
        {
          if(P[n].Type == 5 || P[n].Mass <= 0 || P[n].ID == 0)
            continue;

          if(bh_separation(n, bh[b].Pos, d) >= radius * radius)
            continue;

          sum[0] += P[n].Mass;
          for(int k = 0; k < 3; k++)
            {
              sum[1 + k] += P[n].Mass * d[k];
              sum[4 + k] += P[n].Mass * P[n].Vel[k];
            }
        }

      MPI_Allreduce(MPI_IN_PLACE, sum, 7, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

      if(bh[b].Task == ThisTask && sum[0] > 0)
        {
          int i = bh[b].Index;
          for(int k = 0; k < 3; k++)
            {
              PPB(i).Pos[k] += sum[1 + k] / sum[0];
              PPB(i).Vel[k] = sum[4 + k] / sum[0];
            }
        }
    }

  free(bh);
}

#ifdef TORQUE_ACCRETION
/*! \brief Stellar contribution to the torque accretion model.
 *
 *  Must run after bh_density() (which leaves the gas angular momentum in
 *  BhP[].GasAngularMomentum) and before bh_accretion(). Adds the stars (types 2, 3, 4:
 *  disc, bulge and newly formed stars) within the kernel radius to the angular momentum
 *  that defines the rotation axis, then sums the total and co-rotating stellar mass.
 */
void bh_torque_stars(void)
{
  int nbh;
  bh_info *bh = bh_gather_active(&nbh);

  for(int b = 0; b < nbh; b++)
    {
      double d[3], v[3], h2 = bh[b].H * bh[b].H;
      double L[3] = {0};

      for(int n = 0; n < NumPart; n++)
        {
          if(P[n].Type < 2 || P[n].Type > 4 || P[n].Mass <= 0 || P[n].ID == 0)
            continue;

          if(bh_separation(n, bh[b].Pos, d) >= h2)
            continue;

          for(int k = 0; k < 3; k++)
            v[k] = (P[n].Vel[k] - bh[b].Vel[k]) / All.cf_atime;

          L[0] += P[n].Mass * (d[1] * v[2] - d[2] * v[1]);
          L[1] += P[n].Mass * (d[2] * v[0] - d[0] * v[2]);
          L[2] += P[n].Mass * (d[0] * v[1] - d[1] * v[0]);
        }

      if(bh[b].Task == ThisTask)
        for(int k = 0; k < 3; k++)
          L[k] += BhP[bh[b].Index].GasAngularMomentum[k];

      MPI_Allreduce(MPI_IN_PLACE, L, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

      double mass[2] = {0}; /* total, co-rotating */

      for(int n = 0; n < NumPart; n++)
        {
          if(P[n].Type < 2 || P[n].Type > 4 || P[n].Mass <= 0 || P[n].ID == 0)
            continue;

          if(bh_separation(n, bh[b].Pos, d) >= h2)
            continue;

          for(int k = 0; k < 3; k++)
            v[k] = (P[n].Vel[k] - bh[b].Vel[k]) / All.cf_atime;

          double l_dot = (d[1] * v[2] - d[2] * v[1]) * L[0] + (d[2] * v[0] - d[0] * v[2]) * L[1] + (d[0] * v[1] - d[1] * v[0]) * L[2];

          mass[0] += P[n].Mass;
          if(l_dot > 0)
            mass[1] += P[n].Mass;
        }

      MPI_Allreduce(MPI_IN_PLACE, mass, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

      if(bh[b].Task == ThisTask)
        {
          int i = bh[b].Index;
          for(int k = 0; k < 3; k++)
            BhP[i].GasAngularMomentum[k] = L[k];
          BhP[i].TorqueMstar     = mass[0];
          BhP[i].TorqueMstarDisk = mass[1];
        }
    }

  free(bh);
}
#endif /* #ifdef TORQUE_ACCRETION */

#define BH_LOG_FIELDS 15

/*! \brief Append one line per active black hole to blackholes.txt (all values in code units). */
void bh_write_log(void)
{
  int nloc = TimeBinsBh.NActiveParticles;
  double *local = (double *)mymalloc("bh_log", (nloc + 1) * BH_LOG_FIELDS * sizeof(double));

  for(int idx = 0; idx < nloc; idx++)
    {
      int i       = TimeBinsBh.ActiveParticleList[idx];
      double *r   = &local[idx * BH_LOG_FIELDS];
#ifdef BH_ACCRETION_ACTIVE
      double dt = bh_accretion_dt(i);
#else
      double dt = 0;
#endif

      for(int k = 0; k < BH_LOG_FIELDS; k++)
        r[k] = 0;

      r[0] = (double)PPB(i).ID;
      r[1] = PPB(i).Mass;
      for(int k = 0; k < 3; k++)
        r[2 + k] = PPB(i).Pos[k];
      r[5] = BhP[i].Hsml;
      r[6] = BhP[i].NgbsMass;
      r[7] = dt;
#ifdef BH_ACCRETION_ACTIVE
      r[8] = dt > 0 ? BhP[i].Accretion / dt : 0;
      r[9] = BhP[i].EddingtonRate;
#endif
#ifdef BH_THERMAL_FEEDBACK
      r[10] = BhP[i].ThermalRelease;
      r[11] = BhP[i].ThermalReservoir;
#endif
#ifdef ADP_ACCRETION
      r[12] = BhP[i].ADP_ReservoirMass;
      r[13] = BhP[i].ADP_DiscMass;
#endif
#ifdef TORQUE_ACCRETION
      r[14] = BhP[i].TorqueFd;
#endif
    }

  int *counts = (int *)mymalloc("bh_counts", NTask * sizeof(int));
  int *offset = (int *)mymalloc("bh_offset", NTask * sizeof(int));
  int ndbl    = nloc * BH_LOG_FIELDS;

  MPI_Allgather(&ndbl, 1, MPI_INT, counts, 1, MPI_INT, MPI_COMM_WORLD);

  int ntot = 0;
  for(int task = 0; task < NTask; task++)
    {
      offset[task] = ntot;
      ntot += counts[task];
    }

  double *all = (double *)mymalloc("bh_log_all", (ntot + 1) * sizeof(double));
  MPI_Gatherv(local, ndbl, MPI_DOUBLE, all, counts, offset, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  if(ThisTask == 0)
    {
      for(int j = 0; j < ntot; j += BH_LOG_FIELDS)
        {
          fprintf(FdBlackHoles, "%.10g %lld", All.Time, (long long)all[j]);
          for(int k = 1; k < BH_LOG_FIELDS; k++)
            fprintf(FdBlackHoles, " %.8g", all[j + k]);
          fprintf(FdBlackHoles, "\n");
        }
      fflush(FdBlackHoles);
    }

  myfree(all);
  myfree(offset);
  myfree(counts);
  myfree(local);
}

#endif /* #ifdef BH_ACTIVE */
