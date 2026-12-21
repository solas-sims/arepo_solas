#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../main/allvars.h"
#include "../main/proto.h"
#ifdef DUST
#include "../dust/dust.h"
#endif

#if defined(WINDS) || defined(SUPERNOVAE)

/* SN host-injection modes, returned by SN_feedback_radius() */
#define MESH 0 /* Couple across Voronoi faces */
#define HOST 1 /* Thermal dump into host  */

/* Percent thermal energy in the energy conserving phase (Sedov-Taylor) of an SN */
#define SN_F_THERMAL 0.72 

/* Multiplier on the terminal momentum cap of unresolved SNe (default 1: the Kimm & Cen fit). Set with
 * SN_TERMINAL_MOMENTUM_BOOST=<x> in Config.sh. */
#ifndef SN_TERMINAL_MOMENTUM_BOOST
#define SN_TERMINAL_MOMENTUM_BOOST 1.0
#endif

#ifdef SN_STOCHASTIC_THERMAL
/* Stochastic thermal injection (Dalla Vecchia & Schaye 2012 style) for unresolved SNe. The thermal share of an event goes to
 * ONE face neighbour, chosen with probability proportional to its weight |wbar_j|, which is heated by a fixed temperature rise
 * SN_STOCHASTIC_DT [K] with probability p_j = E_th / (m_j du_target); otherwise nothing is heated. The expected energy given to
 * each neighbour equals the deterministic share. The momentum, ejecta and swept-mass channels are unchanged. */
#ifndef SN_STOCHASTIC_DT
#define SN_STOCHASTIC_DT 10.0e6
#endif
#endif

#ifdef STAR_FEEDBACK_DIAGNOSTIC
/* Accumulated since the last report (this task): unresolved (mesh-coupled) SN events and host-dump events. */
#define SNDIAG_N 16
double SNDiag[SNDIAG_N];
enum { D_NMESH, D_NHOST, D_NSN, D_NCAPPED, D_PSN, D_PE, D_EKIN, D_ESN, D_DTTH, D_MNB, D_MHOST, D_DMH,
       D_NHEAT, D_DTHEAT, D_EEXP, D_EREAL };
#endif

/* Kick packet sent to remote face-neighbor cells */
struct Feedback_Kick
{ 
  /* Cell index on the receiving task */
  int CellIndex; 

#ifdef WINDS
  MyDouble DeltaMass;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble DeltaChem[GRACKLE_SPECIES_NUMBER];
#endif
#ifdef METALS
  MyDouble DeltaMetals;
#endif
  MyDouble DeltaP[3];
  MyDouble DeltaE;
#endif

#ifdef SUPERNOVAE
  MyDouble SN_DeltaMass;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble SN_DeltaChem[GRACKLE_SPECIES_NUMBER];
#endif
#ifdef METALS
  MyDouble SN_DeltaMetals;
#endif
#ifdef DUST
  MyDouble SN_DeltaDust; /* signed: production minus shock destruction */
#endif
  MyDouble SN_DeltaP[3];
  MyDouble SN_DeltaE;
#endif

#ifdef STAR_HII_HEATING
  integertime HIIUntil; /* 0: this cell was not ionised by this star */
#endif
};

#ifdef STAR_HII_HEATING
#if !defined(WINDS) || !defined(AGORA_SF)
#error "STAR_HII_HEATING requires WINDS and AGORA_SF"
#endif

#define HII_ALPHA_B 2.6e-13 /* case B recombination coefficient at 1e4 K, cm^3 s^-1 */

/* photon budget of this task since the last report: emitted and spent [s^-1 summed over star steps], cells and mass ionised */
static double HIIStat[4];
static int HIICalls = 0;

/* Ionising photons per second needed to keep a cell of this comoving density and volume ionised */
static double hii_recombination_rate(double density, double volume)
{
  double n_H = HYDROGEN_MASSFRAC * density * All.cf_UnitDensity_in_cgs / PROTONMASS;
  double N_H = HYDROGEN_MASSFRAC * density * volume * All.cf_UnitMass_in_g / PROTONMASS;
  return HII_ALPHA_B * n_H * N_H;
}
#endif /* #ifdef STAR_HII_HEATING */

#ifdef STAR_FEEDBACK_IMMEDIATE_DEPOSIT
/* Local cells that received a kick during this call of star_feedback(); flushed to their conserved variables at the end */
static int *TouchedCells = NULL;
static int NTouched = 0, MaxTouched = 0;

static void note_touched_cell(int j)
{
  if(NTouched >= MaxTouched)
    {
      MaxTouched = (MaxTouched > 0) ? 2 * MaxTouched : 1024;
      TouchedCells = realloc(TouchedCells, MaxTouched * sizeof(int));
    }
  TouchedCells[NTouched++] = j;
}
#endif /* #ifdef STAR_FEEDBACK_IMMEDIATE_DEPOSIT */

/* Apply a kick packet to a local cell */
static void apply_kick(int j, const struct Feedback_Kick *Kick)
{
#ifdef STAR_HII_HEATING
  if(Kick->HIIUntil > SphP[j].HIIUntil)
    SphP[j].HIIUntil = Kick->HIIUntil;
#endif
#ifdef STAR_FEEDBACK_IMMEDIATE_DEPOSIT
  note_touched_cell(j);
#endif
#ifdef WINDS
  SphP[j].StarMassFeed += Kick->DeltaMass;
  All.StarFeedbackLocal[0] += Kick->DeltaMass;
#if GRACKLE_CHEMISTRY >= 1
  for(int s = 0; s < GRACKLE_SPECIES_NUMBER; s++)
    SphP[j].StarChemFeed[s] += Kick->DeltaChem[s];
#endif
#ifdef METALS
  SphP[j].StarMetalsFeed += Kick->DeltaMetals;
  All.StarFeedbackLocal[1] += Kick->DeltaMetals;
#endif
  for(int k = 0; k < 3; k++)
    SphP[j].StarMomentumFeed[k] += Kick->DeltaP[k];

  SphP[j].StarEnergyFeed += Kick->DeltaE;
  All.StarFeedbackLocal[2] += Kick->DeltaE;
#endif 

#ifdef SUPERNOVAE
  SphP[j].StarMassFeed += Kick->SN_DeltaMass;
  All.StarFeedbackLocal[0] += Kick->SN_DeltaMass;
#if GRACKLE_CHEMISTRY >= 1
  for(int s = 0; s < GRACKLE_SPECIES_NUMBER; s++)
    SphP[j].StarChemFeed[s] += Kick->SN_DeltaChem[s];
#endif
#ifdef METALS
  SphP[j].StarMetalsFeed += Kick->SN_DeltaMetals;
  All.StarFeedbackLocal[1] += Kick->SN_DeltaMetals;
#endif
#ifdef DUST
  SphP[j].StarDustFeed += Kick->SN_DeltaDust;
#endif
  for(int k = 0; k < 3; k++)
    SphP[j].StarMomentumFeed[k] += Kick->SN_DeltaP[k];

  SphP[j].StarEnergyFeed += Kick->SN_DeltaE;
  All.StarFeedbackLocal[2] += Kick->SN_DeltaE;
#endif 
}

/* Mirror of apply_kick(), but for the local copy of a remote cell (ghost) */
static void apply_kick_primexch(int particle, const struct Feedback_Kick *Kick)
{
#ifdef WINDS
  PrimExch[particle].MassFeed += Kick->DeltaMass;
#ifdef METALS
  PrimExch[particle].MetalsFeed += Kick->DeltaMetals;
#endif
  for(int k = 0; k < 3; k++)
    PrimExch[particle].MomentumFeed[k] += Kick->DeltaP[k];
#endif

#ifdef SUPERNOVAE
  PrimExch[particle].MassFeed += Kick->SN_DeltaMass;
#ifdef METALS
  PrimExch[particle].MetalsFeed += Kick->SN_DeltaMetals;
#endif
#ifdef DUST
  PrimExch[particle].DustFeed += Kick->SN_DeltaDust;
#endif
  for(int k = 0; k < 3; k++)
    PrimExch[particle].MomentumFeed[k] += Kick->SN_DeltaP[k];
#endif
}

#ifdef SUPERNOVAE
/*
 * Solve the energy-conserving SN momentum quadratic
 *
 * alpha p^2 + beta p + gamma = 0 , gamma = dU_SN,th - E_SN <= 0
 *
 * and return the physical (positive) root
 *
 * p_SN = (-beta + sqrt(beta^2 - 4 alpha gamma)) / (2 alpha)
 */
static void SN_compute(int ev, int h, double alpha, double beta, double gamma, double NgbsDensity, double NgbsMetallicity, double *p,
                       double *p_energy, double *p_terminal)
{
  *p_energy = *p_terminal = 0.0;

  if(alpha <= 0.0)
    {
      *p = 0.0;
      return;
    }

  double disc = beta * beta - 4.0 * alpha * gamma;
  
  if(disc < 0.0)
    disc = 0.0;

  double p_SN = (-beta + sqrt(disc)) / (2.0 * alpha);
  
  if(p_SN < 0.0)
    p_SN = 0.0;

  /* Terminal momentum: T. Kimm et al. (2015) and Matthew Smith (2026) */
  Mechanical_Feedback_Data *MechanicalFeedbackData = &MechanicalFeedbackEvents.MechanicalFeedbackData[ev + h];
  Mechanical_Feedback *MechanicalFeedback = &MechanicalFeedbackData->MechanicalFeedback;

  double E_SN  = MechanicalFeedback->SN_EnergyInject;
  double E51 = E_SN * All.cf_UnitEnergy_in_cgs / SN_ENERGY;
  
  double n_H = HYDROGEN_MASSFRAC * NgbsDensity * All.cf_UnitDensity_in_cgs / PROTONMASS;
  
  double Zsol = fmax(NgbsMetallicity / 0.0127, 0.01);

 
  double p_term = 3.0e5 /* Msun km/s */
                * pow(E51, 16.0 / 17.0)
                * pow(n_H, -2.0 / 17.0)
                * pow(Zsol, -0.14);
  
  /* Msun km/s -> cgs, then to code momentum; cf_UnitMomentum_in_cgs carries the 1/a so the
   * cap is in the same canonical (a * p_phys) convention as p_SN */
  p_term *= SN_TERMINAL_MOMENTUM_BOOST;

  p_term *= SOLAR_MASS * 1.0e5 / All.cf_UnitMomentum_in_cgs;

  *p_energy = p_SN;
  *p_terminal = p_term;

  if(p_SN > p_term)
    p_SN = p_term;

  *p = p_SN;
}
#endif

#ifdef WINDS
/*
 * TODO
 */
static int Wind_feedback_radius(int i, int ev, int h)
{
  return MESH;
}

/*
 * Host-only injection path: deposit this star's wind mass, metals,
 * momentum, and energy budget directly into its host cell, with no
 * mesh-neighbour loop.
 */
static void Wind_feedback_host(int i, int ev, int h, int mode)
{
  terminate("Wind_feedback_host: host-mode winds not yet implemented (cell %d, mode %d)\n", i, mode);
}
#endif

#ifdef SUPERNOVAE
/* 
 * Sedov/cooling radius check: is the host cell able to resolve the
 * pressure-driven expansion of this SN?
 * Kim & Ostriker (2015)-> r_SN = 22.6 pc * (E_SN / SN_ENERGY erg)^0.29 * (rho_h / (1.4*m_p) / cm^-3)^(-0.42) 
 */
static int SN_feedback_radius(int i, int ev, int h)
{
  double r_host = get_cell_radius(i); 

  Mechanical_Feedback_Data *MechanicalFeedbackData = &MechanicalFeedbackEvents.MechanicalFeedbackData[ev + h];
  Mechanical_Feedback *MechanicalFeedback = &MechanicalFeedbackData->MechanicalFeedback;
  
  double E_SN = MechanicalFeedback->SN_EnergyInject;
 
  double E51 = E_SN * All.cf_UnitEnergy_in_cgs / SN_ENERGY;
  
  double rho = (P[i].Mass + SphP[i].StarMassFeed) / SphP[i].Volume;
  double rho_cgs = rho * All.cf_UnitDensity_in_cgs;

  /* Based on Kim & Ostriker */
  double n_cgs = rho_cgs / (1.4 * PROTONMASS); 
 
  double r_SN_pc = 22.6 * pow(E51, 0.29) * pow(n_cgs, -0.42); /* parsec */
  double r_SN = (r_SN_pc * PARSEC) / All.cf_UnitLength_in_cm; /* code units */

  /* Thermal dump into host  */
  if(r_host < r_SN / 10.0)
    return HOST;
  
  /* Couple across Voronoi faces */ 
  return MESH;
}
 
/* 
 * Host-only injection path: deposit this star's SN mass, momentum, and
 * energy budget directly into its host cell, with no
 * mesh-neighbour loop. Density/metallicity feeding into SN_compute() are
 * the host cell's own (unweighted) values, since there is nothing to average over.
 */
static void SN_feedback_host(int i, int ev, int h, int mode)
{
  Mechanical_Feedback_Data *MechanicalFeedbackData = &MechanicalFeedbackEvents.MechanicalFeedbackData[ev + h];
  Mechanical_Feedback *MechanicalFeedback = &MechanicalFeedbackData->MechanicalFeedback;

  int k;

  double m_ej = MechanicalFeedback->SN_MassLoss;

  double sq_vstar = MechanicalFeedback->StarVelocity[0]*MechanicalFeedback->StarVelocity[0]
  + MechanicalFeedback->StarVelocity[1]*MechanicalFeedback->StarVelocity[1]
  + MechanicalFeedback->StarVelocity[2]*MechanicalFeedback->StarVelocity[2];

  double E;

  if(mode == HOST)
    {
      /* Thermal + advected-mass dump: no directed momentum into the host */
      E = 0.5 * m_ej * sq_vstar + MechanicalFeedback->SN_EnergyInject;
    }
  else
    terminate("SN_feedback_host: unknown mode %d for host cell %d\n", mode, i);

  struct Feedback_Kick Kick = {0};
  Kick.CellIndex = i;

  Kick.SN_DeltaMass = m_ej;
#if GRACKLE_CHEMISTRY >= 1
  Kick.SN_DeltaChem[CHEM_HII] = MechanicalFeedback->SN_HLoss;
  Kick.SN_DeltaChem[CHEM_HeIII] = MechanicalFeedback->SN_HeLoss;
#endif
#ifdef METALS
  Kick.SN_DeltaMetals = MechanicalFeedback->SN_MetalsLoss;
#endif
#ifdef DUST
  /* HOST mode fires when the host cell is much smaller than the SN remnant
   * (r_host < r_SN/10, see SN_feedback_radius()) -- there is no swept-mass
   * split to compute here, so the whole cell is treated as processed by the
   * shock: all of its pre-existing dust is destroyed, and freshly-condensed
   * SN dust is added. */
  {
    double host_dust     = SphP[i].GasDustMass + SphP[i].StarDustFeed;
    double host_gas_mass = P[i].Mass + SphP[i].StarMassFeed;
    double dust_destroyed =
        dust_destruction_sn(DUST_PHASE1_SPECIES, host_dust, host_gas_mass, host_gas_mass, 1.0);
    Kick.SN_DeltaDust = dust_production_sn(DUST_PHASE1_SPECIES, MechanicalFeedback->SN_MetalsLoss) - dust_destroyed;
  }
#endif
  /* Advected mass only: ejecta carries the star's own velocity */
  for(k = 0; k < 3; k++)
    Kick.SN_DeltaP[k] = m_ej * MechanicalFeedback->StarVelocity[k];

  Kick.SN_DeltaE = E;

  apply_kick(i, &Kick);
}
#endif

/* star_feedback() -> main entry point */
void star_feedback(void)
{
  TIMER_START(CPU_STARS_FEEDBACK);

  /* Most faces a host cell may have. A Voronoi cell has about 14 faces on average, but a large, hot cell wrapped around a
   * compact clump of many small cells (stars forming at 1000 cm^-3 in a cavity, as in the FIRE-like AGORA runs) can have
   * several hundred. All arrays sized by it live on the stack (about 100 kB at 1024). */
  #define MAX_FACES 1024

  int ev, h, i, k, q, f;
  double xtmp, ytmp, ztmp;

  int n_export = 0;
  int max_export = 20 * MechanicalFeedbackEvents.NumEvents;
  
  int *ExportTask = (int *) mymalloc_movable(&ExportTask, "ExportTask", max_export * sizeof(int));
  struct Feedback_Kick *ExportBuf =
  (struct Feedback_Kick *) mymalloc_movable(&ExportBuf, "ExportBuf", max_export * sizeof(struct Feedback_Kick));

#ifdef STAR_FEEDBACK_IMMEDIATE_DEPOSIT
  NTouched = 0;
#endif

  /* Act on host cells */
  for(ev = 0; ev < MechanicalFeedbackEvents.NumEvents;)
    {
      i = MechanicalFeedbackEvents.MechanicalFeedbackData[ev].HostIndex;

      for(h = 0; h < SphP[i].Host; h++)
        {                    
          int flag_wind = 0, flag_sn = 0;
          int flag_wind_host = 0, flag_sn_host = 0;
          int flag_hii = 0;

          Mechanical_Feedback_Data *MechanicalFeedbackData = &MechanicalFeedbackEvents.MechanicalFeedbackData[ev + h];
          Mechanical_Feedback *MechanicalFeedback = &MechanicalFeedbackData->MechanicalFeedback;

#ifdef WINDS
          if(MechanicalFeedback->MassLoss)
            flag_wind = 1;
#endif

#ifdef SUPERNOVAE
          if(MechanicalFeedback->SN_MassLoss || MechanicalFeedback->SN_EnergyInject)
            flag_sn = 1;
#endif
        
#ifdef WINDS
          /* Wind radius */
          /* Skip the mesh-neighbour geometry entirely and dump Wind into the host cell */
          if(flag_wind)
            {
              int wind_mode = Wind_feedback_radius(i, ev, h);
              
              if(wind_mode != MESH)
                {
                  Wind_feedback_host(i, ev, h, wind_mode);
                  flag_wind_host = 1;
                }
            }
#endif

#ifdef SUPERNOVAE
          /* SN radius */
          /* Skip the mesh-neighbour geometry entirely and dump SN into the host cell */
          if(flag_sn)
            {
              int sn_mode = SN_feedback_radius(i, ev, h);

              if(sn_mode != MESH)
                {
                  SN_feedback_host(i, ev, h, sn_mode);
#ifdef STAR_FEEDBACK_DIAGNOSTIC
                  SNDiag[D_NHOST] += 1;
#endif
                  flag_sn_host = 1;
                }
            }
#endif
          
#ifdef STAR_HII_HEATING
          if(MechanicalFeedback->IonRate > 0)
            flag_hii = 1;
#endif

          /* No feedback star */
          if(!flag_wind && !flag_sn && !flag_hii)
            continue;
          
          /* Host deposition */
          if((!flag_wind || flag_wind_host) && (!flag_sn || flag_sn_host) && !flag_hii)
            continue;

          /* Treat periodic boundaries */
          double xstar[3];

          xstar[0] = P[i].Pos[0] - NEAREST_X(P[i].Pos[0] - MechanicalFeedback->StarPosition[0]);
          xstar[1] = P[i].Pos[1] - NEAREST_Y(P[i].Pos[1] - MechanicalFeedback->StarPosition[1]);
          xstar[2] = P[i].Pos[2] - NEAREST_Z(P[i].Pos[2] - MechanicalFeedback->StarPosition[2]);

          /* Mesh deposition */
          /* We will loop over the cell faces 4 times */
          int n_faces = 0;
          int dc_list[MAX_FACES];     

          /* GEOMETRY: passes 1 & 2 (Voronoi mesh) */
          /* Compute weights */
          double nplus[3], nminus[3], fplus[3], fminus[3];
          
          for(k = 0; k < 3; k++) 
            nplus[k] = nminus[k] = fplus[k] = fminus[k] = 0.0;
      
          /* Accumulate helper */
          double Splus[3], Sminus[3];
          
          for(k = 0; k < 3; k++)
            Splus[k] = Sminus[k] = 0.0;

          /* First pass */            
          q = SphP[i].first_connection;

          while(q >= 0)
            {
              if(q < 0 || q >= MaxNvc)
                {
                  char buf[1000];
                  sprintf(buf, "Strange connectivity q=%d Nvc=%d", q, MaxNvc);
                  terminate(buf);
                }
              
              int dp = DC[q].dp_index;
              int vf = DC[q].vf_index;
              int particle = Mesh.DP[dp].index;
          
              /* Cell has been removed */
              if(particle < 0)
                {
                  if(q == SphP[i].last_connection)
                    break;
                  
                  q = DC[q].next;
                    continue;
                }

              /* Face normal - from cell generator to cell generator */
              double n[3], nn; 

              n[0] = Mesh.DP[dp].x - P[i].Pos[0];
              n[1] = Mesh.DP[dp].y - P[i].Pos[1];
              n[2] = Mesh.DP[dp].z - P[i].Pos[2];
          
              nn = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);

              /* Star-to-face direction */
              double d[3], dd; 
                  
              d[0] = Mesh.VF[vf].cx - xstar[0];
              d[1] = Mesh.VF[vf].cy - xstar[1];
              d[2] = Mesh.VF[vf].cz - xstar[2];
              
              dd = sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);

              if(nn > 0.0 && dd > 0.0 && Mesh.VF[vf].area > 0.0)
                {
                  n[0] /= nn;  n[1] /= nn;  n[2] /= nn;
                  
                  d[0] /= dd;  d[1] /= dd;  d[2] /= dd;

                  double costheta = n[0]*d[0] + n[1]*d[1] + n[2]*d[2];
                  if(costheta < 0.0) costheta = 0.0;
            
                  double omega = 0.5 * (1 - 1 / sqrt(1 + Mesh.VF[vf].area * costheta / (M_PI * dd*dd)));

                  /* Star-to-cell direction */
                  double r[3], rr; 
                  
                  r[0] = Mesh.DP[dp].x - xstar[0];
                  r[1] = Mesh.DP[dp].y - xstar[1];
                  r[2] = Mesh.DP[dp].z - xstar[2];

                  rr = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);

                  if(rr > 0.0)
                    {
                      r[0] /= rr;  r[1] /= rr;  r[2] /= rr;

                      for(k = 0; k < 3; k++)
                        {
                          nplus[k] = r[k] >= 0 ? r[k] : 0;
                          nminus[k] = r[k] < 0 ? r[k] : 0; 
                        
                          Splus[k] += omega * fabs(nplus[k]);
                          Sminus[k] += omega * fabs(nminus[k]);
                        }
                    }
                }
          
              if(n_faces >= MAX_FACES)
                terminate("star_feedback: MAX_FACES=%d exceeded for cell %d (ID %llu, density %g, volume %g)\n", MAX_FACES, i,
                          (unsigned long long)P[i].ID, SphP[i].Density, SphP[i].Volume);

              dc_list[n_faces++] = q;

              if(q == SphP[i].last_connection) 
                break;
          
              q = DC[q].next;
            }

          double weights[MAX_FACES][3];
          double wtot = 0.0; 
  
          /* Second pass */
          for(f = 0; f < n_faces; f++)
            {
              q = dc_list[f];
          
              int dp = DC[q].dp_index;
              int vf = DC[q].vf_index;

              double w[3] = {0.0, 0.0, 0.0};

             /* Face normal - from cell generator to cell generator */
              double n[3], nn; 

              n[0] = Mesh.DP[dp].x - P[i].Pos[0];
              n[1] = Mesh.DP[dp].y - P[i].Pos[1];
              n[2] = Mesh.DP[dp].z - P[i].Pos[2];
          
              nn = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);

              /* Star-to-face direction */
              double d[3], dd; 
                  
              d[0] = Mesh.VF[vf].cx - xstar[0];
              d[1] = Mesh.VF[vf].cy - xstar[1];
              d[2] = Mesh.VF[vf].cz - xstar[2];
              
              dd = sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);

              if(nn > 0.0 && dd > 0.0 && Mesh.VF[vf].area > 0.0)
                {
                  n[0] /= nn;  n[1] /= nn;  n[2] /= nn;
                  
                  d[0] /= dd;  d[1] /= dd;  d[2] /= dd;

                  double costheta = n[0]*d[0] + n[1]*d[1] + n[2]*d[2];
                  if(costheta < 0.0) costheta = 0.0;
            
                  double omega = 0.5 * (1 - 1 / sqrt(1 + Mesh.VF[vf].area * costheta / (M_PI * dd*dd)));

                  /* Star-to-cell direction */
                  double r[3], rr; 
                  
                  r[0] = Mesh.DP[dp].x - xstar[0];
                  r[1] = Mesh.DP[dp].y - xstar[1];
                  r[2] = Mesh.DP[dp].z - xstar[2];

                  rr = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);

                  if(rr > 0.0)
                    {
                      r[0] /= rr;  r[1] /= rr;  r[2] /= rr;
                    
                      for(k = 0; k < 3; k++)
                        {
                          nplus[k] = r[k] >= 0 ? r[k] : 0;
                          nminus[k] = r[k] < 0 ? r[k] : 0; 
                          fplus[k] = (Splus[k] > 0.0) ? sqrt(0.5 * (1 + Sminus[k]*Sminus[k] / (Splus[k]*Splus[k]))) : 0;
                          fminus[k] =(Sminus[k] > 0.0) ? sqrt(0.5 * (1 + Splus[k]*Splus[k] / (Sminus[k]*Sminus[k]))) : 0;

                          w[k] = omega * (nplus[k] * fplus[k] + nminus[k] * fminus[k]); 
                        }
                    }                                         
                }
                
              for(k = 0; k < 3; k++)
                weights[f][k] = w[k];
                                    
              wtot += sqrt(w[0]*w[0] + w[1]*w[1] + w[2]*w[2]);
            }

          if(wtot <= 0.0)
            terminate("STAR_FEEDBACK: invalid weight for host cell %d\n", i);
    
#ifdef SUPERNOVAE
          /* Directed momentum magnitude and thermal budget for this event */
          double p_SN = 0.0;
          double dU_SN_th = 0.0;

          /* Stochastic thermal injection: face that receives the whole thermal budget (-1: none) and the energy it receives */
          int SN_hot_f = -1;
          double SN_hot_E = 0.0;

          /* Ejecta mass */
          double m_ej = MechanicalFeedback->SN_MassLoss;

          /* Ejecta internal energy; cold ejecta default */
          double U_ej = 0.0;

          /* Approximate SN shell mass */
          double E_SN = MechanicalFeedback->SN_EnergyInject;
          double E51 = E_SN * All.cf_UnitEnergy_in_cgs / SN_ENERGY;

          double rho = (P[i].Mass + SphP[i].StarMassFeed) / SphP[i].Volume;
          double rho_cgs = rho * All.cf_UnitDensity_in_cgs;

          double n_cgs = rho_cgs / (1.4 * PROTONMASS);

          /* Shell mass from Kim & Ostriker (2015) */
          double Msh = (1680.0 / All.cf_UnitMass_in_Msun) * pow(E51, 0.87) * pow(n_cgs, -0.26);

          /* Host swept mass and internal energy */
          double m_h = P[i].Mass + SphP[i].StarMassFeed;

          double shell_sweep_frac = fmin(All.SN_HostShellSweepFrac, 0.9);
          double dm_h = shell_sweep_frac * fmin(Msh, m_h);
          dm_h = fmin(dm_h, m_h - 0.1 * P[i].Mass);
          dm_h = fmax(dm_h, 0.0);

#if GRACKLE_CHEMISTRY >= 1
          double dmChem_h[GRACKLE_SPECIES_NUMBER];
            for(int s = 0; s < GRACKLE_SPECIES_NUMBER; s++)
              dmChem_h[s] = dm_h * (SphP[i].GrackleSpeciesConserved(GRACKLE_SPECIES_INDEX + s) + SphP[i].StarChemFeed[s]) / m_h;
#endif

#ifdef METALS
          double dmZ_h = dm_h * (SphP[i].GasMetals + SphP[i].StarMetalsFeed) / m_h;
#endif

#ifdef DUST
          /* Dust contained in the swept mass: destroyed by the shock, not
           * redistributed intact like dmZ_h (see dust.h). Implemented via
           * dust_destruction_sn() with dm_h itself as the McKee-style
           * destroy-mass threshold, so it reduces exactly to the swept-mass
           * fraction of the host's current dust. */
          double dmD_h = dust_destruction_sn(DUST_PHASE1_SPECIES, SphP[i].GasDustMass + SphP[i].StarDustFeed, m_h, dm_h, 1.0);
#endif

          double p_h[3], v_h[3];
          for(k = 0; k < 3; k++)
            {
              p_h[k] = (SphP[i].Momentum[k] + SphP[i].StarMomentumFeed[k]);
              v_h[k] = (SphP[i].Momentum[k] + SphP[i].StarMomentumFeed[k]) / m_h;
            }

          double K_h = (p_h[0]*p_h[0] + p_h[1]*p_h[1] + p_h[2]*p_h[2]) / (2 * m_h);
          double U_h = SphP[i].Energy + SphP[i].StarEnergyFeed - K_h;
          
          if(U_h < 0.0)
            U_h = 0.0;    
          
          double dU_h = (dm_h / m_h) * U_h; 

          /* Total advected (ejecta + swept host) mass */
          double m_feed = m_ej + dm_h; 

          /* Per-face state carried from the coefficient pass to deposition */
          double SN_ptilde[MAX_FACES][3]; /* pre-kick momentum m_j v_j + advected */
          double SN_mfj[MAX_FACES];       /* final neighbour mass m_j + |w|m_dep   */
          double SN_wj[MAX_FACES];        /* |wbar_j|, the share of the event received by face j */
          double SN_KEj[MAX_FACES];       /* initial neighbour kinetic energy      */
          double SN_Dj[MAX_FACES];        /* kinetic energy dissipated in-place    */

          if(flag_sn && !flag_sn_host)
            {
              /* Quadratic coefficients alpha p^2 + beta p + gamma = 0 */
              double alpha = 0.0, beta = 0.0;

              /* Ngbs properties (for the optional terminal-momentum cap) */
              double NgbsDensity = 0.0, NgbsMetallicity = 0.0;

              double sq_vstar = MechanicalFeedback->StarVelocity[0]*MechanicalFeedback->StarVelocity[0]
              + MechanicalFeedback->StarVelocity[1]*MechanicalFeedback->StarVelocity[1]
              + MechanicalFeedback->StarVelocity[2]*MechanicalFeedback->StarVelocity[2];

              double sq_vh = v_h[0]*v_h[0] + v_h[1]*v_h[1] + v_h[2]*v_h[2];

              /* Coefficient pass */
              for(f = 0; f < n_faces; f++)
                {
                  q = dc_list[f];

                  int dp = DC[q].dp_index;
                  int particle = Mesh.DP[dp].index;

                  if(particle >= NumGas && Mesh.DP[dp].task == ThisTask)
                    particle -= NumGas;

                  double wbar[3];

                  for(k = 0; k < 3; k++)
                    wbar[k] = weights[f][k] / wtot;

                  double sq_wbar = (wbar[0]*wbar[0] + wbar[1]*wbar[1] + wbar[2]*wbar[2]);
                  double sqrtsq_wbar = sqrt(sq_wbar);

                  double mj, vj[3];
                  if(Mesh.DP[dp].task == ThisTask)
                    {
                      mj = P[particle].Mass + SphP[particle].StarMassFeed;

                      for(k = 0; k < 3; k++)
                        vj[k] = (SphP[particle].Momentum[k] + SphP[particle].StarMomentumFeed[k]) / mj;
                    }
                  else
                    {
                      mj = PrimExch[particle].Mass + PrimExch[particle].MassFeed;

                      for(k = 0; k < 3; k++)
                        vj[k] = (PrimExch[particle].Momentum[k] + PrimExch[particle].MomentumFeed[k]) / mj;
                    }

                  double sq_vj = vj[0]*vj[0] + vj[1]*vj[1] + vj[2]*vj[2];

                  /* Pre-kick momentum: neighbour + advected ejecta (at v_star) + advected swept host (at v_host) */
                  double ptilde[3];
                  for(k = 0; k < 3; k++)
                    ptilde[k] = mj * vj[k] + (m_ej * MechanicalFeedback->StarVelocity[k] + dm_h * v_h[k]) * sqrtsq_wbar;

                  double mfj = mj + m_feed * sqrtsq_wbar;
                  double sq_ptilde = ptilde[0]*ptilde[0] + ptilde[1]*ptilde[1] + ptilde[2]*ptilde[2];
                  double bw_dot_pt = wbar[0]*ptilde[0] + wbar[1]*ptilde[1] + wbar[2]*ptilde[2];

                  /* alpha = sum |wbar|^2 / (2 m_f) ; beta = sum wbar.ptilde / m_f */
                  alpha += sq_wbar / (2.0 * mfj);
                  beta += bw_dot_pt / mfj;

                  /* Kinetic energy dissipated in the inelastic merge of the
                   * (neighbour, ejecta, host) streams; thermalised in place. */
                  double ke_streams = 0.5 * mj * sq_vj + 0.5 * m_ej * sqrtsq_wbar * sq_vstar + 0.5 * dm_h * sqrtsq_wbar * sq_vh;

                  double D = ke_streams - 0.5 * sq_ptilde / mfj;
                  
                  if(D < 0.0)
                    D = 0.0;

                  for(k = 0; k < 3; k++)
                    SN_ptilde[f][k] = ptilde[k];
                  
                  SN_mfj[f] = mfj;
                  SN_wj[f] = sqrtsq_wbar;
                  SN_KEj[f] = 0.5 * mj * sq_vj;
                  SN_Dj[f] = D;

                  if(Mesh.DP[dp].task == ThisTask)
                    {
                      NgbsDensity += mj / SphP[particle].Volume * sqrtsq_wbar;
#ifdef METALS
                      NgbsMetallicity += (SphP[particle].GasMetals + SphP[particle].StarMetalsFeed) / mj * sqrtsq_wbar;
#endif
                    }
                  else
                    {
                      NgbsDensity += mj / PrimExch[particle].Volume * sqrtsq_wbar;
#ifdef METALS
                      NgbsMetallicity += (PrimExch[particle].Metals + PrimExch[particle].MetalsFeed) / mj * sqrtsq_wbar;
#endif
                    }
                }

              /* gamma = dU_SN,th - E_SN, then solve the quadratic for p_SN */
              dU_SN_th = SN_F_THERMAL * E_SN;
              double gamma = dU_SN_th - E_SN;

              double p_energy, p_terminal;
              SN_compute(ev, h, alpha, beta, gamma, NgbsDensity, NgbsMetallicity, &p_SN, &p_energy, &p_terminal);

#ifdef SN_STOCHASTIC_THERMAL
              {
                /* Target specific energy in code units: du = k dT / ((gamma-1) mu m_p), mu = 0.6 */
                double du_cgs = BOLTZMANN * SN_STOCHASTIC_DT / (GAMMA_MINUS1 * 0.6 * PROTONMASS);
                double du_target = du_cgs / (All.cf_UnitEnergy_in_cgs / (All.cf_UnitMass_in_Msun * SOLAR_MASS));

                double wsum_s = 0.0, P_tot = 0.0;
                double pf_heat[MAX_FACES];

                for(f = 0; f < n_faces; f++)
                  wsum_s += SN_wj[f];

                /* Heat face f with probability P_f = (w_f/sum w) * p_f, p_f = min(1, E_th/E_need,f), giving it E_th/p_f */
                for(f = 0; f < n_faces; f++)
                  {
                    double E_need = SN_mfj[f] * du_target;
                    double pj = (E_need > 0.0) ? dU_SN_th / E_need : 1.0;
                    if(pj > 1.0)
                      pj = 1.0;
                    pf_heat[f] = pj;
                    P_tot += (wsum_s > 0.0) ? SN_wj[f] / wsum_s * pj : 0.0;
                  }

                double ur = get_random_number_aux();

                if(ur < P_tot)
                  {
                    double c = 0.0;
                    for(f = 0; f < n_faces; f++)
                      {
                        c += SN_wj[f] / wsum_s * pf_heat[f];
                        if(ur < c)
                          {
                            SN_hot_f = f;
                            SN_hot_E = dU_SN_th / pf_heat[f];
                            break;
                          }
                      }
                  }

#ifdef STAR_FEEDBACK_DIAGNOSTIC
                SNDiag[D_EEXP] += dU_SN_th;
                if(SN_hot_f >= 0)
                  {
                    SNDiag[D_NHEAT] += 1;
                    SNDiag[D_EREAL] += SN_hot_E;
                    SNDiag[D_DTHEAT] += GAMMA_MINUS1 * 0.6 * PROTONMASS * (SN_hot_E / SN_mfj[SN_hot_f]) *
                                        (All.cf_UnitEnergy_in_cgs / (All.cf_UnitMass_in_Msun * SOLAR_MASS)) / BOLTZMANN;
                  }
#endif
              }
#endif

#ifdef STAR_FEEDBACK_DIAGNOSTIC
              {
                /* kinetic energy delivered by the coupling: alpha p^2 + beta p (dissipated and advected terms excluded) */
                double ekin = alpha * p_SN * p_SN + beta * p_SN;
                /* mean thermal energy per unit mass added to a neighbour (|w_j|-weighted), as a temperature */
                double u_th = 0.0, wsum = 0.0;
                for(f = 0; f < n_faces; f++)
                  {
                    u_th += SN_wj[f] * (SN_wj[f] * dU_SN_th / SN_mfj[f]);
                    wsum += SN_wj[f];
                  }
                u_th = (wsum > 0.0) ? u_th / wsum : 0.0;
                u_th *= All.cf_UnitEnergy_in_cgs / (All.cf_UnitMass_in_Msun * SOLAR_MASS);
                SNDiag[D_DTTH] += GAMMA_MINUS1 * 0.6 * PROTONMASS * u_th / BOLTZMANN;
                SNDiag[D_MNB] += 1;
                SNDiag[D_NMESH] += 1;
                SNDiag[D_NSN] += E51;
                SNDiag[D_NCAPPED] += (p_energy > p_terminal) ? 1 : 0;
                SNDiag[D_PSN] += p_SN * All.cf_UnitMomentum_in_cgs / (SOLAR_MASS * 1.0e5);
                SNDiag[D_PE] += p_energy * All.cf_UnitMomentum_in_cgs / (SOLAR_MASS * 1.0e5);
                SNDiag[D_EKIN] += ekin;
                SNDiag[D_ESN] += E_SN;
                SNDiag[D_DMH] += dm_h * All.cf_UnitMass_in_Msun;
                SNDiag[D_MHOST] += m_h * All.cf_UnitMass_in_Msun;
              }
#endif
            }
#endif

#ifdef STAR_HII_HEATING
          /* Poor man's Stromgren sphere: spend the star's ionising photons on the host cell, then on the face neighbours,
           * nearest first. A cell that cannot be paid for in full is taken with probability (photons left)/(its cost).
           * Cells another local star has already paid for in this step are skipped; photons left at the end are dropped. */
          char hii_cell[MAX_FACES] = {0};
          integertime hii_until    = 0;

          if(flag_hii)
            {
              double budget = MechanicalFeedback->IonRate;
              hii_until     = All.Ti_Current + MechanicalFeedback->HIIDuration;
              HIIStat[0] += budget;

              if(SphP[i].HIIClaimed != All.Ti_Current + 1)
                {
                  double cost = hii_recombination_rate(SphP[i].Density, SphP[i].Volume);
                  if(budget >= cost || get_random_number_aux() * cost < budget)
                    {
                      SphP[i].HIIClaimed = All.Ti_Current + 1;
                      if(hii_until > SphP[i].HIIUntil)
                        SphP[i].HIIUntil = hii_until;
                      HIIStat[1] += fmin(budget, cost);
                      HIIStat[2] += 1;
                      HIIStat[3] += P[i].Mass;
                    }
                  budget -= cost;
                }

              /* squared distance of each neighbour from the star; -1 once visited */
              double dist[MAX_FACES];
              for(f = 0; f < n_faces; f++)
                {
                  int dp = DC[dc_list[f]].dp_index;
                  double dx = Mesh.DP[dp].x - xstar[0], dy = Mesh.DP[dp].y - xstar[1], dz = Mesh.DP[dp].z - xstar[2];
                  dist[f]   = dx * dx + dy * dy + dz * dz;
                }

              while(budget > 0)
                {
                  int next = -1;
                  for(f = 0; f < n_faces; f++)
                    if(dist[f] >= 0 && (next < 0 || dist[f] < dist[next]))
                      next = f;

                  if(next < 0)
                    break;
                  dist[next] = -1;

                  int dp       = DC[dc_list[next]].dp_index;
                  int particle = Mesh.DP[dp].index;
                  if(particle < 0)
                    continue;
                  if(particle >= NumGas && Mesh.DP[dp].task == ThisTask)
                    particle -= NumGas;

                  int local = (DC[dc_list[next]].task == ThisTask);

                  if(local && SphP[DC[dc_list[next]].index].HIIClaimed == All.Ti_Current + 1)
                    continue;

                  double density = local ? SphP[DC[dc_list[next]].index].Density : PrimExch[particle].Density;
                  double volume  = local ? SphP[DC[dc_list[next]].index].Volume : PrimExch[particle].Volume;
                  double cost    = hii_recombination_rate(density, volume);

                  if(budget >= cost || get_random_number_aux() * cost < budget)
                    {
                      hii_cell[next] = 1;
                      if(local)
                        SphP[DC[dc_list[next]].index].HIIClaimed = All.Ti_Current + 1;
                      HIIStat[1] += fmin(budget, cost);
                      HIIStat[2] += 1;
                      HIIStat[3] += density * volume;
                    }
                  budget -= cost;
                }
            }
#endif /* #ifdef STAR_HII_HEATING */
      
          /* Fourth pass */  
          for(f = 0; f < n_faces; f++)
            {
              q = dc_list[f];

              int dp = DC[q].dp_index;
              int particle = Mesh.DP[dp].index;

              if(particle >= NumGas && Mesh.DP[dp].task == ThisTask)
                particle -= NumGas;

              double wbar[3]; 
          
              for(k = 0; k < 3; k++)
                wbar[k] = weights[f][k] / wtot;

              double sq_wbar = (wbar[0]*wbar[0] + wbar[1]*wbar[1] + wbar[2]*wbar[2]);
              double sqrtsq_wbar = sqrt(sq_wbar);
      
              struct Feedback_Kick Kick = {0};
              Kick.CellIndex = DC[q].index;
#ifdef STAR_HII_HEATING
              Kick.HIIUntil = hii_cell[f] ? hii_until : 0;
#endif
           
              /* Mesh ngbs feedback */
#ifdef WINDS
              if(flag_wind && !flag_wind_host)
                {
                  Kick.DeltaMass = MechanicalFeedback->MassLoss * sqrtsq_wbar;
#if GRACKLE_CHEMISTRY >= 1
                  Kick.DeltaChem[CHEM_HI] = MechanicalFeedback->HLoss * sqrtsq_wbar;
                  Kick.DeltaChem[CHEM_HeI] = MechanicalFeedback->HeLoss * sqrtsq_wbar;
#endif
#ifdef METALS
                  Kick.DeltaMetals = MechanicalFeedback->MetalsLoss * sqrtsq_wbar;
#endif    
                  for(k = 0; k < 3; k++)
                    Kick.DeltaP[k] = MechanicalFeedback->MassLoss * sqrtsq_wbar * MechanicalFeedback->StarVelocity[k] + MechanicalFeedback->WindMomentum * wbar[k];
          
                  double sq_vstar = MechanicalFeedback->StarVelocity[0]*MechanicalFeedback->StarVelocity[0] 
                  + MechanicalFeedback->StarVelocity[1]*MechanicalFeedback->StarVelocity[1] 
                  + MechanicalFeedback->StarVelocity[2]*MechanicalFeedback->StarVelocity[2];

                  double sq_vwind = MechanicalFeedback->WindMomentum / MechanicalFeedback->MassLoss
                  * MechanicalFeedback->WindMomentum / MechanicalFeedback->MassLoss; 

                  Kick.DeltaE = 0.5 * MechanicalFeedback->MassLoss * (sq_vstar + sq_vwind) * sqrtsq_wbar;
                }   
#endif
 
#ifdef SUPERNOVAE
              if(flag_sn && !flag_sn_host)
                {
                  /* Advected mass = ejecta + swept host, shared by |wbar| */
                  Kick.SN_DeltaMass = m_feed * sqrtsq_wbar;
#if GRACKLE_CHEMISTRY >= 1
                  for(int s = 0; s < GRACKLE_SPECIES_NUMBER; s++)
                    Kick.SN_DeltaChem[s] = dmChem_h[s] * sqrtsq_wbar;
                  Kick.SN_DeltaChem[CHEM_HII] += MechanicalFeedback->SN_HLoss * sqrtsq_wbar;
                  Kick.SN_DeltaChem[CHEM_HeIII] += MechanicalFeedback->SN_HeLoss * sqrtsq_wbar;
#endif 
#ifdef METALS
                  Kick.SN_DeltaMetals = (MechanicalFeedback->SN_MetalsLoss + dmZ_h) * sqrtsq_wbar ;
#endif
#ifdef DUST
                  /* Only freshly-condensed SN dust is redistributed here --
                   * the swept host dust (dmD_h) was destroyed, not carried
                   * along, unlike the metal tracer mass. */
                  Kick.SN_DeltaDust = dust_production_sn(DUST_PHASE1_SPECIES, MechanicalFeedback->SN_MetalsLoss) * sqrtsq_wbar;
#endif
                  /* Momentum = advected (ejecta @ v_star + host @ v_host)
                   * + directed energy-conserving kick p_SN * wbar.          */
                  for(k = 0; k < 3; k++)
                    Kick.SN_DeltaP[k] = (m_ej * MechanicalFeedback->StarVelocity[k] + dm_h * v_h[k]) * sqrtsq_wbar
                    + p_SN * wbar[k];

                  /* Total energy = kinetic change + internal-energy gain.
                   * StarEnergyFeed tracks *total* energy, so we form the
                   * exact final-minus-initial cell energy here:
                   *   DKE = |ptilde + p_SN wbar|^2 / (2 m_f) - KE_j
                   *   dU  = |wbar|(U_ej + dU_h + dU_SN,th) + D_j            */
                  double pf[3];
                  for(k = 0; k < 3; k++)
                    pf[k] = SN_ptilde[f][k] + p_SN * wbar[k];

                  double sq_pf = pf[0]*pf[0] + pf[1]*pf[1] + pf[2]*pf[2];

                  double DKE = sq_pf / (2.0 * SN_mfj[f]) - SN_KEj[f];
#ifdef SN_STOCHASTIC_THERMAL
                  double dU = (U_ej + dU_h) * sqrtsq_wbar + ((f == SN_hot_f) ? SN_hot_E : 0.0) + SN_Dj[f];
#else
                  double dU = (U_ej + dU_h + dU_SN_th) * sqrtsq_wbar + SN_Dj[f];
#endif

                  Kick.SN_DeltaE = DKE + dU;
                }
#endif

              if(DC[q].task == ThisTask)
                apply_kick(DC[q].index, &Kick);
              else
                {
                  /* Keep local copy current */
                  apply_kick_primexch(particle, &Kick);   

                  if(n_export >= max_export)
                    {
                      max_export *= 2;
 
                      ExportTask = (int *) myrealloc_movable(ExportTask, max_export * sizeof(int));
                      ExportBuf = (struct Feedback_Kick *) myrealloc_movable(ExportBuf, max_export * sizeof(struct Feedback_Kick));
                    }
                  
                  ExportTask[n_export] = DC[q].task;
                  ExportBuf[n_export] = Kick;
                  n_export++;
                }
            }

#ifdef SUPERNOVAE
          if(flag_sn && !flag_sn_host && dm_h > 0.0)
            {
              double sq_vh = v_h[0]*v_h[0] + v_h[1]*v_h[1] + v_h[2]*v_h[2];

              struct Feedback_Kick Kick_h = {0};
              Kick_h.CellIndex = i;

              Kick_h.SN_DeltaMass = -dm_h;
#if GRACKLE_CHEMISTRY >= 1
              for(int s = 0; s < GRACKLE_SPECIES_NUMBER; s++)
                Kick_h.SN_DeltaChem[s] = -dmChem_h[s];
#endif
#ifdef METALS
              Kick_h.SN_DeltaMetals = -dmZ_h;
#endif
#ifdef DUST
              Kick_h.SN_DeltaDust = -dmD_h; /* swept dust destroyed, not returned */
#endif
              for(k = 0; k < 3; k++)
                Kick_h.SN_DeltaP[k] = -dm_h * v_h[k];

              Kick_h.SN_DeltaE = -(0.5 * dm_h * sq_vh + dU_h);

              apply_kick(i, &Kick_h);
            }
#endif
        } //for(int h = 0; h < SphP[i].Host; h++)
      
      /* Go to next host */
      ev += SphP[i].Host;
      /* All stars processed: release host slot */        
      //SphP[i].Host = 0;
    } //for(int ev = 0; ev < MechanicalFeedbackEvents.NumEvents;)

  /* MPI exchange of remote kick packets via MPI_Alltoallv */
  int *SendCount = mymalloc("FBSendCount", NTask * sizeof(int));
  int *RecvCount = mymalloc("FBRecvCount", NTask * sizeof(int));
  int *SendDisp = mymalloc("FBSendDisp",  NTask * sizeof(int));
  int *RecvDisp = mymalloc("FBRecvDisp",  NTask * sizeof(int));
 
  memset(SendCount, 0, NTask * sizeof(int));
  for(k = 0; k < n_export; k++)
    SendCount[ExportTask[k]]++;
 
  MPI_Alltoall(SendCount, 1, MPI_INT, RecvCount, 1, MPI_INT, MPI_COMM_WORLD);
 
  SendDisp[0] = RecvDisp[0] = 0;
  for(int t = 1; t < NTask; t++)
    {
      SendDisp[t] = SendDisp[t-1] + SendCount[t-1];
      RecvDisp[t] = RecvDisp[t-1] + RecvCount[t-1];
    }
  int n_recv = RecvDisp[NTask-1] + RecvCount[NTask-1];
 
  /* Sort ExportBuf into task-contiguous order for Alltoallv */
  struct Feedback_Kick *SortedExport = mymalloc("FBSortedExport", (n_export > 0 ? n_export : 1) * sizeof(struct Feedback_Kick));
  
  int *tmp_offset = mymalloc("FBTmpOffset", NTask * sizeof(int));
  memcpy(tmp_offset, SendDisp, NTask * sizeof(int));
  for(k = 0; k < n_export; k++)
    {
      int t = ExportTask[k];
      SortedExport[tmp_offset[t]++] = ExportBuf[k];
    }
  myfree(tmp_offset);
 
  struct Feedback_Kick *RecvBuf = mymalloc("RecvBuf",
  (n_recv > 0 ? n_recv : 1) * sizeof(struct Feedback_Kick));
 
  const int sz = (int)sizeof(struct Feedback_Kick);
 
  int *SendCountB = mymalloc("SendCountB", NTask * sizeof(int));
  int *RecvCountB = mymalloc("RecvCountB", NTask * sizeof(int));
  int *SendDispB  = mymalloc("SendDispB",  NTask * sizeof(int));
  int *RecvDispB  = mymalloc("RecvDispB",  NTask * sizeof(int));
 
  for(int t = 0; t < NTask; t++)
    {
      SendCountB[t] = SendCount[t] * sz;
      RecvCountB[t] = RecvCount[t] * sz;
      SendDispB[t]  = SendDisp[t]  * sz;
      RecvDispB[t]  = RecvDisp[t]  * sz;
    }
 
  MPI_Alltoallv(SortedExport, SendCountB, SendDispB, MPI_BYTE,
  RecvBuf, RecvCountB, RecvDispB, MPI_BYTE,
  MPI_COMM_WORLD);
 
  /* Free byte-count arrays in reverse allocation order (LIFO stack) */
  myfree(RecvDispB); myfree(SendDispB); myfree(RecvCountB); myfree(SendCountB);
 
  /* Apply received kicks to local cells */
  for(k = 0; k < n_recv; k++)
    apply_kick(RecvBuf[k].CellIndex, &RecvBuf[k]);
 
  /* Cleanup in reverse allocation order */
  myfree(RecvBuf); myfree(SortedExport);

  myfree(RecvDisp); myfree(SendDisp); myfree(RecvCount); myfree(SendCount);

  myfree(ExportBuf); myfree(ExportTask);

#ifdef STAR_HII_HEATING
  /* report every 20 calls, per call: photons emitted and spent, cells and gas mass ionised */
  if(++HIICalls >= 20)
    {
      double glob[4];
      MPI_Allreduce(HIIStat, glob, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      if(glob[0] > 0)
        mpi_printf("STAR_HII: a=%g photons/s=%.3g spent=%.1f%% cells_per_call=%.1f mass_per_call=%.3g Msun\n", All.Time,
                   glob[0] / HIICalls, 100.0 * glob[1] / glob[0], glob[2] / HIICalls,
                   glob[3] / HIICalls * All.cf_UnitMass_in_Msun);
      HIICalls = 0;
      memset(HIIStat, 0, sizeof(HIIStat));
    }
#endif

#ifdef STAR_FEEDBACK_IMMEDIATE_DEPOSIT
  /* All kicks (local and received) are in the pending fields: put them into the conserved variables now, for active and inactive
   * cells alike, instead of waiting until each cell is next active */
  star_flush_pending_feed(NTouched, TouchedCells);
#endif
 
  TIMER_STOP(CPU_STARS_FEEDBACK);
}

#endif /* #if defined(WINDS) || defined(SUPERNOVAE) */
