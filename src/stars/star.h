#ifndef STAR_H
#define STAR_H

#include "../main/allvars.h"

#ifdef STAR_PARTICLES
#include "../stars/star_particle.h"
#endif

#ifdef STAR_RADIATION_ACTIVE
#include "../stars/star_radiation.h"
#endif

#ifdef STAR_FEEDBACK_ACTIVE
#include "../stars/star_tables.h"
#endif


#define ALLOC_STAR_ROOM 64
extern int NumStars;

#ifdef STAR_FEEDBACK_ACTIVE
/* Lowest stellar mass (in Msolar) which contributes to feedback */
#define LOWEST_MASS_FEEDBACK 2 
/* Lowest stellar mass (in Msolar) which explodes as an SN */
#define LOWEST_MASS_SN 8

#define STAR_MS 0
#define STAR_SN 1
#define STAR_POST_SN 2

#define STAR_UNBORN 0
#define STAR_ACTIVE 1
#define STAR_INACTIVE (-1)  

#define SN_ENERGY 1.0e51

/* Energy each supernova injects: SN_ENERGY times SN_ENERGY_BOOST (Config.sh, default 1; for tests of feedback strength).
 * SN_ENERGY stays the unit of E51, so a boost raises E51, and with it the terminal momentum cap, along with the energy. */
#ifndef SN_ENERGY_BOOST
#define SN_ENERGY_BOOST 1.0
#endif
#define SN_ENERGY_INJECTED (SN_ENERGY_BOOST * SN_ENERGY)

/* SN_ENERGY_BOOST_METALLICITY replaces the constant multiplier with one set at run time by each star's birth metallicity. */
#if defined(SN_ENERGY_BOOST_METALLICITY) && (!defined(SUPERNOVAE) || !defined(METALS))
#error "SN_ENERGY_BOOST_METALLICITY requires SUPERNOVAE and METALS"
#endif

extern struct TimeBinData TimeBinsStar;

typedef struct Star_Interpolate
{
  MyDouble Radius;
  MyDouble Temperature;
#ifdef STAR_HII_HEATING
  MyDouble IonFlux;
#endif

#ifdef WINDS
  MyDouble MassLossRate;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble HLossRate;
  MyDouble HeLossRate;
#endif
#ifdef METALS
  MyDouble MetalsLossRate;
#endif
  MyDouble WindVelocity;
#endif

#ifdef STAR_RADIATION_ACTIVE
  WavebandData Flux[WAVEBANDS];
#endif

#ifdef SUPERNOVAE
  MyDouble SN_MassLoss;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble SN_HLoss;
  MyDouble SN_HeLoss;
#endif
#ifdef METALS
  MyDouble SN_MetalsLoss;
#endif
  MyDouble SN_EnergyInject;
#endif
} Star_Interpolate;

typedef struct Star_Feedback
{
#if defined(TREE_BASED_TIMESTEPS) && defined(SUPERNOVAE)
  MyDouble TimeToSN;
  MyDouble NextSNEnergy;
#endif

  /* 
    STAR_MS: Main sequence, STAR_SN: Supernova (if any), STAR_POST_SN: After main sequence/Supernova
  */  
  int Stage; 

  /* 1: Active, -1: Inactive */
  int State;

#ifdef STAR_HII_HEATING
  MyDouble IonRate; /* ionising photons per s */
#endif

#ifdef WINDS
  MyDouble MassLoss;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble HLoss;
  MyDouble HeLoss;
#endif
#ifdef METALS
  MyDouble MetalsLoss;
#endif
  MyDouble WindMomentum;
#endif

#ifdef STAR_RADIATION_ACTIVE
  WavebandData Radiated[WAVEBANDS];
#endif

#ifdef SUPERNOVAE
  MyDouble SN_MassLoss;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble SN_HLoss;
  MyDouble SN_HeLoss;
#endif
#ifdef METALS
  MyDouble SN_MetalsLoss;
#endif
  MyDouble SN_EnergyInject;
#endif
} Star_Feedback;

typedef struct Mechanical_Feedback
{
  MyDouble StarPosition[3];
  MyDouble StarVelocity[3];

#ifdef STAR_HII_HEATING
  MyDouble IonRate;        /* ionising photons per s */
  integertime HIIDuration; /* how long the cells it ionises stay ionised: the star's time step */
#endif

#ifdef WINDS 
  MyDouble MassLoss;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble HLoss;
  MyDouble HeLoss;
#endif
#ifdef METALS
  MyDouble MetalsLoss;
#endif
  MyDouble WindMomentum;
#endif

#ifdef STAR_RADIATION_ACTIVE
  WavebandData Radiated[WAVEBANDS];
#endif

#ifdef SUPERNOVAE
  MyDouble SN_MassLoss;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble SN_HLoss;
  MyDouble SN_HeLoss;
#endif
#ifdef METALS
  MyDouble SN_MetalsLoss;
#endif
  MyDouble SN_EnergyInject;
#endif
} Mechanical_Feedback;

typedef struct Mechanical_Feedback_Data
{
  int StarIndex; /* local star index */
  int StarTask; /* task that owns the star */
  int HostIndex; /* local gas-cell index */
  int HostTask; /* task that owns the host */

  Mechanical_Feedback MechanicalFeedback;
} Mechanical_Feedback_Data;

typedef struct Mechanical_Feedback_Events
{
  int NumEvents;
  int MaxEvents;

  long long TotEvents;

  Mechanical_Feedback_Data *MechanicalFeedbackData;
} Mechanical_Feedback_Events;

extern Mechanical_Feedback_Events MechanicalFeedbackEvents;
#endif

typedef struct Star_Particle_Data
{
  MyIDType PID;

#ifdef STAR_PARTICLES
  int PopulationType;
#endif
  /* Properties at the moment of formation, written to snapshots as StarFormationTime (scale factor) and
   * StarFormationDensity (comoving gas density of the parent cell, code units) */
  MyDouble FormationTime;
  MyDouble FormationDensity;

#ifdef METALS
  MyDouble Metallicity;
#endif

#ifdef STAR_PARTICLES
  MyDouble MassOfStar;
#endif

#if defined(STAR_PARTICLES) && STAR_PARTICLES < 2
  int NumOfStarsInBins[NBINS];
#endif

#ifdef INDIVIDUAL_STAR_BY_STAR_FORMATION
  MyDouble MassToDrain;
#endif

#if defined(TREE_BASED_TIMESTEPS) && defined(SUPERNOVAE)
  MyDouble TimeToSN;
  MyDouble NextSNEnergy;
#endif

#ifdef STAR_FEEDBACK_ACTIVE
  /* 
    Permanent flag
    STAR_UNBORN: before activation, STAR_ACTIVE: post activation, STAR_INACTIVE: inactive
  */  
  int Active; 
  /* Per timestep-> 0: no feedback, 1: feedback (of any type) */
  int WithFeedback; 
  
  MyDouble Hsml;
  int DensityFlag;
  MyDouble NgbsMass;
  MyDouble NgbsVolume;
  int HostHydroBin;
  signed char TimeBinStar;
  
  MyDouble Age;
  MyDouble Birthtime;

#ifdef SN_SINGLE_RELEASE
  /* Supernova yields held back until the star reaches All.SN_ReleaseAge. Physical units (Msun, erg), as returned by the
   * yield tables: the code units of comoving runs change between now and the release. */
  MyDouble HeldSN_MassLoss;
#if GRACKLE_CHEMISTRY >= 1
  MyDouble HeldSN_HLoss;
  MyDouble HeldSN_HeLoss;
#endif
#ifdef METALS
  MyDouble HeldSN_MetalsLoss;
#endif
  MyDouble HeldSN_EnergyInject;
#endif
  
  Mechanical_Feedback MechanicalFeedback;
#endif
} Star_Particle_Data;

extern Star_Particle_Data *SP;

#define SPP(i) SP[P[i].SID]
#define PPS(i) P[SP[i].PID]

#endif