#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  Enable/Disable compile-time options as needed #
##################################################

#--------------------------------------- SOLAS additions
#TODO                   # Placeholder, not a real compile-time option; not referenced by the code

#---------------------------------------- Dark Matter parameters
#SIDM                   # Self-interacting Dark Matter - allows for particle scattering following Vogelsberger et al. 2019
#SIDM_H
#SIDM_TREE_H
#SIDM_KICK_POSITION_CORRECTION   # SIDM: post-kick position correction + neighbour wake-up (see sidm_scatter.c); off by default
#SIDM_LOG_COLLISIONS             # SIDM: diagnostic mode, logs detected collisions without applying them (see sidm_scatter.c); off by default

#---------------------------------------- Metal parameters
#PASSIVE_SCALARS=1      # Number of passive scalar fields advected with fluid (default: 0)
#PASSIVE_SCALARS_EXTRA  # Extra passive scalar slots on top of those auto-counted for METALS/GRACKLE/jet tracer (default: 0)

#ENABLE_PROFILE_UTIL    # Enables the internal profiling/timing utility (src/utils/system.c, main.c)
#_MPI                   # Requires ENABLE_PROFILE_UTIL; also logs MPI-specific profiling data (node memory, MPI comm binding)
#USE_CELIB              # Use the CELib libraries

#---------------------------------------- Dust parameters
#DUST                   # Single-species dust mass, advected as a PASSIVE_SCALARS (requires METALS). Phase 1: production (SN-channel only)/growth/sputtering/SN-destruction.
#DUST_INIT_DTM=0.4      # Requires DUST. Dust-to-metal mass ratio of the gas in the initial conditions. Unset: no dust until supernovae make it.
#DUST_SPECIES=1         # (not yet implemented, Phase 2b) number of dust species carried per cell; Phase 1 code is written to be indexed by species so this only needs to grow later
#DUST_SIZE_BINS         # (not yet implemented, Phase 2b) piecewise-linear grain-size bin discretization (McKinnon 2018)
#DUST_LIVE              # (not yet implemented, Phase 4) two-fluid dynamical dust particles

#---------------------------------------- Cooling parameters
#USE_GRACKLE
#GRACKLE_CHEMISTRY=0    # Curretly only grackle mode=0 (lookup tables) with no chemistry network is supported

#---------------------------------------- Star Formation options
#EEOS_SF                # Default SF scheme in Arepo
#AGORA_SF               # Agora based SF
#SF_VIRIAL_CRITERION    # Requires AGORA_SF. Gas forms stars only if self-gravitating: alpha = (|grad v|^2 + (c_s/dx)^2) / (8 pi G rho) below SF_VIRIAL_ALPHA_MAX (Hopkins et al. 2013, 2018), from the resolved velocity gradients. SF_TESTS lines report what passes.
#SF_VIRIAL_ALPHA_MAX=1.0  # Requires SF_VIRIAL_CRITERION. Largest virial parameter of star-forming gas. Default 1.
#SF_CONVERGING_FLOW     # Requires AGORA_SF. Gas forms stars only if its physical velocity divergence (Hubble flow included) is negative.
#SF_H2_DEPENDENT        # Requires AGORA_SF and GRACKLE_CHEMISTRY>=2. The star formation rate is multiplied by the fraction of hydrogen in H2. Normally used with GRACKLE_H2_ON_DUST.
#JEANS_SF               # Jeans length based SF
#JEANS_MASS_BASED       # Jeans mass based SF

#SF_THRESHOLD_HALO_MASS_DEPENDENT # Requires USE_SFR, AGORA_SF, and HALO_SEEDING; raises the density threshold for star
                                   # formation (All.NumberDensThreshold) for gas cells whose on-the-fly-FOF host halo mass
                                   # is below MinHaloMassForNormalSF (param.txt), by a factor of LowMassHaloNumberDensThresholdFactor
                                   # (param.txt). A crude, single-knob stand-in for physics not otherwise modelled here --
                                   # e.g. a background UV/Lyman-Werner radiation field suppressing cooling/self-shielding in
                                   # small halos, or a Pop III -> Pop II transition in effective collapse threshold. See
                                   # documentation/source/sf_threshold_halo_mass.md for the full design rationale, including
                                   # why this is a hard step rather than a smooth transition, and what a collaborator would
                                   # need to change to improve on it.

#INDIVIDUAL_STAR_BY_STAR_FORMATION # Form individual resolved stars (need STAR_PARTICLES=2 AND USE_SFR)
#DIVVEL                 # Enables an alternate one-dimensional velocity-divergence gradient calculation (src/mesh/voronoi/voronoi_gradients_onedims.c)

#POPIII_SF              # form pop-III stars from metal-poor gas using a distinct IMF. Requires METALS. Requires GRACKLE_CHEMISTRY>=2 if using H_2 threshold for SF.

#---------------------------------------- Star options
#STAR_HOST_REFINEMENT   # Refine cells around star particles (see criterion_refinement.c)

#STARS                  # General stars framework flag

#STAR_PARTICLES=1       # Star particles model flag: set to 0, 1 for massive star particles, set to 2 for resolved individual stars
#STAR_MAX_TIMESTEP_MYR=0.01  # Requires STAR_FEEDBACK_ACTIVE (STARS). Upper limit on a star particle's timestep in Myr (default 0.01, as for resolved galaxy runs). In cosmological boxes this sets the global step count: raise it (e.g. 1.0), and check SFR and stellar mass against a default run.
#SN_TERMINAL_MOMENTUM_BOOST=1.0  # Requires SUPERNOVAE. Multiplier on the terminal momentum cap of unresolved (mesh-coupled) SNe, default 1 (Kimm & Cen fit). Values above 1 strengthen SN feedback when the cell mass is too large to resolve the remnant; for tests of feedback strength.
#STAR_FEEDBACK_DIAGNOSTIC  # Requires SUPERNOVAE. Print one SN_DIAG: line per step with SN events: events, SNe per event, how often the momentum cap binds, momentum per SN, kinetic energy delivered / E_SN, thermal temperature rise per neighbour, swept/host mass.
#STAR_HII_HEATING  # Requires WINDS and AGORA_SF. Poor man's Stromgren sphere: each young star particle's ionising photons (from the star tables) are spent on recombinations in its host cell, then its face neighbours, nearest first; the last cell it cannot pay for in full is taken with the fraction it can pay as probability. Photons left over are dropped. Ionised cells are held at STAR_HII_TEMPERATURE and form no stars until the star's next step. STAR_HII lines report the photon budget.
#STAR_HII_TEMPERATURE=1.0e4  # Requires STAR_HII_HEATING. Temperature [K] of ionised cells (default 1e4, for a mean molecular weight of 0.6).
#SN_ENERGY_BOOST=1.0  # Requires SUPERNOVAE. Multiplier on the energy of every supernova (1e51 erg), default 1. Raises the thermal energy, the momentum and the terminal momentum cap (as E^(16/17)); ejecta and winds are unchanged. For tests of feedback strength.
#SN_ENERGY_BOOST_METALLICITY  # Requires SUPERNOVAE and METALS. Multiply each star particle's supernova energy by a factor set by its birth metallicity Z: rich + (poor - rich) / (1 + (Z / pivot)^slope), with the parameters SN_BoostMetalPoor, SN_BoostMetalRich, SN_BoostPivotZsun (solar units) and SN_BoostSlope. Acts like SN_ENERGY_BOOST (thermal energy, momentum, terminal cap) and multiplies it if both are set.
#SN_SINGLE_RELEASE  # Requires SUPERNOVAE. Hold each star particle's supernovae and release them all in one event when it reaches the age SN_ReleaseAge [Myr] (parameter; ~40 covers every SN). Winds unchanged. Held yields are kept in restart files but lost when restarting from a snapshot. For tests of feedback clustering.
#SN_STOCHASTIC_THERMAL  # Requires SUPERNOVAE. Unresolved (mesh-coupled) SNe: instead of spreading the thermal share (72% of E_SN) over all face neighbours, give it to ONE neighbour, chosen by face weight, which is heated by SN_STOCHASTIC_DT with probability E_th/(m_j du). Expected energy is unchanged; momentum, ejecta and swept mass are unchanged. For cells too massive for a thermal dump to survive cooling.
#SN_STOCHASTIC_DT=10.0e6  # Requires SN_STOCHASTIC_THERMAL. Temperature rise [K] of a heated neighbour (default 1e7). 10^7-10^7.5 K is above the cooling peak; larger means rarer, stronger heating events. Reported by STAR_FEEDBACK_DIAGNOSTIC as SN_DIAG_STOCH.
#GRACKLE_GUARD_RATIO=1.0e3  # Requires USE_GRACKLE. A cell is flagged when the batched Grackle solve returns a thermal energy that is not finite, is negative, or exceeds this factor times the pre-cooling value (default 1e3) while also lying above GRACKLE_GUARD_MIN_U_CGS. Flagged cells are printed (GRACKLE_GUARD: lines) and re-integrated alone in substeps; if that also fails the run stops with the cell state printed. The guard is always active; this only changes the threshold.
#GRACKLE_GUARD_MIN_U_CGS=1.0e14  # Requires USE_GRACKLE. A finite, non-negative result is flagged for large growth only if its specific thermal energy also exceeds this, in erg/g (default 1e14, about 5e5 K for ionised gas), so that correct heating of very cold gas by the UV background passes.
#GRACKLE_GUARD_SUBSTEPS=64  # Requires USE_GRACKLE. Number of substeps for the single-cell re-integration of a flagged cell (default 64).

#STAR_FEEDBACK          # Include full star feedback (winds + full radiation + supernovae)

#WINDS                  # Only winds

#AGB                    # AGB star treatment 

#RADIATION              # Full radiation
#RADIATION_PRESSURE     # Only radiation pressure
#PHOTOELECTRIC_HEATING  # Only photoelectric
#DISSOCIATION           # Only dissociation
#PHOTOIONIZATION        # Only photoionization

#SUPERNOVAE             # Only supernovae
#STAR_FEEDBACK_IMMEDIATE_DEPOSIT  # Requires WINDS and/or SUPERNOVAE. Apply the wind/SN mass, momentum, energy, metals and species
                                  # to the conserved variables of every receiving cell at the end of star_feedback(), instead of when each
                                  # cell is next active. With hierarchical time steps a long-step cell otherwise exchanges fluxes with
                                  # its neighbours between the event and the application, so SN host-cell removals can exceed the cell
                                  # content (negative mass/energy). Default (off) keeps the previous behaviour.

#TREECOLUMN             # Column density estimate through the gravity tree (src/gravity/forcetree.c)
#RAD_OPENING_ANGLE      # Alternate tree-opening criterion for radiation transport neighbour walks (src/ngbtree/ngbtree.c)

#---------------------------------------- Blackhole options
#BLACKHOLES             # General blackholes framework flag

#BH_CONSTANT_RADIUS     # Accretion and thermal feedback in a set radius

#BONDI_ACCRETION        # Accretion models
#TORQUE_ACCRETION       # Gravitational-torque-driven accretion model (src/blackholes/bh_accretion.c)
#ADP_ACCRETION          # Angular-momentum/disc-based accretion model with viscous and capture timescales (src/blackholes/bh_accretion.c)

#BH_FEEDBACK            # Include full bh feedback (thermal + jet)
#BLACKHOLES_FEEDBACK    # Extra BH feedback prototypes (bh_jet_density/bh_ngb_feedback); see src/blackholes/bh_proto.h

#BH_THERMAL_FEEDBACK    # Only thermal

#BH_JET_FEEDBACK        # Only jet (not operational yet)
#BURST_MODE             # Only turn on for jet (not operational yet)
#JET_TRACER             # Only turn on for jet (not operational yet)

#BH_MERGER              # Requires BH_ACTIVE; merges gravitationally-bound black hole pairs closer than
                        # BhMergerRadiusFactor (param.txt) x <length scale> of each other (src/blackholes/bh_merger.c).
                        # <length scale> is chosen by BhMergerRadiusCriterion (param.txt): HSML (default, legacy
                        # behaviour, max(Hsml_i,Hsml_j)), SOFTENING, MAX_HSML_SOFTENING, or MIN_HSML_SOFTENING.

#REFINEMENT_AROUND_BH   # BH refinement options
#MIN_REFINEMENT_BH_MASS # Minimum BH mass above which refinement around the BH is applied (src/blackholes/bh_refinement.c)
#REFINEMENT_AROUND_BH_FIXED   # Refine within a fixed radius around the BH
#REFINEMENT_AROUND_BH_HYBRID  # Refine within a radius that adapts between fixed and resolution-dependent behaviour
#BH_JET_FEEDBACK        # Repeated here as a reminder: required by BH_JET_REFINEMENT below (see main listing above for details, not operational yet)
#BH_JET_REFINEMENT      # Additional refinement around the BH jet region; requires BH_JET_FEEDBACK
#OUTPUT_REFBHCOUNTER    # Output a per-cell counter of BH-driven refinement events

#---------------------------------------- Special behaviour
#FEEDBACK_TESTING_RESTRICT_SNAPSHOTS     # Only dump snapshots after a feedback event

#BLACKHOLE_SEEDING # Requires HALOS_SEEDING; seeds black holes in halos. Requires at least one of BH_SEED_ON_MASS /
                   # BH_SEED_ON_ZERO_METALLICITY / BH_SEED_ON_VELDISP below (channels OR together if more than one is
                   # enabled); a halo already hosting a black hole is never reseeded regardless of channel.
#BH_SEED_ON_MASS # Requires BLACKHOLE_SEEDING; seed once halo mass exceeds MinHaloMassForFOFSeeding (param.txt)
#BH_SEED_ON_ZERO_METALLICITY # Requires BLACKHOLE_SEEDING and METALS; seed pristine halos, i.e. every gas cell's metal mass
                             # fraction <= ZeroMetallicityThresholdForFOFSeeding (param.txt)
#BH_SEED_ON_VELDISP # Requires BLACKHOLE_SEEDING; seed once a halo's DM-only 3D velocity dispersion exceeds
                    # MinVelDispForFOFSeeding (param.txt)
#BH_SEED_ON_POTENTIAL_POSITION # Requires BLACKHOLE_SEEDING and EVALPOTENTIAL; donor cell for a new black hole is the
                               # densest gas cell (searched over all particle types, not DM-only) within
                               # PotentialDonorSearchNSoft (param.txt) x the DM softening length of the halo's
                               # gravitational-potential minimum, instead of the halo's unrestricted densest gas cell.
                               # If no gas cell qualifies, seeding is deferred to the next FOF pass rather than falling
                               # back to the unrestricted donor.

#--------------------------------------- Cooling parameters
#USE_GRACKLE         # Use the Grackle cooling/chemistry library instead of the simple primordial cooling
#GRACKLE_CHEMISTRY=3 # Required with USE_GRACKLE. Non-equilibrium primordial network: 1 = H and He; 2 = adds H2, H2+ and H-; 3 = adds deuterium (D, D+, HD). Tables only (0) does not build
#GRACKLE_UVB_SELF_SHIELDING=3 # Requires USE_GRACKLE. Grackle self_shielding_method (Rahmati et al. 2013) for dense gas against the UV background; 3 is what Grackle recommends. The cooling table must hold /UVBRates/CrossSections.
#GRACKLE_H2_ON_DUST     # Requires METALS and GRACKLE_CHEMISTRY>=2. Grackle h2_on_dust: H2 forms on dust grains, with dust cooling and dust-gas heat exchange, the dust-to-gas ratio scaling with metallicity. No local Lyman-Werner field from young stars.
#GRACKLE_DUST_FIELD     # Requires DUST and GRACKLE_H2_ON_DUST. Grackle takes each cell's dust mass from the DUST module (use_dust_density_field) instead of assuming dust in proportion to the metals.
#NOUVBACKGROUND      # Disables the UV background in the main run loop's cooling/star-formation step

#--------------------------------------- Metal parameters
#METALS # Advect all metals, ie metal mass fraction, as a PASSIVE_SCALARS.
#COSMO_PRIMORDIAL_INIT         # Requires USE_GRACKLE and GRACKLE_CHEMISTRY>=1. Start the gas with residual ionisation, H2 and D/D+ (parameters InitHIIFraction = n_HII/n_H, InitH2Fraction = n_H2/n_H) instead of fully neutral; for cosmological runs starting after recombination.

#--------------------------------------- Inline halo finding
#HALO_SEEDING # Requires FOF; seeds halos above a certain mass threshold with collisionless particles; this can be used for example to seed black holes in halos (with BLACKHOLE_SEEDING)


#---------------------------------------- Arepo public

#---------------------------------------- Basic operation mode of code; default: 3d with 6 particle types; type 0: gas >0: only gravitationally interacting
#NTYPES=6                      # number of particle types
#TWODIMS                       # 2d simulation
#ONEDIMS                       # 1d simulation
#ONEDIMS_SPHERICAL             # 1d spherically symmetric simulation

#---------------------------------------- Computational box and boundaries; default: cubic, periodic box
#LONG_X=10.0                   # stretch x extent of box by given factor
#LONG_Y=2.0                    # stretch y extent of box by given factor
#LONG_Z=10.0                   # stretch z extent of box by given factor
#REFLECTIVE_X=1 #=2            # X Boundary; 1: Reflective, 2: Inflow/Outflow; not active: periodic
#REFLECTIVE_Y=1 #=2            # Y Boundary; 1: Reflective, 2: Inflow/Outflow; not active: periodic
#REFLECTIVE_Z=1 #=2            # Z Boundary; 1: Reflective, 2: Inflow/Outflow; not active: periodic

#---------------------------------------- Hydrodynamics; default: GAMMA=5/3 ideal hydrodynamics
#NOHYDRO                       # No hydrodynamics calculation
#GAMMA=1.4                     # Adiabatic index of gas; 5/3 if not set
#ISOTHERM_EQS                  # Isothermal gas
#NO_SCALAR_GRADIENTS           # disables time and spatial extrapolation for passive scalar fields (use only if you know why you're doing this)

#---------------------------------------- Magnetohydrodynamics
#MHD                           # Master switch for magnetohydrodynamics
#MHD_POWELL                    # Powell div(B) cleaning scheme for magnetohydrodynamics
#MHD_POWELL_LIMIT_TIMESTEP     # Timestep constraint due to Powell cleaning scheme
#MHD_SEEDFIELD                 # Uniform magnetic seed field of specified orientation and strength set up after reading in IC

#---------------------------------------- Riemann solver; default: exact Riemann solver
#RIEMANN_HLLC                  # HLLC approximate Riemann solver
#RIEMANN_HLLD                  # HLLD approximate Riemann solver (required to use for MHD)

#---------------------------------------- Mesh motion and regularization; default: moving mesh
#VORONOI_STATIC_MESH           # static mesh
#VORONOI_STATIC_MESH_DO_DOMAIN_DECOMPOSITION  # for VORONOI_STATIC_MESH force domain decomposition if there exist non-gas particles
#REGULARIZE_MESH_CM_DRIFT      # Mesh regularization; Move mesh generating point towards center of mass to make cells rounder.
#REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED  # Limit mesh regularization speed by local sound speed
#REGULARIZE_MESH_FACE_ANGLE    # Use maximum face angle as roundness criterion in mesh regularization

#---------------------------------------- Refinement and derefinement; default: no refinement/derefinement; criterion: target mass
#REFINEMENT_SPLIT_CELLS        # Refinement
#REFINEMENT_MERGE_CELLS        # Derefinement
#REFINEMENT_VOLUME_LIMIT       # Limit the volume of cells and the maximum volume difference between neighboring cels
#REFINEMENT_VOLUME_MIN_MASS_FRAC=0.5 # Requires REFINEMENT_VOLUME_LIMIT. Cells lighter than this fraction of the target gas mass are not split for their volume difference (MaxVolumeDiff). Stops supernova bubbles being split into very light hot cells with very short timesteps.
#JEANS_REFINEMENT              # Refinement criterion to ensure Jeans stability of cells
#REFINEMENT_HIGH_RES_GAS       # Refinement criterion for high-resolution region in zoom simulation. Only cells flagged AllowRefinement whose mass is at least half high-resolution gas are refined, form stars or receive the collapsed-gas Jeans floor.
#NODEREFINE_BACKGROUND_GRID    # Do not de-refine low-res gas cells in zoom simulations
#OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT  # deletes the mesh structures not needed for refinement/derefinemet to lower the peak memory consumption

#---------------------------------------- non-standard phyiscs
#COOLING                       # Simple primordial cooling
#LOW_TEMP_COOLING              # Maschenko et al. 2008 # Don't use while USE_GRACKLE
#ENFORCE_JEANS_STABILITY_OF_CELLS  # this imposes an adaptive floor for the temperature
#JEANS_ENERGY_FLOOR            # Requires AGORA_SF. Floors the specific internal energy of each active gas cell so that its Jeans mass is resolved: JEANS_FLOOR_NCELLS cell masses (Robertson & Kravtsov 2008, eqs 7-10; Truelove et al. 1997) or, in mode 2, a fixed EAGLE-style equation of state (Schaye & Dalla Vecchia 2008). The mass-based floor scales as T ~ M_cell^(2/3) rho^(1/3), so at higher resolution with the same NCELLS it falls below the physical gas temperatures and removes itself. Prints a JEANS_FLOOR: line every 200 steps. Distinct from ENFORCE_JEANS_STABILITY_OF_CELLS, which floors the pressure only and not with density. Recommended for a 9e6 Msun cosmological box: JEANS_FLOOR_MODE=1, JEANS_FLOOR_NH_MIN=0.1, JEANS_FLOOR_SF_GATE=2 (without NH_MIN the floor heats cold intergalactic gas at high redshift).
#JEANS_FLOOR_NCELLS=33.0       # Requires JEANS_ENERGY_FLOOR (modes 0, 1). Required Jeans mass in cell masses. 33 = Truelove (lambda_J >= 4 dx). The SPH criterion of Robertson & Kravtsov (30 kernel masses) is roughly 420 if a kernel is the cell plus ~13 neighbours. For 9e6 Msun cells the floor is about 1.2e4 K at n_H = 0.1 and 1.2e5 K at 100 cm^-3 (33), or 6.7e4 and 6.7e5 K (420).
#JEANS_FLOOR_MODE=1           # Requires JEANS_ENERGY_FLOOR. 0: raise the energy after the cooling step. 1 (default): as 0, and cells already at the floor are not passed to the cooling solver, so cooling never removes energy from gas on the floor. 2: fixed EAGLE-style EOS, T = JEANS_FLOOR_EOS_T0 (n_H/JEANS_FLOOR_EOS_NH0)^(JEANS_FLOOR_EOS_GAMMA-1) above NH0 (defaults 8000 K, 0.1 cm^-3, 4/3), independent of cell mass; applied as in mode 1.
#JEANS_FLOOR_NH_MIN=0.1        # Requires JEANS_ENERGY_FLOOR. [cm^-3] no floor below this hydrogen number density (default 0: none).
#JEANS_FLOOR_COLLAPSED_ONLY    # Requires JEANS_ENERGY_FLOOR. Also require, in comoving runs, an overdensity above CritOverDensity times the mean baryon density and, with REFINEMENT_HIGH_RES_GAS, a high-resolution cell. Recommended for cosmological zooms: without it the whole IGM, background cells included, is floored at high redshift.
#JEANS_FLOOR_EOS_GAMMA=1.3333333  # Requires JEANS_FLOOR_MODE=2. Polytropic index of the EAGLE-style floor, T = T0 (n_H/NH0)^(gamma-1). Default 4/3.
#JEANS_FLOOR_EOS_NH0=0.1       # Requires JEANS_FLOOR_MODE=2. [cm^-3] density above which the EAGLE-style floor applies. Default 0.1.
#JEANS_FLOOR_EOS_T0=8000.0     # Requires JEANS_FLOOR_MODE=2. [K] floor temperature at NH0. Default 8000.
#JEANS_FLOOR_SF_DEX=0.5        # Requires JEANS_FLOOR_SF_GATE=2. Gas with energy within this many dex of the floor may form stars. Default 0.5.
#JEANS_FLOOR_SF_GATE=2         # Requires JEANS_ENERGY_FLOOR. 0 (default): the star formation temperature gate (TemperatureThreshold) sees the floored energy, so floored gas hotter than the threshold cannot form stars. 1: cells at the floor pass the gate. 2: gas whose energy is within JEANS_FLOOR_SF_DEX (default 0.5) dex of the floor passes the gate (EAGLE-like).
#USE_SFR                       # Star formation model, turning dense gas into collisionless partices
#SFR_KEEP_CELLS                # Do not distroy cell out of which a star has formed

#---------------------------------------- Gravity treatment; default: no gravity
#SELFGRAVITY                   # gravitational intraction between simulation particles/cells
#HIERARCHICAL_GRAVITY          # use hierarchical splitting of the time integration of the gravity
#CELL_CENTER_GRAVITY           # uses geometric centers to calculate gravity of cells, only possible with HIERARCHICAL_GRAVITY
#NO_GAS_SELFGRAVITY            # switch off gas self-gravity in tree
#GRAVITY_NOT_PERIODIC          # gravity is not treated periodically
#ALLOW_DIRECT_SUMMATION        # Performed direct summation instead of tree-based gravity if number of active particles < DIRECT_SUMMATION_THRESHOLD (= 3000 unless specified differently here)
#DIRECT_SUMMATION_THRESHOLD=1000  # Overrides maximum number of active particles for which direct summation is performed instead of tree based calculation
#EXACT_GRAVITY_FOR_PARTICLE_TYPE=4  #N-squared fashion gravity for a small number of particles of the given type
#EVALPOTENTIAL                 # computes gravitational potential

#---------------------------------------- TreePM Options; default: no Particle-Mesh
#PMGRID=512                    # Enables particle mesh; number of cells used for grid in each dimension
#ASMTH=1.25                    # This can be used to override the value assumed for the scale that defines the long-range/short-range force-split in the TreePM algorithm. The default value is 1.25, in mesh-cells.
#RCUT=6.0                      # This can be used to override the maximum radius in which the short-range tree-force is evaluated (in case the TreePM algorithm is used). The default value is 4.5, given in mesh-cells.
#PM_ZOOM_OPTIMIZED             # Particle-mesh calculation that is optimized for cosmological zoom simulations; disable for cosmological volume simulations.
#PLACEHIGHRESREGION=2          # Places a second, high-resolution PM grid; number encodes high-res particle types from which the extent of this second PM grid is calculated.
#ENLARGEREGION=1.1             # Factor by which high res region is increased with respect to max-min position of high-res particles
#GRIDBOOST=2                   # Factor by which PMGRID is increased in non-periodic (or high res) PM calculation (if not set, code uses 2)
#FFT_COLUMN_BASED              # Use column-based FFT; slightly slower, but necessary to achieve good load-balancing if number of tasks larger than PMGRID (usually the case for very large runs)

#---------------------------------------- Gravity softening
#NSOFTTYPES=4                  # Number of different softening values to which particle types can be mapped.
#MULTIPLE_NODE_SOFTENING       # If a tree node is to be used which is softened, this is done with the softenings of its different mass components
#INDIVIDUAL_GRAVITY_SOFTENING=2+4  # bitmask with particle types where the softenig type should be chosen with that of parttype 1 as a reference type
#ADAPTIVE_HYDRO_SOFTENING      # Adaptive softening of gas cells depending on their size
#NSOFTTYPES_HYDRO=64           # Overrides number of discrete softening values for gas cellls when ADAPTIVE_HYDRO_SOFTENING (default is 64)

#---------------------------------------- External gravity; default: no external potential
#EXTERNALGRAVITY               # master switch for external potential
#EXTERNALGY=0.0                # constant external gravity in y direction

#---------------------------------------- Static NFW Potential
#STATICNFW                     # static gravitational Navarro-Frenk-White (NFW) potential
#NFW_C=12                      # concentration parameter of NFW potential
#NFW_M200=100.0                # mass causing the NFW potential
#NFW_Eps=0.01                  # softening of NFW potential
#NFW_DARKFRACTION=0.87         # fraction in dark matter in NFW potential

#---------------------------------------- Static Isothermal Sphere Potential
#STATICISO                     # static gravitational isothermal sphere potential
#ISO_M200=100.0                # mass causing the isothermal sphere potential
#ISO_R200=160.0                # radius of the isothermal sphere potential
#ISO_Eps=0.1                   # softening of isothermal sphere potential
#ISO_FRACTION=0.9              # fraction in dark matter in isothermal sphere potential

#---------------------------------------- Static Hernquist Potential (This is setup for the nuclear star cluster)
#STATICHQ                      # static gravitational Hernquist potential
#HQ_M200=186.015773            # mass causing the Hernquist potential
#HQ_C=10.0                     # concentration parameter of Hernquist potential
#HQ_DARKFRACTION=0.9           # fraction in dark matter in Hernquist potential

#---------------------------------------- Time integration options
#FORCE_EQUAL_TIMESTEPS         # variable but global timestep
#TREE_BASED_TIMESTEPS          # non-local timestep criterion (take 'signal speed' into account)
#PM_TIMESTEP_BASED_ON_TYPES=2+4  # particle types that should be considered in setting the PM timestep
#NO_PMFORCE_IN_SHORT_RANGE_TIMESTEP  # PM force is not included in short-range timestep criterion
#ENLARGE_DYNAMIC_RANGE_IN_TIME # This extends the dynamic range of the integer timeline from 32 to 64 bit

#---------------------------------------- MPI
#IMPOSE_PINNING                # Enforce pinning of MPI tasks to cores if MPI does not do it
#IMPOSE_PINNING_OVERRIDE_MODE  # Override MPI pinning, if present

#---------------------------------------- Single/Double Precision
#DOUBLEPRECISION=1             # Mode of double precision: not defined: single; 1: full double precision 2: mixed, 3: mixed, fewer single precisions; unless short of memory, use 1.
#DOUBLEPRECISION_FFTW          # FFTW calculation in double precision
#OUTPUT_IN_DOUBLEPRECISION     # snapshot files will be written in double precision
#INPUT_IN_DOUBLEPRECISION      # initial conditions are in double precision
#OUTPUT_COORDINATES_IN_DOUBLEPRECISION  # will always output coordinates in double precision
#NGB_TREE_DOUBLEPRECISION      # if this is enabled, double precision is used for the neighbor node extension

#---------------------------------------- On the fly FOF groupfinder
#FOF                           # enable FoF output
#FOF_PRIMARY_LINK_TYPES=2      # 2^type for the primary dark matter type
#FOF_SECONDARY_LINK_TYPES=1+16+32  # 2^type for the types linked to nearest primaries
#FOF_SECONDARY_LINK_TARGET_TYPES=  # should normally be set to a list of all dark matter types (in zoom runs), if not set defaults to FOF_PRIMARY_LINK_TYPES
#FOF_GROUP_MIN_LEN=32          # Minimum number of particles in one group (default is 32)
#FOF_LINKLENGTH=0.16           # Linkinglength for FoF (default=0.2)
#FOF_STOREIDS                  # store IDs in group/subfind catalogue, do not order particles in snapshot files by group order

#---------------------------------------- Subfind
#SUBFIND                       # enables substructure finder
#SAVE_HSML_IN_SNAPSHOT         # stores hsml, density, and velocity dispersion values in the snapshot files
#SUBFIND_CALC_MORE             # calculates also the velocity dispersion in the local density estimate (this is automatically enabled by several other options, e.g. SAVE_HSML_IN_SNAPSHOT)
#SUBFIND_EXTENDED_PROPERTIES   # adds calculation of further quantities related to angular momentum in different components

#---------------------------------------- Things for special behaviour
#RUNNING_SAFETY_FILE           # if file './running' exists, do not start the run
#MULTIPLE_RESTARTS             # Keep restart files instead of just two copies
#EXTENDED_GHOST_SEARCH         # This extends the ghost search to the full 3x3 domain instead of the principal domain
#DOUBLE_STENCIL                # this will ensure that the boundary region of the local mesh is deep enough to have a valid double stencil for all local cells
#TETRA_INDEX_IN_FACE           # adds an index to each entry of VF[] and DC[] to one of the tetrahedra that share this edge
#NOSTOP_WHEN_BELOW_MINTIMESTEP # Simulation does not terminate when timestep drops below minimum timestep
#TIMESTEP_OUTPUT_LIMIT         # Limit timesteps to write snaps on time for output lists with huge range
#ALLOWEXTRAPARAMS              # Tolerate extra parameters that are not used
#FIX_SPH_PARTICLES_AT_IDENTICAL_COORDINATES  # this can be used to load SPH ICs that contain identical particle coordinates
#RECOMPUTE_POTENTIAL_IN_SNAPSHOT  # needed for postprocess option 18 that can be used to calculate potential values for a snapshot
#ACTIVATE_MINIMUM_OPENING_ANGLE  # this does not open tree nodes under the relative opening criterion any more if their opening angle has dropped below a minimum angle
#USE_DIRECT_IO_FOR_RESTARTS    # Try to use O_DIRECT for low-level read/write operations of restart files to circumvent the linux kernel page caching
#HUGEPAGES                     # use huge pages for memory allocation, through hugetlbfs library
#DETAILEDTIMINGS               # creates individual timings entries for primary/secondary kernels to diagnose work-load balancing
#BITS_PER_DIMENSION=42         # Peano-Hilbert order

#---------------------------------------- input options
#COMBINETYPES                  # reads in the IC file types 4+5 as type 3
#LOAD_TYPES=1+2+4+16+32        # load only specific types sum(2^type)
#READ_COORDINATES_IN_DOUBLE    # read coordinates in double precision
#LONGIDS                       # Store IDs in type unsigned long long instead of unsigned int
#OFFSET_FOR_NON_CONTIGUOUS_IDS # Determines offset of IDs on startup instead of using fixed offset.
#GENERATE_GAS_IN_ICS           # Generates gas from dark matter only ICs.
#SPLIT_PARTICLE_TYPE=4+8       # Overrides splitting particle type 1 in GENERATE_GAS_IN_ICS use sum(2^type)
#SHIFT_BY_HALF_BOX             # Shift all positions by half a box size after reading in
#NTYPES_ICS=6                  # number of particle types in ICs, if not NTYPES (only works for 6, and non-HDF5 ICs!)
#READ_MASS_AS_DENSITY_IN_INPUT # Reads the mass field in the IC as density

#---------------------------------------- special input options
#IDS_OFFSET=1                  # Override offset for gas particles if created from DM
#READ_DM_AS_GAS                # reads in dark matter particles as gas cells
#TILE_ICS                      # tile ICs by TileICsFactor in each dimension

#---------------------------------------- output fields in snapshots--Default output filds are: position, velocity, ID, mass, spec. internal energy (gas), density(gas)
#OUTPUT_TASK                   # output MPI task
#OUTPUT_TIMEBIN_HYDRO          # output hydrodynamics time-bin
#OUTPUT_PRESSURE_GRADIENT      # output pressure gradient
#OUTPUT_DENSITY_GRADIENT       # output density gradient
#OUTPUT_VELOCITY_GRADIENT      # output velocity gradient
#OUTPUT_BFIELD_GRADIENT        # output magnetic field gradient
#OUTPUT_MESH_FACE_ANGLE        # output max. face angle of cells
#OUTPUT_VERTEX_VELOCITY        # output velocity of cell
#OUTPUT_VERTEX_VELOCITY_DIVERGENCE # output deivergence of cell velocity
#OUTPUT_VOLUME                 # output volume of cells; note that this can always be computat as both, density and mass of cells are by default in output
#OUTPUT_CENTER_OF_MASS         # output center of mass of cells (position is mesh-generating point)
#OUTPUT_SURFACE_AREA           # output surface area of cells
#OUTPUT_PRESSURE               # output pressure of gas
#OUTPUTPOTENTIAL               # output potential at particle position
#OUTPUTACCELERATION            # output gravitational acceleration
#OUTPUTTIMESTEP                # output timestep of particle
#OUTPUT_SOFTENINGS             # output particle softenings
#OUTPUTGRAVINTERACTIONS        # output gravitatational interactions (from the tree) of particles
#OUTPUTCOOLRATE                # outputs cooling rate, and conduction rate if enabled
#OUTPUT_DIVVEL                 # output  velocity divergence
#OUTPUT_CURLVEL                # output  velocity curl
#OUTPUT_COOLHEAT               # output actual energy loss/gain in cooling/heating routine
#OUTPUT_VORTICITY              # output vorticity of gas
#OUTPUT_CSND                   # output sound speed. This one is only used for tree-based timesteps! Calculate from hydro quantities in postprocessing if required for science applications.
#OUTPUT_TIMEBIN_BH      # output BH particle timebin
#OUTPUT_TIMEBIN_STAR    # output star particle timebin

#---------------------------------------- output options
#PROCESS_TIMES_OF_OUTPUTLIST   # goes through times of output list prior to starting the simulaiton to ensure that outputs are written as close to the desired time as possible (as opposed to at next possible time if this flag is not active)
#REDUCE_FLUSH                  # only flush output to log-files in predefined intervals
#OUTPUT_EVERY_STEP             # Create snapshot on every (global) synchronization point, independent of parameters choosen or output list.
#OUTPUT_CPU_CSV                # output of a cpu.csv file on top of cpu.txt
#HAVE_HDF5                     # needed when HDF5 I/O support is desired (recommended)
#HDF5_FILTERS                  # activate snapshot compression and checksum for HDF5 output
#OUTPUT_XDMF                   # writes an .xmf file for each snapshot, which can be read by visit (with the hdf5 snapshot)

#---------------------------------------- Testing and Debugging options
#DEBUG                         # enables core-dumps
#VERBOSE                       # reports readjustments of buffer sizes

#---------------------------------------- Mesh-relaxing or mesh-adding (this will not carry out a simulation)
#MESHRELAX                     # this keeps the mass constant and only regularizes the mesh
#ADDBACKGROUNDGRID=16          # Re-grid hydrodynamics quantities on a Oct-tree AMR grid. This does not perform a simulation.
