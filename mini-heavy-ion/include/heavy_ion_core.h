#ifndef HEAVY_ION_CORE_H
#define HEAVY_ION_CORE_H

/* ================================================================
 * heavy_ion_core.h — Core definitions and utilities for heavy-ion physics
 *
 * Covers L1 Definitions: all fundamental data structures and basic
 * kinematic/scattering quantities for heavy-ion collisions.
 *
 * Reference: MIT 22.101, R. Bass "Nuclear Reactions with Heavy Ions",
 *            W. Nörenberg & H.A. Weidenmüller "Introduction to the
 *            Theory of Heavy-Ion Collisions"
 * ================================================================ */

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------
 * Physical constants (SI + nuclear units)
 * ------------------------------------------------------------------ */
#define HI_HBAR_SI       1.054571817e-34   /* J·s */
#define HI_HBAR_MEV_S    6.582119569e-22   /* MeV·s */
#define HI_E_CHARGE      1.602176634e-19   /* C */
#define HI_EPSILON0      8.8541878128e-12  /* F/m */
#define HI_AMU_KG        1.66053906660e-27 /* kg */
#define HI_AMU_MEV       931.49410242      /* MeV/c² */
#define HI_C_LIGHT       2.99792458e8      /* m/s */
#define HI_FM_TO_M       1.0e-15           /* fm → m */
#define HI_MB_TO_M2      1.0e-31           /* mb → m² */
#define HI_E2_OVER_4PE0  1.43996448        /* e²/(4πε₀) [MeV·fm] */

/* ------------------------------------------------------------------
 * L1: Core enums for heavy-ion reaction classification
 * ------------------------------------------------------------------ */

/* Reaction regime classified by projectile energy per nucleon */
typedef enum {
    HI_REACTION_COULOMB_EXCITATION = 0,  /* < 3 MeV/u */
    HI_REACTION_FUSION              = 1,  /* 3-10 MeV/u (Coulomb barrier region) */
    HI_REACTION_DEEP_INELASTIC      = 2,  /* 10-50 MeV/u */
    HI_REACTION_MULTIFRAGMENTATION  = 3,  /* 50-200 MeV/u */
    HI_REACTION_SPALLATION          = 4,  /* 200-1000 MeV/u */
    HI_REACTION_RELATIVISTIC        = 5   /* > 1 GeV/u */
} HI_ReactionRegime;

/* Result type for fusion probability classification */
typedef enum {
    HI_FUSION_SUB_BARRIER    = 0, /* E_cm < V_B */
    HI_FUSION_NEAR_BARRIER   = 1, /* |E_cm - V_B| < 2 MeV */
    HI_FUSION_ABOVE_BARRIER  = 2  /* E_cm > V_B + 2 MeV */
} HI_FusionRegime;

/* Evaporation channel classification */
typedef enum {
    HI_EVAP_NEUTRON  = 0,
    HI_EVAP_PROTON   = 1,
    HI_EVAP_ALPHA    = 2,
    HI_EVAP_GAMMA    = 3,
    HI_EVAP_FISSION  = 4
} HI_EvapChannel;

/* ------------------------------------------------------------------
 * L1: Primary data structures
 * ------------------------------------------------------------------ */

/**
 * HI_Nucleus — Representation of a nuclear species
 *
 * Stores the minimal set of quantities needed for heavy-ion calculations.
 * All masses in atomic mass units (u), radii in fm, energies in MeV.
 */
typedef struct {
    int    Z;                 /* proton number */
    int    N;                 /* neutron number */
    int    A;                 /* mass number (Z+N) */
    double mass_excess_MeV;   /* mass excess Δ = m - A [MeV] */
    double binding_energy;    /* total binding energy [MeV] */
    double rms_radius_fm;     /* RMS charge radius [fm] */
    double beta2;             /* quadrupole deformation parameter */
    double beta4;             /* hexadecapole deformation parameter */
    double t_z;               /* isospin: (N-Z)/2 */
} HI_Nucleus;

/**
 * HI_ReactionKinematics — Two-body reaction kinematics
 *
 * Captures the essential kinematic quantities for a binary
 * heavy-ion collision in the center-of-mass frame.
 */
typedef struct {
    double E_cm;              /* center-of-mass energy [MeV] */
    double E_lab;             /* laboratory energy (projectile) [MeV] */
    double mu;                /* reduced mass [u] */
    double k;                 /* wave number [fm⁻¹] */
    double eta;               /* Sommerfeld parameter */
    double v_cm;              /* relative velocity in CM [m/s] */
    double l_grazing;         /* grazing angular momentum [ħ] */
    double theta_grazing_rad; /* grazing angle [rad] */
} HI_ReactionKinematics;

/**
 * HI_ImpactParameter — Impact parameter scan point
 *
 * Used for trajectory integrations and cross-section sampling.
 */
typedef struct {
    double b_fm;              /* impact parameter [fm] */
    double l_hbar;            /* corresponding angular momentum L = k·b [ħ] */
    double theta_cm_rad;      /* CM scattering angle [rad] */
    double distance_closest;  /* distance of closest approach [fm] */
    int    is_fusion;         /* 0 = scattering, 1 = fusion */
} HI_ImpactParameter;

/**
 * HI_CrossSection — Differential and integrated cross sections
 */
typedef struct {
    double total_mb;          /* total reaction cross section [mb] */
    double fusion_mb;         /* fusion cross section [mb] */
    double elastic_mb;        /* shape-elastic cross section [mb] */
    double deep_inelastic_mb; /* deep inelastic cross section [mb] */
    double fusion_evap_mb;    /* fusion-evaporation residue [mb] */
} HI_CrossSection;

/**
 * HI_FissionBarrier — Fission barrier description
 */
typedef struct {
    double B_f_MeV;           /* liquid-drop fission barrier [MeV] */
    double B_f_shell_MeV;     /* shell-corrected barrier [MeV] */
    double x_fissibility;     /* fissility parameter x */
    double saddle_deformation;/* deformation at saddle point */
    double ground_deformation;/* ground-state deformation */
} HI_FissionBarrier;

/**
 * HI_TimeEvolution — Time-step data for dynamical evolution
 */
typedef struct {
    int    n_steps;
    double t_initial_s;       /* start time [s] */
    double t_final_s;         /* end time [s] */
    double dt_s;              /* time step [s] */
    double *r_fm;             /* radial trajectory array */
    double *theta_rad;        /* angular trajectory array */
    double *E_cm_arr;         /* energy loss along trajectory */
} HI_TimeEvolution;

/* ------------------------------------------------------------------
 * L1: Core kinematic functions — all return SI or nuclear units
 * ------------------------------------------------------------------ */

/**
 * nuclear_radius — r = r0 * A^{1/3}
 *
 * Standard nuclear radius parametrization. The constant r0 is chosen
 * based on the observable: ~1.2 fm for charge radius, ~1.25 fm for
 * matter radius, ~1.4 fm for strong absorption radius.
 *
 * Source: R. Hofstadter, Rev. Mod. Phys. 28, 214 (1956)
 * Complexity: O(1)
 */
double nuclear_radius(double A, double r0_fm);

/**
 * touching_distance — distance where nuclear surfaces touch
 *
 * R_touch = r0 * (A1^{1/3} + A2^{1/3})
 *
 * For fusion entrance channel, r0 ≈ 1.36 fm (Bass convention).
 * For strong absorption, r0 ≈ 1.44 fm.
 *
 * Source: R. Bass, Nucl. Phys. A231, 45 (1974)
 * Complexity: O(1)
 */
double touching_distance(double A1, double A2, double r0_fm);

/**
 * reduced_mass — μ = m1·m2/(m1+m2) in atomic mass units
 *
 * For heavy-ion kinematics the reduced mass is conveniently
 * expressed in u (atomic mass units) for use with MeV energies.
 *
 * Source: Classical mechanics standard
 * Complexity: O(1)
 */
double reduced_mass_amu(double A1, double A2);

/**
 * coulomb_barrier — point-sphere Coulomb barrier height
 *
 * V_C = (Z1·Z2·e²) / (4πε₀·R_C)
 *
 * where R_C = r_C · (A1^{1/3} + A2^{1/3}) with r_C ≈ 1.2 fm.
 * Returns MeV. This is the classical barrier ignoring nuclear attraction.
 *
 * Source: J.R. Birkelund et al., Phys. Rep. 56, 107 (1979)
 * Complexity: O(1)
 */
double coulomb_barrier_MeV(int Z1, int Z2, double A1, double A2, double r_C);

/**
 * sommerfeld_parameter — η = Z1·Z2·e² / (4πε₀·ħ·v)
 *
 * The Sommerfeld parameter governs the importance of Coulomb effects
 * in scattering. η >> 1: classical regime; η << 1: quantum regime.
 *
 * Source: A. Sommerfeld, Ann. Phys. 403, 257 (1931)
 * Complexity: O(1)
 */
double sommerfeld_parameter(int Z1, int Z2, double E_cm_MeV, double mu_amu);

/**
 * wave_number_cm — k = √(2μE_cm) / ħ in fm⁻¹
 *
 * Center-of-mass wave number. Essential for all partial-wave expansions
 * and cross-section calculations.
 *
 * Source: Quantum scattering theory
 * Complexity: O(1)
 */
double wave_number_cm(double E_cm_MeV, double mu_amu);

/**
 * grazing_angular_momentum — critical L for touching configuration
 *
 * L_gr = k · R_int · √(1 - V_C/E_cm)  for E_cm > V_C
 * Returns L in units of ħ.
 *
 * Source: R. Bass, "Nuclear Reactions with Heavy Ions" (1980)
 * Complexity: O(1)
 */
double grazing_angular_momentum(double E_cm_MeV, double mu_amu,
                                 int Z1, int Z2, double A1, double A2,
                                 double r_int_fm);

/**
 * de_broglie_wavelength_cm — λ̄ = 1/k = ħ/√(2μE_cm) in fm
 *
 * Reduced de Broglie wavelength. When λ̄ << R_nuc, semi-classical
 * methods are applicable.
 *
 * Source: Quantum mechanics standard
 * Complexity: O(1)
 */
double de_broglie_wavelength_cm_fm(double E_cm_MeV, double mu_amu);

/**
 * rutherford_scattering_angle — classical Coulomb trajectory
 *
 * tan(θ/2) = η / (k·b), or equivalently
 * b = (η/k)·cot(θ/2) for repulsive Coulomb scattering.
 *
 * Returns CM scattering angle in radians for given impact parameter.
 *
 * Source: E. Rutherford, Phil. Mag. 21, 669 (1911)
 * Complexity: O(1)
 */
double rutherford_angle_rad(double b_fm, double eta, double k_fm_inv);

/**
 * distance_closest_approach — classical apsidal distance
 *
 * r_min = (η/k)·(csc(θ/2) + 1) for pure Coulomb repulsion.
 * With nuclear potential, solved numerically via effective potential.
 *
 * Source: H. Goldstein, "Classical Mechanics" §3.6
 * Complexity: O(1)
 */
double distance_closest_approach_fm(double b_fm, double eta, double k_fm_inv);

/**
 * velocity_cm — relative velocity in center-of-mass frame
 *
 * v = √(2·E_cm / μ), returns m/s.
 *
 * Complexity: O(1)
 */
double velocity_cm_m_per_s(double E_cm_MeV, double mu_amu);

/**
 * excitation_energy — E* of compound nucleus formed in fusion
 *
 * E* = E_cm + Q_gg, where Q_gg is the ground-state Q-value
 * for the fusion reaction.
 *
 * Complexity: O(1)
 */
double excitation_energy_MeV(double E_cm_MeV, double Q_gg_MeV);

/**
 * centre_of_mass_energy_from_lab — relativistic conversion
 *
 * E_cm = √(m1² + m2² + 2·m2·E_lab)  (relativistic)
 * Non-relativistic: E_cm = (m2/(m1+m2))·E_lab
 *
 * Complexity: O(1)
 */
double cm_energy_from_lab_MeV(double E_lab_MeV, double A_proj, double A_targ);

/**
 * fusion_regime_classify — classify sub-barrier / near-barrier / above-barrier
 *
 * Complexity: O(1)
 */
HI_FusionRegime fusion_regime_classify(double E_cm_MeV, double V_B_MeV);

/**
 * reaction_regime_classify — classify by projectile energy per nucleon
 *
 * Uses the standard energy regime classification: Coulomb excitation
 * (<3 MeV/u), fusion (3-10), deep inelastic (10-50), multifragmentation
 * (50-200), spallation (200-1000), relativistic (>1000).
 *
 * Complexity: O(1)
 */
HI_ReactionRegime reaction_regime_classify(double E_per_nucleon_MeV);

/**
 * print_nucleus_info — diagnostic output for HI_Nucleus
 *
 * Complexity: O(1)
 */
void hi_print_nucleus(const HI_Nucleus *nuc);

/**
 * print_kinematics_summary — diagnostic output for reaction kinematics
 *
 * Complexity: O(1)
 */
void hi_print_kinematics(const HI_ReactionKinematics *kin);

#endif /* HEAVY_ION_CORE_H */
