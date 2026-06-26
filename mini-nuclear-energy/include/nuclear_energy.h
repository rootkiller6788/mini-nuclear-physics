/**
 * mini-nuclear-energy — Nuclear Energy Engineering
 *
 * Reference: MIT 22.101 Applied Nuclear Physics / Todreas & Kazimi (2012)
 *            "Nuclear Systems Volume I & II"
 *
 * This module implements core nuclear reactor physics:
 *   - Fission physics and neutron cross sections
 *   - Neutron diffusion theory and criticality
 *   - Point reactor kinetics with delayed neutrons
 *   - Fuel cycle analysis (burnup, depletion, poisoning)
 *   - Thermal-hydraulic reactivity feedback
 *   - Decay heat calculations (ANS standard)
 *
 * Knowledge Levels covered:
 *   L1: Core physical constants and type definitions
 *   L2: Fundamental nuclear reactor concepts
 *   L3: Mathematical structures (diffusion matrices, kinetics ODEs)
 *   L4: Fick''s law, point kinetics equations, Bateman equations
 *   L5: Numerical solvers (RK4, finite difference, matrix exponential)
 *   L6: PWR/BWR canonical systems, xenon oscillation
 *   L7: Reactor core design applications
 *   L8: Stochastic kinetics, Monte Carlo transport
 *   L9: Gen-IV concepts documented
 */

#ifndef NUCLEAR_ENERGY_H
#define NUCLEAR_ENERGY_H

#include <stddef.h>
#include <math.h>

/* M_PI is not standard in C11, define it explicitly */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1: Core Physical Constants
 * ================================================================ */

/** Avogadro''s number [mol^-1] */
#define NE_NAVOGADRO   6.02214076e23

/** Energy released per U-235 fission [MeV] */
#define NE_FISSION_ENERGY_MEV   200.0

/** Energy per fission in Joules: 200 MeV * 1.602176634e-13 J/MeV */
#define NE_FISSION_ENERGY_J     3.204353268e-11

/** Electron volt to Joule conversion [J/eV] */
#define NE_EV_TO_J              1.602176634e-19

/** MeV to Joule conversion [J/MeV] */
#define NE_MEV_TO_J             1.602176634e-13

/** Boltzmann constant [J/K] */
#define NE_K_BOLTZMANN          1.380649e-23

/** Speed of light [m/s] */
#define NE_C_LIGHT              2.99792458e8

/** Seconds in a day, for burnup calculations [s] */
#define NE_SECONDS_PER_DAY      86400.0

/** Seconds in a tropical year (365.25 days) [s] */
#define NE_SECONDS_PER_YEAR     31557600.0

/** Thermal neutron energy at 293.6 K (0.0253 eV) [J] */
#define NE_THERMAL_NEUTRON_EV   0.0253
#define NE_THERMAL_NEUTRON_J    (NE_THERMAL_NEUTRON_EV * NE_EV_TO_J)

/** Thermal neutron velocity at 0.0253 eV [m/s] */
#define NE_THERMAL_NEUTRON_V    2200.0

/** Microscopic cross section unit: barn [cm^2] */
#define NE_BARN                 1.0e-24

/**
 * L1: Delayed neutron group data for U-235 thermal fission
 *
 * Source: Keepin (1965), Physics of Nuclear Kinetics, Phys. Rev. 107, 1044
 *
 * Six delayed neutron precursor groups characterized by:
 *   - decay constant lambda_i [1/s]
 *   - delayed neutron fraction beta_i [unitless]
 *   - total delayed fraction beta = sum_i beta_i ~ 0.006502 for U-235
 */
#define NE_DELAYED_GROUPS       6

/** U-235 thermal fission delayed neutron fractions beta_i */
#define NE_BETA_1 0.000215
#define NE_BETA_2 0.001424
#define NE_BETA_3 0.001274
#define NE_BETA_4 0.002568
#define NE_BETA_5 0.000748
#define NE_BETA_6 0.000273

/** Total delayed neutron fraction for U-235 (thermal) */
#define NE_BETA_TOTAL 0.006502

/** U-235 delayed precursor group decay constants [1/s] */
#define NE_LAMBDA_1 0.0124
#define NE_LAMBDA_2 0.0305
#define NE_LAMBDA_3 0.111
#define NE_LAMBDA_4 0.301
#define NE_LAMBDA_5 1.14
#define NE_LAMBDA_6 3.01

/** Prompt neutron generation time for thermal reactors [s] */
#define NE_PROMPT_LIFETIME_THERMAL  1.0e-4

/** Prompt neutron generation time for fast reactors [s] */
#define NE_PROMPT_LIFETIME_FAST     1.0e-7

/** Neutron yield per U-235 thermal fission (nu) */
#define NE_NU_THERMAL               2.43

/** Neutron yield per Pu-239 thermal fission */
#define NE_NU_PU239                 2.87

/* ================================================================
 * L1: Core Data Types — Struct Definitions
 * ================================================================ */

/** Neutron flux state at a spatial point.
 *  Represents scalar (angle-integrated) neutron flux
 *  used in one-group and two-group diffusion theory. [n/(cm^2*s)] */
typedef struct {
    double fast_flux;
    double thermal_flux;
    double total_flux;
} NeutronFlux;

/** Macroscopic cross section set for a material region.
 *  Sigma = N * sigma, N = atom density [cm^-3].
 *  All macroscopic cross sections in [cm^-1]. */
typedef struct {
    double sigma_a;          /* Absorption */
    double sigma_f;          /* Fission */
    double sigma_s;          /* Scattering */
    double sigma_tr;         /* Transport = sigma_s*(1-mu_bar) */
    double sigma_removal;    /* Removal (fast group) */
    double nu_sigma_f;       /* Neutron production: nu * Sigma_f */
    double diffusion_coeff;  /* D = 1/(3*Sigma_tr) */
} MaterialCrossSection;

/** Reactivity in various units.
 *  rho = (k-1)/k represents deviation from criticality. */
typedef struct {
    double rho_abs;          /* dk/k [unitless] */
    double rho_dollars;      /* in dollars = rho/beta */
    double rho_pcm;          /* pcm = 1e-5 */
} Reactivity;

/** Reactivity feedback coefficients.
 *  Partial derivatives of reactivity w.r.t. reactor parameters. */
typedef struct {
    double doppler_coeff;
    double moderator_coeff;
    double void_coeff;
    double power_coeff;
    double boron_coeff;
    double fuel_expansion_coeff;
} FeedbackCoefficients;

/** Fuel composition state — tracks isotope inventory during depletion */
typedef struct {
    double N_U235, N_U238, N_Pu239, N_Pu240, N_Pu241;
    double N_fp;
    double N_Xe135, N_I135;
    double N_Sm149, N_Pm149;
    double enrichment;
    double burnup;
} FuelComposition;

/** Delayed neutron precursor concentration state (6 groups) */
typedef struct {
    double C[6];
    double beta[6];
    double lambda[6];
    double total;
} PrecursorState;

/** Point reactor kinetics full state */
typedef struct {
    double power;
    double power_normalized;
    double reactivity;
    double source;
    PrecursorState precursors;
    double time;
    double prompt_lifetime;
    double beta_total;
} ReactorState;

/** Decay heat ANS-5.1 model parameters */
typedef struct {
    double shutdown_time;
    double operating_time;
    double nominal_power;
    int    n_groups;
    double *decay_constants;
    double *energy_fractions;
} DecayHeatModel;

/** 1D slab geometry neutron diffusion solution */
typedef struct {
    int    n_nodes;
    double slab_width;
    double *positions;
    double *flux;
    double k_eff;
    double buckling;
} Diffusion1DSolution;

/** Nuclear power plant operational state (PWR reference) */
typedef struct {
    double thermal_power;
    double electrical_power;
    double efficiency;
    double coolant_flow;
    double T_inlet, T_outlet, T_avg;
    double T_fuel_centerline;
    double pressurizer_pressure;
    double boron_concentration;
    double control_rod_position;
    double burnup;
    double core_lifetime;
} PlantState;

/**
 * Four-factor formula for thermal reactor criticality
 *
 * k_eff = eta * epsilon * p * f * P_FNL * P_TNL
 *
 * eta    = nu*Sigma_f(fuel) / Sigma_a(fuel)   — reproduction factor
 * epsilon = fast fission factor                 — enhancement from U-238 fast fission
 * p       = resonance escape probability        — fraction avoiding resonance capture
 * f       = thermal utilization factor          — fraction absorbed in fuel
 * P_FNL   = fast non-leakage probability
 * P_TNL   = thermal non-leakage probability
 */
typedef struct {
    double eta;
    double epsilon;
    double p_resonance;
    double f_utilization;
    double P_fnl;
    double P_tnl;
    double k_eff;
} FourFactorFormula;

/** Isotope microscopic cross sections (thermal, 0.0253 eV).
 *  Values from ENDF/B-VIII. sigma in barns. */
typedef struct {
    const char *isotope;
    double sigma_a, sigma_f, sigma_gamma, sigma_s;
    double nu_bar;
    int    atomic_mass;
} NuclideMicroscopicCS;

#endif /* NUCLEAR_ENERGY_H */
