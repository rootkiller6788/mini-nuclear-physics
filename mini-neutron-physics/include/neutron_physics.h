#ifndef NEUTRON_PHYSICS_H
#define NEUTRON_PHYSICS_H

/* ================================================================
 * mini-neutron-physics — Core Types, Constants & Enumerations
 *
 * References:
 *   Lamarsh & Baratta, "Introduction to Nuclear Engineering", 4th ed. (2018)
 *   Duderstadt & Hamilton, "Nuclear Reactor Analysis" (1976)
 *   Stacey, "Nuclear Reactor Physics", 2nd ed. (2007)
 *   MIT 22.101 — Applied Nuclear Physics
 *
 * Knowledge coverage:
 *   L1 (Definitions): Neutron flux, cross sections, mean free path,
 *                      multiplication factor, reactivity
 *   L2 (Core Concepts): Neutron balance, criticality, chain reaction
 *   L3 (Math Structures): Diffusion operator, transport operator,
 *                         eigenvalue problems
 * ================================================================ */

#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ========== Physical Constants (2018 CODATA) ========== */

#define NP_AVOGADRO      6.02214076e23   /* Avogadro constant [mol^-1] */
#define NP_KB            1.380649e-23    /* Boltzmann constant [J/K] */
#define NP_KB_EV         8.617333262e-5  /* Boltzmann constant [eV/K] */
#define NP_M_N           1.67492749804e-27 /* Neutron rest mass [kg] */
#define NP_M_N_MEV       939.5654133     /* Neutron rest mass [MeV/c^2] */
#define NP_EV_TO_J       1.602176634e-19 /* eV to Joule */
#define NP_C_LIGHT       2.99792458e8    /* Speed of light [m/s] */
#define NP_BARN_TO_CM2   1.0e-24         /* 1 barn = 10^-24 cm^2 */
#define NP_THERMAL_ENERGY 0.0253         /* Thermal neutron energy at 293.6 K [eV] */
#define NP_THERMAL_VELOCITY 2.2e5        /* Thermal neutron speed 2200 m/s [cm/s] */
#define NP_PCM           1.0e-5          /* per cent mille = 1e-5 dk/k */

/* ========== Enumerated Types ========== */

/** Neutron energy classification */
typedef enum {
    NP_ENERGY_THERMAL     = 0,  /* E < 1 eV */
    NP_ENERGY_EPITHERMAL  = 1,  /* 1 eV <= E < 100 keV */
    NP_ENERGY_FAST        = 2,  /* 100 keV <= E < 20 MeV */
    NP_ENERGY_RELATIVISTIC = 3  /* E >= 20 MeV */
} np_energy_group_t;

/** Neutron-induced reaction types */
typedef enum {
    NP_RXN_SCATTER_ELASTIC   = 0,  /* (n,n) elastic scattering */
    NP_RXN_SCATTER_INELASTIC = 1,  /* (n,n'') inelastic scattering */
    NP_RXN_RADIATIVE_CAPTURE = 2,  /* (n,gamma) radiative capture */
    NP_RXN_FISSION           = 3,  /* (n,f) fission */
    NP_RXN_N2N               = 4,  /* (n,2n) */
    NP_RXN_N3N               = 5,  /* (n,3n) */
    NP_RXN_NP                = 6,  /* (n,p) */
    NP_RXN_NA                = 7   /* (n,alpha) */
} np_reaction_type_t;

/** Reactor kinetic state */
typedef enum {
    NP_STATE_SUBCRITICAL     = -1,
    NP_STATE_CRITICAL        =  0,
    NP_STATE_SUPERCRITICAL   =  1,
    NP_STATE_PROMPT_CRITICAL =  2   /* reactivity >= effective beta */
} np_reactor_state_t;

/** Reactor core geometry for eigenvalue (buckling) calculation */
typedef enum {
    NP_GEOM_INFINITE_SLAB   = 0,  /* thickness a in x-direction */
    NP_GEOM_RECTANGULAR     = 1,  /* dimensions a,b,c */
    NP_GEOM_SPHERE          = 2,  /* radius R */
    NP_GEOM_FINITE_CYLINDER = 3   /* radius R, height H */
} np_geometry_type_t;

/* ========== Core Data Structures ========== */

/**
 * Microscopic neutron cross section [barns]
 * L1: sigma(E) for each reaction channel
 */
typedef struct {
    double sigma_elastic;
    double sigma_inelastic;
    double sigma_capture;
    double sigma_fission;
    double sigma_alpha;       /* (n,alpha) */
    double sigma_total;       /* sum of all partial cross sections */
} np_microscopic_xs_t;

/**
 * Macroscopic neutron cross section [cm^-1]
 * Sigma = N * sigma
 * L1: Sigma_t, Sigma_a, Sigma_s, Sigma_f, Sigma_tr
 */
typedef struct {
    double Sigma_total;
    double Sigma_absorption;  /* = Sigma_capture + Sigma_fission + ... */
    double Sigma_scattering;  /* elastic + inelastic */
    double Sigma_fission;
    double Sigma_transport;   /* = Sigma_t - mu0*Sigma_s for linear anisotropic */
} np_macroscopic_xs_t;

/**
 * Neutron flux descriptor
 * phi(r,E) = integral over Omega of psi(r,E,Omega) dOmega
 * L1: Scalar flux, angular flux, current
 */
typedef struct {
    double scalar_flux;            /* phi [n/(cm^2*s)] */
    double net_current[3];         /* J vector [n/(cm^2*s)] */
    double partial_current_plus;   /* J_+ outward */
    double partial_current_minus;  /* J_- inward */
} np_flux_t;

/**
 * Diffusion parameters
 * D = 1/(3*Sigma_tr) [cm]
 * L^2 = D/Sigma_a [cm^2]
 * L1: Diffusion coefficient, diffusion length
 */
typedef struct {
    double D_coefficient;        /* diffusion coefficient [cm] */
    double L_diffusion_length;   /* L = sqrt(D/Sigma_a) [cm] */
    double L2_diffusion_area;    /* L^2 [cm^2] */
} np_diffusion_params_t;

/**
 * Nuclide composition entry
 */
typedef struct {
    int    Z;                     /* atomic number */
    int    A;                     /* mass number */
    double atom_density;          /* N [atoms/cm^3] */
    double mass_fraction;         /* [0..1] */
    double enrichment;            /* e.g., 0.035 for 3.5% U-235 */
    char   symbol[4];             /* e.g., "U235" */
} np_nuclide_t;

/**
 * Material composition (mixture of nuclides)
 */
typedef struct {
    np_nuclide_t nuclides[20];    /* up to 20 nuclides */
    int          n_nuclides;
    double       total_density;   /* total mass density [g/cm^3] */
    double       total_atom_density; /* total atom density [atoms/cm^3] */
} np_material_t;

/**
 * Delayed neutron group data
 * L1: beta_i, lambda_i for 6 or 8 precursor groups
 * L4: Point kinetics delayed neutron model
 */
typedef struct {
    int    num_groups;            /* typically 6 (Keepin) or 8 (Tuttle) */
    double beta_i[8];             /* absolute delayed neutron fraction per group */
    double lambda_i[8];           /* decay constant [s^-1] */
    double beta_effective;        /* total effective beta = sum(beta_i) */
    double mean_lambda;           /* mean decay constant = beta / sum(beta_i/lambda_i) */
    double mean_lifetime;         /* mean precursor lifetime = 1/mean_lambda */
} np_delayed_neutron_t;

/**
 * Four-factor formula components
 * k_inf = eta * epsilon * p * f
 * L1: Each factor definition
 * L2: Neutron life cycle in thermal reactors
 */
typedef struct {
    double eta_reproduction;      /* eta = nu * Sigma_f / Sigma_a in fuel */
    double epsilon_fast_fission;  /* epsilon (fast fission factor, ~1.02-1.08) */
    double p_resonance_escape;    /* p (resonance escape probability) */
    double f_thermal_utilization; /* f (thermal utilization) */
    double k_infinity;            /* k_inf = eta * epsilon * p * f */
} np_four_factor_t;

/**
 * Geometry dimensions for buckling calculation
 */
typedef struct {
    np_geometry_type_t geom;
    double a;     /* slab thickness / rectangular x */
    double b;     /* rectangular y */
    double c;     /* rectangular z / cylinder height H */
    double R;     /* sphere or cylinder radius */
} np_geometry_dims_t;

/**
 * One-group homogenized reactor constants
 * L2: Neutron balance parameters
 */
typedef struct {
    double D;               /* diffusion coefficient [cm] */
    double Sigma_a;         /* macroscopic absorption [cm^-1] */
    double nu_Sigma_f;      /* macroscopic fission production nu*Sigma_f [cm^-1] */
    double k_inf;           /* infinite multiplication factor */
    double L2;              /* diffusion area [cm^2] */
    double M2;              /* migration area L2 + tau [cm^2] */
    double Bm2;             /* material buckling [cm^-2] */
} np_one_group_t;

/**
 * Two-group homogenized cross sections
 * Group 1 = fast, Group 2 = thermal
 * L4: Two-group diffusion equations
 */
typedef struct {
    double D1;              /* fast diffusion coefficient [cm] */
    double D2;              /* thermal diffusion coefficient [cm] */
    double Sigma_r1;        /* fast removal = Sigma_a1 + Sigma_s12 [cm^-1] */
    double Sigma_a2;        /* thermal absorption [cm^-1] */
    double nu_Sigma_f1;     /* nu*Sigma_f in fast group [cm^-1] */
    double nu_Sigma_f2;     /* nu*Sigma_f in thermal group [cm^-1] */
    double Sigma_s12;       /* scattering from fast to thermal [cm^-1] */
    double k_inf;           /* k_inf from two-group */
    double tau;             /* Fermi age [cm^2] */
    double L2;              /* thermal diffusion area [cm^2] */
    double M2;              /* migration area = L2 + tau [cm^2] */
} np_two_group_t;

/**
 * Point kinetics state
 * L4: Point kinetics equations — stiff ODE system
 */
typedef struct {
    double neutron_density;         /* n(t) amplitude function */
    double precursor_density[8];    /* C_i(t) delayed neutron precursors */
    int    num_precursor_groups;
    double reactivity;              /* rho = (k-1)/k */
    double generation_time;         /* Lambda prompt generation time [s] */
    double time;                    /* current simulation time [s] */
    double power;                   /* relative power P(t)/P0 */
} np_kinetics_state_t;

/**
 * Burnup state tracker
 * L7: Nuclear fuel depletion over irradiation cycle
 */
typedef struct {
    double initial_heavy_metal_kg;  /* initial heavy metal mass [kg] */
    double burnup_MWd_per_kgHM;     /* burnup [MWd/kgHM] */
    double fluence;                 /* time-integrated flux [n/cm^2] */
    double U235_kg;                 /* remaining U-235 [kg] */
    double U238_kg;                 /* remaining U-238 [kg] */
    double Pu239_kg;                /* produced Pu-239 [kg] */
    double Pu241_kg;                /* produced Pu-241 [kg] */
    double fission_products_kg;     /* accumulated fission products [kg] */
    double specific_power_MW_per_kg; /* specific power [MW/kgHM] */
} np_burnup_t;

/* ========== Core Function Declarations ========== */

/**
 * 1/v cross section law: sigma(E) = sigma_0 * sqrt(E0/E)
 * Valid for most absorption reactions at low energies.
 * Ref: Lamarsh §3.3
 */
double np_xs_1v(double sigma_thermal, double energy_eV);

/**
 * Atom number density: N = rho * N_A / A
 * rho [g/cm^3], A [g/mol], returns N [atoms/cm^3]
 */
double np_atom_density(double density, double atomic_mass);

/**
 * Macroscopic cross section: Sigma = N * sigma
 * sigma in barns, N in atoms/cm^3, returns Sigma in cm^-1
 */
double np_macroscopic_xs(double atom_density, double sigma_barns);

/**
 * Mean free path: lambda = 1/Sigma [cm]
 */
double np_mean_free_path(double Sigma);

/**
 * Diffusion coefficient: D = 1/(3*Sigma_tr) [cm]
 * Transport-corrected for anisotropic scattering.
 */
double np_diffusion_coeff_from_transport(double Sigma_tr);

/**
 * Neutron speed from kinetic energy: v = sqrt(2E/m)
 * E in eV, returns v in cm/s
 */
double np_neutron_speed(double energy_eV);

/**
 * Maxwell-Boltzmann distribution at temperature T
 * f(E) = (2*pi)/(pi*kT)^(3/2) * sqrt(E) * exp(-E/kT)
 * T in Kelvin, returns probability density at energy E eV
 */
double np_maxwell_boltzmann(double energy_eV, double temperature_K);

/**
 * Effective one-group cross section by flux-weighted averaging
 * L5: Energy group collapsing
 */
double np_flux_weighted_xs(const double* sigma_E, const double* flux_E,
                           int n_energy_points);

/* ========== Reactor Core / L7 Application Declarations ========== */

void np_pwr_fuel_composition(double enrichment, np_material_t* mat);

void np_four_factor_compute(const np_material_t* fuel,
                            const np_material_t* moderator,
                            double S_over_M, double temperature_K,
                            np_four_factor_t* ff_out);

void np_burnup_step(np_burnup_t* state, double dt_days,
                    double flux, double Sigma_f, double Sigma_c_U238);

void np_simple_burnup_cycle(double initial_U_kg, double enrichment,
                            double flux, double cycle_days,
                            double n_cycles, double power_MW_per_kg,
                            np_burnup_t* final_state);

void np_pwr_typical_params(double* core_power_MW,
                           double* enrichment_pct,
                           double* burnup_MWd_per_kg,
                           double* k_eff_cold,
                           double* k_eff_hot);

void np_fukushima_scram_scenario(np_kinetics_state_t* state,
                                 const np_delayed_neutron_t* dn,
                                 double Lambda,
                                 int n_steps, double* t_out,
                                 double* P_out, double* rho_out);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_PHYSICS_H */
