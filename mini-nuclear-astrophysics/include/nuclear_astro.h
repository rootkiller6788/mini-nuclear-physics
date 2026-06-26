/**
 * nuclear_astro.h — Core Nuclear Astrophysics Types & Constants
 *
 * Reference: Iliadis "Nuclear Physics of Stars" (2015)
 *            Rolfs & Rodney "Cauldrons in the Cosmos" (1988)
 *            MIT 22.101 Applied Nuclear Physics
 *
 * Knowledge Coverage:
 *   L1: Nuclear reaction Q-value, cross section, S-factor, Gamow peak
 *   L2: Thermonuclear burning, tunneling, plasma screening
 *   L3: Maxwell-Boltzmann + Gamow convolution integral
 *   L4: Reaction rate theorem, Gamow formula
 */

#ifndef NUCLEAR_ASTRO_H
#define NUCLEAR_ASTRO_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* Ensure M_PI is defined (C99/C11 does not require it) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===========================================================
 * Physical Constants (CODATA 2018 / nuclear astrophysics)
 * =========================================================== */

#define NA_K_BOLTZMANN      1.380649e-23   /* J/K */
#define NA_K_BOLTZMANN_EV   8.617333262e-5 /* eV/K */
#define NA_HBAR             6.582119569e-22/* MeV·s */
#define NA_HBAR_EV_S        6.582119569e-16/* eV·s */
#define NA_C_LIGHT          2.99792458e10  /* cm/s */
#define NA_C_LIGHT_MS       2.99792458e8   /* m/s */
#define NA_AMU_KG           1.66053907e-27 /* kg */
#define NA_AMU_MEV          931.494102     /* MeV/c^2 */
#define NA_M_E_MEV          0.510998950    /* MeV/c^2 (electron mass) */
#define NA_FINE_STRUCTURE   7.2973525693e-3/* alpha */
#define NA_E_CHARGE_ESU     4.8032047e-10  /* esu */
#define NA_E_CHARGE_SQ_MEV_FM (1.43996448) /* e^2 in MeV·fm */
#define NA_AVOGADRO         6.02214076e23  /* mol^-1 */
#define NA_MEV_TO_ERG       1.602176634e-6 /* MeV -> erg */
#define NA_ERG_TO_MEV       6.241509074e5  /* erg -> MeV */

/* Astrophysical temperatures in GK (10^9 K) */
#define NA_T9_SOLAR_CORE     0.0155       /* Solar core T9 */
#define NA_T9_H_BURNING_MIN  0.010        /* H burning onset */
#define NA_T9_HE_BURNING     0.10         /* He burning */
#define NA_T9_C_BURNING      0.50         /* Carbon burning */
#define NA_T9_NE_BURNING     1.00         /* Neon burning */
#define NA_T9_O_BURNING      1.50         /* Oxygen burning */
#define NA_T9_SI_BURNING     2.50         /* Silicon burning */
#define NA_T9_R_PROCESS      1.00         /* r-process temperature */
#define NA_T9_S_PROCESS      0.10         /* s-process temperature */
#define NA_T9_BIG_BANG       1.00         /* Big Bang nucleosynthesis */

/* ===========================================================
 * Nuclide Structure
 * =========================================================== */

typedef struct {
    int    Z;           /* proton number */
    int    N;           /* neutron number */
    int    A;           /* mass number = Z + N */
    double mass_excess; /* mass excess in MeV (experimental) */
    double binding_energy; /* total binding energy in MeV */
    double spin;        /* nuclear spin (ℏ units) */
    double half_life;   /* half-life in seconds (INFINITY if stable) */
    double abundance;   /* mass fraction or number fraction */
    char   symbol[4];   /* element symbol (e.g. "He") */
    char   name[32];    /* full nuclide name */
} Nuclide;

/* ===========================================================
 * Nuclear Reaction Data
 * =========================================================== */

typedef struct {
    Nuclide target;      /* target nuclide */
    Nuclide projectile;  /* projectile (p, n, alpha, gamma) */
    Nuclide product;     /* product nuclide */
    double Q_value;      /* reaction Q-value in MeV */
    double threshold;    /* threshold energy in MeV (lab frame) */
    int    reaction_type;/* 0=radiative capture, 1=charged particle, 2=neutron, 3=beta, 4=photo */
} NuclearReaction;

/* Reaction type constants */
#define NA_REACTION_RADIATIVE   0
#define NA_REACTION_CHARGED     1
#define NA_REACTION_NEUTRON     2
#define NA_REACTION_BETA        3
#define NA_REACTION_PHOTO       4

/* ===========================================================
 * Astrophysical S-Factor Data
 * =========================================================== */

typedef struct {
    double S0;          /* S-factor at zero energy [MeV·barn] */
    double S0_err;      /* uncertainty */
    double dS_dE;       /* first derivative dS/dE [barn] */
    double d2S_dE2;     /* second derivative [barn/MeV] */
    double E0_fit;      /* energy range of fit validity [MeV] */
} SFactor;

/* ===========================================================
 * Gamow Peak / Window Data
 * =========================================================== */

typedef struct {
    double E0;          /* Gamow peak energy [MeV] */
    double delta;       /* Gamow window width [MeV] */
    double tau;         /* Sommerfeld parameter at E0 */
    double peak_height; /* integrand value at E = E0 */
    double rate;        /* reaction rate per particle pair [cm^3/s] */
} GamowPeak;

/* ===========================================================
 * Thermonuclear Reaction Rate
 *
 * The core formula:
 *   <σv> = (8/(π μ))^(1/2) (k_B T)^(-3/2)
 *          ∫_0^∞ S(E) exp[-E/(k_B T) - 2π η(E)] dE
 *
 * where η(E) = Z1 Z2 e^2/(ℏ v) is the Sommerfeld parameter.
 * =========================================================== */

typedef struct {
    double   T9;            /* temperature in GK */
    double   rate;          /* <σv> in cm^3 mol^-1 s^-1 (or cm^3/s) */
    double   rate_err;      /* uncertainty */
    double   Z1, Z2;        /* projectile & target charge numbers */
    double   reduced_mass;  /* reduced mass in amu */
    double   S_eff;         /* effective S-factor used */
    GamowPeak gamow;        /* Gamow peak parameters */
} ReactionRate;

/* Reaction rate compilation flags */
#define NA_RATE_EXPERIMENTAL 0
#define NA_RATE_THEORETICAL  1
#define NA_RATE_INTERPOLATED 2

/* ===========================================================
 * Nucleosynthesis Chain Definition
 * =========================================================== */

#define NA_MAX_CHAIN_STEPS 32

typedef struct {
    char    name[64];       /* chain name */
    int     n_steps;        /* number of reaction steps */
    int     step_Z[NA_MAX_CHAIN_STEPS];  /* Z at each step */
    int     step_N[NA_MAX_CHAIN_STEPS];  /* N at each step */
    double  step_Q[NA_MAX_CHAIN_STEPS];  /* Q-value per step */
    double  net_energy;     /* total energy release [MeV] */
    double  net_neutrinos;  /* energy lost to neutrinos [MeV] */
    int     chain_type;     /* pp1, pp2, pp3, CNO1, CNO2, ... */
} NucleosynthesisChain;

#define NA_CHAIN_PP1        0
#define NA_CHAIN_PP2        1
#define NA_CHAIN_PP3        2
#define NA_CHAIN_HEP        3
#define NA_CHAIN_CNO1       4
#define NA_CHAIN_CNO2       5
#define NA_CHAIN_TRIPLE_A   6
#define NA_CHAIN_ALPHA_12C  7
#define NA_CHAIN_ALPHA_16O  8
#define NA_CHAIN_BBN        9

/* ===========================================================
 * Solar Neutrino Data
 * =========================================================== */

typedef struct {
    char   source[16];     /* neutrino source name */
    double flux_cm2_s;     /* flux at Earth [cm^-2 s^-1] */
    double flux_err;       /* uncertainty */
    double E_max;          /* maximum neutrino energy [MeV] */
    double E_avg;          /* average neutrino energy [MeV] */
    int    is_continuous;  /* 1=continuous spectrum, 0=line */
    double line_energy;    /* monoenergetic line energy [MeV] */
    char   reaction[64];   /* production reaction */
} NeutrinoFlux;

/* Solar neutrino sources */
#define NA_NEUTRINO_PP      0
#define NA_NEUTRINO_PEP     1
#define NA_NEUTRINO_HEP     2
#define NA_NEUTRINO_BE7_384 3
#define NA_NEUTRINO_BE7_861 4
#define NA_NEUTRINO_B8      5
#define NA_NEUTRINO_N13     6
#define NA_NEUTRINO_O15     7
#define NA_NEUTRINO_F17     8
#define NA_NEUTRINO_N_SOURCES 9

/* ===========================================================
 * Nuclear Mass Model Parameters
 * =========================================================== */

/* Bethe-Weizsäcker (Semi-Empirical Mass Formula) coefficients */
typedef struct {
    double a_vol;       /* volume term [MeV] */
    double a_surf;      /* surface term [MeV] */
    double a_coul;      /* Coulomb term [MeV] */
    double a_asym;      /* asymmetry term [MeV] */
    double a_pair;      /* pairing term [MeV] */
    double pairing_exp; /* exponent for A dependence of pairing */
} MassFormulaCoeffs;

/* Standard Bethe-Weizsäcker coefficients (various fits) */
#define NA_BW_FIT_WAPSTRA   {15.75, 17.8, 0.711, 23.7, 11.18, -0.5}
#define NA_BW_FIT_MYERS     {15.67, 17.23, 0.714, 23.285, 11.0, -0.5}
#define NA_BW_FIT_KUTY      {15.52, 17.63, 0.715, 23.3, 12.0, -0.5}

/* ===========================================================
 * Nuclear Reaction Network Node
 * =========================================================== */

#define NA_MAX_NETWORK_SIZE 256

typedef struct {
    int      n_nuclides;       /* number of nuclides in network */
    Nuclide  nuclides[NA_MAX_NETWORK_SIZE];
    double   abundance[NA_MAX_NETWORK_SIZE]; /* mass fraction Y_i */
    double   dYdt[NA_MAX_NETWORK_SIZE];      /* time derivative */
    double   T9;               /* temperature */
    double   rho;              /* density [g/cm^3] */
    double   time;             /* current time [s] */
} ReactionNetwork;

/* ===========================================================
 * Neutron Star Equation of State
 * =========================================================== */

typedef struct {
    double baryon_density;    /* n_B [fm^-3] */
    double energy_density;    /* ε [MeV/fm^3] */
    double pressure;          /* P [MeV/fm^3] */
    double proton_fraction;   /* Y_p = n_p / n_B */
    double electron_fraction; /* Y_e */
    double muon_fraction;     /* Y_μ */
    double symmetry_energy;   /* S(n_B) [MeV] */
    double incompressibility; /* K [MeV] */
    double sound_speed_sq;    /* (c_s / c)^2 */
} EOSPoint;

/* ===========================================================
 * Core API Functions
 * =========================================================== */

/* --- Reaction Rate Calculations --- */

/** Gamow peak energy: E0 = [(b/2) k_B T]^(2/3) where b = π Z1 Z2 e^2 √(2μ/ℏ^2)
 *  Reference: Iliadis §3.2.2, Eq. 3.69 */
double gamow_peak_energy(double Z1, double Z2, double reduced_mass_amu, double T9);

/** Gamow window width: Δ = 4/√3 √(E0 k_B T)
 *  Reference: Iliadis §3.2.2, Eq. 3.72 */
double gamow_window_width(double Z1, double Z2, double reduced_mass_amu, double T9);

/** Sommerfeld parameter: η = Z1 Z2 e^2/(ℏ v) = Z1 Z2 √(μ/(2E)) α c / (hbar c)
 *  Approx: η = 0.1575 Z1 Z2 √(A_red / E_CM_MeV) */
double sommerfeld_parameter(double Z1, double Z2, double A_red, double E_cm_MeV);

/** S-factor from cross section: S(E) = σ(E) E exp(2π η)
 *  Reference: Iliadis §3.2.1, Eq. 3.62 */
double s_factor_from_cross_section(double sigma_MeV_barn, double E_cm_MeV,
                                   double Z1, double Z2, double A_red);

/** Cross section from S-factor: σ(E) = S(E)/E exp(-2π η) */
double cross_section_from_s_factor(double S_MeV_barn, double E_cm_MeV,
                                   double Z1, double Z2, double A_red);

/** Thermonuclear reaction rate via Gamow peak approximation:
 *  <σv> ≈ (2/μ)^(1/2) Δ/√(3) (k_B T)^(-3/2) S(E0) exp(-3E0/(k_B T))
 *  Reference: Iliadis §3.3, Eq. 3.86 */
double reaction_rate_gamow_approx(double Z1, double Z2, double reduced_mass_amu,
                                  double T9, double S_E0_MeV_barn);

/** Thermonuclear reaction rate via numerical integration (Simpson's rule)
 *  Full formula: <σv> = (8/(π μ))^(1/2) (k_B T)^(-3/2) ∫ S(E) exp(-E/kT - 2πη) dE */
double reaction_rate_numerical(double Z1, double Z2, double reduced_mass_amu,
                               double T9, double S_MeV_barn,
                               const double *E_grid, const double *S_grid, int n_points);

/** Maxwell-Boltzmann averaged reactivity for neutrons (no Coulomb barrier):
 *  <σv>_n = √(2/(μ)) (k_B T)^(-3/2) * (2/√π) ∫ σ(E) E exp(-E/kT) dE */
double reaction_rate_neutron(double reduced_mass_amu, double T9,
                             double sigma_thermal_barn, double sigma_1keV_barn);

/** Fitting formula for astrophysical reaction rates (REACLIB format):
 *  N_A <σv> = exp(a0 + a1/T9 + a2/T9^(1/3) + a3 T9^(1/3) + a4 T9 + a5 T9^(5/3) + a6 ln(T9)) */
double reaction_rate_reaclib(double T9, const double coef[7]);

/* --- Nucleosynthesis --- */

/** PP-I chain contribution to solar luminosity */
double pp_chain_energy_release(double T9, double rho, double X_H, double X_He);

/** CNO cycle energy generation rate (Bethe 1939):
 *  ε_CNO ∝ ρ X_H X_CNO T6^(-2/3) exp(-15.231/T6^(1/3)) */
double cno_cycle_energy_rate(double T9, double rho, double X_H, double X_CNO);

/** Triple-alpha reaction rate (Salpeter 1952):
 *  r_3α ∝ ρ^2 Y_α^3 T9^(-3) exp(-4.4027/T9) */
double triple_alpha_rate(double T9, double rho, double Y_alpha);

/** Hydrogen mass fraction at which pp and CNO contribute equally */
double pp_cno_crossover_temperature(void);

/** Effective energy generation exponent ν = d ln ε / d ln T */
double energy_generation_exponent(double T9, int burning_stage);

/** Nuclear energy generation (power law approx): ε = ε0 ρ^λ T^ν */
double energy_generation_rate(double T9, double rho, double X_fuel,
                              double eps0, double lambda, double nu);

/* --- Nuclear Masses --- */

/** Bethe-Weizsäcker mass formula:
 *  B(A,Z) = a_v A - a_s A^(2/3) - a_c Z(Z-1)/A^(1/3) - a_a (A-2Z)^2/A + δ(A,Z) */
double bethe_weizsaecker_binding_energy(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Pairing term δ(A,Z): +a_p/A^p for even-even, -a_p/A^p for odd-odd, 0 for odd-A */
double pairing_term(int A, int Z, double a_pair, double pairing_exp);

/** Beta stability line: Z_β(A) = A / (2 + 0.0155 A^(2/3))
 *  (From minimizing SEMF with respect to Z at constant A) */
double beta_stability_z(int A);

/** Drip line estimates: neutron drip when S_n < 0, proton drip when S_p < 0 */
int is_neutron_drip_line(int Z, int N, double S_n_threshold);
int is_proton_drip_line(int Z, int N, double S_p_threshold);

/** Neutron separation energy: S_n = B(A,Z) - B(A-1,Z) */
double neutron_separation_energy(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Proton separation energy: S_p = B(A,Z) - B(A-1,Z-1) */
double proton_separation_energy(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Alpha separation energy: S_α = B(A,Z) - B(A-4,Z-2) - B(4,2) */
double alpha_separation_energy(const MassFormulaCoeffs *coeffs, int A, int Z,
                               double B_alpha_MeV);

/** Q-value for reaction a + A -> b + B:
 *  Q = B(b) + B(B) - B(a) - B(A) */
double reaction_q_value(const MassFormulaCoeffs *coeffs,
                        int A_a, int Z_a, int A_A, int Z_A,
                        int A_b, int Z_b, int A_B, int Z_B);

/** Iron peak location: maximum binding energy per nucleon */
int iron_peak_a(void);
int iron_peak_z(void);

/** Mass excess from binding energy: ΔM = M(A,Z) - A×amu [MeV] */
double mass_excess_from_binding(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Binding energy per nucleon: B/A [MeV] */
double binding_energy_per_nucleon(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Shell correction energy (simplified Myers-Swiatecki) */
double shell_correction_energy(int Z, int N);

/** Most stable Z for given A (from SEMF) */
int most_stable_z_for_a(const MassFormulaCoeffs *coeffs, int A);

/* --- Solar Neutrinos --- */

/** Solar neutrino fluxes based on standard solar model (BS05/GS98) */
void solar_neutrino_fluxes(NeutrinoFlux fluxes[NA_NEUTRINO_N_SOURCES]);

/** Neutrino energy loss rate for plasma (pair, photo, plasma, bremsstrahlung):
 *  Total emissivity in erg g^-1 s^-1 */
double neutrino_energy_loss_rate(double T9, double rho);

/** Neutrino cross section on ^37Cl (Homestake):
 *  σ ~ 10^-43 cm^2 for B8 neutrinos */
double neutrino_cross_section_cl37(double E_nu_MeV);

/** Neutrino cross section on ^71Ga (GALLEX/SAGE):
 *  σ ~ 10^-45 cm^2 for pp neutrinos */
double neutrino_cross_section_ga71(double E_nu_MeV);

/** MSW resonance density: ρ_res = (Δm^2 cos 2θ) / (2√2 G_F E_ν) */
double msw_resonance_density(double delta_m2_eV2, double mixing_angle, double E_nu_MeV);

/* --- Beta Stability and Decay --- */

/** Beta decay Q-value for (Z,N) -> (Z+1,N-1) + e- + anti-ν_e */
double beta_minus_q_value(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Electron capture Q-value for (Z,N) + e- -> (Z-1,N+1) + ν_e */
double electron_capture_q_value(const MassFormulaCoeffs *coeffs, int A, int Z);

/** Fermi integral for allowed beta decay: f(Z, E0) */
double fermi_integral(int Z_daughter, double E0_MeV);

/** Comparative half-life: ft = const / |M_fi|^2 */
double comparative_half_life(double f, double t_half_s);

/* --- r-Process --- */

/** r-process path condition: S_n(T9, n_n) ≈ 2-3 MeV */
double r_process_neutron_separation_energy(double T9, double neutron_density);

/** r-process waiting point at neutron magic numbers N=50,82,126 */
int is_r_process_waiting_point(int N);

/** Photodissociation rate (relevant for (γ,n) equilibrium in r-process):
 *  λ_γ ∝ T^3 exp(-S_n/kT) */
double photodissociation_rate(double T9, double S_n_MeV, double G_factor);

/* --- s-Process --- */

/** s-process branching ratio at unstable isobars */
double s_process_branching_ratio(double lambda_beta, double lambda_n_capture);

/** Classical s-process: σ N_s ≈ constant between magic numbers */
double classical_s_process_abundance(int A, double sigma_n_capture_barn);

/* --- Nuclear Equation of State --- */

/** Nuclear saturation density approx: n_0 ≈ 0.16 fm^-3 */
double nuclear_saturation_density(void);

/** Incompressibility of nuclear matter: K_0 ≈ 240 ± 20 MeV */
double nuclear_incompressibility(void);

/** Symmetry energy at saturation: S_0 ≈ 31-34 MeV */
double symmetry_energy_at_saturation(void);

/** Free Fermi gas pressure: P = (2/5) n E_F [1 + O(T/E_F)^2] */
double fermi_gas_pressure(double n_fm3, double m_MeV, int degeneracy);

/** Tolman-Oppenheimer-Volkoff mass-radius relation single step */
double tov_dp_dr(double r, double P, double epsilon, double M_enc);

/* --- Electron Screening --- */

/** Weak screening enhancement factor (Salpeter 1954):
 *  f = exp(0.188 Z1 Z2 ζ ρ^(1/2) T6^(-3/2)) where ζ = [Σ(Z_i^2 + Z_i) Y_i]^(1/2) */
double weak_screening_factor(double Z1, double Z2, double T9, double rho,
                             double zeta_sq);

/** Strong screening enhancement factor (Itoh et al. 1979):
 *  f ≈ exp[H12(0) - H12(Γ)] valid for Γ >> 1 */
double strong_screening_factor(double Z1, double Z2, double Gamma_coulomb);

/** Coulomb coupling parameter: Γ = Z^2 e^2/(a k_B T) where a = (3/(4π n_i))^(1/3) */
double coulomb_coupling_parameter(double Z_eff, double n_i_cm3, double T_K);

/* --- Reaction Network Utilities --- */

/** Initialize a reaction network with given nuclides */
void reaction_network_init(ReactionNetwork *rn, int n_nuclides);

/** Single RK4 step for reaction network: dY/dt = f(Y, T, ρ) */
void reaction_network_step_rk4(ReactionNetwork *rn, double dt,
                                double (*rate_func)(int i, int j, double T9, double rho));

/** Nuclear statistical equilibrium (NSE) abundance:
 *  Y_i ∝ G_i A_i^(3/2) exp[(Z_i μ_p + N_i μ_n - B_i)/kT] */
double nse_abundance(int Z, int N, double B_MeV, double T9, double mu_p, double mu_n);

/* --- Extended: Nucleosynthesis Chain Builders --- */
void build_pp_chain(NucleosynthesisChain *chain);
void build_cno_chain(NucleosynthesisChain *chain);
void build_triple_alpha_chain(NucleosynthesisChain *chain);

/* --- Extended: Big Bang Nucleosynthesis --- */
double bbn_helium_mass_fraction(double eta_baryon);
double bbn_deuterium_abundance(double eta_baryon);
double bbn_lithium_abundance(void);

/* --- Extended: Hoyle State --- */
double hoyle_state_energy(void);
double hoyle_state_width(void);

/* --- Extended: Stellar Burning Stages --- */
void massive_star_burning_stages(double mass_solar, double T9_out[8], double rho_out[8]);
double burning_stage_duration(double mass_solar, int stage);
double carbon_burning_energy_rate(double T9, double rho, double X_C);
double neon_burning_energy_rate(double T9, double rho, double X_Ne);
double oxygen_burning_energy_rate(double T9, double rho, double X_O);
double silicon_burning_energy_rate(double T9, double rho, double X_Si);
void explosive_si_burning_yields(double T9_peak, double Ye, double yields[6]);
void presupernova_onion_structure(double mass_coord[8]);
double chandrasekhar_mass(double mu_e);
double type_ia_nickel_mass(void);
double type_ia_peak_luminosity(void);
int is_pair_instability_regime(double mass_solar, double Z_solar);
double iron_photodisintegration_q_value(void);
double iron_photodisintegration_rate(double T9);
double neutron_star_binding_energy(double M_Msun, double R_km);
double electron_capture_timescale(double rho_cgs);

/* --- Extended: Neutrino Physics --- */
double flux_to_snu(double flux_cm2_s, double cross_section_cm2);
double solar_neutrino_luminosity(void);
double neutrino_mean_free_path(double rho, double E_nu_MeV);
double supernova_neutrino_total_energy(void);
double supernova_neutrino_count(double avg_energy_MeV);
double neutrino_oscillation_probability(double delta_m2_eV2, double theta,
                                         double L_km, double E_nu_MeV);
/* solar_neutrino_spectrum_* declared in neutrino_physics.h with full types */

/* --- Extended: Beta Stability & Decay --- */
double free_neutron_q_value(void);
double free_neutron_lifetime(void);
double beta_decay_rate_fermi(double Q_MeV, int Z_daughter);
double half_life_from_rate(double decay_rate);
double electron_capture_rate(double T9, double rho, double mu_e_MeV,
                              double Q_ec_MeV, double B_GT);
double gamow_teller_sum_rule(int N, int Z);
void isobaric_chain_q_values(const MassFormulaCoeffs *coeffs, int A,
                              double *q_beta_minus, double *q_beta_plus,
                              double *q_ec, int z_min, int z_max);
double beta_delayed_neutron_probability(double Q_beta_MeV, double S_n_daughter_MeV);
double radioactive_decay_heating_rate(double t_days, double M_nickel_Msun);
double al26_mean_lifetime_seconds(void);
double ti44_mean_lifetime_seconds(void);
double fe60_mean_lifetime_seconds(void);
double nuclear_level_density_parameter(int A);
double nuclear_level_density(double E_star_MeV, int A);
double direct_urca_threshold_density(void);
double modified_urca_emissivity(double T9);
double beta_equilibrium_proton_fraction(double n_fm3, double symmetry_energy_MeV);
double geiger_nuttall_law(int Z, double Q_alpha_MeV);
double spontaneous_fission_barrier(double Z, double A);

/* --- Extended: Nuclear EOS --- */
double nuclear_saturation_mass_density(void);
double symmetry_energy_slope(void);
double relativistic_fermi_pressure(double n_fm3, int degeneracy);
double polytropic_pressure(double rho, double K, double Gamma);
double polytropic_density(double P, double K, double Gamma);
void tov_rk4_step(double *r, double *M, double *P, double dr,
                   double (*eos_epsilon)(double P));
double skyrme_energy_per_nucleon(double n_fm3);
double skyrme_pressure(double n_fm3);
double skyrme_energy_density(double n_fm3);
double maximum_neutron_star_mass(void);
double canonical_neutron_star_radius(void);
double neutron_star_crust_pressure(double rho_cgs);
double sound_speed_squared(double n_fm3);
double neutron_star_moment_of_inertia(double M_Msun, double R_km);
double tidal_deformability(double M_Msun, double R_km, double k2);

/* --- Extended: Abundances --- */
double solar_mass_fraction(int Z);
double solar_number_abundance(int Z);
int is_r_process_waiting_point(int N);
double r_process_z_path(int N);
double neutron_exposure_integrated(double n_n_cm3, double v_T_cm_s, double time_s);
int is_p_nucleus(int Z, int A);
double closed_box_metallicity(double gas_fraction, double yield);
double type_ii_sn_iron_yield(void);
double type_ia_sn_iron_yield(void);
double ns_merger_rprocess_ejecta_mass(void);
double kilonova_peak_luminosity(void);
double kilonova_peak_temperature(void);

/* --- Extended: Misc --- */
double iron_peak_binding_per_nucleon(void);
double coulomb_energy(double Z, double A, double r0_fm);
double symmetry_energy_func(double Z, double A, double a_asym);
double symmetry_energy(double Z, double A, double a_asym);
double surface_energy(double A, double a_surf);
double experimental_mass_excess(int A, int Z);

#endif /* NUCLEAR_ASTRO_H */
