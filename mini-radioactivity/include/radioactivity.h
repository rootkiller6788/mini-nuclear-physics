#ifndef RADIOACTIVITY_H
#define RADIOACTIVITY_H

/**
 * mini-radioactivity — Radioactive Decay Physics
 * ==============================================
 *
 * Core header defining fundamental data structures and APIs for
 * radioactive decay computations.
 *
 * Reference: Krane "Introductory Nuclear Physics" Ch.6-8
 *            MIT 22.101 Applied Nuclear Physics
 *            Knoll "Radiation Detection and Measurement"
 *
 * @module radioactivity
 * @license MIT
 */

#include <stddef.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Physical Constants ──────────────────────────────────────────── */

/** Avogadro constant (mol⁻¹) */
#define RAD_NA 6.02214076e23

/** Electron mass in atomic mass units */
#define RAD_ME_U 5.48579909065e-4

/** Fine-structure constant α ≈ 1/137.036 */
#define RAD_ALPHA_FS 7.2973525693e-3

/** Planck constant h (J·s) */
#define RAD_H 6.62607015e-34

/** h-bar (J·s) */
#define RAD_HBAR 1.054571817e-34

/** Speed of light (m/s) */
#define RAD_C 2.99792458e8

/** Elementary charge (C) */
#define RAD_E 1.602176634e-19

/** 1 u (atomic mass unit) in MeV/c² */
#define RAD_U_MEV 931.49410242

/** Electron rest energy (MeV) */
#define RAD_ME_MEV 0.510998950

/** Proton mass (u) */
#define RAD_MP_U 1.007276466621

/** Neutron mass (u) */
#define RAD_MN_U 1.00866491588

/** Alpha particle mass (u) */
#define RAD_MALPHA_U 4.00260325413

/** ln(2) */
#define RAD_LN2 0.6931471805599453

/** 1/ln(2) */
#define RAD_INV_LN2 1.4426950408889634

/** Fermi coupling constant (MeV·fm³) */
#define RAD_GF 1.1663787e-11

/* ─── Decay Mode Enumeration ──────────────────────────────────────── */

/** All known radioactive decay modes. */
typedef enum {
    DECAY_ALPHA              = 0,  /** ⁴₂He emission                    */
    DECAY_BETA_MINUS         = 1,  /** e⁻ + ν̄ₑ emission                */
    DECAY_BETA_PLUS          = 2,  /** e⁺ + νₑ emission                */
    DECAY_ELECTRON_CAPTURE   = 3,  /** orbital e⁻ capture + νₑ         */
    DECAY_GAMMA_IT           = 4,  /** isomeric transition (γ emission) */
    DECAY_INTERNAL_CONVERSION= 5,  /** orbital e⁻ ejection             */
    DECAY_SPONTANEOUS_FISSION= 6,  /** spontaneous nuclear fission      */
    DECAY_PROTON_EMISSION    = 7,  /** proton radioactivity             */
    DECAY_NEUTRON_EMISSION   = 8,  /** neutron emission                */
    DECAY_CLUSTER_EMISSION   = 9,  /** ¹⁴C, ²⁰O, etc. cluster emission */
    DECAY_DOUBLE_BETA_MINUS  = 10, /** 2νββ / 0νββ                    */
    DECAY_DOUBLE_BETA_PLUS   = 11, /** double β⁺/EC                   */
    DECAY_STABLE             = 255 /** non-radioactive                  */
} DecayMode;

/** Human-readable decay mode names. */
const char *decay_mode_name(DecayMode mode);

/** Decay mode string (e.g. "α", "β⁻", "γ (IT)"). */
const char *decay_mode_symbol(DecayMode mode);

/* ─── Nuclear Type Classification ─────────────────────────────────── */

/** Isotope classification by neutron/proton ratio. */
typedef enum {
    NUCLIDE_STABLE,          /** stable against all decays             */
    NUCLIDE_ALPHA_EMITTER,   /** α-unstable (heavy nuclei)             */
    NUCLIDE_BETA_MINUS_EMIT, /** neutron-rich → β⁻                    */
    NUCLIDE_BETA_PLUS_EMIT,  /** proton-rich → β⁺/EC                 */
    NUCLIDE_NEUTRON_EMITTER, /** extremely neutron-rich                */
    NUCLIDE_PROTON_EMITTER,  /** extremely proton-rich (beyond dripline)*/
    NUCLIDE_SPONT_FISSION,   /** Z ≥ 90, fissile                       */
    NUCLIDE_ISOMERIC         /** metastable excited state               */
} NuclideClass;

/* ─── Nuclide Data Structure ──────────────────────────────────────── */

/**
 * Represents a single nuclear species (isotope) with full decay
 * parameters.
 *
 * Z = proton number, A = mass number (total nucleons),
 * N = A - Z = neutron number.
 */
typedef struct {
    char    symbol[8];        /** element symbol, e.g. "U"           */
    int     Z;                /** proton number (atomic number)      */
    int     A;                /** mass number (nucleons total)       */
    double  mass_excess_keV;  /** mass excess Δ = (M - A·u)·c² [keV] */
    double  half_life_s;      /** half-life in seconds (∞ if stable) */
    double  decay_energy_MeV; /** total decay Q-value [MeV]          */
    DecayMode  primary_mode;  /** dominant decay mode                */
    double  branching_ratio;  /** branching fraction of primary mode */
    int     daughter_Z;       /** Z of daughter (primary branch)     */
    int     daughter_A;       /** A of daughter (primary branch)     */
    double  specific_activity_Bq_per_g; /** A_s = λ·N_A / M [Bq/g]  */
    int     is_stable;        /** 1 if stable, 0 if radioactive      */
} Nuclide;

/**
 * Initialize a Nuclide from basic parameters. All derived quantities
 * (decay constant, specific activity, etc.) are computed automatically.
 *
 * @param sym   element symbol string (copied internally)
 * @param Z     proton number
 * @param A     mass number
 * @param me_k  mass excess in keV
 * @param t12   half-life in seconds (negative → treat as infinite/stable)
 * @param mode  primary decay mode
 * @param dZ    daughter Z for primary branch
 * @param dA    daughter A for primary branch
 * @return      initialized Nuclide struct
 */
Nuclide nuclide_create(const char *sym, int Z, int A,
                       double me_k, double t12, DecayMode mode,
                       int dZ, int dA);

/** Print nuclide summary to stdout (for debugging/examples). */
void nuclide_print(const Nuclide *n);

/** Decay constant λ = ln(2) / t½ [s⁻¹]. Returns 0 for stable nuclides. */
double nuclide_decay_constant(const Nuclide *n);

/** Mean lifetime τ = 1/λ = t½ / ln(2) [s]. */
double nuclide_mean_lifetime(const Nuclide *n);

/** Specific activity A_s = λ·N_A / M [Bq/g]. */
double nuclide_specific_activity(const Nuclide *n);

/** Number of atoms per gram: N_A / A [atoms/g]. */
double nuclide_atoms_per_gram(const Nuclide *n);

/* ─── Decay Statistics ────────────────────────────────────────────── */

/**
 * Radioactive decay follows Poisson statistics. For N atoms observed
 * over time t (t ≪ t½), the expected count is μ = N·(1 - e^{-λt}) ≈ Nλt.
 *
 * Standard deviation σ = √μ.
 */

/**
 * Compute expected decay count μ over measurement time t.
 *
 * @param N0   initial number of atoms
 * @param lam  decay constant λ [s⁻¹]
 * @param t    measurement duration [s]
 * @return     expected count μ
 */
double decay_expected_count(double N0, double lam, double t);

/**
 * Poisson probability P(k; μ) = μ^k e^{-μ} / k!
 *
 * @param k    observed count
 * @param mu   expected count μ
 * @return     P(k; μ)
 */
double decay_poisson_prob(int k, double mu);

/**
 * Gaussian approximation to counting uncertainty:
 * measurement = k ± √k (1σ confidence).
 */
double decay_count_uncertainty(double k);

/**
 * Binomial decay probability: for N₀ atoms, probability that exactly
 * k have decayed after time t.
 *
 * P(k; N₀, p) = C(N₀, k) p^k (1-p)^{N₀-k},  p = 1 - e^{-λt}
 *
 * Uses the normal approximation for large N₀.
 */
double decay_binomial_prob(int k, double N0, double p_decay);

/* ─── Core Decay Functions ────────────────────────────────────────── */

/**
 * Radioactive decay law: N(t) = N₀·e^{-λt}
 *
 * @param N0   initial number of atoms at t=0
 * @param lam  decay constant λ [s⁻¹]
 * @param t    elapsed time [s]
 * @return     number of atoms remaining N(t)
 */
static inline double decay_law_N(double N0, double lam, double t) {
    return N0 * exp(-lam * t);
}

/**
 * Activity: A(t) = λ·N(t) = λ·N₀·e^{-λt} = A₀·e^{-λt}
 *
 * @param N0   initial number of atoms
 * @param lam  decay constant λ [s⁻¹]
 * @param t    elapsed time [s]
 * @return     activity A(t) [Bq]
 */
static inline double decay_law_activity(double N0, double lam, double t) {
    return lam * N0 * exp(-lam * t);
}

/**
 * Activity from half-life and mass:
 * A = (m / M) · N_A · ln(2) / t½
 *
 * @param mass_g       mass of sample [g]
 * @param molar_mass   molar mass M [g/mol]
 * @param half_life_s  half-life t½ [s]
 * @return             activity A [Bq]
 */
static inline double activity_from_mass(double mass_g, double molar_mass,
                                         double half_life_s) {
    return (mass_g / molar_mass) * RAD_NA * RAD_LN2 / half_life_s;
}

/**
 * Mass from activity:
 * m = A · t½ · M / (N_A · ln(2))
 */
static inline double mass_from_activity(double activity_Bq, double molar_mass,
                                         double half_life_s) {
    return activity_Bq * half_life_s * molar_mass / (RAD_NA * RAD_LN2);
}

/**
 * Convert half-life to decay constant.
 * λ = ln(2) / t½
 */
static inline double half_life_to_lambda(double t_half_s) {
    return RAD_LN2 / t_half_s;
}

/**
 * Convert decay constant to half-life.
 * t½ = ln(2) / λ
 */
static inline double lambda_to_half_life(double lambda) {
    return RAD_LN2 / lambda;
}

/**
 * Compute fraction remaining after time t.
 * f = N(t)/N₀ = e^{-λt}
 */
static inline double fraction_remaining(double lam, double t) {
    return exp(-lam * t);
}

/**
 * Compute time to reach fraction f of original amount.
 * t = -ln(f) / λ
 */
static inline double time_to_fraction(double lam, double f) {
    return -log(f) / lam;
}

/**
 * Number of half-lives elapsed: n = t / t½ = λt / ln(2)
 */
static inline double number_of_half_lives(double lam, double t) {
    return lam * t / RAD_LN2;
}

/* ─── Mixture Decay ───────────────────────────────────────────────── */

/**
 * Activity of a mixture of N independent radioactive species:
 * A_total(t) = Σᵢ λᵢ Nᵢ₀ e^{-λᵢ t}
 *
 * @param N0      array of initial atom counts [length n_species]
 * @param lam     array of decay constants [length n_species]
 * @param n_species  number of distinct radionuclides
 * @param t       time [s]
 * @return        total activity [Bq]
 */
double mixture_activity(const double *N0, const double *lam,
                        int n_species, double t);

/**
 * Effective decay constant for a mixture (weighted by initial activity):
 * λ_eff(t) = A_total(t) / N_total(t)
 * Note: λ_eff is time-dependent for mixtures.
 */
double mixture_effective_lambda(const double *N0, const double *lam,
                                 int n_species, double t);

/* ─── Q-value Computations ────────────────────────────────────────── */

/**
 * Q-value from mass excess of parent and daughter (+ emitted particles).
 *
 * Q = [M_parent - (M_daughter + M_emitted)] · c²
 *
 * For alpha decay:   Q_α = ΔM_parent - ΔM_daughter - ΔM_α
 * For beta-minus:    Q_β⁻ = ΔM_parent - ΔM_daughter
 * For beta-plus:     Q_β⁺ = ΔM_parent - ΔM_daughter - 2mₑc²
 * For EC:            Q_EC = ΔM_parent - ΔM_daughter - Bₑ (binding energy)
 *
 * All inputs/outputs in keV unless noted.
 */
double qvalue_alpha_keV(double parent_me_keV, double daughter_me_keV);
double qvalue_beta_minus_keV(double parent_me_keV, double daughter_me_keV);
double qvalue_beta_plus_keV(double parent_me_keV, double daughter_me_keV);
double qvalue_ec_keV(double parent_me_keV, double daughter_me_keV,
                      double electron_binding_keV);

/* ─── Branching Ratio ─────────────────────────────────────────────── */

/**
 * For nuclides with multiple decay branches (branching fractions bᵢ),
 * total decay constant λ_total = Σᵢ λ_i where λ_i = b_i · λ_total.
 *
 * Partial half-life: t½^(i) = ln(2) / λ_i = t½_total / b_i
 */
double partial_half_life(double total_half_life, double branching_fraction);
double partial_decay_constant(double total_lambda, double branching_fraction);

/* ─── Activity Units ──────────────────────────────────────────────── */

/** Convert Becquerel (Bq) to Curie (Ci). 1 Ci = 3.7×10¹⁰ Bq */
static inline double bq_to_ci(double bq) { return bq / 3.7e10; }

/** Convert Curie to Becquerel. */
static inline double ci_to_bq(double ci) { return ci * 3.7e10; }

/** Convert Gray (Gy) to rad. 1 Gy = 100 rad */
static inline double gy_to_rad(double gy) { return gy * 100.0; }

/** Convert rad to Gray. */
static inline double rad_to_gy(double rad) { return rad / 100.0; }

/** Convert Sievert (Sv) to rem. 1 Sv = 100 rem */
static inline double sv_to_rem(double sv) { return sv * 100.0; }

/** Convert rem to Sievert. */
static inline double rem_to_sv(double rem) { return rem / 100.0; }

/* ─── Units: eV Conversions ───────────────────────────────────────── */

/** Convert eV to Joules. */
static inline double ev_to_joule(double ev) { return ev * RAD_E; }

/** Convert MeV to Joules. */
static inline double mev_to_joule(double mev) { return mev * 1.0e6 * RAD_E; }

#ifdef __cplusplus
}
#endif

#endif /* RADIOACTIVITY_H */
