/**
 * reaction_rates.h — Thermonuclear Reaction Rate Structures
 *
 * Additional specialized types and inline utilities for
 * stellar reaction rate computations.
 *
 * Reference: Iliadis §3, Fowler et al. ARAA 1967/1975
 */

#ifndef REACTION_RATES_H
#define REACTION_RATES_H

#include "nuclear_astro.h"

/* ===========================================================
 * Resonant Reaction Rate Parameters
 *
 * For narrow resonances (Γ << E_R), the reaction rate is:
 *   N_A<σv> = 1.540×10^{11} (μ T_9)^{-3/2}
 *            Σ ωγ_i exp(-11.605 E_R^i / T_9)  [cm^3 mol^{-1} s^{-1}]
 *
 * where ωγ = (2J_R+1) Γ_a Γ_b / ((2J_a+1)(2J_A+1) Γ_total)
 * is the resonance strength in MeV.
 * =========================================================== */
typedef struct {
    double E_R;       /* resonance energy in CM [MeV] */
    double omega_gamma; /* resonance strength ωγ [MeV] */
    double J_R;       /* resonance spin */
    double J_a;       /* projectile spin */
    double J_A;       /* target spin */
} ResonanceParams;

/* ===========================================================
 * Non-resonant Direct Capture Parameters
 *
 * For direct capture (E1 transitions to bound states):
 *   σ_DC ∝ E_γ^3 * |⟨f|r|i⟩|^2
 * =========================================================== */
typedef struct {
    double S_DC_0;     /* DC S-factor at zero energy [MeV·barn] */
    double Q_eff;      /* effective Q-value for γ transition [MeV] */
    double rms_radius; /* RMS radius for radial integral [fm] */
} DirectCaptureParams;

/* ===========================================================
 * Reaction Rate Compilation Entry (REACLIB-style)
 * =========================================================== */
typedef struct {
    char   name[32];      /* reaction name, e.g. "p + p" */
    double coef[7];       /* REACLIB 7-parameter fit */
    double T9_min;        /* validity range: min T9 */
    double T9_max;        /* validity range: max T9 */
    int    reaction_type; /* NA_REACTION_* */
    double Q_value;       /* reaction Q-value [MeV] */
    int    target_Z, target_A;
    int    projectile_Z, projectile_A;
} ReactionRateEntry;

/* ===========================================================
 * Inline: Maxwell-Boltzmann energy distribution
 *
 * P(E) dE = 2/√π (kT)^{-3/2} √E exp(-E/kT) dE
 *
 * Most probable energy: E_mp = kT/2
 * Mean energy: ⟨E⟩ = 3kT/2
 * =========================================================== */
static inline double maxwell_boltzmann_prob(double E_MeV, double kT_MeV) {
    if (kT_MeV <= 0 || E_MeV < 0) return 0.0;
    return (2.0 / sqrt(M_PI)) * pow(kT_MeV, -1.5)
           * sqrt(E_MeV) * exp(-E_MeV / kT_MeV);
}

static inline double mb_most_probable_energy(double kT_MeV) {
    return 0.5 * kT_MeV;
}

static inline double mb_mean_energy(double kT_MeV) {
    return 1.5 * kT_MeV;
}

/* ===========================================================
 * Inline: Gamow factor (tunneling probability)
 *
 * Tunneling probability through Coulomb barrier:
 *   P(E) ∝ exp(-2π η) where η = Sommerfeld parameter
 *
 * The exponential is the dominant energy dependence
 * for charged-particle reactions at low energies.
 * =========================================================== */
static inline double gamow_factor(double Z1, double Z2, double A_red, double E_cm_MeV) {
    double eta = sommerfeld_parameter(Z1, Z2, A_red, E_cm_MeV);
    return exp(-2.0 * M_PI * eta);
}

/* ===========================================================
 * Inline: Gamow integrand (for plotting/integration)
 *
 * I(E) = exp[-E/kT - 2π η(E)]
 *
 * This function peaks at E = E0 (Gamow peak).
 * =========================================================== */
static inline double gamow_integrand(double E_MeV, double kT_MeV,
                                      double Z1, double Z2, double A_red) {
    double eta = sommerfeld_parameter(Z1, Z2, A_red, E_MeV);
    return exp(-E_MeV / kT_MeV - 2.0 * M_PI * eta);
}

/* ===========================================================
 * Inline: Electron screening correction to Coulomb barrier
 *
 * Effective interaction: U_eff(r) = Z1 Z2 e^2/r - U_sc(r)
 * Screening potential: U_sc reduces the barrier height.
 *
 * Enhancement: f = exp(U_sc / kT)  (for weak screening)
 * f = 1 + 0.188 Z1 Z2 ρ^{1/2} T6^{-3/2} (Salpeter 1954)
 * =========================================================== */
static inline double screening_salpeter_coefficient(double Z1, double Z2) {
    return 0.188 * Z1 * Z2;
}

/* ===========================================================
 * Nuclear cross section conversion utilities
 *
 * 1 barn = 10^{-24} cm^2 = 100 fm^2 = 10^{-28} m^2
 * =========================================================== */
static inline double barn_to_cm2(double barn) {
    return barn * 1.0e-24;
}

static inline double cm2_to_barn(double cm2) {
    return cm2 * 1.0e24;
}

static inline double barn_to_fm2(double barn) {
    return barn * 100.0;
}

#endif /* REACTION_RATES_H */