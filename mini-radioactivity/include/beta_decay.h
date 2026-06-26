#ifndef BETA_DECAY_H
#define BETA_DECAY_H

/**
 * Beta Decay Physics
 * ===================
 *
 * β⁻ decay:  n → p + e⁻ + ν̄ₑ     (neutron-rich nuclei)
 *            ᴬZX → ᴬ_{Z+1}Y + e⁻ + ν̄ₑ + Q_β
 *
 * β⁺ decay:  p → n + e⁺ + νₑ     (proton-rich nuclei)
 *            ᴬZX → ᴬ_{Z-1}Y + e⁺ + νₑ + Q_β
 *
 * EC:        p + e⁻_orbital → n + νₑ
 *            ᴬZX + e⁻ → ᴬ_{Z-1}Y + νₑ + Q_EC
 *
 * Fermi Theory (1934): weak interaction → allowed/forbidden transitions.
 *
 * Phase-space integral (Fermi integral):
 *   f(Z, Q) = ∫₁^{w₀} F(Z,w)·w·√(w²-1)·(w₀-w)² dw
 *
 * Comparative half-life (ft value):
 *   f·t½ = K / (g_V²|M_F|² + g_A²|M_GT|²)
 *
 * Selection rules:
 *   Allowed:           ΔJ = 0, ±1 (no 0→0), Δπ = no
 *   First-forbidden:  ΔJ = 0, ±1, ±2; Δπ = yes
 *   ...
 *
 * Sargent's rule (empirical):
 *   λ ∝ Q^5  (for allowed transitions)
 *
 * Reference: Krane Ch.9
 *            Fermi, Z. Phys. 88, 161 (1934)
 *            Konopinski-Uhlenbeck, Phys. Rev. 60, 308 (1941)
 */

#include "radioactivity.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Beta Q-values ───────────────────────────────────────────────── */

/**
 * Q_β⁻ = ΔM_parent - ΔM_daughter   (mass excess in keV)
 *
 * No electron mass correction needed if using atomic masses.
 */
double beta_minus_qvalue_keV(double parent_me_keV, double daughter_me_keV);

/**
 * Q_β⁺ = ΔM_parent - ΔM_daughter - 2·mₑc²   (using atomic masses)
 *
 * Threshold: Q_β⁺ must exceed 2mₑc² = 1022 keV for β⁺ to occur.
 */
double beta_plus_qvalue_keV(double parent_me_keV, double daughter_me_keV);

/**
 * Q_EC = ΔM_parent - ΔM_daughter - Bₑ (electron binding energy)
 *
 * Using atomic masses. Bₑ is the binding energy of the captured electron
 * (typically K-shell: ~Z²·13.6 eV for hydrogen-like, actual values tabulated).
 */
double ec_qvalue_keV(double parent_me_keV, double daughter_me_keV,
                      double electron_binding_keV);

/** K-shell binding energy estimate (hydrogen-like scaling). */
double k_shell_binding_energy_keV(int Z);

/* ─── Phase Space / Fermi Integral ────────────────────────────────── */

/**
 * Fermi function F(Z, w) — Coulomb correction for beta spectrum.
 *
 * For β⁻:  F(Z,w) = 2πν/(1 - e^{-2πν})    ν = ±Zα·w/√(w²-1)
 * For β⁺:  F(Z,w) = 2πν/(e^{2πν} - 1)    ν < 0
 *
 * w = E_e/mₑc² + 1   (total electron energy in mₑc² units)
 *
 * Z = daughter Z for β⁻ (+), daughter Z for β⁺ (− in formula)
 *
 * @param Z_daughter  proton number of daughter nucleus
 * @param w           total electron energy in m_e·c² units
 * @param is_beta_plus  1 for β⁺, 0 for β⁻
 * @return            F(Z, w)
 */
double fermi_function(int Z_daughter, double w, int is_beta_plus);

/**
 * Simplified Fermi function for low Z (Primakoff-Rosen):
 *
 * F(Z,w) ≈ w/√(w²-1) · 2πν/(1 - e^{-2πν})
 *
 * with ν ≈ ±Zα (non-relativistic limit).
 */
double fermi_function_lowZ(int Z_daughter, double w, int is_beta_plus);

/**
 * Phase-space integral f(Z, w₀) for allowed transitions:
 *
 * f(Z, w₀) = ∫₁^{w₀} F(Z,w) · w · √(w²-1) · (w₀ - w)² dw
 *
 * w₀ = 1 + Q_β/mₑc²  (maximum electron total energy)
 *
 * Uses numerical integration (Simpson's rule with n points).
 *
 * @param Z_daughter  daughter Z
 * @param Q_MeV       beta Q-value [MeV]
 * @param is_beta_plus  1 for β⁺, 0 for β⁻
 * @param n_points    number of integration points (≥ 100 recommended)
 * @return            f(Z, w₀)
 */
double fermi_integral_f(int Z_daughter, double Q_MeV,
                        int is_beta_plus, int n_points);

/**
 * log₁₀(f·t½) — logarithmic ft value.
 *
 * @param Z_daughter  daughter Z
 * @param Q_MeV       beta Q-value [MeV]
 * @param t12_s       experimental half-life [s]
 * @param is_beta_plus  1 for β⁺, 0 for β⁻
 * @param n_points    integration accuracy
 * @return            log₁₀(ft [s])
 */
double log_ft_value(int Z_daughter, double Q_MeV, double t12_s,
                    int is_beta_plus, int n_points);

/**
 * Classify beta transition based on log ft value:
 *
 * log ft < 6:    allowed (Gamow-Teller or Fermi)
 * log ft 6-10:   first-forbidden
 * log ft 10-13:  second-forbidden
 * log ft 13-18:  third-forbidden
 * log ft > 18:   fourth-forbidden or higher
 *
 * @return classification string
 */
const char *beta_transition_class(double log_ft);

/* ─── Beta Spectrum Shape ─────────────────────────────────────────── */

/**
 * Beta energy spectrum dN/dE (normalized shape, not absolute rate).
 *
 * dN/dE ∝ F(Z,w) · w · √(w²-1) · (w₀ - w)²
 *
 * @param E_keV       electron kinetic energy [keV]
 * @param Z_daughter  daughter Z
 * @param Q_keV       endpoint energy (Q-value) [keV]
 * @param is_beta_plus  1 for β⁺, 0 for β⁻
 * @return            relative probability density dN/dE (arbitrary units)
 */
double beta_spectrum_shape(double E_keV, int Z_daughter,
                           double Q_keV, int is_beta_plus);

/**
 * Kurie plot: linearized form for endpoint determination.
 *
 * K(E) = √[ dN/dE / (F·w·√(w²-1)) ] ∝ (w₀ - w)
 *
 * A linear Kurie plot → allowed transition.
 * Non-linear → forbidden or neutrino mass effects.
 *
 * @param E_keV       electron kinetic energy [keV]
 * @param Z_daughter  daughter Z
 * @param Q_keV       endpoint energy [keV]
 * @param is_beta_plus  1 for β⁺, 0 for β⁻
 * @return            K(E) value (should be linear in E near endpoint)
 */
double kurie_plot_value(double E_keV, int Z_daughter,
                        double Q_keV, int is_beta_plus);

/**
 * Endpoint energy extraction from Kurie plot data.
 * Linear fit to K(E) vs E, intercept with x-axis gives Q.
 *
 * @param E_keV       array of electron energies [keV]
 * @param K           array of Kurie values (same length)
 * @param n           number of data points
 * @param Q_out       fitted endpoint [keV] (output)
 * @param slope_out   fitted slope (output)
 * @return            R² of linear fit
 */
double kurie_fit_endpoint(const double *E_keV, const double *K, int n,
                          double *Q_out, double *slope_out);

/* ─── Beta Decay Selection Rules ──────────────────────────────────── */

/**
 * Determine if a β transition is allowed based on spin-parity changes.
 *
 * Allowed:   ΔJ = 0, ±1 (except 0→0 for Fermi pure), Δπ = no
 * 1st forbidden: ΔJ = 0, ±1, ±2; Δπ = yes
 * nth forbidden: ΔJ ≤ n+1; Δπ = (-1)^n
 *
 * @param Ji     initial spin
 * @param Jf     final spin
 * @param pi_i   initial parity (+1 or -1)
 * @param pi_f   final parity (+1 or -1)
 * @return       forbiddenness degree: 0=allowed, 1=1st forbidden, ...
 */
int beta_forbiddenness(int Ji_half, int Jf_half, int pi_i, int pi_f);

/** Name of forbiddenness degree. */
const char *beta_forbiddenness_name(int degree);

/* ─── Sargent's Rule ──────────────────────────────────────────────── */

/**
 * Sargent's rule: decay constant λ ∝ Q_β^5  (rough empirical law).
 *
 * λ₂/λ₁ ≈ (Q₂/Q₁)⁵
 *
 * @param Q_ref_MeV   reference Q-value [MeV]
 * @param lam_ref     reference decay constant [s⁻¹]
 * @param Q_new_MeV   new Q-value [MeV]
 * @return            predicted decay constant [s⁻¹]
 */
double sargent_rule_lambda(double Q_ref_MeV, double lam_ref,
                           double Q_new_MeV);

/* ─── Neutrino Mass Effect ────────────────────────────────────────── */

/**
 * Modifies the beta spectrum near the endpoint for non-zero neutrino mass.
 *
 * (w₀ - w) term becomes: √[(w₀-w)² - (m_ν/mₑ)²]
 *
 * @param E_keV            electron kinetic energy [keV]
 * @param Q_keV            Q-value [keV]
 * @param neutrino_mass_eV neutrino mass [eV]
 * @param Z_daughter       daughter Z
 * @param is_beta_plus     1 for β⁺, 0 for β⁻
 * @return                 spectrum value with massive neutrino
 */
double beta_spectrum_massive_nu(double E_keV, double Q_keV,
                                 double neutrino_mass_eV,
                                 int Z_daughter, int is_beta_plus);

#ifdef __cplusplus
}
#endif

#endif /* BETA_DECAY_H */
