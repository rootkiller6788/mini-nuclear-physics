#ifndef GAMMA_DECAY_H
#define GAMMA_DECAY_H

/**
 * Gamma Decay & Electromagnetic Transitions
 * ==========================================
 *
 * γ decay:  ᴬZX* → ᴬZX + γ
 *
 * Nuclear electromagnetic transitions between energy levels.
 * Competing with internal conversion (IC): excited nucleus transfers
 * energy to atomic electron, ejecting it.
 *
 * Weisskopf Single-Particle Estimates (1951):
 * Transition probability λ(EL) and λ(ML) for electric/magnetic
 * multipole radiation of order L.
 *
 * λ(E1) ≈ 1.0×10¹⁴ · A^{2/3} · E³         [s⁻¹, E in MeV]
 * λ(E2) ≈ 7.3×10⁷  · A^{4/3} · E⁵          [s⁻¹, E in MeV]
 * λ(E3) ≈ 3.4×10¹  · A²      · E⁷          [s⁻¹, E in MeV]
 * λ(M1) ≈ 5.6×10¹³ · E³                    [s⁻¹, E in MeV]
 * λ(M2) ≈ 3.5×10⁷  · A^{2/3} · E⁵          [s⁻¹, E in MeV]
 *
 * Internal conversion coefficient α = λ_IC / λ_γ
 *
 * Reference: Blatt & Weisskopf, "Theoretical Nuclear Physics" (1952)
 *            Krane Ch.10
 *            Siegbahn, "Alpha-, Beta-, and Gamma-ray Spectroscopy"
 */

#include "radioactivity.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Transition Type ─────────────────────────────────────────────── */

/** Multipole type: Electric (E) or Magnetic (M). */
typedef enum {
    MULTIPOLE_ELECTRIC = 0,
    MULTIPOLE_MAGNETIC = 1
} MultipoleType;

/**
 * Weisskopf single-particle transition probability.
 *
 * λ(EL) = 2(L+1)/(L·(2L+1)!!²) · (3/(L+3))² · e²/(4πε₀ℏc)
 *          · c · k^{2L+1} · R^{2L}
 *
 * λ(ML) = 20(L+1)/(L·(2L+1)!!²) · (3/(L+3))²
 *          · (ℏ/mₚc)² · e²/(4πε₀ℏc) · c · k^{2L+1} · R^{2L-2}
 *
 * @param E_MeV    gamma-ray energy [MeV]
 * @param A        mass number
 * @param L        multipolarity (1, 2, 3, ...)
 * @param type     MULTIPOLE_ELECTRIC or MULTIPOLE_MAGNETIC
 * @return         transition probability λ [s⁻¹]
 */
double weisskopf_lambda(double E_MeV, int A, int L, MultipoleType type);

/**
 * Weisskopf half-life estimate:
 * t½ = ln(2) / λ
 */
double weisskopf_half_life(double E_MeV, int A, int L, MultipoleType type);

/**
 * All electric multipole rates E1 through E5.
 * Fills array lambda[5].
 */
void weisskopf_electric_rates(double E_MeV, int A, double lambda_out[5]);

/**
 * All magnetic multipole rates M1 through M5.
 */
void weisskopf_magnetic_rates(double E_MeV, int A, double lambda_out[5]);

/* ─── Internal Conversion ─────────────────────────────────────────── */

/**
 * Internal conversion coefficient (K-shell, non-relativistic estimate):
 *
 * α_K(EL) ≈ Z³/(n³) · α_fs⁴ · (L/(L+1)) · (2mₑc²/E)^{L+5/2}
 *
 * More precise values are tabulated (Rose, Hager-Seltzer, Band).
 * Here we implement the Butterworth semi-empirical formula.
 *
 * @param E_MeV    transition energy [MeV]
 * @param Z        atomic number
 * @param L        multipolarity
 * @param type     E or M
 * @return         α_K ≈ λ_IC,K / λ_γ
 */
double internal_conversion_coefficient_K(double E_MeV, int Z,
                                          int L, MultipoleType type);

/**
 * Total internal conversion coefficient α_total ≈ α_K + α_L + α_M + ...
 * Approximate: α_total ≈ α_K · (1 + α_L/α_K + α_M/α_K + ...)
 *
 * α_total ≈ α_K · (1 + 0.25 + 0.05 + 0.01) ≈ 1.31 · α_K (rough)
 */
double internal_conversion_total(double E_MeV, int Z, int L,
                                  MultipoleType type);

/**
 * Total transition probability including IC:
 * λ_total = λ_γ · (1 + α_total)
 */
double gamma_total_lambda(double E_MeV, int A, int Z, int L,
                          MultipoleType type);

/**
 * Gamma-ray emission probability per decay (considering IC):
 * P_γ = 1 / (1 + α_total)
 */
double gamma_emission_probability(double E_MeV, int Z, int L,
                                   MultipoleType type);

/* ─── Selection Rules ─────────────────────────────────────────────── */

/**
 * Multipole selection rules for γ transitions:
 *
 * |J_i - J_f| ≤ L ≤ J_i + J_f   (angular momentum)
 * π_i · π_f = (-1)^L  for EL
 * π_i · π_f = (-1)^{L+1} for ML
 *
 * Determine possible multipoles given initial/final spins and parities.
 *
 * @param Ji   initial spin (×2, so 1 = spin-½)
 * @param Jf   final spin (×2)
 * @param pi_i initial parity (+1 or -1)
 * @param pi_f final parity (+1 or -1)
 * @param L    candidate multipole order
 * @param type candidate multipole type
 * @return     1 if transition allowed, 0 otherwise
 */
int gamma_selection_rule(int Ji_x2, int Jf_x2, int pi_i, int pi_f,
                         int L, MultipoleType type);

/**
 * Dominant multipolarity for a given transition.
 * Returns the lowest allowed L, with E preferred over M of same L.
 *
 * @param Ji_x2  initial spin ×2
 * @param Jf_x2  final spin ×2
 * @param pi_i   initial parity
 * @param pi_f   final parity
 * @param L_out  lowest allowed L (output)
 * @param type_out  E or M (output)
 * @return       0 if transition possible, -1 if impossible (0→0 E0)
 */
int gamma_dominant_multipole(int Ji_x2, int Jf_x2, int pi_i, int pi_f,
                             int *L_out, MultipoleType *type_out);

/* ─── Gamma Attenuation ───────────────────────────────────────────── */

/**
 * Gamma-ray attenuation in matter:
 * I(x) = I₀ · e^{-μx}
 *
 * μ = μ_photoelectric + μ_Compton + μ_pair
 *
 * @param I0              incident intensity
 * @param mu_cm_inv       linear attenuation coefficient [cm⁻¹]
 * @param x_cm            thickness [cm]
 * @return                transmitted intensity
 */
static inline double gamma_attenuation(double I0, double mu_cm_inv,
                                        double x_cm) {
    return I0 * exp(-mu_cm_inv * x_cm);
}

/**
 * Half-value layer (HVL):
 * HVL = ln(2) / μ
 */
static inline double gamma_half_value_layer_cm(double mu_cm_inv) {
    return RAD_LN2 / mu_cm_inv;
}

/**
 * Tenth-value layer (TVL):
 * TVL = ln(10) / μ
 */
static inline double gamma_tenth_value_layer_cm(double mu_cm_inv) {
    return log(10.0) / mu_cm_inv;
}

/**
 * Mass attenuation coefficient:
 * μ/ρ [cm²/g] = μ [cm⁻¹] / ρ [g/cm³]
 */
static inline double mass_attenuation_coefficient(double mu_cm_inv,
                                                   double rho_g_cm3) {
    return mu_cm_inv / rho_g_cm3;
}

/**
 * Approximate linear attenuation coefficient for gamma rays in lead.
 * E in MeV, returns μ in cm⁻¹ for lead (ρ ≈ 11.34 g/cm³).
 *
 * Uses interpolation between tabulated NIST values.
 */
double mu_lead_approx_cm_inv(double E_MeV);

/** Attenuation in water/concrete (approximate). */
double mu_water_approx_cm_inv(double E_MeV);

/* ─── Isomeric Transitions ────────────────────────────────────────── */

/**
 * Isomeric states: long-lived excited nuclear states (T½ > 1 ns).
 *
 * Spin trap: large ΔJ between isomeric state and lower levels
 *            → high multipolarity → slow transition.
 *
 * K-isomer: K quantum number change large → hindered transition.
 *
 * Example: ¹⁸⁰ᵐTa (t½ = 7.1×10¹⁵ yr, the only naturally occurring isomer).
 *          ^{99m}Tc (t½ = 6.01 h, medical workhorse).
 */

/**
 * Isomer half-life estimate based on multipole hindrance.
 * t½(isomer) ≈ t½(Weisskopf) · hindrance
 *
 * Hindrance per degree of K-forbiddenness: ~100 per unit of ν = ΔK - L.
 */
double isomer_half_life_estimate(double E_MeV, int A, int L,
                                  MultipoleType type,
                                  double hindrance_per_k_unit,
                                  int delta_K);

/* ─── Angular Correlations ────────────────────────────────────────── */

/**
 * Gamma-gamma angular correlation for a cascade J₁ →^L₁ J →^L₂ J₂.
 *
 * W(θ) = 1 + A₂P₂(cosθ) + A₄P₄(cosθ) + ...
 *
 * For pure dipole-dipole 0→1→0 cascade:
 * W(θ) = 1 + cos²θ
 *
 * @param cos_theta  cos of angle between two γ rays
 * @param Ji         initial spin ×2
 * @param J_inter    intermediate spin ×2
 * @param Jf         final spin ×2
 * @param L1         first transition multipolarity
 * @param L2         second transition multipolarity
 * @return           W(θ) normalized angular correlation
 */
double gamma_gamma_angular_correlation(double cos_theta,
                                        int Ji_x2, int J_int_x2, int Jf_x2,
                                        int L1, int L2);

#ifdef __cplusplus
}
#endif

#endif /* GAMMA_DECAY_H */
