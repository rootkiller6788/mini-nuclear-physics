#ifndef HEAVY_ION_CROSS_SECTION_H
#define HEAVY_ION_CROSS_SECTION_H

/* ================================================================
 * heavy_ion_cross_section.h — cross sections in heavy-ion reactions
 *
 * Covers L4 Fundamental Laws (Rutherford, Wong formulas),
 * L5 Computational Methods (partial wave sums, integration),
 * L6 Canonical Systems (fusion systematics).
 *
 * Reference: C.Y. Wong, Phys. Rev. Lett. 31, 766 (1973)
 *            L.C. Vaz et al., Phys. Rep. 69, 373 (1981)
 *            R. Bass, "Nuclear Reactions with Heavy Ions" (1980)
 * ================================================================ */

#include "heavy_ion_core.h"

/* ------------------------------------------------------------------
 * L4: Rutherford scattering cross section
 * ------------------------------------------------------------------ */

/**
 * rutherford_differential — dσ/dΩ in the CM frame [mb/sr]
 *
 * (dσ/dΩ)_R = (η/(2·k·sin²(θ/2)))²
 *
 * Transformed to mb/sr from fm².
 * This is the exact classical result for pure Coulomb scattering,
 * valid for any spinless point charges.
 *
 * Source: E. Rutherford, Phil. Mag. 21, 669 (1911)
 * Complexity: O(1)
 */
double rutherford_differential_mb_per_sr(double theta_cm_rad,
    double eta, double k_fm_inv);

/**
 * rutherford_integrated — σ_R(θ_min, θ_max) [mb]
 *
 * ∫_{θ_min}^{θ_max} (dσ/dΩ)_R · 2π sinθ dθ
 *
 * Analytic integration using the Rutherford formula.
 *
 * Complexity: O(1)
 */
double rutherford_integrated_angle_range_mb(double theta_min_rad,
    double theta_max_rad, double eta, double k_fm_inv);

/**
 * rutherford_quarter_point_angle — θ₁/₄ where σ/σ_R = 1/4
 *
 * The quarter-point angle is commonly used to extract the total
 * reaction cross section from elastic scattering data. It marks
 * the transition from Fresnel diffraction to Rutherford scattering.
 *
 * Source: W.E. Frahn, "Diffractive Processes in Nuclear Physics" (1985)
 * Complexity: O(1)
 */
double rutherford_quarter_point_angle_rad(double eta, double k_fm_inv,
                                           double R_int_fm);

/* ------------------------------------------------------------------
 * L4: Wong formula for fusion cross section
 * ------------------------------------------------------------------ */

/**
 * wong_fusion — Wong's analytic expression for fusion σ
 *
 * σ_fus(E) = (ħω·R_B²/(2E)) · ln(1 + exp(2π(E - V_B)/ħω))
 *
 * Derived for a parabolic barrier with the Hill-Wheeler transmission.
 * This is the most widely-used analytic fusion formula.
 *
 * Source: C.Y. Wong, Phys. Rev. Lett. 31, 766 (1973)
 * Complexity: O(1)
 */
double wong_fusion_cross_section_mb(double E_cm_MeV, double V_B_MeV,
    double R_B_fm, double hbar_omega_MeV);

/**
 * wong_fusion_sub_barrier_limit — low-energy asymptotic form
 *
 * For E << V_B: σ(E) ≈ πR_B² · (ħω/(2π(V_B-E))) · exp(2π(E-V_B)/ħω)
 *
 * This captures the exponential falloff of fusion below the barrier.
 *
 * Complexity: O(1)
 */
double wong_sub_barrier_cross_section_mb(double E_cm_MeV, double V_B_MeV,
    double R_B_fm, double hbar_omega_MeV);

/**
 * wong_fusion_above_barrier_limit — high-energy limit
 *
 * For E >> V_B: σ(E) ≈ πR_B² · (1 - V_B/E)
 *
 * Recovering the classical geometric cross section with Coulomb
 * correction. This is the sharp-cutoff limit.
 *
 * Source: Classical fusion model
 * Complexity: O(1)
 */
double wong_above_barrier_cross_section_mb(double E_cm_MeV, double V_B_MeV,
    double R_B_fm);

/* ------------------------------------------------------------------
 * L4/L5: Partial-wave cross section sum
 * ------------------------------------------------------------------ */

/**
 * fusion_cross_section_partial_waves — sum over all L
 *
 * σ_fus(E) = π/(k²) · Σ_L (2L+1)·T_L(E)
 *
 * where T_L(E) is the transmission coefficient for partial wave L.
 * Sum up to L_max where T_L → 0.
 *
 * Source: Quantum scattering theory
 * Complexity: O(L_max)
 */
double fusion_cross_section_L_sum_mb(double k_fm_inv,
    double (*transmission_fn)(double E, double L, void *params),
    void *params, double E_cm_MeV, int L_max);

/**
 * glas_mosel_fusion — sharp cutoff fusion model
 *
 * σ_fus(E) = π·R_int²·(1 - V_C/E_cm) for E_cm > V_C
 *
 * Simple geometric model with Coulomb correction. Gives good estimates
 * for systems where the nuclear attraction is weak.
 *
 * Source: D. Glas & U. Mosel, Nucl. Phys. A237, 429 (1975)
 * Complexity: O(1)
 */
double glas_mosel_cross_section_mb(double E_cm_MeV, int Z1, int Z2,
    double A1, double A2, double r_int_fm);

/**
 * bass_fusion_cross_section — Bass model fusion excitation function
 *
 * Combines the Bass 1980 potential with the Wong formula for a
 * self-contained prediction of the fusion cross section from only
 * Z1, Z2, A1, A2.
 *
 * Source: R. Bass, "Nuclear Reactions with Heavy Ions" (1980)
 * Complexity: O(1)
 */
double bass_fusion_cross_section_mb(double E_cm_MeV,
    int Z1, int Z2, double A1, double A2);

/* ------------------------------------------------------------------
 * L4: Elastic scattering cross section
 * ------------------------------------------------------------------ */

/**
 * elastic_scattering_angular_distribution — semi-classical elastic σ(θ)
 *
 * dσ_el/dΩ = |f_C(θ) + f_N(θ)|²
 *
 * where f_C is the Coulomb amplitude and f_N is the nuclear
 * scattering amplitude in the semi-classical approximation.
 *
 * Source: W.E. Frahn, "Heavy-Ion Scattering" in "Treatise on
 *         Heavy-Ion Science" Vol. 1 (1984)
 * Complexity: O(1) per angle
 */
double elastic_angular_distribution_mb_per_sr(double theta_cm_rad,
    double eta, double k_fm_inv, double Lambda_c, double delta_Lambda);

/**
 * fresnel_cross_section — Fresnel diffraction model
 *
 * Approximation to elastic scattering for strong absorption:
 * σ_el/σ_R ≈ (1/2)|1 - (C(ω) + iS(ω))exp(iφ)|²
 *
 * where C, S are Fresnel integrals and ω is related to angle.
 *
 * Source: W.E. Frahn, Ann. Phys. 72, 524 (1972)
 * Complexity: O(1)
 */
double fresnel_elastic_ratio(double theta_cm_rad, double theta_14_rad,
                              double delta_theta_rad, double eta);

/* ------------------------------------------------------------------
 * L4/L6: Fusion-evaporation residues
 * ------------------------------------------------------------------ */

/**
 * fusion_evaporation_cross_section — residue formation
 *
 * σ_ER = σ_capture · P_CN · P_survival
 *
 * where P_CN is the compound nucleus formation probability and
 * P_survival is the probability to survive fission.
 *
 * Source: V.V. Volkov, Phys. Rep. 44, 93 (1978)
 * Complexity: O(1)
 */
double fusion_evaporation_cross_section_mb(double sigma_cap_mb,
    double P_CN, double P_survival);

/**
 * survival_probability — statistical model estimate
 *
 * P_survival ≈ Π_{i} (Γ_n / (Γ_n + Γ_f))_i
 *
 * evaluated at each evaporation step. Simplified single-step:
 * P_surv ≈ Γ_n/(Γ_n + Γ_f)
 *
 * Source: A. Bohr & B.R. Mottelson, "Nuclear Structure" Vol. 2 (1975)
 * Complexity: O(1)
 */
double survival_probability_simple(double E_star_MeV, double B_f_MeV,
    double a_n_MeV_inv, double a_f_MeV_inv);

/**
 * neutron_width — Γ_n from detailed balance
 *
 * Γ_n ≈ (2m_n·R²/πħ²) · T² · exp(2√(a_n·E*))
 *
 * Calculates the neutron decay width in MeV.
 *
 * Source: V. Weisskopf, Phys. Rev. 52, 295 (1937)
 * Complexity: O(1)
 */
double neutron_evaporation_width_MeV(double E_star_MeV, double S_n_MeV,
    double A, double a_n_MeV_inv);

/**
 * fission_width — Γ_f from Bohr-Wheeler transition state
 *
 * Γ_f ≈ (1/(2π)) · T_saddle · exp(2√(a_f·E*_saddle) - 2√(a_n·E*_gs))
 *
 * Source: N. Bohr & J.A. Wheeler, Phys. Rev. 56, 426 (1939)
 * Complexity: O(1)
 */
double fission_width_MeV(double E_star_MeV, double B_f_MeV,
    double a_f_MeV_inv);

/* ------------------------------------------------------------------
 * L5: Angular momentum coupling and transfer
 * ------------------------------------------------------------------ */

/**
 * critical_angular_momentum — L_crit for fusion
 *
 * The highest partial wave for which the pocket in the effective
 * potential still exists. Above L_crit, the pocket vanishes and
 * the ions re-separate.
 *
 * Determined by solving: V_eff'(r) = 0 and V_eff''(r) = 0 simultaneously.
 *
 * Source: S. Cohen et al., Ann. Phys. 82, 557 (1974)
 * Complexity: O(log N) for root finding
 */
double critical_angular_momentum_hbar(double E_cm_MeV,
    int Z1, int Z2,
    double A1, double A2, double V_B_MeV, double R_B_fm);

/**
 * total_reaction_cross_section — optical model estimate
 *
 * σ_R = π/(k²) · Σ_L (2L+1)·(1 - |S_L|²)
 *
 * Approximated by the sharp cutoff: σ_R ≈ π·R_int²·(1 - V_C/E_cm)
 *
 * Complexity: O(1)
 */
double total_reaction_cross_section_mb(double E_cm_MeV, int Z1, int Z2,
    double A1, double A2, double r_int_fm);

/**
 * absorption_cross_section_from_S_matrix — extract from S-matrix elements
 *
 * σ_abs = (π/k²) Σ_L (2L+1)(1 - |S_L|²)
 *
 * For a given array of S-matrix elements S_L for L = 0..L_max.
 *
 * Complexity: O(L_max)
 */
double absorption_cross_section_S_matrix_mb(double k_fm_inv,
    const double *S_L_real, const double *S_L_imag, int L_max);

/* ------------------------------------------------------------------
 * L6: Deep inelastic cross sections
 * ------------------------------------------------------------------ */

/**
 * deep_inelastic_cross_section — semi-classical estimate
 *
 * σ_DI = π/(k²)·Σ_L (2L+1)·P_DI(L)
 *
 * where P_DI(L) ≈ 1 for L_crit < L < L_graz.
 *
 * Source: W.U. Schröder & J.R. Huizenga, "Damped Nuclear
 *         Reactions" in Treatise on Heavy-Ion Science, Vol. 2 (1984)
 * Complexity: O(1)
 */
double deep_inelastic_cross_section_geometric_mb(double L_crit,
    double L_graz, double k_fm_inv);

/**
 * wilczynski_plot_angle — semi-classical deflection function
 *
 * θ(L) = Θ_C(L) + Θ_N(L)
 *
 * where Θ_C = 2·arctan(η/L) is the Coulomb deflection and
 * Θ_N is the nuclear contribution. Together they produce the
 * characteristic focus-angle pattern in Wilczynski plots.
 *
 * Source: J. Wilczynski, Phys. Lett. 47B, 484 (1973)
 * Complexity: O(1)
 */
double wilczynski_deflection_angle_rad(double L, double eta,
    double Lambda_c, double delta_Lambda);

#endif /* HEAVY_ION_CROSS_SECTION_H */
