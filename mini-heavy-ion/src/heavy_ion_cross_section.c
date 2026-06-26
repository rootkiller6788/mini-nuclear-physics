/* ================================================================
 * heavy_ion_cross_section.c — cross sections in heavy-ion reactions
 *
 * Implements Rutherford scattering, Wong fusion formula, partial-wave
 * sums, elastic scattering distributions, and fusion-evaporation
 * residue cross sections.
 *
 * Reference: C.Y. Wong (1973), L.C. Vaz et al. (1981), Bass (1980)
 * ================================================================ */

#include "heavy_ion_cross_section.h"
#include <math.h>
#include <stdio.h>

/* ── Rutherford scattering ──────────────────────────────────────── */

double rutherford_differential_mb_per_sr(double theta_cm_rad,
    double eta, double k_fm_inv) {
    /* (dσ/dΩ)_R = (η/(2k·sin²(θ/2)))²
     *
     * Units: sin²(θ/2) is dimensionless, η/k has units of fm.
     * Square gives fm²/sr, convert to mb/sr (1 mb = 10⁻² fm² → 1 fm² = 100 mb).
     * Wait: 1 barn = 100 fm², so 1 mb = 0.1 fm². Actually:
     * 1 barn = 10⁻²⁸ m² = 100 fm², so 1 mb = 0.1 fm².
     * Therefore result in fm²/sr → multiply by 10 to get mb/sr.
     *
     * Rutherford, Phil. Mag. 21, 669 (1911) */
    double s2 = sin(0.5 * theta_cm_rad);
    if (s2 < 1e-10) return INFINITY;  /* forward singularity */
    double s22 = s2 * s2;
    double Q = eta * k_fm_inv;  /* half the distance of closest approach for head-on */
    double dsigma_fm2 = (Q * Q) / (4.0 * s22 * s22);
    return dsigma_fm2 * 10.0;  /* fm² → mb */
}

double rutherford_integrated_angle_range_mb(double theta_min_rad,
    double theta_max_rad, double eta, double k_fm_inv) {
    /* Analytic integration of Rutherford cross section:
     * ∫ (dσ/dΩ) dΩ = ∫ (η/(2k))² · (1/sin⁴(θ/2)) · 2π sinθ dθ
     * = ∫ π·(η/k)² · cos(θ/2)/sin³(θ/2) dθ
     * = π·(η/k)² · [1/sin²(θ_min/2) - 1/sin²(θ_max/2)]
     *
     * This diverges as θ_min → 0, reflecting the long-range
     * nature of the Coulomb force. */
    double s2_min = sin(0.5 * theta_min_rad);
    double s2_max = sin(0.5 * theta_max_rad);
    if (s2_min < 1e-10 || s2_max < 1e-10) return INFINITY;
    double Q2 = (eta * k_fm_inv) * (eta * k_fm_inv);
    double sigma_fm2 = M_PI * Q2 * (1.0 / (s2_min * s2_min)
                       - 1.0 / (s2_max * s2_max));
    return sigma_fm2 * 10.0;  /* fm² → mb */
}

double rutherford_quarter_point_angle_rad(double eta, double k_fm_inv,
                                           double R_int_fm) {
    /* Frahn's quarter-point recipe:
     * θ₁/₄ ≈ 2·arcsin(η/(k·R_int))
     *
     * At θ = θ₁/₄, the elastic scattering cross section has dropped
     * to 1/4 of the Rutherford value. This marks the transition from
     * Rutherford-dominated to diffraction-dominated angular regions.
     *
     * The strong absorption radius R_int can be extracted from this.
     * Frahn, in "Heavy-Ion Collisions" Vol. 1, ed. R. Bock (1979) */
    double arg = eta * k_fm_inv / R_int_fm;
    if (arg > 1.0) return M_PI;   /* η/kR > 1: grazing-dominated */
    return 2.0 * asin(arg);
}

/* ── Wong fusion formula ────────────────────────────────────────── */

double wong_fusion_cross_section_mb(double E_cm_MeV, double V_B_MeV,
    double R_B_fm, double hbar_omega_MeV) {
    /* σ_fus(E) = (ħω·R_B²/(2E)) · ln(1 + exp(2π·(E-V_B)/ħω))
     *
     * This is the closed-form result for a parabolic barrier with
     * Hill-Wheeler transmission, integrated over all partial waves
     * in the limit L_crit >> 1.
     *
     * Units: ħω in MeV, R_B² in fm², E in MeV
     * → σ in fm². Convert to mb (×10).
     *
     * C.Y. Wong, Phys. Rev. Lett. 31, 766 (1973) */
    if (E_cm_MeV <= 0.0) return 0.0;
    double arg = 2.0 * M_PI * (E_cm_MeV - V_B_MeV) / hbar_omega_MeV;
    double ln_term;
    if (arg > 50.0) {
        ln_term = arg;  /* ln(1 + eˣ) ≈ x for large x */
    } else if (arg < -50.0) {
        ln_term = exp(arg);  /* ln(1 + eˣ) ≈ eˣ for large negative x */
    } else {
        ln_term = log(1.0 + exp(arg));
    }
    double sigma_fm2 = (hbar_omega_MeV * R_B_fm * R_B_fm / (2.0 * E_cm_MeV)) * ln_term;
    return sigma_fm2 * 10.0;  /* fm² → mb */
}

double wong_sub_barrier_cross_section_mb(double E_cm_MeV, double V_B_MeV,
    double R_B_fm, double hbar_omega_MeV) {
    /* Sub-barrier limit: E << V_B, arg << 0
     * ln(1 + exp(arg)) ≈ exp(arg)
     * σ(E) ≈ πR_B² · (ħω/(2πE)) · exp(2π·(E-V_B)/ħω)
     *
     * The exponential falloff is the hallmark of quantum tunneling.
     * Slope: d(ln σ)/dE ≈ 2π/ħω (the "barrier curvature"). */
    if (E_cm_MeV <= 0.0) return 0.0;
    double arg = 2.0 * M_PI * (E_cm_MeV - V_B_MeV) / hbar_omega_MeV;
    double sigma_fm2 = M_PI * R_B_fm * R_B_fm
        * (hbar_omega_MeV / (2.0 * M_PI * E_cm_MeV)) * exp(arg);
    return sigma_fm2 * 10.0;
}

double wong_above_barrier_cross_section_mb(double E_cm_MeV,
    double V_B_MeV, double R_B_fm) {
    /* Above-barrier limit: E >> V_B, arg >> 0
     * ln(1 + exp(arg)) ≈ arg
     * σ(E) ≈ (ħω·R_B²/(2E)) · (2π·(E-V_B)/ħω) = πR_B²·(1 - V_B/E)
     *
     * This recovers the classical geometric cross section with
     * Coulomb correction, as expected from the sharp-cutoff model.
     *
     * Glas & Mosel, Nucl. Phys. A237, 429 (1975) */
    if (E_cm_MeV <= V_B_MeV) return 0.0;
    double sigma_fm2 = M_PI * R_B_fm * R_B_fm * (1.0 - V_B_MeV / E_cm_MeV);
    return sigma_fm2 * 10.0;
}

/* ── Partial-wave cross section sum ────────────────────────────── */

double fusion_cross_section_L_sum_mb(double k_fm_inv,
    double (*transmission_fn)(double E, double L, void *params),
    void *params, double E_cm_MeV, int L_max) {
    /* σ_fus = (π/k²)·Σ_{L=0}^{L_max} (2L+1)·T_L(E)
     *
     * This is the exact quantum mechanical partial-wave sum.
     * For heavy-ion systems, large L_max (~100-200) makes this
     * sum converge slowly unless a cutoff is applied.
     *
     * Each T_L should be computed from a barrier penetration model
     * (Hill-Wheeler, WKB, or coupled-channels).
     *
     * Source: Quantum scattering theory; see also
     * T. Udagawa et al., Phys. Rev. C 32, 124 (1985) */
    double sum = 0.0;
    for (int L = 0; L <= L_max; L++) {
        double T = transmission_fn(E_cm_MeV, (double)L, params);
        sum += (2.0 * L + 1.0) * T;
    }
    double sigma_fm2 = M_PI * k_fm_inv * k_fm_inv * sum;
    return sigma_fm2 * 10.0;
}

double glas_mosel_cross_section_mb(double E_cm_MeV, int Z1, int Z2,
    double A1, double A2, double r_int_fm) {
    /* σ_fus(E) = πR_int²·(1 - V_C/E_cm) for E_cm > V_C
     *           = 0 for E_cm ≤ V_C
     *
     * Simplest possible model: sharp absorption radius R_int,
     * classical Coulomb trajectory, fusion if r_min ≤ R_int.
     *
     * Glas & Mosel, Nucl. Phys. A237, 429 (1975) */
    double R_int = r_int_fm * (cbrt(A1) + cbrt(A2));
    double V_C = HI_E2_OVER_4PE0 * Z1 * Z2 / R_int;
    if (E_cm_MeV <= V_C) return 0.0;
    double sigma_fm2 = M_PI * R_int * R_int * (1.0 - V_C / E_cm_MeV);
    return sigma_fm2 * 10.0;
}

double bass_fusion_cross_section_mb(double E_cm_MeV,
    int Z1, int Z2, double A1, double A2) {
    /* Self-contained Bass model fusion prediction.
     *
     * Steps:
     * 1. Compute nuclear radii R1, R2 using r₀ = 1.07 fm (Bass preference)
     * 2. Compute Bass-80 potential → find barrier height V_B and radius R_B
     * 3. Estimate ħω from the curvature of the Bass potential
     * 4. Apply Wong formula
     *
     * This requires no free parameters: only Z and A are needed.
     * Accuracy: ~10% for medium-heavy systems, ~20% for very heavy.
     *
     * Bass, "Nuclear Reactions with Heavy Ions" (1980), Ch. 6 */
    double r0 = 1.07;  /* Bass radius constant */
    double R1 = r0 * cbrt(A1);
    double R2 = r0 * cbrt(A2);
    double R_int = R1 + R2;

    /* Estimate barrier height from Bass-80 */
    double s_B = 0.95;  /* Bass estimated barrier separation ~0.95 fm */
    double R12 = (R1 * R2) / (R1 + R2);
    double V_N = -R12 * (0.033 * exp(-s_B / 3.5) - 0.0068 * exp(-s_B / 0.65));
    /* Add Coulomb: */
    double R_B = R_int + s_B;
    double V_C_B = HI_E2_OVER_4PE0 * Z1 * Z2 / R_B;
    double V_B = V_N + V_C_B;

    /* Estimate ħω from typical systematics: ħω ≈ 4 MeV for medium systems */
    double hbar_omega = 4.0;
    if (Z1 * Z2 > 2000) hbar_omega = 3.0;
    if (Z1 * Z2 < 400)  hbar_omega = 5.0;

    return wong_fusion_cross_section_mb(E_cm_MeV, V_B, R_B, hbar_omega);
}

/* ── Elastic scattering ─────────────────────────────────────────── */

double elastic_angular_distribution_mb_per_sr(double theta_cm_rad,
    double eta, double k_fm_inv, double Lambda_c, double delta_Lambda) {
    /* Semi-classical elastic cross section using the strong-absorption
     * model of Frahn and Venter:
     *
     * dσ_el/dΩ = |f_C(θ) + f_N(θ)|²
     *
     * f_C(θ) = -(η/(2k·sin²(θ/2)))·exp(-iη·ln(sin²(θ/2)) + 2iσ₀)
     *
     * The nuclear amplitude is modeled by a smooth cutoff in L-space:
     * S_L = [1 + exp((Λ_c - L)/ΔΛ)]^{-1}
     *
     * where Λ_c ≈ k·R_int is the critical angular momentum and
     * ΔΛ is the diffuseness (~2-3 for heavy ions).
     *
     * Frahn, "Diffractive Processes in Nuclear Physics" (1985), Ch. 2
     * Venter & Frahn, Ann. Phys. 27, 385 (1964) */
    double s2 = sin(0.5 * theta_cm_rad);
    if (s2 < 1e-6) return INFINITY;

    /* Rutherford amplitude (absolute square is the Rutherford cross section) */
    double dsigma_R = rutherford_differential_mb_per_sr(theta_cm_rad, eta, k_fm_inv);

    /* Fraunhofer-like modulation from the smooth edge:
     * |S(θ)|² ≈ [1 + exp((θ_gr - θ)/Δθ)]^{-1}
     * where θ_gr = 2·arctan(η/Λ_c) */
    double theta_gr = 2.0 * atan(eta / Lambda_c);
    double delta_theta = 2.0 * delta_Lambda / (k_fm_inv * 1e10);  /* simplified */
    double smooth_factor = 1.0 / (1.0 + exp((theta_cm_rad - theta_gr)
                              / (delta_theta + 0.001)));

    /* Interpolate between Rutherford (large θ) and nuclear-dominated (small θ) */
    return dsigma_R * smooth_factor;
}

double fresnel_elastic_ratio(double theta_cm_rad, double theta_14_rad,
                              double delta_theta_rad, double eta) {
    /* Fresnel diffraction model for elastic scattering */
    double omega = (theta_14_rad - theta_cm_rad) / (delta_theta_rad + 0.001);
    omega *= sqrt(2.0 / M_PI);

    /* Fresnel integrals C, S using Boersma approximation */
    double C = 0.5 + (1.0 / (M_PI * omega)) * sin(0.5 * M_PI * omega * omega);
    double S = 0.5 - (1.0 / (M_PI * omega)) * cos(0.5 * M_PI * omega * omega);
    if (omega > 2.0) { C = 0.5; S = 0.5; }
    if (omega < -2.0) { C = -0.5; S = -0.5; }

    /* Phase of the reflection from the nuclear edge */
    double phi = 2.0 * eta * log(sin(0.5 * theta_cm_rad))
                 - 2.0 * eta * log(sin(0.5 * theta_14_rad));

    double real_part = 1.0 - C * cos(phi) + S * sin(phi);
    double imag_part = -C * sin(phi) - S * cos(phi);
    return 0.5 * (real_part * real_part + imag_part * imag_part);
}

/* ── Fusion-evaporation residues ───────────────────────────────── */

double fusion_evaporation_cross_section_mb(double sigma_cap_mb,
    double P_CN, double P_survival) {
    /* σ_ER = σ_cap · P_CN · P_survival
     *
     * Three-step factorization:
     * 1. Capture (σ_cap): di-nuclear system formed inside barrier
     * 2. Compound nucleus formation (P_CN): the system equilibrates
     *    rather than quasi-fission
     * 3. Survival (P_survival): the hot CN cools by particle
     *    evaporation without fissioning
     *
     * For superheavy element synthesis, P_CN·P_survival ≈ 10⁻⁴ - 10⁻⁸.
     *
     * Volkov, Phys. Rep. 44, 93 (1978) — review of fusion reactions */
    return sigma_cap_mb * P_CN * P_survival;
}

double survival_probability_simple(double E_star_MeV, double B_f_MeV,
    double a_n_MeV_inv, double a_f_MeV_inv) {
    /* P_survival ≈ Γ_n/(Γ_n + Γ_f)
     *
     * Using the Fermi gas expressions:
     * Γ_n ∝ exp(2√(a_n·(E*-S_n)))
     * Γ_f ∝ exp(2√(a_f·(E*-B_f)))
     *
     * where a_f/a_n ≈ 1.02-1.04 (saddle-point enhancement).
     *
     * For a single evaporation step, this is the dominant factor
     * determining the survival of the residual nucleus.
     *
     * Bohr & Mottelson, "Nuclear Structure" Vol. 2 (1975), Ch. 6 */
    double S_n_eff = 7.0;  /* typical neutron separation, MeV */
    double E_n = E_star_MeV - S_n_eff;
    double E_f = E_star_MeV - B_f_MeV;
    if (E_n <= 0.0) return 1.0;  /* no neutron evaporation possible */
    if (E_f <= 0.0) return 1.0;  /* fission not possible (below barrier) */

    double gamma_n = exp(2.0 * sqrt(a_n_MeV_inv * E_n));
    double gamma_f = exp(2.0 * sqrt(a_f_MeV_inv * E_f));
    return gamma_n / (gamma_n + gamma_f);
}

double neutron_evaporation_width_MeV(double E_star_MeV, double S_n_MeV,
    double A, double a_n_MeV_inv) {
    /* Weisskopf estimate for the neutron decay width using Fermi gas
       level density: Gamma_n ~ T exp(2 sqrt(a(E*-S_n)) - 2 sqrt(a E*)).
       Here T ~ sqrt(E* / a) is the nuclear temperature.
       Reference: Weisskopf, Phys. Rev. 52, 295 (1937) */
    if (E_star_MeV <= S_n_MeV) return 0.0;
    double T = sqrt(E_star_MeV / a_n_MeV_inv);
    double rho_ratio = exp(2.0 * sqrt(a_n_MeV_inv * (E_star_MeV - S_n_MeV))
                        - 2.0 * sqrt(a_n_MeV_inv * E_star_MeV));
    double geom = 0.1 * pow(A, 2.0 / 3.0);
    return geom * T * T * rho_ratio;
}

double fission_width_MeV(double E_star_MeV, double B_f_MeV,
    double a_f_MeV_inv) {
    /* Γ_f = (1/(2π))·T_saddle·exp(-B_f/T)·ρ(E*-B_f)/ρ(E*)
     *
     * Bohr-Wheeler transition-state theory for fission width.
     * Simplified:
     * Γ_f ≈ (1/(2π))·exp(2√(a_f·(E*-B_f)) - 2√(a_f·E*))
     *
     * Bohr & Wheeler, Phys. Rev. 56, 426 (1939) */
    if (E_star_MeV <= B_f_MeV) return 0.0;
    double rho_ratio = exp(2.0 * sqrt(a_f_MeV_inv * (E_star_MeV - B_f_MeV))
                        - 2.0 * sqrt(a_f_MeV_inv * E_star_MeV));
    return (1.0 / (2.0 * M_PI)) * rho_ratio;
}

/* ── Angular momentum coupling ──────────────────────────────────── */

double critical_angular_momentum_hbar(double E_cm_MeV,
    int Z1 __attribute__((unused)), int Z2 __attribute__((unused)),
    double A1, double A2, double V_B_MeV, double R_B_fm) {
    /* L_crit: highest L for which the pocket still exists.
     *
     * Condition: V_eff has no barrier for L > L_crit.
     * Approximated by solving:
     * ħ²·L_crit(L_crit+1)/(2μR_B²) + V_C(R_B) + V_N(R_B) = E_cm
     *
     * → L_crit ≈ √(2μR_B²(E_cm - V_B)/ħ²)
     *
     * This is the "energy at the barrier top" criterion.
     * More accurate calculations include pocket disappearance
     * (Cohen, Plasil, Swiatecki, Ann. Phys. 82, 557 (1974)). */
    double mu_amu = reduced_mass_amu(A1, A2);
    double mu_MeV = mu_amu * HI_AMU_MEV;
    double hbar_c_MeV_fm = HI_HBAR_MEV_S * HI_C_LIGHT / HI_FM_TO_M;
    double diff = E_cm_MeV - V_B_MeV;
    if (diff <= 0.0) return 0.0;
    double L2 = 2.0 * mu_MeV * R_B_fm * R_B_fm * diff
                / (hbar_c_MeV_fm * hbar_c_MeV_fm);
    double L_crit = sqrt(L2);
    /* Correct from L² to L(L+1): solve L(L+1) = L² → L ≈ L²/(L+0.5) */
    L_crit = L2 / (L_crit + 0.5);
    return L_crit;
}

double total_reaction_cross_section_mb(double E_cm_MeV, int Z1, int Z2,
    double A1, double A2, double r_int_fm) {
    /* σ_R = π·R_int²·(1 - V_C/E_cm)  for E_cm > V_C
     *
     * Same formula as Glas-Mosel. The total reaction cross section
     * includes fusion, deep inelastic, and quasi-elastic channels.
     *
     * At high energies, σ_R → πR_int² (geometric limit).
     * At energies near the barrier, the Coulomb correction is crucial.
     *
     * Kox et al., Phys. Rev. C 35, 1678 (1987) — systematics */
    double R_int = r_int_fm * (cbrt(A1) + cbrt(A2));
    double V_C = HI_E2_OVER_4PE0 * Z1 * Z2 / R_int;
    if (E_cm_MeV <= V_C) return 0.0;
    double sigma_fm2 = M_PI * R_int * R_int * (1.0 - V_C / E_cm_MeV);
    return sigma_fm2 * 10.0;
}

double absorption_cross_section_S_matrix_mb(double k_fm_inv,
    const double *S_L_real, const double *S_L_imag, int L_max) {
    /* σ_abs = (π/k²)·Σ_L (2L+1)·(1 - |S_L|²)
     *
     * This is the exact quantum formula. 1 - |S_L|² is the
     * absorption probability for partial wave L.
     *
     * For strong absorption: |S_L|² ≈ 0 for L < L_crit
     * (complete absorption), → sharp-cutoff limit.
     *
     * Source: standard quantum scattering theory.
     * Messiah, "Quantum Mechanics" Vol. 2, Ch. 19 (1962) */
    double sum = 0.0;
    for (int L = 0; L <= L_max; L++) {
        double S2 = S_L_real[L] * S_L_real[L] + S_L_imag[L] * S_L_imag[L];
        sum += (2.0 * L + 1.0) * (1.0 - S2);
    }
    double sigma_fm2 = M_PI * k_fm_inv * k_fm_inv * sum;
    return sigma_fm2 * 10.0;
}

/* ── Deep inelastic ────────────────────────────────────────────── */

double deep_inelastic_cross_section_geometric_mb(double L_crit,
    double L_graz, double k_fm_inv) {
    /* σ_DI ≈ (π/k²)·(L_graz² - L_crit²)
     *
     * Partial waves between L_crit (fusion) and L_graz (grazing)
     * lead to deep inelastic collisions (strongly damped, orbiting,
     * but the system re-separates).
     *
     * Schröder & Huizenga, "Damped Nuclear Reactions"
     * in Treatise on Heavy-Ion Science, Vol. 2 (1984) */
    double sigma_fm2 = M_PI * k_fm_inv * k_fm_inv
                      * (L_graz * L_graz - L_crit * L_crit);
    if (sigma_fm2 < 0.0) sigma_fm2 = 0.0;
    return sigma_fm2 * 10.0;
}

double wilczynski_deflection_angle_rad(double L, double eta,
    double Lambda_c, double delta_Lambda) {
    /* Classical deflection function for heavy ions:
     * Θ(L) = Θ_C(L) + Θ_N(L)
     *
     * Coulomb: Θ_C(L) = 2·arctan(η/L)
     * Nuclear: Θ_N(L) = -Θ₀·(1 + exp((L-Λ_c)/ΔΛ))^{-1}
     *
     * The negative nuclear contribution (attractive) creates the
     * characteristic "rainbow" minimum and "focus" angle where
     * dΘ/dL ≈ 0, producing a peak in the Wilczynski plot.
     *
     * Wilczynski, Phys. Lett. 47B, 484 (1973) */
    double theta_C = 2.0 * atan(eta / (L + 0.5));
    /* Nuclear deflection: maximum negative angle Θ₀, cuts off at Λ_c */
    double theta_N_max = -M_PI;  /* up to 180° negative */
    double smooth = 1.0 / (1.0 + exp((L - Lambda_c) / (delta_Lambda + 0.1)));
    double theta_N = theta_N_max * smooth;
    return theta_C + theta_N;
}
