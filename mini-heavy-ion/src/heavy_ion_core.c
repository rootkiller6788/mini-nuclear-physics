/* ================================================================
 * heavy_ion_core.c — Core definitions and kinematics for heavy ions
 *
 * Every function implements an independent physics knowledge point.
 * Mathematical sources and O() complexity documented in each function.
 * ================================================================ */

#include "heavy_ion_core.h"
#include <stdio.h>
#include <math.h>

/* ── Nuclear geometry ──────────────────────────────────────────── */

double nuclear_radius(double A, double r0_fm) {
    /* R = r₀·A^{1/3}
     * r₀: 1.2 fm (charge radius), 1.25 fm (matter), 1.36-1.44 fm (absorption)
     * Hofstadter (1956) — Nobel Prize 1961 for electron scattering */
    return r0_fm * cbrt(A);
}

double touching_distance(double A1, double A2, double r0_fm) {
    /* R_touch = r₀·(A₁^{1/3} + A₂^{1/3})
     * When nuclear surfaces just touch, the density overlap begins.
     * For Bass model, r₀ ≈ 1.36 fm; for strong absorption, r₀ ≈ 1.44 fm.
     * Bass, Nucl. Phys. A231, 45 (1974) */
    return r0_fm * (cbrt(A1) + cbrt(A2));
}

/* ── Kinematics ────────────────────────────────────────────────── */

double reduced_mass_amu(double A1, double A2) {
    /* μ = m₁·m₂/(m₁+m₂) ≈ A₁·A₂/(A₁+A₂) in atomic mass units
     * Relativistic corrections are < 0.1% for E < 20 MeV/u. */
    return (A1 * A2) / (A1 + A2);
}

double coulomb_barrier_MeV(int Z1, int Z2, double A1, double A2,
                           double r_C) {
    /* V_C = Z₁·Z₂·e²/(4πε₀·R_C)
     * Point-sphere Coulomb barrier. The nuclear attraction typically
     * reduces the "empirical" barrier by 2-8 MeV relative to V_C.
     * e²/(4πε₀) ≈ 1.43996448 MeV·fm.
     * Birkelund et al., Phys. Rep. 56, 107 (1979) — systematics review */
    double R_C = r_C * (cbrt(A1) + cbrt(A2));
    if (R_C <= 0.0) return INFINITY;
    return HI_E2_OVER_4PE0 * Z1 * Z2 / R_C;
}

double sommerfeld_parameter(int Z1, int Z2, double E_cm_MeV,
                             double mu_amu) {
    /* η = Z1·Z2·e²/(4πε₀·ħ·v)
     *
     * In nuclear units:
     * e²/(4πε₀) = 1.44 MeV·fm
     * ħc = 197.327 MeV·fm
     *
     * Therefore: η = Z1·Z2·(e²/(4πε₀))/(ħc·β)
     *             = Z1·Z2·1.44/(197.327·β)
     *             ≈ Z1·Z2/(137·β)
     *
     * where β = v/c = √(2E_cm/(μ·c²))
     *
     * Sommerfeld, Ann. Phys. 403, 257 (1931) */
    if (E_cm_MeV <= 0.0) return INFINITY;
    double mu_MeV = mu_amu * HI_AMU_MEV;
    double beta = sqrt(2.0 * E_cm_MeV / mu_MeV);
    if (beta <= 0.0) return INFINITY;
    return (HI_E2_OVER_4PE0 * Z1 * Z2)
           / (197.3269804 * beta);  /* ħc = 197.327 MeV·fm */
}

double wave_number_cm(double E_cm_MeV, double mu_amu) {
    /* k = √(2μE_cm)/ħ in fm⁻¹
     * Reciprocal of reduced de Broglie wavelength.
     * For ¹⁶O + ²⁰⁸Pb at 80 MeV: k ≈ 56 fm⁻¹, λ̄ ≈ 0.018 fm */
    if (E_cm_MeV <= 0.0) return 0.0;
    double mu_MeV = mu_amu * HI_AMU_MEV;
    double p = sqrt(2.0 * mu_MeV * E_cm_MeV);  /* MeV/c */
    double hbar_c_MeV_fm = HI_HBAR_MEV_S * HI_C_LIGHT / HI_FM_TO_M;
    return p / hbar_c_MeV_fm;
}

double grazing_angular_momentum(double E_cm_MeV, double mu_amu,
                                 int Z1, int Z2, double A1, double A2,
                                 double r_int_fm) {
    /* L_gr = k·R_int·√(1 - V_C/E_cm) for E_cm > V_C
     *        0                                   for E_cm ≤ V_C
     *
     * At the grazing angular momentum, the classical trajectory just
     * grazes the surface of the strong-absorption radius R_int.
     *
     * Bass, "Nuclear Reactions with Heavy Ions" (1980), Ch. 3 */
    double R_int = r_int_fm * (cbrt(A1) + cbrt(A2));
    double V_C = HI_E2_OVER_4PE0 * Z1 * Z2 / R_int;
    if (E_cm_MeV <= V_C) return 0.0;
    double k = wave_number_cm(E_cm_MeV, mu_amu);
    return k * R_int * sqrt(1.0 - V_C / E_cm_MeV);
}

double de_broglie_wavelength_cm_fm(double E_cm_MeV, double mu_amu) {
    /* λ̄ = 1/k = ħ/√(2μE_cm)
     * Reduced wavelength. Ratio λ̄/R determines classical/quantum character. */
    if (E_cm_MeV <= 0.0) return INFINITY;
    double k = wave_number_cm(E_cm_MeV, mu_amu);
    return (k > 0.0) ? 1.0 / k : INFINITY;
}

double velocity_cm_m_per_s(double E_cm_MeV, double mu_amu) {
    /* v = √(2E_cm/μ) = c·√(2E_cm/(μ·u·c²))
     * At 5 MeV/u: v ≈ 0.1c = 3×10⁷ m/s. Typical Coulomb barrier energies
     * give v ≈ 0.05-0.1c for medium-heavy projectiles. */
    if (E_cm_MeV <= 0.0) return 0.0;
    double mu_MeV = mu_amu * HI_AMU_MEV;
    return HI_C_LIGHT * sqrt(2.0 * E_cm_MeV / mu_MeV);
}

double distance_closest_approach_fm(double b_fm, double eta,
                                     double k_fm_inv) {
    /* Pure Coulomb: r_min = (η/k)·(1 + 1/sin(θ/2)) where θ = 2·arccot(k·b/η)
     * Equivalent closed form: r_min = (η/k) + √((η/k)² + b²)
     *
     * This is the apsidal distance for pure repulsive Coulomb scattering.
     * For head-on (b=0): r_min = 2η/k.
     *
     * Goldstein, "Classical Mechanics" §3.6 — Kepler problem */
    double eta_over_k = eta * k_fm_inv;
    return eta_over_k + sqrt(eta_over_k * eta_over_k + b_fm * b_fm);
}

double rutherford_angle_rad(double b_fm, double eta, double k_fm_inv) {
    /* Rutherford scattering relation:
     * tan(θ/2) = η/(k·b)  →  θ = 2·arctan(η/(k·b))
     *
     * This is the classical deflection angle for pure Coulomb repulsion.
     * The singularity at b=0 gives θ=π (backscattering).
     *
     * Rutherford, Phil. Mag. 21, 669 (1911) — discovery of the nucleus */
    if (b_fm <= 0.0) return M_PI;  /* head-on collision */
    return 2.0 * atan(eta * k_fm_inv / b_fm);
}

double excitation_energy_MeV(double E_cm_MeV, double Q_gg_MeV) {
    /* E* = E_cm + Q_gg
     * The compound nucleus is formed with all the CM kinetic energy
     * plus the ground-state Q-value of the fusion reaction.
     * Example: ⁴⁸Ca + ²⁴⁴Pu → ²⁹²114*, Q_gg ≈ -180 MeV
     * E_cm around Coulomb barrier (~210 MeV) → E* ≈ 30 MeV (cold fusion) */
    return E_cm_MeV + Q_gg_MeV;
}

double cm_energy_from_lab_MeV(double E_lab_MeV, double A_proj,
                               double A_targ) {
    /* Non-relativistic: E_cm = (m_targ/(m_proj+m_targ))·E_lab = μ/m_proj · E_lab
     * Relativistic (used here for E_lab > 50 MeV/u):
     * E_cm = √(m_proj² + m_targ² + 2·m_targ·E_lab) - (m_proj + m_targ)
     *
     * For E_lab < 50 MeV/u, non-relativistic is accurate to < 1%.
     * Using A ≈ mass in u (good to ~0.5% for stable nuclei). */
    double m_p = A_proj;
    double m_t = A_targ;
    if (E_lab_MeV < 50.0 * A_proj) {
        /* Non-relativistic: E_cm = μ/A_proj · E_lab = A_targ/(A_proj+A_targ) · E_lab */
        return (m_t / (m_p + m_t)) * E_lab_MeV;
    }
    /* Relativistic conversion */
    double term = m_p * m_p + m_t * m_t + 2.0 * m_t * E_lab_MeV / HI_AMU_MEV;
    if (term < 0.0) return 0.0;
    return HI_AMU_MEV * (sqrt(term) - (m_p + m_t));
}

/* ── Classification ────────────────────────────────────────────── */

HI_FusionRegime fusion_regime_classify(double E_cm_MeV, double V_B_MeV) {
    double diff = E_cm_MeV - V_B_MeV;
    if (diff < -2.0) return HI_FUSION_SUB_BARRIER;
    if (diff <= 2.0) return HI_FUSION_NEAR_BARRIER;
    return HI_FUSION_ABOVE_BARRIER;
}

HI_ReactionRegime reaction_regime_classify(double E_per_nucleon_MeV) {
    /* Standard classification of heavy-ion reaction regimes.
     * Boundaries from: W. Greiner, "Heavy Ion Physics" (1995)
     * and experimental systematization by J. Galin et al. */
    if (E_per_nucleon_MeV < 3.0)   return HI_REACTION_COULOMB_EXCITATION;
    if (E_per_nucleon_MeV < 10.0)  return HI_REACTION_FUSION;
    if (E_per_nucleon_MeV < 50.0)  return HI_REACTION_DEEP_INELASTIC;
    if (E_per_nucleon_MeV < 200.0) return HI_REACTION_MULTIFRAGMENTATION;
    if (E_per_nucleon_MeV < 1000.0)return HI_REACTION_SPALLATION;
    return HI_REACTION_RELATIVISTIC;
}

/* ── Diagnostic output ─────────────────────────────────────────── */

void hi_print_nucleus(const HI_Nucleus *nuc) {
    if (!nuc) { printf("HI_Nucleus: NULL\n"); return; }
    printf("HI_Nucleus: Z=%d N=%d A=%d\n", nuc->Z, nuc->N, nuc->A);
    printf("  mass excess = %.3f MeV\n", nuc->mass_excess_MeV);
    printf("  B.E.        = %.1f MeV (%.3f MeV/u)\n",
           nuc->binding_energy, nuc->binding_energy / nuc->A);
    printf("  RMS radius  = %.3f fm\n", nuc->rms_radius_fm);
    printf("  β₂ = %.3f  β₄ = %.3f  T_z = %.1f\n",
           nuc->beta2, nuc->beta4, nuc->t_z);
}

void hi_print_kinematics(const HI_ReactionKinematics *kin) {
    if (!kin) { printf("HI_ReactionKinematics: NULL\n"); return; }
    printf("HI_ReactionKinematics:\n");
    printf("  E_cm     = %.2f MeV\n", kin->E_cm);
    printf("  E_lab    = %.2f MeV\n", kin->E_lab);
    printf("  μ        = %.3f u\n", kin->mu);
    printf("  k        = %.2f fm⁻¹\n", kin->k);
    printf("  η        = %.3f\n", kin->eta);
    printf("  v_cm     = %.3e m/s\n", kin->v_cm);
    printf("  L_graz   = %.1f ħ\n", kin->l_grazing);
    printf("  θ_graz   = %.2f deg\n", kin->theta_grazing_rad * 180.0 / M_PI);
}
