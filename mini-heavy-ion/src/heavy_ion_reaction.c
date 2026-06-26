/* ================================================================
 * heavy_ion_reaction.c — heavy-ion reaction mechanisms
 *
 * Implements fusion formalism (capture, compound nucleus formation,
 * quasi-fission, extra-push), deep inelastic collisions (TKEL,
 * charge equilibration, Wilczynski), multi-nucleon transfer,
 * participant-spectator fragmentation, relativistic kinematics,
 * and evaporation cascades.
 *
 * Reference: Fröbrich & Lipperheide (1996), Schröder & Huizenga (1984),
 *            Swiatecki (1981), Bjorken (1983)
 * ================================================================ */

#include "heavy_ion_reaction.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ── Compound nucleus formation ────────────────────────────────── */

double compound_nucleus_formation_prob(int Z1, int Z2, double E_star_MeV) {
    /* P_CN: probability that the captured di-nuclear system
     * evolves into an equilibrated compound nucleus.
     *
     * Empirically:
     * For Z₁·Z₂ < 1600: P_CN ≈ 1 (quasi-fission negligible)
     * For Z₁·Z₂ ≥ 1600: P_CN ≈ exp[-c·(Z₁·Z₂ - 1600)/E*]
     *
     * The parameterization reflects the competition between the
     * attractive nuclear force (favoring fusion) and the Coulomb
     * repulsion (favoring re-separation / quasi-fission).
     *
     * Adamian et al., Phys. Rev. C 68, 034601 (2003)
     * Zagrebaev & Greiner, Nucl. Phys. A944, 257 (2015) */
    int Zprod = Z1 * Z2;
    if (Zprod < 1600) return 1.0;
    double excess = (double)(Zprod - 1600);
    double c = 0.001;  /* MeV⁻¹ empirical constant */
    double exponent = -c * excess / (E_star_MeV + 1.0);  /* +1 to avoid /0 */
    if (exponent < -50.0) return 0.0;
    return exp(exponent);
}

double quasi_fission_probability(int Z1, int Z2, double E_cm_MeV) {
    /* P_QF ≈ 1 - P_CN (dominant for very heavy systems)
     *
     * Quasi-fission is the re-separation of the di-nuclear system
     * before full equilibration. It produces fragments with masses
     * close to the entrance channel (no full mass equilibration),
     * unlike fusion-fission which produces symmetric fragments.
     *
     * Toke et al., Nucl. Phys. A440, 327 (1985) */
    double E_star = E_cm_MeV;  /* approximate for capture */
    double P_CN = compound_nucleus_formation_prob(Z1, Z2, E_star);
    return 1.0 - P_CN;
}

double capture_cross_section_mb(double E_cm_MeV, int Z1, int Z2,
    double A1, double A2, double V_B_MeV, double R_B_fm,
    double hbar_omega_MeV) {
    /* σ_cap: cross section for the two nuclei to come within
     * the range of nuclear forces and form a di-nuclear system.
     *
     * Uses the Hill-Wheeler transmission summed over partial waves.
     * For L_max ≈ 200 for medium-heavy systems at barrier energies.
     *
     * This is effectively the Wong formula — capture ≈ fusion
     * for light/medium systems where P_CN ≈ 1.
     *
     * Balantekin & Takigawa, Rev. Mod. Phys. 70, 77 (1998) */
    double mu_amu = reduced_mass_amu(A1, A2);
    double k = wave_number_cm(E_cm_MeV, mu_amu);
    double k_inv = (k > 0.0) ? 1.0 / k : 0.0;
    int L_max = (int)grazing_angular_momentum(E_cm_MeV, mu_amu, Z1, Z2, A1, A2, 1.36);
    double sum = 0.0;
    for (int L = 0; L <= L_max; L++) {
        /* V_B(L) ≈ V_B + ħ²·L(L+1)/(2μ·R_B²) */
        double mu_MeV = mu_amu * HI_AMU_MEV;
        double hbar_c = HI_HBAR_MEV_S * HI_C_LIGHT / HI_FM_TO_M;
        double V_L = V_B_MeV + (L * (L + 1.0) * hbar_c * hbar_c)
                               / (2.0 * mu_MeV * R_B_fm * R_B_fm);
        /* Slightly increase ħω for higher L */
        double hw_L = hbar_omega_MeV * 1.1;
        double T = 1.0 / (1.0 + exp(2.0 * M_PI * (V_L - E_cm_MeV) / hw_L));
        sum += (2.0 * L + 1.0) * T;
    }
    double sigma_fm2 = M_PI * k_inv * k_inv * sum;
    return sigma_fm2 * 10.0;
}

/* ── Extra-push model ──────────────────────────────────────────── */

double extra_push_energy_MeV(int Z1, int Z2, double A1, double A2) {
    /* E_push: additional kinetic energy needed (beyond the
     * one-dimensional barrier) to bring the system inside the
     * conditional saddle point.
     *
     * Swiatecki's extra-push model:
     * E_push ≈ k·(Z²/A_eff - (Z²/A)_threshold)²
     *
     * where (Z²/A)_eff = 4·Z₁·Z₂/(A₁^{1/3}·A₂^{1/3}·(A₁^{1/3}+A₂^{1/3}))
     * and k ≈ 500 MeV.
     *
     * Swiatecki, Phys. Scripta 24, 113 (1981)
     * Bjørnholm & Swiatecki, Nucl. Phys. A391, 471 (1982) */
    double a13 = cbrt(A1), a23 = cbrt(A2);
    double Z2A_eff = 4.0 * Z1 * Z2 / (a13 * a23 * (a13 + a23));
    double threshold = 30.0;  /* empirical threshold */
    double excess = Z2A_eff - threshold;
    if (excess <= 0.0) return 0.0;
    return 500.0 * excess * excess;
}

double extra_extra_push_energy_MeV(int Z1, int Z2) {
    /* E_xx: for systems where the touching configuration lies
     * inside the fission saddle → additional energy penalty.
     *
     * This applies when Z₁·Z₂ > ~2500 (very heavy systems).
     * The extra-extra-push explains the dramatic drop in fusion
     * probabilities for superheavy element synthesis.
     *
     * Bjørnholm & Swiatecki, Nucl. Phys. A391, 471 (1982) */
    int Zprod = Z1 * Z2;
    if (Zprod <= 2500) return 0.0;
    return 0.05 * (Zprod - 2500);
}

/* ── Deep inelastic collisions ─────────────────────────────────── */

double viola_systematics_TKEL_MeV(int Z1, int Z2, double A1, double A2) {
    /* Total kinetic energy loss for fully damped events.
     *
     * V_Viola = 0.755·Z₁·Z₂/(A₁^{1/3}+A₂^{1/3}) + 7.3 [MeV]
     *
     * This semi-empirical formula gives the most probable TKEL
     * for fully damped deep-inelastic collisions. The scaling
     * with Coulomb repulsion reflects that the available kinetic
     * energy is dissipated into internal excitation.
     *
     * Viola et al., Phys. Rev. C 31, 1550 (1985) */
    double denom = cbrt(A1) + cbrt(A2);
    return 0.755 * Z1 * Z2 / denom + 7.3;
}

double charge_variance_deep_inelastic(double TKEL_MeV,
    double D_Z_MeV_inv) {
    /* σ_Z² = D_Z · TKEL
     *
     * The charge variance grows linearly with dissipated energy,
     * reflecting a diffusion process in (N,Z) space. D_Z is the
     * charge diffusion coefficient, typically ~0.05-0.1 MeV⁻¹.
     *
     * Freiesleben & Kratz, Phys. Rep. 106, 1 (1984) */
    return D_Z_MeV_inv * TKEL_MeV;
}

double unchanged_charge_distribution_Z(int Z_total, double A_frag,
    double A_total) {
    /* Z_UCD = Z_total · (A_fragment / A_total)
     *
     * The "unchanged charge distribution" (UCD) hypothesis:
     * the N/Z ratio of the projectile-like fragment equals
     * that of the composite system. Deviations from UCD
     * measure the degree of charge equilibration.
     *
     * Kratz et al., Phys. Rev. C 13, 2347 (1976) */
    if (A_total <= 0.0) return 0.0;
    return (double)Z_total * A_frag / A_total;
}

/* ── Multinucleon transfer ──────────────────────────────────────── */

double multinucleon_transfer_prob(int delta_A, double sigma_A,
                                   double A_drift) {
    /* P(ΔA) = (1/√(2πσ_A²))·exp(-(ΔA - ΔA_drift)²/(2σ_A²))
     *
     * Gaussian distribution of transferred nucleons. The width
     * σ_A increases with energy loss (diffusion), and the centroid
     * ΔA_drift reflects the potential energy gradient in the (N,Z)
     * plane (drift toward the minimum of the driving potential).
     *
     * von Oertzen & Vitturi, Rep. Prog. Phys. 64, 1247 (2001) */
    double norm = 1.0 / (sigma_A * sqrt(2.0 * M_PI));
    double arg = (delta_A - A_drift) / sigma_A;
    return norm * exp(-0.5 * arg * arg);
}

double optimum_Q_value_transfer_MeV(int Z1, int Z2, int A1, int A2,
    int Z3, int Z4, int A3, int A4, double R_fm) {
    /* Brink's Q_opt matching condition for transfer reactions:
     *
     * Q_opt = (Z₃·Z₄ - Z₁·Z₂)·e²/R + Δmismatch
     *
     * The optimum Q-value minimizes the kinematic mismatch between
     * entrance and exit channels. Reactions proceeding at Q ≈ Q_opt
     * have strongly enhanced cross sections.
     *
     * Brink, Phys. Lett. 40B, 37 (1972) */
    double dCoulomb = (double)(Z3 * Z4 - Z1 * Z2) * HI_E2_OVER_4PE0 / R_fm;
    /* Mass mismatch correction (simplified) */
    double mismatch = 0.5 * ((double)(A3 + A4 - A1 - A2));
    return dCoulomb + mismatch;
}

/* ── Fragmentation (participant-spectator) ──────────────────────── */

double participant_zone_mass(double b_fm, int A_proj, int A_targ,
    double r0_fm) {
    /* Geometric overlap model:
     * A_part ≈ A_proj·(V_overlap/V_proj) where V_overlap is the
     * intersection volume of two spheres at impact parameter b.
     *
     * Simplified: A_part ≈ A_proj^{1/3}·A_targ^{1/3}·(1 - b/b_max)
     * when b < b_max, 0 otherwise.
     *
     * Bowman, Swiatecki, Tsang (1973); Hüfner, Phys. Rep. 125, 129 (1985) */
    double R_proj = r0_fm * cbrt(A_proj);
    double R_targ = r0_fm * cbrt(A_targ);
    double b_max = R_proj + R_targ;
    if (b_fm >= b_max) return 0.0;
    /* Overlap fraction: cylindrical cut through intersecting spheres */
    double overlap = 1.0 - b_fm / b_max;
    /* Participant mass proportional to the overlap of the smaller nucleus */
    double a_part = cbrt((double)A_proj) * cbrt((double)A_targ);
    return a_part * overlap * overlap;
}

double spectator_mass(int A_total, double A_participant) {
    /* A_spec = A - A_part
     * The spectator is the part of the projectile/target that
     * does not overlap geometrically with the collision partner. */
    return (double)A_total - A_participant;
}

double abrasion_ablation_cross_section_mb(double sigma_geom, int A_proj,
    int A_frag, double E_exc_per_nucleon) {
    /* σ(ΔA) = σ_geom · P_ablation(ΔA)
     *
     * Abrasion: nucleons in the overlap zone are removed, leaving
     * an excited pre-fragment.
     * Ablation: the pre-fragment de-excites by evaporating particles.
     *
     * The yield distribution P(ΔA) is approximately exponential:
     * P(ΔA) ∝ exp(-ΔA/⟨ΔA⟩) where ⟨ΔA⟩ ∝ E*
     *
     * Hüfner, Phys. Rep. 125, 129 (1985) */
    int deltaA = A_proj - A_frag;
    if (deltaA < 0) return 0.0;
    double mean_deltaA = 3.0 + 0.4 * E_exc_per_nucleon;
    double prob = exp(-(double)deltaA / mean_deltaA) / mean_deltaA;
    return sigma_geom * prob;
}

double fireball_temperature_MeV(double E_star_MeV, double A) {
    /* T ≈ √(E* / a) with a = A/8 MeV⁻¹
     *
     * Temperature of the participant "fireball" formed in the
     * overlap zone. At Fermi energies (20-50 MeV/u), T ≈ 8-15 MeV,
     * well above the typical nuclear binding energy per nucleon.
     *
     * Westfall et al., Phys. Rev. C 17, 1368 (1978) */
    double a = A / 8.0;  /* MeV⁻¹ */
    if (a <= 0.0) return 0.0;
    return sqrt(E_star_MeV / a);
}

/* ── Relativistic kinematics ───────────────────────────────────── */

double gamma_center_of_mass(double E_lab_MeV_per_u,
    double A_proj, double A_targ) {
    /* γ_cm = (γ_proj·A_proj + A_targ) / √(A_proj² + A_targ² + 2·γ_proj·A_proj·A_targ)
     *
     * CM Lorentz factor for asymmetric collider systems.
     * For symmetric collider (A_proj = A_targ): γ_cm = √((γ_proj+1)/2)
     *
     * Used in relativistic heavy-ion physics (AGS, SPS, RHIC, LHC energies).
     *
     * Jackson, "Classical Electrodynamics" §11 (1975) */
    double gamma_proj = 1.0 + E_lab_MeV_per_u / HI_AMU_MEV;
    double numer = gamma_proj * A_proj + A_targ;
    double denom2 = A_proj * A_proj + A_targ * A_targ
                   + 2.0 * gamma_proj * A_proj * A_targ;
    if (denom2 <= 0.0) return 1.0;
    return numer / sqrt(denom2);
}

double beam_rapidity(double E_lab_MeV_per_u) {
    /* y_beam = arccosh(γ_beam) = ln(γ + √(γ²-1))
     *
     * Rapidity is the natural longitudinal phase-space variable
     * for relativistic collisions (additive under Lorentz boosts).
     *
     * For RHIC Au+Au at 100 GeV/u: y_beam ≈ 5.4
     * For LHC Pb+Pb at 2.76 TeV/u: y_beam ≈ 8.7 */
    double gamma = 1.0 + E_lab_MeV_per_u / HI_AMU_MEV;
    if (gamma <= 1.0) return 0.0;
    return log(gamma + sqrt(gamma * gamma - 1.0));
}

double bjorken_energy_density_GeV_per_fm3(double dET_dy_GeV,
    double R_fm, double tau0_fm_per_c) {
    /* ε₀ = (1/(πR²))·(1/τ₀)·dE_T/dy
     *
     * Bjorken's formula estimates the initial energy density in
     * the central rapidity region of ultra-relativistic heavy-ion
     * collisions. It assumes 1D longitudinal expansion starting
     * at proper time τ₀ (~1 fm/c).
     *
     * For RHIC Au+Au: ε₀ ≈ 5-15 GeV/fm³ (above the QGP transition)
     *
     * Bjorken, Phys. Rev. D 27, 140 (1983) */
    double area = M_PI * R_fm * R_fm;
    if (area <= 0.0 || tau0_fm_per_c <= 0.0) return 0.0;
    return dET_dy_GeV / (area * tau0_fm_per_c);
}

/* ── Incomplete fusion and breakup ─────────────────────────────── */

double incomplete_fusion_fraction(double E_cm_over_VB,
    double breakup_threshold_MeV, double S_n_MeV) {
    /* For weakly-bound projectiles (⁶Li, ⁷Be, ⁸B, ⁹Be etc.),
     * breakup followed by capture of one fragment reduces
     * the complete fusion cross section.
     *
     * Phenomenological model:
     * f_ICF ≈ σ_bu/(σ_bu+σ_CF) ≈ 1/(1 + exp((S_n-E*)/Δ))
     *
     * where E* ≈ (E_cm - V_B) is the available excitation and
     * S_n is the breakup threshold.
     *
     * Canto et al., Phys. Rep. 596, 1 (2015) — review */
    double available = (E_cm_over_VB - 1.0) * breakup_threshold_MeV;
    if (available <= 0.0) return 0.05;  /* small constant at barrier */
    double exponent = -(available - S_n_MeV) / 2.0;
    if (exponent > 20.0) return 0.01;
    if (exponent < -20.0) return 0.99;
    return 1.0 / (1.0 + exp(exponent));
}

double breakup_probability_simple(double sigma_bu_mb, double sigma_fus_mb) {
    /* P_bu = σ_bu / (σ_bu + σ_fus)
     *
     * Simplest two-state model: the incoming projectile either
     * breaks up or fuses. Neglects sequential breakup-after-transfer
     * and other complex channels. */
    double total = sigma_bu_mb + sigma_fus_mb;
    if (total <= 0.0) return 0.0;
    return sigma_bu_mb / total;
}

/* ── Evaporation cascade ───────────────────────────────────────── */

HI_EvapChannel evaporation_step(double E_star_MeV, int A, int Z,
    double *E_residual_MeV, int *A_residual, int *Z_residual) {
    /* Single evaporation step using Weisskopf statistical model.
     *
     * Compares partial widths for n, p, α, γ emission.
     * The particle with the largest width dominates the decay.
     * After emission, the residual excitation is decreased by
     * the separation energy plus kinetic energy (~2T).
     *
     * Separation energies from simplified mass formula.
     * Level density parameter: a = A/8 MeV⁻¹.
     *
     * Weisskopf, Phys. Rev. 52, 295 (1937) */
    double a_MeV_inv = A / 8.0;
    double T = sqrt(E_star_MeV / a_MeV_inv);  /* nuclear temperature */

    /* Neutron separation (typical: S_n ≈ 7-8 MeV for medium nuclei) */
    int N_curr = A - Z;
    double S_n_val = 8.0 - 0.05 * (N_curr - Z);

    /* Proton separation */
    double S_p = 8.0 + 0.05 * (Z - N_curr);

    /* Alpha separation */
    double S_alpha = 6.0;  /* typical around 6 MeV */

    /* Partial widths (relative scale, normalized to neutron) */
    double Gamma_n = (E_star_MeV > S_n_val) ? exp(2.0 * sqrt(a_MeV_inv * (E_star_MeV - S_n_val))) : 0.0;
    double Gamma_p = (E_star_MeV > S_p && Z > 1) ? 0.5 * exp(2.0 * sqrt(a_MeV_inv * (E_star_MeV - S_p))) : 0.0;
    double Gamma_alpha = (E_star_MeV > S_alpha && Z > 2) ? 0.1 * exp(2.0 * sqrt(a_MeV_inv * (E_star_MeV - S_alpha))) : 0.0;
    double Gamma_gamma = 0.001 * exp(2.0 * sqrt(a_MeV_inv * E_star_MeV));

    /* Choose channel with largest width */
    double max_width = Gamma_n;
    HI_EvapChannel channel = HI_EVAP_NEUTRON;

    if (Gamma_p > max_width) { max_width = Gamma_p; channel = HI_EVAP_PROTON; }
    if (Gamma_alpha > max_width) { max_width = Gamma_alpha; channel = HI_EVAP_ALPHA; }
    if (Gamma_gamma > max_width) { max_width = Gamma_gamma; channel = HI_EVAP_GAMMA; }

    /* If all widths essentially zero (E* too low), emit γ to cool */
    if (max_width < 1e-10) channel = HI_EVAP_GAMMA;

    /* Compute residual */
    double E_loss = 0.0;
    switch (channel) {
        case HI_EVAP_NEUTRON:
            E_loss = S_n_val + 2.0 * T;
            *A_residual = A - 1;
            *Z_residual = Z;
            break;
        case HI_EVAP_PROTON:
            E_loss = S_p + 2.0 * T;
            *A_residual = A - 1;
            *Z_residual = Z - 1;
            break;
        case HI_EVAP_ALPHA:
            E_loss = S_alpha + 2.0 * T;
            *A_residual = A - 4;
            *Z_residual = Z - 2;
            break;
        case HI_EVAP_GAMMA:
            E_loss = 1.0;  /* gamma carries ~1 MeV */
            *A_residual = A;
            *Z_residual = Z;
            break;
        default:
            E_loss = 0.0;
            *A_residual = A;
            *Z_residual = Z;
            break;
    }
    *E_residual_MeV = E_star_MeV - E_loss;
    if (*E_residual_MeV < 0.0) *E_residual_MeV = 0.0;
    return channel;
}

int evaporation_cascade(double E_star_initial_MeV, int A0, int Z0,
    double *A_final, double *Z_final, int max_steps,
    double *E_loss_per_step_MeV) {
    /* Full evaporation cascade from initial compound nucleus
     * until E* falls below all particle thresholds or max steps.
     *
     * Records the energy loss at each step for analysis of
     * the de-excitation chain.
     *
     * Returns: number of steps executed.
     *
     * Thomas, Ann. Rev. Nucl. Sci. 18, 343 (1968) — review
     * Pühlhofer, Nucl. Phys. A280, 267 (1977) — cascade code */
    int A = A0, Z = Z0;
    double E_star = E_star_initial_MeV;
    int step;
    for (step = 0; step < max_steps; step++) {
        int A_res, Z_res;
        double E_res;
        /* HI_EvapChannel ch = */ evaporation_step(E_star, A, Z, &E_res, &A_res, &Z_res);
        double E_loss = E_star - E_res;
        if (E_loss_per_step_MeV) E_loss_per_step_MeV[step] = E_loss;

        A = A_res; Z = Z_res; E_star = E_res;

        /* Minimum excitation thresholds */
        double S_n_min = 5.0;  /* roughly */
        if (E_star < S_n_min && E_star < 6.0 && E_star < 5.0) break;
        if (A <= 4) break;  /* too light to continue */
    }
    *A_final = (double)A;
    *Z_final = (double)Z;
    return step;
}
