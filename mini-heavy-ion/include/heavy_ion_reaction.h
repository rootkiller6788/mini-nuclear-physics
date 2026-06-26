#ifndef HEAVY_ION_REACTION_H
#define HEAVY_ION_REACTION_H

/* ================================================================
 * heavy_ion_reaction.h — heavy-ion reaction mechanisms
 *
 * Covers L2 Core Concepts (fusion, deep-inelastic, fragmentation),
 * L4 Fundamental Laws (participant-spectator, abrasion-ablation),
 * L6 Canonical Systems (multi-nucleon transfer, compound nucleus).
 *
 * Reference: P. Fröbrich & R. Lipperheide, "Theory of Nuclear
 *            Reactions" (1996)
 *            W.U. Schröder & J.R. Huizenga, "Damped Nuclear Reactions"
 *            in Treatise on Heavy-Ion Science, Vol. 2 (1984)
 * ================================================================ */

#include "heavy_ion_core.h"
#include "heavy_ion_potential.h"
#include "heavy_ion_cross_section.h"

/* ------------------------------------------------------------------
 * L2: Fusion reaction modeling
 * ------------------------------------------------------------------ */

/**
 * compound_nucleus_formation_probability — P_CN estimate
 *
 * P_CN is the probability that the di-nuclear system, once inside
 * the Coulomb barrier, evolves into an equilibrated compound
 * nucleus rather than re-separating (quasi-fission).
 *
 * For light systems P_CN ≈ 1. For heavy systems (Z1·Z2 > 1600),
 * quasi-fission competes strongly and P_CN << 1.
 *
 * Source: G.G. Adamian et al., Phys. Rev. C 68, 034601 (2003)
 * Complexity: O(1)
 */
double compound_nucleus_formation_prob(int Z1, int Z2, double E_star_MeV);

/**
 * quasi_fission_probability — competition with compound nucleus formation
 *
 * P_QF ≈ 1 - P_CN. Dominant for heavy systems where the Coulomb
 * repulsion drives re-separation before equilibration.
 *
 * Source: J. Toke et al., Nucl. Phys. A440, 327 (1985)
 * Complexity: O(1)
 */
double quasi_fission_probability(int Z1, int Z2, double E_cm_MeV);

/**
 * capture_cross_section — cross section for forming di-nuclear system
 *
 * σ_cap = Σ_L (π/k²)·(2L+1)·T_L^{cap}
 *
 * where T_L^{cap} = 1/(1+exp(2π(V_B(L)-E_cm)/ħω(L)))
 *
 * Source: A.B. Balantekin & N. Takigawa, Rev. Mod. Phys. 70, 77 (1998)
 * Complexity: O(L_max)
 */
double capture_cross_section_mb(double E_cm_MeV, int Z1, int Z2,
    double A1, double A2, double V_B_MeV, double R_B_fm,
    double hbar_omega_MeV);

/**
 * extra_push_energy — additional energy needed for fusion
 *
 * For very heavy systems, an "extra push" beyond the Bass barrier
 * is needed to overcome the conditional saddle. E_push increases
 * with Z1·Z2.
 *
 * Source: W.J. Swiatecki, Phys. Scripta 24, 113 (1981)
 * Complexity: O(1)
 */
double extra_push_energy_MeV(int Z1, int Z2, double A1, double A2);

/**
 * extra_extra_push_energy — for the heaviest systems
 *
 * When the touching configuration lies inside the fission saddle,
 * an additional energy penalty applies. Leads to the fusion
 * hindrance for superheavy element synthesis.
 *
 * Source: S. Bjørnholm & W.J. Swiatecki, Nucl. Phys. A391, 471 (1982)
 * Complexity: O(1)
 */
double extra_extra_push_energy_MeV(int Z1, int Z2);

/* ------------------------------------------------------------------
 * L2/L4: Deep inelastic collisions
 * ------------------------------------------------------------------ */

/**
 * energy_loss_deep_inelastic — total kinetic energy loss
 *
 * TKEL as a function of interaction time. Approaches the
 * Viola systematics limit for fully damped events:
 * V_Viola ≈ 0.755·Z1·Z2/(A1^{1/3}+A2^{1/3}) + 7.3 MeV
 *
 * Source: V.E. Viola et al., Phys. Rev. C 31, 1550 (1985)
 * Complexity: O(1)
 */
double viola_systematics_TKEL_MeV(int Z1, int Z2, double A1, double A2);

/**
 * charge_distribution_deep_inelastic — N/Z equilibration
 *
 * The charge variance grows with energy loss:
 * σ_Z² ≈ D_Z·TKEL, where D_Z is the charge diffusion coefficient.
 *
 * Returns σ_Z at the given TKEL.
 *
 * Source: H. Freiesleben & J.V. Kratz, Phys. Rep. 106, 1 (1984)
 * Complexity: O(1)
 */
double charge_variance_deep_inelastic(double TKEL_MeV,
    double D_Z_MeV_inv);

/**
 * drift_toward_isobaric_equilibrium — N/Z drift
 *
 * The most probable Z for a given mass split tends toward
 * Z_UCD = Z_total · (A_fragment / A_total),
 * i.e., the unchanged charge distribution (UCD).
 *
 * Returns the UCD charge for a given mass split.
 *
 * Source: J.V. Kratz et al., Phys. Rev. C 13, 2347 (1976)
 * Complexity: O(1)
 */
double unchanged_charge_distribution_Z(int Z_total, double A_frag,
    double A_total);

/* ------------------------------------------------------------------
 * L2/L4: Multinucleon transfer
 * ------------------------------------------------------------------ */

/**
 * transfer_probability_gaussian — probability for ΔN transfer
 *
 * P(ΔN) ≈ P₀·exp(-(ΔN-ΔN_drift)²/(2σ_N²))
 *
 * where σ_N² ∝ TKEL and ΔN_drift ∝ (N/Z gradient).
 *
 * Source: W. von Oertzen & A. Vitturi, Rep. Prog. Phys. 64, 1247 (2001)
 * Complexity: O(1)
 */
double multinucleon_transfer_prob(int delta_A, double sigma_A,
                                   double A_drift);

/**
 * one_nucleon_transfer_Q_optimum — optimum Q-value window
 *
 * Q_opt = (Z3·Z4 - Z1·Z2)·e²/R + ΔV_C + pairing
 *
 * where the kinematics favor transfers that minimize the Q-value
 * mismatch between initial and final channels.
 *
 * Source: D.M. Brink, Phys. Lett. 40B, 37 (1972)
 * Complexity: O(1)
 */
double optimum_Q_value_transfer_MeV(int Z1, int Z2, int A1, int A2,
    int Z3, int Z4, int A3, int A4, double R_fm);

/* ------------------------------------------------------------------
 * L6: Fragmentation and participant-spectator
 * ------------------------------------------------------------------ */

/**
 * abrasion_ablation_fragmentation — final fragment cross section
 *
 * σ(ΔA) = σ_abrasion(ΔA_abraded) × P_ablation(ΔA_evap|ΔA_abraded)
 *
 * The projectile spectators (abrasion) lose some nucleons,
 * then the excited prefragment de-excites (ablation).
 *
 * Source: J. Hüfner, Phys. Rep. 125, 129 (1985)
 * Complexity: O(1)
 */
double abrasion_ablation_cross_section_mb(double sigma_geom, int A_proj,
    int A_frag, double E_exc_per_nucleon);

/**
 * participant_zone_mass — mass in the overlap region
 *
 * A_part = A_proj^(1/3)·A_targ^(1/3)·(b/b_max)·...
 *
 * Geometric estimate of how many nucleons participate.
 *
 * Source: J.D. Bowman et al., LBL Report LBL-2908 (1973)
 * Complexity: O(1)
 */
double participant_zone_mass(double b_fm, int A_proj, int A_targ,
    double r0_fm);

/**
 * spectator_mass — mass of the projectile/target spectator
 *
 * A_spec = A - A_part (geometric abrasion)
 *
 * Complexity: O(1)
 */
double spectator_mass(int A_total, double A_participant);

/**
 * fireball_temperature — participant zone temperature
 *
 * T approx sqrt(E_star / a) where a = A/8 MeV^-1 is the level density parameter.
 * The participant zone is heated by the kinetic energy dissipated.
 *
 * Source: G.D. Westfall et al., Phys. Rev. C 17, 1368 (1978)
 * Complexity: O(1)
 */
double fireball_temperature_MeV(double E_star_MeV, double A);

/* ------------------------------------------------------------------
 * L6: Relativistic heavy-ion regimes
 * ------------------------------------------------------------------ */

/**
 * gamma_cm — Lorentz factor in the CM frame
 *
 * γ_cm = (γ_proj·A_proj + A_targ) / √(A_proj² + A_targ² + 2·γ_proj·A_proj·A_targ)
 *
 * For relativistic heavy-ion collisions (RHIC, LHC energies).
 *
 * Complexity: O(1)
 */
double gamma_center_of_mass(double E_lab_MeV_per_u,
    double A_proj, double A_targ);

/**
 * rapidity_beam — beam rapidity
 *
 * y_beam = arccosh(γ_beam) = arcsinh(p_beam/m)
 *
 * For comparing longitudinal phase space in relativistic collisions.
 *
 * Complexity: O(1)
 */
double beam_rapidity(double E_lab_MeV_per_u);

/**
 * bjorken_energy_density — initial energy density estimate
 *
 * ε₀ = (1/(π·R²·τ₀)) · dE_T/dy
 *
 * Bjorken's formula for the initial energy density in ultra-relativistic
 * heavy-ion collisions, central for QGP studies.
 *
 * Source: J.D. Bjorken, Phys. Rev. D 27, 140 (1983)
 * Complexity: O(1)
 */
double bjorken_energy_density_GeV_per_fm3(double dET_dy_GeV,
    double R_fm, double tau0_fm_per_c);

/* ------------------------------------------------------------------
 * L6: Incomplete fusion and break-up
 * ------------------------------------------------------------------ */

/**
 * incomplete_fusion_fraction — fraction that undergoes incomplete fusion
 *
 * For loosely-bound projectiles (e.g., ⁶Li, ⁷Be, ⁹Be), breakup before
 * fusion is significant. The fraction of complete fusion at above-barrier
 * energies.
 *
 * Source: L.F. Canto et al., Phys. Rep. 596, 1 (2015)
 * Complexity: O(1)
 */
double incomplete_fusion_fraction(double E_cm_over_VB,
    double breakup_threshold_MeV, double S_n_MeV);

/**
 * breakup_probability_CDCC — continuum-discretized coupled channels estimate
 *
 * P_bu ≈ (σ_bu) / (σ_bu + σ_fus)
 *
 * Simple two-state model for breakup coupling.
 *
 * Complexity: O(1)
 */
double breakup_probability_simple(double sigma_bu_mb, double sigma_fus_mb);

/* ------------------------------------------------------------------
 * L5: Evaporation cascade
 * ------------------------------------------------------------------ */

/**
 * evaporation_step — single particle evaporation
 *
 * Given an excited nucleus (A, Z, E*), determine the most probable
 * evaporated particle (n, p, α, γ) and the residual nucleus state.
 * Returns the evaporated particle type.
 *
 * Source: V. Weisskopf, Phys. Rev. 52, 295 (1937)
 * Complexity: O(1) per step
 */
HI_EvapChannel evaporation_step(double E_star_MeV, int A, int Z,
    double *E_residual_MeV, int *A_residual, int *Z_residual);

/**
 * evaporation_cascade — full de-excitation chain
 *
 * Follows the evaporation chain from initial compound nucleus to
 * final residue. Terminates when E* < min(S_n, S_p, S_α).
 *
 * Returns the number of evaporation steps.
 *
 * Source: T.D. Thomas, Ann. Rev. Nucl. Sci. 18, 343 (1968)
 * Complexity: O(N_steps)
 */
int evaporation_cascade(double E_star_initial_MeV, int A0, int Z0,
    double *A_final, double *Z_final, int max_steps,
    double *E_loss_per_step_MeV);

#endif /* HEAVY_ION_REACTION_H */
