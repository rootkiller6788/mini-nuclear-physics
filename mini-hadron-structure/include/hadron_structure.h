#ifndef MINI_HADRON_STRUCTURE_HADRON_STRUCTURE_H
#define MINI_HADRON_STRUCTURE_HADRON_STRUCTURE_H

/**
 * hadron_structure.h — Hadron Structure: Form Factors, PDFs, DIS
 *
 * Reference: Thomson "Modern Particle Physics" (2013) Ch.8-9,
 *            Halzen & Martin "Quarks and Leptons" (1984) Ch.8-9,
 *            Roberts & Schmidt "Dyson-Schwinger Equations..." (2000),
 *            PDG "Structure Functions" review
 *
 * Knowledge coverage:
 *   L1: Form factor definitions (Dirac, Pauli, Sachs)
 *   L2: Deep Inelastic Scattering (DIS) kinematics
 *   L3: Operator product expansion, moments of structure functions
 *   L4: DGLAP evolution equations (1-loop)
 *   L5: Structure function models and QCD fits
 *   L6: Proton electromagnetic form factors
 */

#include <stddef.h>

/* ─── L1: Electromagnetic Form Factors ───────────────────────────────── */

/**
 * Dirac and Pauli form factors F_1(Q^2) and F_2(Q^2).
 *
 * The nucleon electromagnetic vertex is:
 *   Γ^μ = γ^μ F_1(Q^2) + i σ^{μν} q_ν/(2M) F_2(Q^2)
 *
 * where Q^2 = -q^2 > 0 is the momentum transfer squared.
 *
 * Sachs form factors (more physical):
 *   G_E(Q^2) = F_1(Q^2) - τ F_2(Q^2)    (electric)
 *   G_M(Q^2) = F_1(Q^2) + F_2(Q^2)      (magnetic)
 *
 * where τ = Q^2 / (4M^2).
 */

/**
 * Compute τ = Q^2 / (4 M^2), the dimensionless kinematic variable.
 * Q2_GeV2: momentum transfer squared in GeV^2
 * M_GeV: hadron mass in GeV
 */
double form_factor_tau(double Q2_GeV2, double M_GeV);

/**
 * Convert Dirac/Pauli form factors to Sachs electric form factor.
 *   G_E = F_1 - τ F_2
 */
double sachs_electric(double F1, double F2, double tau);

/**
 * Convert Dirac/Pauli form factors to Sachs magnetic form factor.
 *   G_M = F_1 + F_2
 */
double sachs_magnetic(double F1, double F2);

/**
 * Empirical dipole form factor for the proton:
 *
 *   G_D(Q^2) = 1 / (1 + Q^2 / Λ^2)^2
 *
 * where Λ^2 ≈ 0.71 GeV^2 from electron-proton scattering.
 *
 * Within this approximation:
 *   G_E^p(Q^2) ≈ G_D(Q^2)
 *   G_M^p(Q^2) ≈ μ_p G_D(Q^2)
 *   G_M^n(Q^2) ≈ μ_n G_D(Q^2)
 *
 * Q2_GeV2: momentum transfer squared in GeV^2
 * Lambda2_GeV2: dipole mass parameter squared
 */
double dipole_form_factor(double Q2_GeV2, double Lambda2_GeV2);

/**
 * Kelly's parameterization of nucleon form factors (2004).
 *
 *   G(Q^2) ∝ (1 + Σ a_k τ^k) / (1 + Σ b_k τ^k)
 *
 * Simpler empirical form:
 *   G(Q^2) / G_D(Q^2) ≈ 1 + A τ / (1 + B τ)
 *
 * Where G_D is the dipole form factor. This captures the
 * deviation from pure dipole behavior.
 */
double kelly_form_factor_ratio(double Q2_GeV2, double A, double B,
                                double M_GeV);

/**
 * Compute the proton charge radius from the low-Q^2 behavior
 * of the electric form factor:
 *
 *   <r^2> = -6 dG_E/dQ^2 |_{Q^2=0}
 *
 * Uses numerical derivative of the dipole form factor.
 * Returns <r^2>^(1/2) in fm.
 */
double proton_charge_radius_dipole_fm(void);

/* ─── L2: Deep Inelastic Scattering Kinematics ───────────────────────── */

/**
 * DIS kinematic variables:
 *
 *   Q^2 = -q^2 = -(k - k')^2           (virtuality of photon, > 0)
 *   ν   = (P·q)/M                       (energy transfer in lab frame)
 *   x   = Q^2/(2Mν)                     (Bjorken scaling variable, 0 < x ≤ 1)
 *   y   = (P·q)/(P·k) = ν/E            (inelasticity, 0 < y ≤ 1)
 *   W^2 = M^2 + Q^2(1-x)/x            (invariant mass squared of hadronic final state)
 *
 * Bjorken limit: Q^2 → ∞, ν → ∞, with x fixed.
 */

/**
 * Compute Bjorken x from Q^2 and ν.
 * x = Q^2 / (2 M ν)
 */
double bjorken_x(double Q2_GeV2, double nu_GeV, double M_GeV);

/**
 * Compute the invariant mass W of the hadronic final state.
 * W^2 = M^2 + Q^2 (1-x)/x
 */
double dis_invariant_mass_GeV(double M_GeV, double Q2_GeV2, double x);

/**
 * Compute the inelasticity y = ν/E_beam.
 */
double dis_inelasticity(double nu_GeV, double E_beam_GeV);

/**
 * Determine if we are in the DIS regime.
 * DIS requires Q^2 > 1 GeV^2 and W > 2 GeV (above resonance region).
 * Returns 1 if DIS, 0 if resonance/quasielastic regime.
 */
int is_dis_regime(double Q2_GeV2, double W_GeV);

/* ─── L2: Structure Functions ───────────────────────────────────────── */

/**
 * The nucleon structure functions F_1, F_2, F_L, and g_1, g_2 (polarized).
 *
 * In the quark-parton model (QPM), at leading order:
 *   F_1(x) = (1/2) Σ_q e_q^2 [q(x) + q̄(x)]
 *   F_2(x) = 2x F_1(x)               (Callan-Gross relation, spin-1/2 partons)
 *   F_L(x) = F_2(x) - 2x F_1(x)     (longitudinal structure function)
 *
 * where q(x) is the parton distribution function (PDF).
 */

/**
 * Leading-order QPM expression for proton F_2:
 *
 *   F_2^{ep}(x) = x Σ_q e_q^2 [q(x) + q̄(x)]
 *
 * e_q: quark charge in units of e
 * q(x): parton distribution at Bjorken x
 * qbar(x): anti-parton distribution
 *
 * n_flavors: number of active quark flavors (3, 4, or 5)
 * q_dist: array of [u, d, s, c, b] distributions (length n_flavors)
 * qbar_dist: array of antiquark distributions (length n_flavors)
 */
double structure_function_F2_proton(double x, int n_flavors,
                                     const double q_dist[],
                                     const double qbar_dist[]);

/**
 * Callan-Gross relation: F_2 = 2x F_1 for spin-1/2 partons.
 * Deviation from this relation indicates either:
 *   - Parton intrinsic transverse momentum (k_T effects)
 *   - Target mass corrections
 *   - Higher-twist effects
 *
 * Returns the ratio F_2 / (2x F_1). Should be 1.0 in naive QPM.
 */
double callan_gross_ratio(double F2, double F1, double x);

/**
 * Gottfried sum rule (flavor asymmetry test):
 *
 *   S_G = ∫_0^1 [F_2^p(x) - F_2^n(x)] dx / x
 *       = (1/3) ∫_0^1 [u_v(x) - d_v(x)] dx + (2/3) ∫_0^1 [ū(x) - d̄(x)] dx
 *
 * Naive expectation: S_G = 1/3 (if ū = d̄)
 * NMC measurement (1991): S_G ≈ 0.235 ± 0.026
 *   → strong evidence for flavor asymmetry in the nucleon sea (d̄ > ū)
 *
 * Returns the Gottfried integral contribution from a measured F_2 diff.
 */
double gottfried_integrand(double F2p, double F2n, double x);

/* ─── L3: Parton Distribution Functions (PDFs) ───────────────────────── */

/**
 * Simple valence quark parameterization:
 *
 *   x u_v(x) = A_u x^{α_u} (1-x)^{β_u}
 *   x d_v(x) = A_d x^{α_d} (1-x)^{β_d}
 *
 * Normalization: ∫_0^1 u_v(x) dx = 2, ∫_0^1 d_v(x) dx = 1
 *
 * Typical values (low scale, Q^2 ~ few GeV^2):
 *   α_u ≈ α_d ≈ 0.5, β_u ≈ β_d ≈ 3-4
 */

/**
 * Compute the valence PDF x*q_v(x) at a given x.
 *
 * x: Bjorken x
 * A: normalization constant
 * alpha: low-x exponent
 * beta: high-x exponent
 */
double valence_pdf(double x, double A, double alpha, double beta);

/**
 * Sea quark parameterization (simple model):
 *
 *   x S(x) = A_S x^{α_S} (1-x)^{β_S}
 */
double sea_pdf(double x, double A_S, double alpha_S, double beta_S);

/**
 * Gluon PDF simple parameterization:
 *
 *   x g(x) = A_g x^{α_g} (1-x)^{β_g}
 *
 * The gluon dominates at low x: α_g < 0 at small scales.
 */
double gluon_pdf(double x, double A_g, double alpha_g, double beta_g);

/**
 * Compute the momentum sum rule check:
 *
 *   ∫_0^1 [Σ_q (x q(x) + x q̄(x)) + x g(x)] dx = 1
 *
 * for a given set of PDF parameters. Uses Simpson rule integration.
 * n_points: number of integration points (must be even, > 10)
 *
 * Returns the sum (should be ~1.0 if PDFs are properly normalized).
 */
double momentum_sum_rule(int n_flavors,
                         const double A_val[], const double alpha_val[],
                         const double beta_val[],
                         const double A_sea[], const double alpha_sea[],
                         const double beta_sea[],
                         double A_g, double alpha_g, double beta_g,
                         int n_points);

/* ─── L4: DGLAP Evolution ────────────────────────────────────────────── */

/**
 * DGLAP (Dokshitzer-Gribov-Lipatov-Altarelli-Parisi) evolution at leading order.
 *
 * The evolution equation for the singlet quark distribution Σ(x,Q^2)
 * and gluon distribution g(x,Q^2):
 *
 *   d/d ln Q^2 ( Σ )  = α_s/(2π) ( P_qq  P_qg ) ⊗ ( Σ )
 *   d/d ln Q^2 ( g )             ( P_gq  P_gg )    ( g )
 *
 * where ⊗ denotes the Mellin convolution:
 *   (P ⊗ f)(x) = ∫_x^1 (dy/y) P(y) f(x/y)
 *
 * LO splitting functions (for x < 1):
 *   P_qq(x) = (4/3) (1+x^2)/(1-x)_+
 *   P_qg(x) = (1/2) [x^2 + (1-x)^2]
 *   P_gq(x) = (4/3) [1 + (1-x)^2] / x
 *   P_gg(x) = 6 [ x/(1-x)_+ + (1-x)/x + x(1-x) ] + (33-2N_f)/6 δ(1-x)
 */

/**
 * Compute the LO quark-quark splitting function P_qq(x).
 *
 * This gives the probability that a quark with momentum fraction y
 * radiates a gluon and becomes a quark with momentum fraction x,
 * where the emitted gluon carries fraction y-x.
 *
 * The "+" prescription regulates the singularity at x→1.
 */
double dglap_P_qq_LO(double x);

/**
 * Compute the LO quark-gluon splitting function P_qg(x).
 *
 * Probability that a gluon splits into a qq̄ pair.
 */
double dglap_P_qg_LO(double x);

/**
 * Compute the LO gluon-quark splitting function P_gq(x).
 */
double dglap_P_gq_LO(double x);

/**
 * Compute the LO gluon-gluon splitting function P_gg(x).
 * Excluding the δ(1-x) term (handled separately).
 */
double dglap_P_gg_LO(double x);

/**
 * Perform one step of DGLAP evolution on a grid in x.
 *
 * Q2_initial, Q2_final: initial and final scales
 * n_flavors: number of active flavors
 * n_x: number of x-grid points
 * x_grid: logarithmically spaced x values
 * Sigma_in, g_in: input singlet quark and gluon distributions
 * Sigma_out, g_out: evolved distributions at Q2_final
 * alpha_s_evol: α_s at the evolution scale (geometric mean)
 *
 * Uses Euler step for simplicity. Returns 0 on success.
 */
int dglap_evolve_step(int n_flavors, int n_x, const double *x_grid,
                      const double *Sigma_in, const double *g_in,
                      double *Sigma_out, double *g_out,
                      double dlnQ2, double alpha_s);

#endif /* MINI_HADRON_STRUCTURE_HADRON_STRUCTURE_H */
