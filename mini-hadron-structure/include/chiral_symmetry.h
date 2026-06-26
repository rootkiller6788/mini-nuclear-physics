#ifndef MINI_HADRON_STRUCTURE_CHIRAL_SYMMETRY_H
#define MINI_HADRON_STRUCTURE_CHIRAL_SYMMETRY_H

/**
 * chiral_symmetry.h — Chiral Symmetry, PCAC, and Chiral Perturbation Theory
 *
 * Reference: Gell-Mann & Lévy (1960) NC 16, 705 "The axial vector current in beta decay",
 *            Gell-Mann, Oakes, Renner (1968) PR 175, 2195 "Behavior of current divergences under SU(3)×SU(3)",
 *            Weinberg (1968) PR 166, 1568 "Nonlinear realizations of chiral symmetry",
 *            Gasser & Leutwyler (1984) Ann. Phys. 158, 142 "Chiral perturbation theory to one loop",
 *            Gasser & Leutwyler (1985) NP B250, 465 "Chiral perturbation theory: expansions in the mass",
 *            Scherer & Schindler "A Primer for Chiral Perturbation Theory" (2012)
 *
 * Knowledge coverage:
 *   L1: Chiral symmetry group definitions
 *   L2: Spontaneous chiral symmetry breaking (χSB)
 *   L3: Nonlinear sigma model, chiral Lagrangian at O(p^2)
 *   L4: PCAC, GMOR relation, Goldstone theorem
 *   L5: ChPT amplitudes at tree level
 *   L6: Pion-pion scattering at threshold
 */

#include <stddef.h>

/* ─── L1: Chiral Symmetry Parameters ─────────────────────────────────── */

/* Pion decay constant in GeV (physical value: f_π ≈ 92.2 MeV) */
#define CHIRAL_FPI_GEV      0.0922

/* Pion decay constant in the chiral limit */
#define CHIRAL_F0_GEV       0.0860

/* Chiral condensate in the chiral limit (GeV^3) */
#define CHIRAL_CONDENSATE_GEV3   (-(0.225*0.225*0.225))

/* B_0 parameter: B_0 = -<0|q̄q|0> / f_0^2 (GeV) */
#define CHIRAL_B0_GEV        2.6

/* Average light quark mass (m_u + m_d)/2 at μ = 2 GeV (GeV) */
#define CHIRAL_M_LIGHT_GEV   0.00345

/* Strange quark mass at μ = 2 GeV (GeV) */
#define CHIRAL_M_STRANGE_GEV 0.0934

/* ─── L1: SU(N_f) Chiral Group ───────────────────────────────────────── */

/**
 * Chiral symmetry group for N_f massless quark flavors:
 *
 *   G = SU(N_f)_L × SU(N_f)_R × U(1)_V × U(1)_A
 *
 * The U(1)_A is broken by the axial anomaly (instanton effects).
 * The U(1)_V corresponds to baryon number conservation.
 *
 * For N_f = 2 (u, d only): G = SU(2)_L × SU(2)_R ≅ O(4)
 * The order parameter is the chiral condensate <q̄q> = <q̄_L q_R + q̄_R q_L>.
 *
 * Spontaneous breaking: SU(N_f)_L × SU(N_f)_R → SU(N_f)_V
 * Number of Goldstone bosons: N_f^2 - 1 = 3 for N_f=2 (pions),
 *                                      8 for N_f=3 (π, K, η).
 */

/**
 * Number of Goldstone bosons for N_f light flavors.
 * N_GB = N_f^2 - 1
 */
int chiral_n_goldstone_bosons(int n_flavors);

/**
 * SU(N_f) group dimension.
 * dim(SU(N)) = N^2 - 1
 */
int su_N_dimension(int N);

/* ─── L2: Spontaneous Chiral Symmetry Breaking ───────────────────────── */

/**
 * Quark condensate order parameter.
 *
 * In the chiral limit (m_q → 0), the QCD vacuum has a non-zero
 * expectation value:
 *
 *   <0|q̄q|0> = -(250 MeV)^3 ≈ -0.0156 GeV^3
 *
 * This signals spontaneous χSB.
 *
 * With finite quark masses, the condensate is modified:
 *   <0|q̄q|0>_{m_q} = <0|q̄q|0>_{m_q=0} * (1 - c * m_q/Λ_QCD + ...)
 *
 * Returns condensate in GeV^3 (negative value).
 */
double chiral_condensate_GeV3(double m_q_GeV);

/**
 * Quark condensate in the chiral limit (m_q → 0).
 * Returns negative value in GeV^3.
 */
double chiral_condensate_chiral_limit_GeV3(void);

/**
 * Compute the pion mass from the GMOR relation.
 *
 * Gell-Mann–Oakes–Renner (GMOR) relation:
 *
 *   m_π^2 f_π^2 = -(m_u + m_d) <0|q̄q|0>  + O(m_q^2)
 *
 * Or equivalently:
 *   m_π^2 = 2 B_0 m_l
 *
 * where m_l = (m_u + m_d)/2 is the average light quark mass,
 * and B_0 = -<0|q̄q|0>/f_0^2.
 *
 * Returns m_π in GeV.
 */
double gmor_pion_mass_GeV(double m_u_GeV, double m_d_GeV,
                           double B0_GeV);

/**
 * Compute the kaon mass from the GMOR relation (SU(3) version).
 *
 *   m_K^2 f_K^2 = -(m_s + m_u/d) <0|q̄q|0>_{s} + ...
 *
 *   m_K^2 = B_0 (m_s + m_l)
 */
double gmor_kaon_mass_GeV(double m_s_GeV, double m_l_GeV, double B0_GeV);

/**
 * Compute the eta mass from the GMOR relation.
 *
 * In SU(3):
 *   m_η^2 = (B_0/3) (m_l + 4 m_s)
 *
 * This arises from the diagonalization of the η-η' mass matrix
 * including the U(1)_A anomaly contribution.
 */
double gmor_eta_mass_GeV(double m_l_GeV, double m_s_GeV, double B0_GeV);

/* ─── L3: Chiral Lagrangian at O(p^2) ───────────────────────────────── */

/**
 * Leading-order (O(p^2)) chiral Lagrangian for SU(2) (pions only):
 *
 *   L_2 = (f_0^2/4) Tr[∂_μ U ∂^μ U^†] + (f_0^2 B_0/2) Tr[M_q (U + U^†)]
 *
 * where U = exp(i τ·π / f_0) ∈ SU(2) is the nonlinear realization
 * of the Goldstone bosons, and M_q = diag(m_u, m_d) is the quark mass matrix.
 *
 * The nonlinear sigma model field U(x) encodes the pion fields.
 */

/**
 * Construct the SU(2) chiral field U from pion fields.
 *
 *   U = exp(i τ_a π_a / f_0)
 *
 * where τ_a are the Pauli matrices (generators of SU(2)).
 *
 * pi_a: array of 3 pion fields (π_1, π_2, π_3) in GeV
 *        π^± = (π_1 ∓ iπ_2)/√2, π^0 = π_3
 * f0: pion decay constant in chiral limit (GeV)
 *
 * U_out: 2×2 complex matrix, output
 *   U_out[2*i + j] = U_{ij} for i,j ∈ {0,1}
 *
 * Returns 0 on success.
 */
int chiral_field_u2(const double pi[3], double f0_GeV,
                    double U_re[4], double U_im[4]);

/**
 * Compute the kinetic term of the O(p^2) chiral Lagrangian:
 *
 *   L_kin = (f_0^2/4) Tr[∂_μ U ∂^μ U^†]
 *
 * dU_dxmu_re, dU_dxmu_im: derivatives of U w.r.t. x^μ (4-vector of 2×2 matrices)
 *
 * Returns L_kin in GeV^4.
 */
double chiral_lagrangian_kinetic_O_p2(const double dU_dxmu_re[4][4],
                                       const double dU_dxmu_im[4][4],
                                       double f0_GeV);

/**
 * Compute the mass term of the O(p^2) chiral Lagrangian:
 *
 *   L_mass = (f_0^2 B_0/2) Tr[M_q (U + U^†)]
 *
 * M_q: quark mass matrix (diagonal 2×2 for SU(2))
 * m_u_GeV, m_d_GeV: up and down quark masses
 *
 * Returns L_mass in GeV^4.
 */
double chiral_lagrangian_mass_O_p2(double m_u_GeV, double m_d_GeV,
                                    double f0_GeV, double B0_GeV,
                                    const double U_re[4], const double U_im[4]);

/* ─── L4: PCAC (Partial Conservation of Axial Current) ───────────────── */

/**
 * Compute the axial current divergence from PCAC:
 *
 *   ∂^μ A_μ^a = f_π m_π^2 π^a
 *
 * This is the operator PCAC relation. The axial current is
 * partially conserved — its divergence is proportional to the
 * pion mass squared (hence "partial" conservation).
 *
 * f_pi_GeV: pion decay constant
 * m_pi_GeV: pion mass
 * pi_a: pion field value
 *
 * Returns ∂·A in GeV^3.
 */
double pcac_divergence_GeV3(double f_pi_GeV, double m_pi_GeV, double pi_a);

/**
 * Compute the pion decay constant from the axial current
 * matrix element between vacuum and one-pion state:
 *
 *   <0|A_μ^a(0)|π^b(p)> = i p_μ f_π δ^{ab}
 *
 * This defines f_π (and allows us to compute it on the lattice).
 */

/**
 * Goldberger-Treiman relation:
 *
 *   g_A M_N = g_πNN f_π
 *
 * relating the axial coupling g_A, nucleon mass M_N,
 * pion-nucleon coupling g_πNN, and pion decay constant f_π.
 *
 * Returns the predicted g_πNN.
 */
double goldberger_treiman_g_piNN(double gA, double MN_GeV, double fpi_GeV);

/**
 * Verify the Goldberger-Treiman relation:
 * Returns |g_A M_N - g_πNN f_π| / (g_A M_N) as a relative deviation.
 * Should be ~0.02 (2% accuracy of the GT relation at tree level).
 */
double goldberger_treiman_test(double gA, double MN_GeV,
                                double gpiNN, double fpi_GeV);

/* ─── L6: ChPT Amplitudes ────────────────────────────────────────────── */

/**
 * Compute the pion-pion scattering amplitude at O(p^2) in ChPT.
 *
 * For π^a(p_1) π^b(p_2) → π^c(p_3) π^d(p_4):
 *
 *   A^{abcd} = (s - m_π^2)/f_π^2 δ^{ab}δ^{cd}
 *            + (t - m_π^2)/f_π^2 δ^{ac}δ^{bd}
 *            + (u - m_π^2)/f_π^2 δ^{ad}δ^{bc}
 *
 * s = (p_1 + p_2)^2, t = (p_1 - p_3)^2, u = (p_1 - p_4)^2
 * Mandelstam variables.
 *
 * Returns the amplitude (dimensionless at this order).
 */
double pipi_scattering_amplitude_LO(double s_GeV2, double t_GeV2,
                                     double u_GeV2, double mpi_GeV,
                                     double fpi_GeV,
                                     int a, int b, int c, int d);

/**
 * Compute the isospin decomposition of ππ scattering.
 *
 * For I=0 (attractive), I=1 (repulsive at low energy), I=2 (weakly attractive).
 *
 * The scattering lengths in ChPT at O(p^2):
 *   a_0^0 = 7 m_π^2 / (32 π f_π^2)   (I=0, S-wave)
 *   a_0^2 = -m_π^2 / (16 π f_π^2)    (I=2, S-wave)
 */
double pipi_scattering_length_I0_LO(double mpi_GeV, double fpi_GeV);
double pipi_scattering_length_I2_LO(double mpi_GeV, double fpi_GeV);

/**
 * Compute the s-wave isospin amplitudes T^I(s) = 32π Σ (2l+1) P_l(cos θ) a_l^I.
 *
 * At threshold (s = 4m_π^2, t = 0, u = 0), the O(p^2) amplitudes are:
 *   T^0 = (2s - m_π^2)/f_π^2
 *   T^1 = (t - u)/f_π^2 = 0 at threshold
 *   T^2 = -(s - 2m_π^2)/f_π^2
 */
double pipi_isospin_amplitude_threshold(int I, double mpi_GeV, double fpi_GeV);

/**
 * Gell-Mann–Okubo mass formula for pseudoscalar mesons in SU(3) ChPT:
 *
 *   m_π^2 = 2 B_0 m_l
 *   m_K^2 = B_0 (m_s + m_l)
 *   m_η^2 = (2/3) B_0 (m_l + 2 m_s)
 *
 * This yields the GMO relation:
 *   3 m_η^2 + m_π^2 - 4 m_K^2 = 0
 *
 * Returns the GMO combination (should be ~0).
 */
double gmo_pseudoscalar_check(double mpi_GeV, double mK_GeV, double meta_GeV);

/**
 * Compute the nucleon sigma term from the Feynman-Hellmann theorem:
 *
 *   σ_πN = m_l <N| ūu + d̄d |N> = m_l ∂M_N/∂m_l
 *
 * This measures the contribution of the light quark masses to the
 * nucleon mass, i.e., the explicit chiral symmetry breaking in the nucleon.
 *
 * Typical value: σ_πN ≈ 45-60 MeV.
 *
 * fpi_GeV: pion decay constant
 * mpi_GeV: pion mass
 * c1: low-energy constant from πN scattering (GeV^-1)
 *
 * Returns σ_πN in GeV.
 */
double nucleon_sigma_term_GeV(double fpi_GeV, double mpi_GeV, double c1_GeVinv);

/**
 * Compute the strangeness content of the nucleon:
 *
 *   y = 2 <N| s̄s |N> / <N| ūu + d̄d |N>
 *
 * y = 0 → no strange quarks in the proton
 * y > 0 → "strange sea" in the proton
 *
 * Related to the sigma term by:
 *   σ_πN = σ_0 / (1 - y/2)
 *
 * where σ_0 is the sigma term in the absence of strange quarks.
 */
double strangeness_content_y(double sigma_piN_GeV, double sigma0_GeV);

#endif /* MINI_HADRON_STRUCTURE_CHIRAL_SYMMETRY_H */
