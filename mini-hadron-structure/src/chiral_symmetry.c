/**
 * chiral_symmetry.c — Chiral Symmetry, PCAC, and Chiral Perturbation Theory
 *
 * Implements:
 *   - Chiral symmetry group structure
 *   - Chiral condensate and GMOR relation
 *   - Leading-order chiral Lagrangian (O(p^2))
 *   - Pion-pion scattering amplitudes
 *   - Goldberger-Treiman relation
 *   - Nucleon sigma term
 *
 * Reference: Gell-Mann, Oakes, Renner (1968),
 *            Weinberg (1968, 1979),
 *            Gasser & Leutwyler (1984, 1985),
 *            Scherer & Schindler (2012)
 */

#include "chiral_symmetry.h"
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─────────────────────────────────────────────────────────────────────
 * L1: Chiral Group Counting
 * ───────────────────────────────────────────────────────────────────── */

int chiral_n_goldstone_bosons(int n_flavors)
{
    /* Spontaneous breaking pattern:
     *   SU(N_f)_L × SU(N_f)_R → SU(N_f)_V
     *
     * Number of broken generators:
     *   N_GB = dim(SU(N_f)×SU(N_f)) - dim(SU(N_f))
     *        = 2(N_f^2 - 1) - (N_f^2 - 1)
     *        = N_f^2 - 1
     *
     * N_f=2: N_GB = 3 (π^±, π^0)
     * N_f=3: N_GB = 8 (π, K, η)
     */
    return n_flavors * n_flavors - 1;
}

int su_N_dimension(int N)
{
    /* dim(SU(N)) = N^2 - 1 */
    return N * N - 1;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: Chiral Condensate
 * ───────────────────────────────────────────────────────────────────── */

double chiral_condensate_chiral_limit_GeV3(void)
{
    /* In the chiral limit (m_q = 0), the QCD vacuum has a non-zero
     * quark condensate:
     *
     *   <0|q̄q|0> ≈ -(225 MeV)^3 ≈ -0.0114 GeV^3
     *
     * The negative sign indicates the condensate breaks chiral symmetry.
     * This is the order parameter for spontaneous χSB.
     */
    return -0.0114;  /* GeV^3 */
}

double chiral_condensate_GeV3(double m_q_GeV)
{
    /* With finite quark masses, the condensate is slightly enhanced:
     *
     *   <q̄q>_{m_q} ≈ <q̄q>_{m_q=0} * (1 + c * m_q / Λ_χ)
     *
     * where Λ_χ ≈ 1 GeV is the chiral symmetry breaking scale.
     */
    double condensate0 = chiral_condensate_chiral_limit_GeV3();
    double c = 0.5;  /* phenomenological coefficient */
    double Lambda_chi = 1.0;  /* GeV */

    return condensate0 * (1.0 + c * m_q_GeV / Lambda_chi);
}

/* ─────────────────────────────────────────────────────────────────────
 * L4: GMOR Relations (Gell-Mann–Oakes–Renner)
 * ───────────────────────────────────────────────────────────────────── */

double gmor_pion_mass_GeV(double m_u_GeV, double m_d_GeV,
                           double B0_GeV)
{
    /* GMOR relation for the pion:
     *
     *   m_π^2 f_π^2 = -(m_u + m_d) <0|q̄q|0> + O(m_q^2)
     *
     * Equivalent form:
     *   m_π^2 = 2 B_0 m_l
     *
     * where m_l = (m_u + m_d)/2 and B_0 = -<0|q̄q|0> / f_0^2.
     */
    double m_l_GeV = (m_u_GeV + m_d_GeV) / 2.0;
    double m_pi_sq = 2.0 * B0_GeV * m_l_GeV;
    if (m_pi_sq < 0.0) return 0.0;
    return sqrt(m_pi_sq);
}

double gmor_kaon_mass_GeV(double m_s_GeV, double m_l_GeV, double B0_GeV)
{
    /* GMOR for the kaon:
     *
     *   m_K^2 = B_0 (m_s + m_l)
     */
    double m_K_sq = B0_GeV * (m_s_GeV + m_l_GeV);
    if (m_K_sq < 0.0) return 0.0;
    return sqrt(m_K_sq);
}

double gmor_eta_mass_GeV(double m_l_GeV, double m_s_GeV, double B0_GeV)
{
    /* GMOR for the eta meson in SU(3):
     *
     *   m_η^2 = (B_0/3) (m_l + 4 m_s)
     *
     * This comes from diagonalizing the η-η' mass matrix in SU(3) ChPT.
     * The η' is massive due to the U(1)_A anomaly (~958 MeV).
     */
    double m_eta_sq = (B0_GeV / 3.0) * (m_l_GeV + 4.0 * m_s_GeV);
    if (m_eta_sq < 0.0) return 0.0;
    return sqrt(m_eta_sq);
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: Chiral Lagrangian at O(p^2)
 * ───────────────────────────────────────────────────────────────────── */

int chiral_field_u2(const double pi[3], double f0_GeV,
                    double U_re[4], double U_im[4])
{
    /* Construct U = exp(i τ_a π_a / f_0) ∈ SU(2)
     *
     * For SU(2), we can use the closed form:
     *
     *   U = cos(π/f_0) I + i (τ·π̂) sin(π/f_0)
     *
     * where π = |π| = sqrt(π_1^2 + π_2^2 + π_3^2),
     * π̂_a = π_a / π is the unit vector in isospin space,
     * and τ_a are the Pauli matrices.
     */

    if (!pi || !U_re || !U_im) return -1;
    if (f0_GeV <= 0.0) return -1;

    double pi_abs = sqrt(pi[0] * pi[0] + pi[1] * pi[1] + pi[2] * pi[2]);
    double theta = pi_abs / f0_GeV;

    double cos_t = cos(theta);
    double sin_t = (pi_abs > 1e-15) ? sin(theta) / pi_abs : 1.0 / f0_GeV;

    /* U = cos(θ) I + i sin(θ) (τ_a π_a / π_abs)
     *   = cos(θ) I + i sin_t (τ_a π_a)
     *
     * Explicitly:
     *   U = [[cos_t + i sin_t π_3,  i sin_t (π_1 - iπ_2)],
     *        [i sin_t (π_1 + iπ_2), cos_t - i sin_t π_3]]
     */

    U_re[0] = cos_t;                    /* U_{11} real */
    U_im[0] = sin_t * pi[2];           /* U_{11} imag = π_3 * sin_t */
    U_re[1] = 0.0;                     /* U_{12} real */
    U_im[1] = sin_t * pi[0];           /* U_{12} imag = π_1 * sin_t (neglecting iπ2 for now) */
    /* Actually U_{12} = i sin_t (π_1 - iπ_2) = sin_t π_2 + i sin_t π_1 */
    U_re[1] = sin_t * pi[1];           /* U_{12} real part from -i*iπ_2 = π_2 */
    U_im[1] = sin_t * pi[0];           /* U_{12} imag part from i*π_1 */

    U_re[2] = -sin_t * pi[1];          /* U_{21} real = -π_2 (from π_1 + iπ_2 → i*+iπ_2 = -π_2) */
    /* Let me recompute. U_{21} = i sin_t (π_1 + iπ_2) = -sin_t π_2 + i sin_t π_1 */
    U_re[2] = -sin_t * pi[1];
    U_im[2] = sin_t * pi[0];

    U_re[3] = cos_t;                    /* U_{22} real */
    U_im[3] = -sin_t * pi[2];          /* U_{22} imag = -π_3 * sin_t */

    return 0;
}

double chiral_lagrangian_kinetic_O_p2(const double dU_dxmu_re[4][4],
                                       const double dU_dxmu_im[4][4],
                                       double f0_GeV)
{
    /* L_kin = (f_0^2/4) Tr[∂_μ U ∂^μ U^†]
     *
     * = (f_0^2/4) Σ_μ Tr[(∂_μ U) (∂^μ U^†)]
     *
     * In Minkowski space, ∂^μ = g^{μν} ∂_ν with g = diag(+1, -1, -1, -1).
     *
     * Tr[(∂_μ U)(∂^μ U^†)] — when expanded, each ∂_μ U is a 2×2 matrix.
     *
     * We compute for a single spacetime derivative dU_μ = dU/dx^μ.
     * The trace: Tr[dU_μ dU^{μ†}] = Σ_{ij} (dU_μ)_{ij} (dU^{μ†})_{ji}.
     */

    if (!dU_dxmu_re || !dU_dxmu_im) return 0.0;

    /* g^{μν}: μ=0 (time, +1), μ=1,2,3 (space, -1) */
    double metric[4] = {1.0, -1.0, -1.0, -1.0};
    double trace_sum = 0.0;

    for (int mu = 0; mu < 4; mu++) {
        /* dU_μ is a 2×2 complex matrix */
        /* dU^{μ†} = g^{μμ} (dU_μ)^† (since metric is diagonal) */
        double g_mm = metric[mu];

        /* Compute Tr[dU_μ (dU_μ)^†] = Σ_{i,j} |(dU_μ)_{ij}|^2 */
        double tr_per_mu = 0.0;
        for (int i = 0; i < 4; i++) {
            double re = dU_dxmu_re[mu][i];
            double im = dU_dxmu_im[mu][i];
            tr_per_mu += re * re + im * im;
        }

        trace_sum += g_mm * tr_per_mu;
    }

    return (f0_GeV * f0_GeV / 4.0) * trace_sum;
}

double chiral_lagrangian_mass_O_p2(double m_u_GeV, double m_d_GeV,
                                    double f0_GeV, double B0_GeV,
                                    const double U_re[4], const double U_im[4])
{
    /* L_mass = (f_0^2 B_0/2) Tr[M_q (U + U^†)]
     *
     * where M_q = diag(m_u, m_d).
     *
     * U + U^† = 2 Re(U) (since U is unitary, U^† = U^{-1}).
     *
     * Tr[M_q * 2 Re(U)] = 2 [m_u * Re(U_{11}) + m_d * Re(U_{22})]
     */

    if (!U_re || !U_im) return 0.0;

    double trace_mass = m_u_GeV * U_re[0] + m_d_GeV * U_re[3];
    return f0_GeV * f0_GeV * B0_GeV * trace_mass;
}

/* ─────────────────────────────────────────────────────────────────────
 * L4: PCAC and Goldberger-Treiman
 * ───────────────────────────────────────────────────────────────────── */

double pcac_divergence_GeV3(double f_pi_GeV, double m_pi_GeV, double pi_a)
{
    /* Operator PCAC:
     *
     *   ∂^μ A_μ^a(x) = f_π m_π^2 π^a(x)
     *
     * This relates the divergence of the axial current to the
     * pion field. It is "partial" because the current is exactly
     * conserved only in the chiral limit (m_π^2 = 0).
     */
    return f_pi_GeV * m_pi_GeV * m_pi_GeV * pi_a;
}

double goldberger_treiman_g_piNN(double gA, double MN_GeV, double fpi_GeV)
{
    /* Goldberger-Treiman relation:
     *
     *   g_πNN = g_A M_N / f_π
     *
     * Predicted g_πNN ≈ 1.26 * 0.938 / 0.0922 ≈ 12.8
     * Experimental: g_πNN ≈ 13.0-13.5
     *
     * Accuracy at ~2-5% level, consistent with χSB corrections
     * of order (m_π/Λ_χ)^2.
     */
    if (fpi_GeV <= 0.0) return 0.0;
    return gA * MN_GeV / fpi_GeV;
}

double goldberger_treiman_test(double gA, double MN_GeV,
                                double gpiNN, double fpi_GeV)
{
    /* Relative deviation: |g_A M_N - g_πNN f_π| / |g_A M_N| */
    double lhs = gA * MN_GeV;
    double rhs = gpiNN * fpi_GeV;
    if (fabs(lhs) < 1e-15) return 0.0;
    return fabs(lhs - rhs) / fabs(lhs);
}

/* ─────────────────────────────────────────────────────────────────────
 * L6: ππ Scattering Amplitudes at O(p^2)
 * ───────────────────────────────────────────────────────────────────── */

double pipi_scattering_amplitude_LO(double s_GeV2, double t_GeV2,
                                     double u_GeV2, double mpi_GeV,
                                     double fpi_GeV,
                                     int a, int b, int c, int d)
{
    /* ππ scattering at O(p^2) in SU(2) ChPT:
     *
     * A^{abcd} = (1/f_π^2) [ (s - m_π^2) δ^{ab} δ^{cd}
     *                      + (t - m_π^2) δ^{ac} δ^{bd}
     *                      + (u - m_π^2) δ^{ad} δ^{bc} ]
     *
     * where a,b,c,d ∈ {1,2,3} are isospin indices.
     *
     * This is the Weinberg low-energy theorem prediction.
     */

    if (fpi_GeV <= 0.0) return 0.0;
    double fpi_sq = fpi_GeV * fpi_GeV;

    double amplitude = 0.0;

    /* δ^{ab} δ^{cd} * (s - m_π^2) */
    if (a == b && c == d)
        amplitude += (s_GeV2 - mpi_GeV * mpi_GeV);
    else if (a == b || c == d)
        amplitude += 0.0; /* zero if either delta is zero */

    /* δ^{ac} δ^{bd} * (t - m_π^2) */
    if (a == c && b == d)
        amplitude += (t_GeV2 - mpi_GeV * mpi_GeV);

    /* δ^{ad} δ^{bc} * (u - m_π^2) */
    if (a == d && b == c)
        amplitude += (u_GeV2 - mpi_GeV * mpi_GeV);

    return amplitude / fpi_sq;
}

double pipi_scattering_length_I0_LO(double mpi_GeV, double fpi_GeV)
{
    /* Weinberg's prediction for the I=0 S-wave scattering length:
     *
     *   a_0^0 = 7 m_π^2 / (32 π f_π^2) ≈ 0.16 m_π^{-1}
     *
     * Numerically: a_0^0 ≈ 0.22 (in units of m_π^{-1})
     *
     * Experimental: a_0^0 ≈ 0.220 ± 0.005 (NA48/2, 2009)
     */
    if (fpi_GeV <= 0.0) return 0.0;
    return 7.0 * mpi_GeV * mpi_GeV / (32.0 * M_PI * fpi_GeV * fpi_GeV);
}

double pipi_scattering_length_I2_LO(double mpi_GeV, double fpi_GeV)
{
    /* I=2 S-wave scattering length:
     *
     *   a_0^2 = -m_π^2 / (16 π f_π^2) ≈ -0.044 m_π^{-1}
     *
     * Experimental: a_0^2 ≈ -0.0444 ± 0.0010
     */
    if (fpi_GeV <= 0.0) return 0.0;
    return -mpi_GeV * mpi_GeV / (16.0 * M_PI * fpi_GeV * fpi_GeV);
}

double pipi_isospin_amplitude_threshold(int I, double mpi_GeV, double fpi_GeV)
{
    /* Threshold amplitudes for ππ → ππ in definite isospin channels.
     *
     * At threshold: s = 4m_π^2, t = u = 0.
     *
     * T^0(s_thr) = (2s - m_π^2)/f_π^2 = 7 m_π^2 / f_π^2
     * T^1(s_thr) = (t - u)/f_π^2 = 0
     * T^2(s_thr) = -(s - 2m_π^2)/f_π^2 = -2 m_π^2 / f_π^2
     */

    double s_thr = 4.0 * mpi_GeV * mpi_GeV;
    double fpi_sq = fpi_GeV * fpi_GeV;

    switch (I) {
        case 0:
            return (2.0 * s_thr - mpi_GeV * mpi_GeV) / fpi_sq;
        case 1:
            return 0.0;  /* vanishes at threshold */
        case 2:
            return -(s_thr - 2.0 * mpi_GeV * mpi_GeV) / fpi_sq;
        default:
            return 0.0;
    }
}

double gmo_pseudoscalar_check(double mpi_GeV, double mK_GeV, double meta_GeV)
{
    /* Gell-Mann–Okubo relation for pseudoscalar meson masses squared:
     *
     *   3 m_η^2 + m_π^2 - 4 m_K^2 = 0
     *
     * This relation is well satisfied experimentally:
     *   3(0.547^2) + 0.135^2 - 4(0.494^2) ≈ 0.898 - 0.975 ≈ -0.077
     *
     * The small deviation is due to η-η' mixing and
     * SU(3) breaking effects (m_s ≠ m_{u,d}).
     */

    return 3.0 * meta_GeV * meta_GeV
         + mpi_GeV * mpi_GeV
         - 4.0 * mK_GeV * mK_GeV;
}

/* ─────────────────────────────────────────────────────────────────────
 * L7: Nucleon Sigma Term and Strangeness Content
 * ───────────────────────────────────────────────────────────────────── */

double nucleon_sigma_term_GeV(double fpi_GeV, double mpi_GeV, double c1_GeVinv)
{
    /* The πN sigma term from ChPT at O(p^2) + O(p^3):
     *
     *   σ_πN = -4 c_1 m_π^2
     *
     * where c_1 is a LEC (low-energy constant) of the πN Lagrangian.
     * f_π is provided for consistency with the full ChPT expression.
     *
     * Typical value: c_1 ≈ -0.9 GeV^{-1}
     * → σ_πN ≈ -4(-0.9)(0.139)^2 ≈ 0.069 GeV = 69 MeV
     */
    (void)fpi_GeV;  /* provided for full ChPT consistency */

    if (!c1_GeVinv) return 0.0;
    return -4.0 * c1_GeVinv * mpi_GeV * mpi_GeV;
}

double strangeness_content_y(double sigma_piN_GeV, double sigma0_GeV)
{
    /* Strangeness content of the nucleon:
     *
     *   y = 2 <N| s̄s |N> / <N| ūu + d̄d |N>
     *
     * Related to sigma terms:
     *
     *   σ_πN = m_l <N| ūu + d̄d |N>
     *   σ_s  = m_s <N| s̄s |N>
     *
     * The total nucleon mass shift from explicit χSB:
     *
     *   M_N = M_N^0 + σ_πN + σ_s
     *
     * Define σ_0 = m_l <N| ūu + d̄d - 2 s̄s |N>
     *            = σ_πN - 2(m_l/m_s) σ_s
     *
     * Then:
     *   y = 1 - σ_0 / σ_πN
     *
     * If y = 0 (no strangeness in the nucleon):
     *   σ_πN = σ_0
     *
     * Lattice QCD + phenomenology suggest y ≈ 0.1 - 0.2,
     * indicating a modest but non-zero strange quark content.
     */

    if (sigma_piN_GeV <= 0.0) return 0.0;
    return 1.0 - sigma0_GeV / sigma_piN_GeV;
}
