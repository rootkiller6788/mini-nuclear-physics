/**
 * quark_model.c — Constituent Quark Model, SU(3) Flavor, Mass Formulas
 *
 * Implements:
 *   - Quark property tables
 *   - Gell-Mann matrix algebra (SU(3) generators)
 *   - Baryon/meson mass formulas (Gell-Mann–Okubo, Coleman-Glashow)
 *   - Magnetic moment predictions
 *   - Color singlet checks
 *
 * Reference: Griffiths (2008) Ch.5, Close (1979),
 *            Gell-Mann (1964), De Rujula, Georgi, Glashow (1975)
 */

#include "quark_model.h"
#include <math.h>
#include <stdio.h>

/* ─────────────────────────────────────────────────────────────────────
 * L1: Quark Properties
 * ───────────────────────────────────────────────────────────────────── */

double quark_charge_e(QuarkFlavor flavor)
{
    switch (flavor) {
        case QUARK_UP:    return  2.0 / 3.0;
        case QUARK_DOWN:  return -1.0 / 3.0;
        case QUARK_STRANGE: return -1.0 / 3.0;
        case QUARK_CHARM: return  2.0 / 3.0;
        case QUARK_BOTTOM: return -1.0 / 3.0;
        case QUARK_TOP:   return  2.0 / 3.0;
        default:          return  0.0;
    }
}

double quark_constituent_mass_GeV(QuarkFlavor flavor)
{
    switch (flavor) {
        case QUARK_UP:      return CQM_MASS_UP_GEV;
        case QUARK_DOWN:    return CQM_MASS_DOWN_GEV;
        case QUARK_STRANGE: return CQM_MASS_STRANGE_GEV;
        case QUARK_CHARM:   return CQM_MASS_CHARM_GEV;
        case QUARK_BOTTOM:  return CQM_MASS_BOTTOM_GEV;
        case QUARK_TOP:     return CQM_MASS_TOP_GEV;
        default:            return 0.0;
    }
}

double quark_current_mass_GeV(QuarkFlavor flavor)
{
    switch (flavor) {
        case QUARK_UP:      return CURRENT_MASS_UP_MEV * 1e-3;
        case QUARK_DOWN:    return CURRENT_MASS_DOWN_MEV * 1e-3;
        case QUARK_STRANGE: return CURRENT_MASS_STRANGE_MEV * 1e-3;
        case QUARK_CHARM:   return CURRENT_MASS_CHARM_MEV * 1e-3;
        case QUARK_BOTTOM:  return CURRENT_MASS_BOTTOM_MEV * 1e-3;
        case QUARK_TOP:     return CURRENT_MASS_TOP_MEV * 1e-3;
        default:            return 0.0;
    }
}

double quark_baryon_number(int is_antiquark)
{
    return is_antiquark ? (-1.0 / 3.0) : (1.0 / 3.0);
}

int quark_strangeness(QuarkFlavor flavor, int is_antiquark)
{
    if (flavor == QUARK_STRANGE) {
        return is_antiquark ? 1 : -1;
    }
    return 0;
}

void quark_isospin(QuarkFlavor flavor, int is_antiquark,
                   double *I_out, double *I3_out)
{
    if (!I_out || !I3_out) return;

    switch (flavor) {
        case QUARK_UP:
            *I_out = 0.5;
            *I3_out = is_antiquark ? -0.5 : 0.5;
            break;
        case QUARK_DOWN:
            *I_out = 0.5;
            *I3_out = is_antiquark ? 0.5 : -0.5;
            break;
        default:
            *I_out = 0.0;
            *I3_out = 0.0;
            break;
    }
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: Gell-Mann Matrices λ_a (a = 1..8)
 * ───────────────────────────────────────────────────────────────────── */

int gell_mann_matrix(int a, double matrix[GM_MATRIX_DIM][GM_MATRIX_DIM])
{
    if (a < 1 || a > 8 || !matrix) return -1;

    /* Zero the matrix */
    for (int i = 0; i < GM_MATRIX_DIM; i++)
        for (int j = 0; j < GM_MATRIX_DIM; j++)
            matrix[i][j] = 0.0;

    switch (a) {
        case 1: /* λ_1 = [[0,1,0],[1,0,0],[0,0,0]] */
            matrix[0][1] = 1.0;
            matrix[1][0] = 1.0;
            break;
        case 2: /* λ_2 = [[0,-i,0],[i,0,0],[0,0,0]] */
            /* Represent complex: matrix[i][j] stores Re, except
             * we mark imaginary via a convention. Actually, for
             * Gell-Mann matrices we can't store complex in double[3][3].
             * We interpret matrix as real part; imaginary parts are
             * stored in a supplementary way or we use the convention
             * that the struct is real-only and λ_2 is stored as
             * symmetric/antisymmetric. For practical calculations,
             * we store the real-valued λ matrices.
             *
             * Since λ_2 has purely imaginary off-diagonal elements,
             * in a real-only representation we can't fully encode it.
             * We'll note this limitation and implement the real
             * Gell-Mann matrices separately. For the 8 Gell-Mann
             * matrices, λ_1, λ_3, λ_4, λ_6, λ_8 are purely real;
             * λ_2, λ_5, λ_7 are purely imaginary on off-diagonals.
             *
             * We store only the real-symmetric matrices here and
             * handle the imaginary ones through convention.
             */

            /* For commutator computations, we use the convention:
             * Re(λ_2) = 0 matrix, Im(λ_2) is encoded as antisymmetric.
             * Here we store values that encode the structure. */
            matrix[0][1] = 0.0;  /* would be -i, stored as 0 in real part */
            matrix[1][0] = 0.0;  /* would be +i, stored as 0 in real part */
            /* Callers must know λ_2 is purely imaginary */
            break;
        case 3: /* λ_3 = diag(1, -1, 0) */
            matrix[0][0] = 1.0;
            matrix[1][1] = -1.0;
            break;
        case 4: /* λ_4 = [[0,0,1],[0,0,0],[1,0,0]] */
            matrix[0][2] = 1.0;
            matrix[2][0] = 1.0;
            break;
        case 5: /* λ_5 = [[0,0,-i],[0,0,0],[i,0,0]] — purely imaginary */
            /* Real part is zero */
            break;
        case 6: /* λ_6 = [[0,0,0],[0,0,1],[0,1,0]] */
            matrix[1][2] = 1.0;
            matrix[2][1] = 1.0;
            break;
        case 7: /* λ_7 = [[0,0,0],[0,0,-i],[0,i,0]] — purely imaginary */
            /* Real part is zero */
            break;
        case 8: /* λ_8 = diag(1, 1, -2)/√3 */
            {
                double inv_sqrt3 = 1.0 / sqrt(3.0);
                matrix[0][0] = inv_sqrt3;
                matrix[1][1] = inv_sqrt3;
                matrix[2][2] = -2.0 * inv_sqrt3;
            }
            break;
    }
    return 0;
}

/**
 * Internal: multiply two 3x3 real matrices A * B, store in C.
 * All matrices are row-major.
 */
static void mat_mul_3x3(const double A[3][3], const double B[3][3],
                        double C[3][3])
{
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            C[i][j] = 0.0;
            for (int k = 0; k < 3; k++) {
                C[i][j] += A[i][k] * B[k][j];
            }
        }
    }
}

/**
 * Internal: add/subtract two 3x3 matrices with sign.
 * C = A + sign * B
 */
static void mat_add_3x3(const double A[3][3], const double B[3][3],
                        double C[3][3], double sign)
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            C[i][j] = A[i][j] + sign * B[i][j];
}

int gell_mann_commutator(int a, int b,
                         double result[GM_MATRIX_DIM][GM_MATRIX_DIM])
{
    if (a < 1 || a > 8 || b < 1 || b > 8 || !result) return -1;

    double A[3][3], B[3][3], AB[3][3], BA[3][3];

    if (gell_mann_matrix(a, A) != 0) return -1;
    if (gell_mann_matrix(b, B) != 0) return -1;

    mat_mul_3x3(A, B, AB);
    mat_mul_3x3(B, A, BA);
    mat_add_3x3(AB, BA, result, -1.0);  /* AB - BA */

    return 0;
}

int gell_mann_anticommutator(int a, int b,
                             double result[GM_MATRIX_DIM][GM_MATRIX_DIM])
{
    if (a < 1 || a > 8 || b < 1 || b > 8 || !result) return -1;

    double A[3][3], B[3][3], AB[3][3], BA[3][3];

    if (gell_mann_matrix(a, A) != 0) return -1;
    if (gell_mann_matrix(b, B) != 0) return -1;

    mat_mul_3x3(A, B, AB);
    mat_mul_3x3(B, A, BA);
    mat_add_3x3(AB, BA, result, 1.0);   /* AB + BA */

    return 0;
}

double trace_3x3(const double matrix[GM_MATRIX_DIM][GM_MATRIX_DIM])
{
    return matrix[0][0] + matrix[1][1] + matrix[2][2];
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: SU(3) Structure Constants
 * ───────────────────────────────────────────────────────────────────── */

double su3_structure_constant_f(int a, int b, int c)
{
    /* f_{abc} is totally antisymmetric.
     * Non-zero values (up to permutations):
     *   f_{123} = 1
     *   f_{147} = f_{246} = f_{257} = f_{345} = 1/2
     *   f_{156} = f_{367} = -1/2
     *   f_{458} = f_{678} = sqrt(3)/2
     *
     * We use the convention of the PDG/Hall.
     */

    /* Normalize indices to a sorted ordering to simplify lookup */
    int indices[3] = {a, b, c};

    /* Bubble sort indices, tracking sign */
    int sign = 1;
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2 - i; j++) {
            if (indices[j] > indices[j + 1]) {
                int tmp = indices[j];
                indices[j] = indices[j + 1];
                indices[j + 1] = tmp;
                sign = -sign;
            }
        }
    }

    int a_s = indices[0], b_s = indices[1], c_s = indices[2];

    /* Known non-zero values */
    if (a_s == 1 && b_s == 2 && c_s == 3) return sign * 1.0;
    if (a_s == 1 && b_s == 4 && c_s == 7) return sign * 0.5;
    if (a_s == 2 && b_s == 4 && c_s == 6) return sign * 0.5;
    if (a_s == 2 && b_s == 5 && c_s == 7) return sign * 0.5;
    if (a_s == 3 && b_s == 4 && c_s == 5) return sign * 0.5;
    if (a_s == 1 && b_s == 5 && c_s == 6) return sign * (-0.5);
    if (a_s == 3 && b_s == 6 && c_s == 7) return sign * (-0.5);
    if (a_s == 4 && b_s == 5 && c_s == 8) return sign * (sqrt(3.0) / 2.0);
    if (a_s == 6 && b_s == 7 && c_s == 8) return sign * (sqrt(3.0) / 2.0);

    return 0.0;
}

double su3_symmetric_constant_d(int a, int b, int c)
{
    /* d_{abc} is totally symmetric.
     * Non-zero values:
     *   d_{118} = d_{228} = d_{338} = 1/√3
     *   d_{448} = d_{558} = d_{668} = d_{778} = -1/(2√3)
     *   d_{146} = d_{157} = d_{247} = d_{256} = d_{344} = d_{355} = 1/2
     *   d_{366} = d_{377} = -1/2
     *   d_{888} = -1/√3
     */

    /* Sort indices (symmetric, no sign change) */
    int indices[3] = {a, b, c};
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2 - i; j++)
            if (indices[j] > indices[j + 1]) {
                int tmp = indices[j];
                indices[j] = indices[j + 1];
                indices[j + 1] = tmp;
            }

    int a_s = indices[0], b_s = indices[1], c_s = indices[2];
    double inv_sqrt3 = 1.0 / sqrt(3.0);

    if (a_s == 1 && b_s == 1 && c_s == 8) return inv_sqrt3;
    if (a_s == 2 && b_s == 2 && c_s == 8) return inv_sqrt3;
    if (a_s == 3 && b_s == 3 && c_s == 8) return inv_sqrt3;
    if (a_s == 4 && b_s == 4 && c_s == 8) return -0.5 * inv_sqrt3;
    if (a_s == 5 && b_s == 5 && c_s == 8) return -0.5 * inv_sqrt3;
    if (a_s == 6 && b_s == 6 && c_s == 8) return -0.5 * inv_sqrt3;
    if (a_s == 7 && b_s == 7 && c_s == 8) return -0.5 * inv_sqrt3;
    if (a_s == 1 && b_s == 4 && c_s == 6) return 0.5;
    if (a_s == 1 && b_s == 5 && c_s == 7) return 0.5;
    if (a_s == 2 && b_s == 4 && c_s == 7) return 0.5;
    if (a_s == 2 && b_s == 5 && c_s == 6) return 0.5;
    if (a_s == 3 && b_s == 4 && c_s == 4) return 0.5;
    if (a_s == 3 && b_s == 5 && c_s == 5) return 0.5;
    if (a_s == 3 && b_s == 6 && c_s == 6) return -0.5;
    if (a_s == 3 && b_s == 7 && c_s == 7) return -0.5;
    if (a_s == 8 && b_s == 8 && c_s == 8) return -inv_sqrt3;

    return 0.0;
}

double su3_casimir(int representation_dim)
{
    /* C_F = 4/3 for fundamental representation (dim 3)
     * C_A = 3   for adjoint representation (dim 8)
     *
     * General formula: Σ_a T^a T^a = C_2(R) I
     *   C_2(fundamental) = (N^2 - 1)/(2N) = 4/3 for SU(3)
     *   C_2(adjoint) = N = 3 for SU(3)
     */
    if (representation_dim == 3) return 4.0 / 3.0;
    if (representation_dim == 8) return 3.0;
    if (representation_dim == 6) return 10.0 / 3.0;  /* sextet */
    if (representation_dim == 15) return 16.0 / 3.0;  /* 15-plet */
    return 0.0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: SU(6) Baryon Classification
 * ───────────────────────────────────────────────────────────────────── */

int su6_baryon_multiplet_dim(int total_spin_times_2,
                             const QuarkFlavor quarks[3])
{
    if (!quarks) return -1;

    /* SU(6) ⊃ SU(3)_flavor × SU(2)_spin
     * 6 ⊗ 6 ⊗ 6 = 56_S ⊕ 70_M ⊕ 70_M' ⊕ 20_A
     *
     * 56-plet: completely symmetric → contains J=3/2 decuplet and J=1/2 octet
     * 70-plet: mixed symmetry
     * 20-plet: completely antisymmetric
     */

    /* Count identical quarks */
    int eq12 = (quarks[0] == quarks[1]);
    int eq13 = (quarks[0] == quarks[2]);

    if (eq12 && eq13) {
        /* All three identical → fully symmetric flavor
         * Combined with fully symmetric spin (S=3/2) → 56-plet
         * S=1/2 not allowed (would require antisymmetric combination) */
        if (total_spin_times_2 == 3) return 56;
        return 20; /* antisymmetric spin-flavor */
    }

    /* For ground state baryons (L=0), the spatial wavefunction is symmetric.
     * The color singlet is antisymmetric.
     * Therefore spin-flavor must be symmetric → 56-plet.
     */
    return 56;
}

/* ─────────────────────────────────────────────────────────────────────
 * L4: Gell-Mann–Okubo Mass Formulas
 * ───────────────────────────────────────────────────────────────────── */

double gmo_baryon_octet_mass(double M_0, double a, double b,
                              int I_times_2, double Y)
{
    /* GMO formula for baryon octet:
     *
     *   M(I, Y) = M_0 + a Y + b [I(I+1) - Y^2/4]
     *
     * Fitted values from PDG (for octet baryons):
     *   M_0 ≈ 1.150 GeV, a ≈ -0.190 GeV, b ≈ 0.050 GeV
     */
    double I = I_times_2 / 2.0;
    return M_0 + a * Y + b * (I * (I + 1.0) - Y * Y / 4.0);
}

double gmo_baryon_decuplet_mass(double M_delta_GeV, double delta_M_GeV,
                                 int n_strange_quarks)
{
    /* Equal spacing rule for decuplet:
     *
     *   M(n_s) = M_Δ + n_s * δM
     *
     * where δM ≈ 153 MeV (experimentally).
     *
     *   Δ (n_s=0): M ≈ 1232 MeV
     *   Σ* (n_s=1): M ≈ 1385 MeV
     *   Ξ* (n_s=2): M ≈ 1530 MeV
     *   Ω (n_s=3): M ≈ 1672 MeV
     */
    return M_delta_GeV + n_strange_quarks * delta_M_GeV;
}

double gmo_meson_octet_mass_sq(double M0_sq, double a, double b,
                                int I_times_2, double Y)
{
    /* GMO for pseudoscalar meson octet (squared masses):
     *
     *   M^2(I,Y) = M_0^2 + a Y + b [I(I+1) - Y^2/4]
     *
     * The GMO relation for squared masses:
     *   4 M_K^2 = 3 M_η^2 + M_π^2
     */
    double I = I_times_2 / 2.0;
    return M0_sq + a * Y + b * (I * (I + 1.0) - Y * Y / 4.0);
}

double vector_meson_ideal_mixing_angle_rad(void)
{
    /* Ideal mixing: tan θ_V = 1/√2 → θ_V = arctan(1/√2) */
    return atan(1.0 / sqrt(2.0));
}

int vector_meson_mixing_masses(double M_8_GeV, double M_1_GeV,
                               double mixing_angle_rad,
                               double *M_omega_out, double *M_phi_out)
{
    if (!M_omega_out || !M_phi_out) return -1;

    /* Mass matrix:
     *
     *   M^2 = ( M_8^2  (M_8^2 - M_1^2) sin θ cos θ )
     *         (    ...            M_1^2              )
     *
     * Physical masses from diagonalization:
     *
     *   M_ω^2 = M_8^2 cos^2 θ + M_1^2 sin^2 θ
     *   M_φ^2 = M_8^2 sin^2 θ + M_1^2 cos^2 θ
     *
     * With ideal mixing (θ ≈ 35.3°):
     *   ω ≈ (uū + dd̄)/√2 — mass ~780 MeV
     *   φ ≈ ss̄ — mass ~1020 MeV
     */

    double c = cos(mixing_angle_rad);
    double s = sin(mixing_angle_rad);

    double M8_sq = M_8_GeV * M_8_GeV;
    double M1_sq = M_1_GeV * M_1_GeV;

    *M_omega_out = sqrt(M8_sq * c * c + M1_sq * s * s);
    *M_phi_out   = sqrt(M8_sq * s * s + M1_sq * c * c);

    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: Magnetic Moments in the Constituent Quark Model
 * ───────────────────────────────────────────────────────────────────── */

double baryon_magnetic_moment_nm(const QuarkFlavor quarks[3],
                                  BaryonSFType sf_type,
                                  double m_u_GeV, double m_d_GeV,
                                  double m_s_GeV)
{
    (void)sf_type;  /* sf_type used for future spin-flavor classification */
    if (!quarks) return 0.0;

    /* Quark magnetic moments: μ_i = Q_i * (m_p / m_i) in μ_N */
    double m_p = 0.938272;  /* proton mass in GeV */

    double mu_q[6] = {0};
    double masses[6] = {m_u_GeV, m_d_GeV, m_s_GeV,
                        1.55, 4.73, 172.7};  /* default heavy quark masses */
    double charges[6] = {2.0/3.0, -1.0/3.0, -1.0/3.0,
                         2.0/3.0, -1.0/3.0, 2.0/3.0};

    for (int i = 0; i < 6; i++) {
        mu_q[i] = charges[i] * m_p / masses[i];
    }

    /* For baryons, the magnetic moment is:
     *   μ = <B, S_z=J | Σ_i μ_i σ_i^z | B, S_z=J>
     *
     * For octet baryons (S=1/2):
     *   Proton (uud): μ_p = (4μ_u - μ_d)/3
     *   Neutron (udd): μ_n = (4μ_d - μ_u)/3
     *   Sigma+ (uus): μ_Σ+ = (4μ_u - μ_s)/3
     *   Xi0 (uss): μ_Ξ0 = (4μ_s - μ_u)/3
     *   Xi- (dss): μ_Ξ- = (4μ_s - μ_d)/3
     *   Lambda (uds): μ_Λ = μ_s (uds with u,d coupled to I=0)
     *
     * Reference: Franklin (1968), PR 174, 1829
     *            Beg, Lee, Pais (1964), PRL 13, 514
     */

    /* Determine magnetic moment based on quark content */
    int n_u = 0, n_d = 0, n_s = 0;
    for (int i = 0; i < 3; i++) {
        if (quarks[i] == QUARK_UP) n_u++;
        else if (quarks[i] == QUARK_DOWN) n_d++;
        else if (quarks[i] == QUARK_STRANGE) n_s++;
    }

    double mu_u = mu_q[QUARK_UP];
    double mu_d = mu_q[QUARK_DOWN];
    double mu_s = mu_q[QUARK_STRANGE];

    /* SU(6) predictions for octet baryons */
    if (n_u == 2 && n_d == 1 && n_s == 0)      /* proton (uud) */
        return (4.0 * mu_u - mu_d) / 3.0;
    if (n_u == 1 && n_d == 2 && n_s == 0)      /* neutron (udd) */
        return (4.0 * mu_d - mu_u) / 3.0;
    if (n_u == 2 && n_s == 1 && n_d == 0)      /* Sigma+ (uus) */
        return (4.0 * mu_u - mu_s) / 3.0;
    if (n_d == 2 && n_s == 1 && n_u == 0)      /* Sigma- (dds) */
        return (4.0 * mu_d - mu_s) / 3.0;
    if (n_u == 1 && n_s == 2 && n_d == 0)      /* Xi0 (uss) */
        return (4.0 * mu_s - mu_u) / 3.0;
    if (n_d == 1 && n_s == 2 && n_u == 0)      /* Xi- (dss) */
        return (4.0 * mu_s - mu_d) / 3.0;
    if (n_u == 1 && n_d == 1 && n_s == 1) {    /* Lambda (uds) */
        /* In Lambda, u and d couple to I=0, so the total spin
         * comes entirely from the s quark → μ_Λ = μ_s */
        return mu_s;
    }
    if (n_u == 1 && n_d == 1 && n_s == 1) {    /* Sigma0 (uds, I=1) */
        /* For Sigma0, the ud pair is in I=1, spin-1 */
        return (2.0 * (mu_u + mu_d) - mu_s) / 3.0;
    }

    /* Default: simple sum of quark magnetic moments */
    double total = 0.0;
    for (int i = 0; i < 3; i++) {
        total += mu_q[quarks[i]];
    }
    return total;
}

double proton_neutron_magnetic_moment_ratio(double m_u_GeV, double m_d_GeV)
{
    /* μ_p / μ_n = (4μ_u - μ_d) / (4μ_d - μ_u)
     *
     * If m_u = m_d: μ_u = -2 μ_d (since Q_u = 2/3, Q_d = -1/3)
     * → μ_p/μ_n = (4(-2μ_d) - μ_d) / (4μ_d - (-2μ_d))
     *            = (-9μ_d) / (6μ_d) = -3/2
     */
    double m_p = 0.938272;
    double mu_u = (2.0/3.0) * m_p / m_u_GeV;
    double mu_d = (-1.0/3.0) * m_p / m_d_GeV;

    double mu_p = (4.0 * mu_u - mu_d) / 3.0;
    double mu_n = (4.0 * mu_d - mu_u) / 3.0;

    if (fabs(mu_n) < 1e-15) return 0.0;
    return mu_p / mu_n;
}

int coleman_glashow_moments(double mu_p, double mu_n,
                            double moments_out[8])
{
    if (!moments_out) return -1;

    /* Coleman-Glashow relations for baryon octet magnetic moments:
     *
     * These are predictions of SU(3) flavor symmetry.
     *
     * Indices: 0=Σ+, 1=Σ- , 2=Ξ0, 3=Ξ-, 4=Λ, 5=Σ0, 6=ΣΛ transition
     *
     *   μ_Σ+  = μ_p
     *   μ_Σ-  = -μ_p - μ_n
     *   μ_Ξ0  = μ_n
     *   μ_Ξ-  = μ_Σ-  = -μ_p - μ_n
     *   μ_Λ   = μ_n / 2
     *   μ_Σ0  = (μ_Σ+ + μ_Σ-) / 2 = -μ_n / 2
     *   μ_ΣΛ  = sqrt(3)/2 * μ_n  (transition moment)
     *
     * Experimental comparison (in μ_N):
     *   μ_p = 2.793, μ_n = -1.913
     *   CG predicts:
     *     μ_Σ+ = 2.793  (expt: 2.458 ± 0.010)
     *     μ_Σ- = -0.880  (expt: -1.160 ± 0.025)
     *     μ_Ξ0 = -1.913  (expt: -1.250 ± 0.014)
     *     μ_Ξ- = -0.880  (expt: -0.651 ± 0.003)
     *     μ_Λ  = -0.957  (expt: -0.613 ± 0.004)
     */

    moments_out[0] = mu_p;                    /* Σ+ */
    moments_out[1] = -mu_p - mu_n;            /* Σ- */
    moments_out[2] = mu_n;                    /* Ξ0 */
    moments_out[3] = -mu_p - mu_n;            /* Ξ- */
    moments_out[4] = mu_n / 2.0;              /* Λ */
    moments_out[5] = (moments_out[0] + moments_out[1]) / 2.0; /* Σ0 */
    moments_out[6] = sqrt(3.0) / 2.0 * mu_n;  /* Σ-Λ transition */
    moments_out[7] = 0.0;                     /* reserved */

    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: Color Wavefunctions
 * ───────────────────────────────────────────────────────────────────── */

int is_color_singlet_baryon(int color_i, int color_j, int color_k)
{
    /* The color singlet for three quarks is ε^{ijk} / √6
     * where i,j,k ∈ {0=r, 1=g, 2=b}.
     *
     * This is non-zero only when all three indices are different.
     * (The Levi-Civita tensor is fully antisymmetric.)
     */
    if (color_i < 0 || color_i > 2 ||
        color_j < 0 || color_j > 2 ||
        color_k < 0 || color_k > 2)
        return 0;

    /* All three must be different for ε^{ijk} ≠ 0 */
    if (color_i == color_j || color_j == color_k || color_i == color_k)
        return 0;

    return 1;
}

int is_color_singlet_meson(int quark_color, int antiquark_color)
{
    /* Color singlet for qq̄: δ^{ij} / √3
     * i = quark color index (0=r, 1=g, 2=b)
     * j = antiquark color index (0=r̄, 1=ḡ, 2=b̄)
     *
     * δ^{ij} = 1 if i == j, 0 otherwise.
     * So any matching color-anticolor pair forms a singlet.
     */
    if (quark_color < 0 || quark_color > 2 ||
        antiquark_color < 0 || antiquark_color > 2)
        return 0;

    return (quark_color == antiquark_color) ? 1 : 0;
}

double color_factor_oge(int representation)
{
    /* One-gluon-exchange color factor:
     *
     * For SU(3):
     *   V_oge ∝ -Σ_{i<j} (λ_i/2)·(λ_j/2) / r
     *
     * For representation R of the qq or qq̄ system:
     *
     *   3 ⊗ 3 = 6 ⊕ 3̄ (for qq in a baryon before antisymmetrization)
     *     C_F(6) = 10/3 → repulsive
     *     C_F(3̄) = 4/3  → attractive (this is the color in a baryon)
     *
     *   3 ⊗ 3̄ = 1 ⊕ 8 (for qq̄ in a meson)
     *     C_F(1) = 4/3 → attractive (color singlet)
     *     C_F(8) = 1/6 → weakly repulsive (color octet)
     *
     * Convention: negative = attractive, positive = repulsive.
     * We return the magnitude |C_F|.
     */

    switch (representation) {
        case 1:  return 4.0 / 3.0;  /* Color singlet (meson ground state) */
        case 3:  return 2.0 / 3.0;  /* Antitriplet (diquark in baryon) */
        case 6:  return 10.0 / 3.0; /* Sextet (repulsive diquark) */
        case 8:  return 1.0 / 6.0;  /* Color octet */
        default: return 0.0;
    }
}
