#ifndef MINI_HADRON_STRUCTURE_QUARK_MODEL_H
#define MINI_HADRON_STRUCTURE_QUARK_MODEL_H

/**
 * quark_model.h — Constituent Quark Model and SU(3) Flavor Symmetry
 *
 * Reference: Griffiths "Introduction to Elementary Particles" (2008) Ch.5,
 *            Close "An Introduction to Quarks and Partons" (1979),
 *            Gell-Mann (1964) "The Eightfold Way",
 *            Gell-Mann & Ne'eman "The Eightfold Way" (1964)
 *
 * Knowledge coverage:
 *   L1: Quark masses (current vs constituent), flavor quantum numbers
 *   L2: SU(3) flavor symmetry, quark model wavefunctions
 *   L3: SU(3) Lie algebra, Gell-Mann matrices, Clebsch-Gordan coefficients
 *   L4: Gell-Mann–Okubo mass formula, Coleman-Glashow relation
 */

#include <stddef.h>
#include "hadron.h"

/* ─── L1: Constituent Quark Masses (GeV) ─────────────────────────────── */

/* Constituent quark masses in the non-relativistic quark model (GeV).
 * These are effective masses that incorporate QCD dressing effects.
 * They differ significantly from current quark masses (MS-bar scheme).
 *
 * Reference: De Rujula, Georgi, Glashow (1975), PRD 12, 147
 */
#define CQM_MASS_UP_GEV       0.336
#define CQM_MASS_DOWN_GEV     0.336
#define CQM_MASS_STRANGE_GEV  0.540
#define CQM_MASS_CHARM_GEV    1.550
#define CQM_MASS_BOTTOM_GEV   4.730
#define CQM_MASS_TOP_GEV      172.7

/* Current quark masses in MS-bar scheme at μ=2 GeV (MeV) */
#define CURRENT_MASS_UP_MEV       2.16
#define CURRENT_MASS_DOWN_MEV     4.67
#define CURRENT_MASS_STRANGE_MEV  93.4
#define CURRENT_MASS_CHARM_MEV    1270.0
#define CURRENT_MASS_BOTTOM_MEV   4180.0
#define CURRENT_MASS_TOP_MEV      172700.0

/* ─── L1: Quark Properties ──────────────────────────────────────────── */

/**
 * Get the electric charge of a quark flavor in units of |e|.
 *
 * u,c,t : +2/3
 * d,s,b : -1/3
 */
double quark_charge_e(QuarkFlavor flavor);

/**
 * Get the constituent mass of a quark flavor in GeV.
 */
double quark_constituent_mass_GeV(QuarkFlavor flavor);

/**
 * Get the current (MS-bar) mass of a quark flavor in GeV.
 */
double quark_current_mass_GeV(QuarkFlavor flavor);

/**
 * Get the baryon number of a quark: +1/3 for quarks, -1/3 for antiquarks.
 * The is_antiquark flag indicates whether this is an antiquark.
 */
double quark_baryon_number(int is_antiquark);

/**
 * Get the strangeness quantum number for a given flavor.
 * S = -1 for s quark, +1 for anti-s, 0 otherwise.
 */
int quark_strangeness(QuarkFlavor flavor, int is_antiquark);

/**
 * Map a quark flavor to its isospin quantum numbers.
 * u: I=1/2, I3=+1/2
 * d: I=1/2, I3=-1/2
 * Others: I=0, I3=0
 */
void quark_isospin(QuarkFlavor flavor, int is_antiquark,
                   double *I_out, double *I3_out);

/* ─── L3: Gell-Mann Matrices (SU(3) Generators) ──────────────────────── */

/**
 * The eight Gell-Mann λ matrices are the generators of SU(3).
 * They are Hermitian, traceless 3×3 matrices satisfying:
 *
 *   Tr(λ_a λ_b) = 2 δ_{ab}
 *   [λ_a, λ_b] = 2i f_{abc} λ_c
 *   {λ_a, λ_b} = (4/3) δ_{ab} I_3 + 2 d_{abc} λ_c
 *
 * where f_{abc} are the SU(3) structure constants (totally antisymmetric)
 * and d_{abc} are the symmetric structure constants.
 */

/** Maximum dimension for Gell-Mann matrix operations */
#define GM_MATRIX_DIM 3

/**
 * Compute the a-th Gell-Mann matrix λ_a (a = 1..8).
 * The result is stored in matrix[3][3] in row-major order.
 * The matrices are:
 *
 * λ_1 = [[0,1,0],[1,0,0],[0,0,0]]
 * λ_2 = [[0,-i,0],[i,0,0],[0,0,0]]
 * λ_3 = [[1,0,0],[0,-1,0],[0,0,0]]
 * λ_4 = [[0,0,1],[0,0,0],[1,0,0]]
 * λ_5 = [[0,0,-i],[0,0,0],[i,0,0]]
 * λ_6 = [[0,0,0],[0,0,1],[0,1,0]]
 * λ_7 = [[0,0,0],[0,0,-i],[0,i,0]]
 * λ_8 = [[1,0,0],[0,1,0],[0,0,-2]] / sqrt(3)
 *
 * For a < 1 or a > 8, returns -1. On success returns 0.
 */
int gell_mann_matrix(int a, double matrix[GM_MATRIX_DIM][GM_MATRIX_DIM]);

/**
 * Compute the commutator [λ_a, λ_b] = 2i * f_{abc} * λ_c.
 * Returns the coefficient 2i * f_{abc} for each c, and populates
 * the resulting matrix as the commutator [A,B] = A*B - B*A.
 *
 * Returns 0 on success, -1 for invalid indices.
 */
int gell_mann_commutator(int a, int b,
                         double result[GM_MATRIX_DIM][GM_MATRIX_DIM]);

/**
 * Compute the anti-commutator {λ_a, λ_b} = A*B + B*A.
 * Returns 0 on success.
 */
int gell_mann_anticommutator(int a, int b,
                             double result[GM_MATRIX_DIM][GM_MATRIX_DIM]);

/**
 * Compute the trace of a 3x3 matrix.
 */
double trace_3x3(const double matrix[GM_MATRIX_DIM][GM_MATRIX_DIM]);

/**
 * Compute the SU(3) structure constants f_{abc}.
 * These are fully antisymmetric. Non-zero values:
 *
 *   f_{123} = 1
 *   f_{147} = f_{246} = f_{257} = f_{345} = 1/2
 *   f_{156} = f_{367} = -1/2
 *   f_{458} = f_{678} = sqrt(3)/2
 *
 * Returns f_{abc}.
 */
double su3_structure_constant_f(int a, int b, int c);

/**
 * Compute the SU(3) symmetric structure constants d_{abc}.
 * Non-zero values include:
 *
 *   d_{118} = d_{228} = d_{338} = 1/sqrt(3)
 *   d_{448} = d_{558} = d_{668} = d_{778} = -1/(2*sqrt(3))
 *   d_{146} = d_{157} = d_{247} = d_{256} = d_{344} = d_{355} = 1/2
 *   d_{366} = d_{377} = -1/2
 *   d_{888} = -1/sqrt(3)
 *
 * Returns d_{abc}.
 */
double su3_symmetric_constant_d(int a, int b, int c);

/**
 * Compute the quadratic Casimir operator for SU(3) in representation
 * with dimension dim. For the fundamental representation (dim=3):
 *   C_F = 4/3
 * For the adjoint representation (dim=8):
 *   C_A = 3
 *
 * General formula: C_2(R) = (T^a T^a) eigenvalue.
 */
double su3_casimir(int representation_dim);

/* ─── L2: Quark Model Wavefunctions ──────────────────────────────────── */

/**
 * Baryon spin-flavor wavefunction type.
 * For three-quark systems, the spin × flavor wavefunction
 * must combine with the color singlet (antisymmetric)
 * to produce a totally antisymmetric state.
 */
typedef enum {
    BARYON_SF_SYMMETRIC           = 0, /* fully symmetric (e.g., Delta++) */
    BARYON_SF_MIXED_SYMMETRIC     = 1, /* mixed symmetric (e.g., proton) */
    BARYON_SF_MIXED_ANTISYMMETRIC = 2  /* mixed antisymmetric (e.g., proton) */
} BaryonSFType;

/**
 * Compute the SU(6) spin-flavor decomposition for a baryon.
 * SU(6) ⊃ SU(3)_flavor × SU(2)_spin
 *
 * For three quarks: 6 × 6 × 6 = 56_S ⊕ 70_M ⊕ 70_M' ⊕ 20_A
 *
 * The 56-plet (completely symmetric in spin-flavor) contains:
 *   - Spin-3/2 decuplet (Δ, Σ*, Ξ*, Ω) — flavor symmetric
 *   - Spin-1/2 octet (N, Σ, Λ, Ξ) — flavor mixed
 *
 * Returns the SU(6) multiplet dimension (56, 70, or 20).
 */
int su6_baryon_multiplet_dim(int total_spin_times_2,
                             const QuarkFlavor quarks[3]);

/* ─── L4: Mass Formulas ──────────────────────────────────────────────── */

/**
 * Gell-Mann–Okubo mass formula for baryon octet (J^P = 1/2^+).
 *
 *   M = M_0 + a Y + b [ I(I+1) - Y^2/4 ]
 *
 * This gives the equal-spacing rule:
 *   (M_N + M_Ξ)/2 = (3 M_Λ + M_Σ)/4
 *
 * Parameters:
 *   M_0: singlet mass parameter (GeV)
 *   a:   hypercharge slope (GeV)
 *   b:   isospin splitting parameter (GeV)
 *   I_times_2: twice the isospin
 *   Y:   hypercharge
 *
 * Returns the predicted mass in GeV.
 */
double gmo_baryon_octet_mass(double M_0, double a, double b,
                              int I_times_2, double Y);

/**
 * Gell-Mann–Okubo mass formula for baryon decuplet (J^P = 3/2^+).
 *
 * Equal spacing in strangeness:
 *   M = M_Δ - n_s * δM
 *
 * where n_s is the number of strange quarks and
 * δM ≈ 150 MeV is the decuplet spacing.
 *
 * Observed pattern:
 *   M_Δ ~ 1232 MeV, M_Σ* ~ 1385 MeV, M_Ξ* ~ 1530 MeV, M_Ω ~ 1672 MeV
 */
double gmo_baryon_decuplet_mass(double M_delta_GeV, double delta_M_GeV,
                                 int n_strange_quarks);

/**
 * Gell-Mann–Okubo mass formula for pseudoscalar meson octet.
 *
 *   M^2 = M_0^2 + a Y + b [ I(I+1) - Y^2/4 ]
 *
 * This yields:
 *   M_K^2 = M_π^2 + a
 *   4 M_K^2 = 3 M_η^2 + M_π^2
 *
 * Parameters are the squared-mass versions.
 */
double gmo_meson_octet_mass_sq(double M0_sq, double a, double b,
                                int I_times_2, double Y);

/**
 * Ideal mixing angle for vector mesons.
 * In the ideally mixed case, ω = (uu_bar + dd_bar)/sqrt(2) and φ = ss_bar.
 *
 * The physical states are:
 *   |ω>  =  cos θ_V |ω_8>  + sin θ_V |ω_1>
 *   |φ>  = -sin θ_V |ω_8>  + cos θ_V |ω_1>
 *
 * Ideal mixing corresponds to θ_V = arctan(1/sqrt(2)) ≈ 35.3°.
 * With this angle, φ is pure ss_bar and ω is pure (uu_bar + dd_bar)/sqrt(2).
 */
double vector_meson_ideal_mixing_angle_rad(void);

/**
 * Mass matrix for vector meson nonet including mixing.
 * Given the octet mass M_8 and singlet mass M_1, and mixing angle θ,
 * compute the physical masses M_ω and M_φ.
 *
 * Returns 0 on success.
 */
int vector_meson_mixing_masses(double M_8_GeV, double M_1_GeV,
                               double mixing_angle_rad,
                               double *M_omega_out, double *M_phi_out);

/* ─── L2: Magnetic Moments ───────────────────────────────────────────── */

/**
 * Compute the magnetic moment of a baryon in the non-relativistic
 * constituent quark model (in units of nuclear magneton μ_N).
 *
 * The magnetic moment operator for a baryon is:
 *   μ = Σ_i μ_i σ_i^z
 *
 * where μ_i = Q_i * (m_p / m_i) is the quark magnetic moment,
 * Q_i is the quark charge, m_p is the proton mass, m_i is the
 * constituent quark mass.
 *
 * For the proton (uud with spin-flavor wavefunction):
 *   μ_p = (4 μ_u - μ_d)/3  ≈  2.79 μ_N  (experimental)
 *
 * For the neutron (udd):
 *   μ_n = (4 μ_d - μ_u)/3  ≈ -1.91 μ_N  (experimental)
 *
 * Returns magnetic moment in units of μ_N.
 */
double baryon_magnetic_moment_nm(const QuarkFlavor quarks[3],
                                  BaryonSFType sf_type,
                                  double m_u_GeV, double m_d_GeV,
                                  double m_s_GeV);

/**
 * Compute the predicted ratio of proton to neutron magnetic moments.
 * In the simple SU(6) quark model with m_u = m_d:
 *   μ_p / μ_n = -3/2
 *
 * Experimental value: μ_p/μ_n ≈ -0.685 (close to -3/2 = -1.5, but
 * the deviation comes from m_u ≠ m_d and orbital contributions).
 */
double proton_neutron_magnetic_moment_ratio(double m_u_GeV, double m_d_GeV);

/**
 * Coleman-Glashow relation for baryon magnetic moments (SU(3) prediction).
 *
 * For the baryon octet:
 *   μ_Σ+ = μ_p
 *   μ_Σ- = -μ_p - μ_n
 *   μ_Ξ0 = μ_n
 *   μ_Ξ- = μ_Σ-
 *   μ_Λ   = μ_n/2
 *   μ_Σ0 = (μ_Σ+ + μ_Σ-)/2
 *
 * Returns 0 on success.
 */
int coleman_glashow_moments(double mu_p, double mu_n,
                            double moments_out[8]);

/* ─── L3: Color Wavefunctions ───────────────────────────────────────── */

/**
 * Check that a three-quark color wavefunction is a color singlet.
 *
 * The color singlet state is the completely antisymmetric combination:
 *   |color singlet> = ε^{ijk} |i,j,k> / sqrt(6)
 *
 * where i,j,k ∈ {r,g,b} are color indices and ε is the
 * Levi-Civita tensor.
 *
 * Any three-quark state must be in the color singlet representation
 * for the hadron to be color-neutral (confinement).
 *
 * Returns 1 if the specified combination forms a color singlet, 0 otherwise.
 */
int is_color_singlet_baryon(int color_i, int color_j, int color_k);

/**
 * Check that a quark-antiquark pair forms a color singlet.
 *
 * The meson color singlet is:
 *   |color singlet> = δ^{ij} |i, j_bar> / sqrt(3)
 *
 * This is the only color-neutral combination for a qq_bar system.
 * Returns 1 if color singlet, 0 otherwise.
 */
int is_color_singlet_meson(int quark_color, int antiquark_color);

/**
 * Compute the color factor for one-gluon exchange between two quarks.
 *
 * For a qq pair in a baryon (color 3 × 3 → 3_bar):
 *   CF = -2/3 (attractive in the color-antisymmetric channel)
 *
 * For a qq_bar pair in a meson (color 3 × 3_bar → 1):
 *   CF = -4/3 (attractive in the color singlet channel)
 *
 * The one-gluon-exchange potential is V = CF * α_s / r.
 */
double color_factor_oge(int representation);

#endif /* MINI_HADRON_STRUCTURE_QUARK_MODEL_H */
