/**
 * @file nuclear_shapes.h
 * @brief Nuclear shapes, multipole moments, and deformation parameters
 *
 * Knowledge coverage:
 *   L1 Definitions: MultipoleMoment, Deformation, NuclearShape
 *   L2 Core Concepts: shape coexistence, shape phase transitions,
 *                     prolate/oblate/triaxial deformation
 *   L3 Math Structures: spherical harmonics expansion, Wigner D-matrices,
 *                       rotation group SO(3) representations
 *   L4 Fundamental Laws: Bohr-Mottelson collective Hamiltonian
 *   L6 Canonical Systems: quadrupole-deformed rotor, γ-soft nuclei
 *
 * Course alignment:
 *   MIT 22.101 §8          (Nuclear shapes, collective model)
 *   Krane Ch.5 §7–9        (Nuclear moments, deformation)
 *   Wong Ch.8              (Collective model, deformation)
 *
 * The nuclear shape is parametrized by the surface radius:
 *   R(θ, φ) = R₀ [1 + Σ_{λμ} α_{λμ} Y_{λμ}(θ, φ)]
 *
 * The most important term is λ=2 (quadrupole deformation):
 *   β₂ ≡ quadrupole deformation parameter
 *   γ  ≡ triaxiality angle (0° = prolate, 60° = oblate)
 *
 * Experimental probes: Coulomb excitation, lifetime measurements,
 * laser spectroscopy, muonic atoms.
 *
 * References:
 *   Bohr & Mottelson, "Nuclear Structure" Vol. II (1975)
 *   Ring & Schuck, "The Nuclear Many-Body Problem" (1980)
 *   Aberg et al., Ann. Rev. Nucl. Part. Sci. 40, 439 (1990)
 *   Andreyev et al., Nature 405, 430 (2000) — shape coexistence
 */

#ifndef NUCLEAR_SHAPES_H
#define NUCLEAR_SHAPES_H

#include "nuclear_constants.h"
#include <stdlib.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L1: Core Data Types
 * ======================================================================== */

/**
 * @brief Multipole deformation parameters α_{λμ}
 *
 * Nuclear surface in the body-fixed frame:
 *   R(θ,φ) = R₀·c(α) [1 + Σ_{λ≥2, μ} α_{λμ} Y_{λμ}(θ,φ)]
 *
 * where c(α) ensures volume conservation.
 *
 * Commonly used Hill-Wheeler (β, γ) parametrization:
 *   α_{20} = β₂·cos(γ)
 *   α_{22} = α_{2,-2} = β₂·sin(γ)/√2
 *   α_{2,±1} = 0 (principal axis frame)
 *
 * This is an L1 core definition — the mathematical description
 * of nuclear shape.
 *
 * Ref: Hill & Wheeler, Phys. Rev. 89, 1102 (1953)
 */
typedef struct {
    int lambda_max;         /**< maximum multipole order λ */
    double **alpha_real;    /**< Re(α_{λμ}), lambda_max+1 rows, variable columns */
    double **alpha_imag;    /**< Im(α_{λμ}) */
    double beta2;           /**< quadrupole deformation β₂ */
    double gamma;           /**< triaxiality angle γ [degrees] */
    double beta3;           /**< octupole deformation β₃ (pear shape) */
    double beta4;           /**< hexadecapole deformation β₄ */
    double beta6;           /**< 64-pole deformation β₆ */
} DeformationParams;

/**
 * @brief Nuclear multipole moment
 *
 * The electric multipole moment operator:
 *   Q̂_{λμ} = ∫ ρ_ch(r) r^λ Y_{λμ}(θ,φ) d³r
 *
 * Key moments:
 * - λ=0: total charge Z·e (monopole)
 * - λ=1: electric dipole (vanishes in intrinsic frame)
 * - λ=2: electric quadrupole moment (most important for deformation)
 * - λ=3: electric octupole moment (pear shapes)
 * - λ=4: electric hexadecapole moment
 *
 * For a uniformly charged ellipsoid:
 *   Q₂₀ = (3/√(5π)) Z e R₀² β₂ (1 + 0.16 β₂ + ...)
 *
 * Ref: Krane §3.5, Wong §4.2
 */
typedef struct {
    int lambda;             /**< multipole order λ */
    double Q_lab;           /**< laboratory-frame moment Q [e·fm^λ] */
    double Q_intrinsic;     /**< intrinsic-frame moment Q₀ [e·fm^λ] */
    double beta_lambda;     /**< deformation parameter β_λ */
    char type;              /**< 'E' = electric, 'M' = magnetic */
} MultipoleMoment;

/**
 * @brief Nuclear shape classification
 *
 * Prolate:   γ = 0°,  cigar-shaped (football), Q₀ > 0
 * Oblate:    γ = 60°, disk-shaped (pancake),   Q₀ < 0
 * Triaxial:  0° < γ < 60°, all three axes different
 * Spherical: β₂ = 0, all axes equal
 *
 * Ref: Bohr & Mottelson Vol. II, Ch.4
 */
typedef enum {
    SHAPE_SPHERICAL = 0,
    SHAPE_PROLATE   = 1,
    SHAPE_OBLATE    = 2,
    SHAPE_TRIAXIAL  = 3,
    SHAPE_PEAR      = 4  /**< octupole-deformed (β₃ > 0) */
} ShapeType;

/**
 * @brief Nuclear shape description with physical axes
 */
typedef struct {
    ShapeType type;         /**< shape classification */
    double beta2;           /**< quadrupole deformation β₂ */
    double gamma;           /**< triaxiality γ [degrees] */
    double beta4;           /**< hexadecapole deformation β₄ */
    double delta;           /**< deformation parameter δ (alternative convention) */
    double axis_ratio;      /**< ratio of semi-axes c/a (prolate) or a/c (oblate) */
    double semi_a, semi_b, semi_c; /**< semi-axes of ellipsoid [fm] */
} NuclearShape;

/**
 * @brief Reduced electromagnetic transition probability B(Eλ)
 *
 * B(Eλ; J_i → J_f) = |⟨J_f∥Q̂_λ∥J_i⟩|² / (2J_i + 1)
 *
 * These are the primary experimental observables connecting
 * nuclear structure theory to measurement. Strong E2 transitions
 * (large B(E2) values) indicate collective rotation.
 *
 * For a rigid rotor:  B(E2; J→J−2) ∝ Q₀² · ⟨J 0 2 0|J−2 0⟩²
 *
 * Weisskopf single-particle units provide a baseline:
 *   B_W(Eλ) = (1.2^(2λ)/4π) · [3/(λ+3)]² · A^(2λ/3)  [e²·fm^(2λ)]
 *
 * Ref: Krane §3.6, Wong §4.3
 */
typedef struct {
    int lambda;             /**< multipolarity λ */
    double Ji;              /**< initial spin */
    double Pi;              /**< initial parity (+1 or -1) */
    double Jf;              /**< final spin */
    double Pf;              /**< final parity */
    double B_lambda;        /**< B(Eλ) [e²·fm^(2λ)] */
    double B_weisskopf;     /**< Weisskopf single-particle unit */
    double B_in_Wu;         /**< B(Eλ) in Weisskopf units */
} ReducedTransitionProb;

/* ─── L2: Shape API ───────────────────────────────────────────────────── */

/**
 * @brief Classify nuclear shape from (β₂, γ)
 * @param beta2 Quadrupole deformation
 * @param gamma Triaxiality angle [degrees]
 * @return ShapeType enum
 *
 * Spherical: β₂ < 0.001 (effectively zero)
 * Prolate:   γ = 0°, β₂ > 0
 * Oblate:    γ = 60°, β₂ > 0
 * Triaxial:  0° < γ < 60°, β₂ > 0
 */
ShapeType shape_classify(double beta2, double gamma);

/**
 * @brief Compute ellipsoid semi-axes from deformation
 * @param A Mass number
 * @param r0 Radius parameter [fm]
 * @param beta2 Quadrupole deformation β₂
 * @param gamma Triaxiality γ [radians]
 * @return NuclearShape with semi-axes
 *
 * Volume conservation: a·b·c = R₀³
 *
 * Semi-axes in terms of β₂, γ:
 *   a = R₀ · exp[√(5/4π) β₂ cos(γ − 2π/3)]
 *   b = R₀ · exp[√(5/4π) β₂ cos(γ + 2π/3)]
 *   c = R₀ · exp[√(5/4π) β₂ cos(γ)]
 *
 * where R₀ = r₀ · A^(1/3).
 *
 * Ref: Hill & Wheeler (1953), Eq. (2.3)
 */
NuclearShape shape_from_deformation(double A, double r0,
                                     double beta2, double gamma);

/**
 * @brief Convert between β₂ and δ deformation conventions
 * @param beta2 The β₂ deformation parameter
 * @return δ ≈ 3√(5/4π) β₂ / 2 ≈ 0.946 β₂
 *
 * The δ convention is used in Nilsson-Strutinsky calculations.
 * δ ≈ 0.946 β₂ for small deformations.
 */
double beta2_to_delta(double beta2);

/**
 * @brief Convert δ back to β₂
 * @param delta The δ deformation parameter
 * @return β₂ ≈ 1.057 δ
 */
double delta_to_beta2(double delta);

/* ─── L3: Multipole Moment API ────────────────────────────────────────── */

/**
 * @brief Compute intrinsic electric quadrupole moment from β₂
 * @param Z Atomic number
 * @param A Mass number
 * @param r0 Radius parameter [fm]
 * @param beta2 Quadrupole deformation β₂
 * @return MultipoleMoment with intrinsic and lab-frame Q
 *
 * Intrinsic frame: Q₀ = (3/√(5π)) Z e R₀² β₂ (1 + 0.16 β₂)
 * Lab frame:       Q = Q₀ · 3K²−J(J+1) / [(J+1)(2J+3)]
 *
 * where K is the projection of J on the symmetry axis.
 *
 * The intrinsic moment measures the deviation from sphericity
 * of the charge distribution. Large |Q₀| → strongly deformed.
 *
 * Ref: Krane §3.5 Eq. (3.36), Wong §4.2
 */
MultipoleMoment quadrupole_moment_intrinsic(int Z, int A, double r0, double beta2);

/**
 * @brief Project intrinsic moment to lab frame
 * @param Q_intrinsic Intrinsic quadrupole moment [e·fm²]
 * @param K Projection of total angular momentum on symmetry axis
 * @param J Total angular momentum
 * @return Laboratory-frame quadrupole moment [e·fm²]
 *
 * For ground-state band of even-even nuclei (K=0):
 *   Q_lab = 0 (vanishes because of rotational symmetry averaging)
 *
 * For K ≠ 0 bands, Q_lab ≠ 0, providing information about K.
 */
double quadrupole_lab_frame(double Q_intrinsic, double K, double J);

/**
 * @brief Compute electric hexadecapole moment
 * @param Z Atomic number
 * @param R Nuclear radius [fm]
 * @param beta2 Quadrupole deformation β₂
 * @param beta4 Hexadecapole deformation β₄
 * @return E4 moment Q₄₀ [e·fm⁴]
 *
 * The hexadecapole moment is sensitive to the surface thickness
 * and shell structure. β₄ values typically range −0.05 to +0.10.
 *
 * Ref: De Vries et al., ADNDT 36, 495 (1987)
 */
double hexadecapole_moment(int Z, double R, double beta2, double beta4);

/**
 * @brief Compute Weisskopf single-particle transition probability
 * @param lambda Multipolarity λ
 * @param A Mass number
 * @return B_W(Eλ) [e²·fm^(2λ)]
 *
 * B_W(Eλ) = (1.2^(2λ)/4π) · [3/(λ+3)]² · A^(2λ/3)
 *
 * This provides the single-particle baseline for judging
 * collectivity. B(E2) > 30 W.u. indicates collective rotation.
 *
 * Ref: Weisskopf, Phys. Rev. 83, 1073 (1951)
 */
double weisskopf_unit_electric(int lambda, int A);

/**
 * @brief Compute reduced transition probability for rotational band
 * @param lambda Multipolarity (2 for E2)
 * @param Ji Initial spin J_i
 * @param Ki Initial K quantum number
 * @param Jf Final spin J_f
 * @param Kf Final K
 * @param Q0 Intrinsic quadrupole moment [e·fm²]
 * @return ReducedTransitionProb
 *
 * B(E2; J_i K → J_f K) = (5/16π) Q₀² · ⟨J_i K 2 0|J_f K⟩²
 *
 * For ground-state band (K=0): only J_f = J_i − 2 allowed.
 * The Clebsch-Gordan coefficient gives:
 *   B(E2; J→J−2) = (5/16π) Q₀² · 3J(J−1)/[2(2J−1)(2J+1)]
 */
ReducedTransitionProb b_e2_rotational(double Ji, double Ki,
                                       double Jf, double Kf, double Q0);

/* ─── L4: Bohr Hamiltonian Parameters ─────────────────────────────────── */

/**
 * @brief Bohr collective Hamiltonian mass parameters
 *
 * The Bohr Hamiltonian for quadrupole vibrations:
 *   H = T_vib + V(β,γ)
 *
 * Kinetic energy:
 *   T_vib = ½ B₂ (α̇₂₀² + 2α̇₂₂²)
 *         = ½ B₂ β̇₂² + ½ B₂ β₂² γ̇²
 *
 * where B₂ is the mass parameter.
 *
 * Ref: Bohr, Mat. Fys. Medd. Dan. Vid. Selsk. 26, no.14 (1952)
 */
typedef struct {
    double B2;              /**< quadrupole mass parameter [ħ²/MeV] */
    double B3;              /**< octupole mass parameter [ħ²/MeV] */
    double C2;              /**< quadrupole stiffness (restoring force) [MeV] */
    double C3;              /**< octupole stiffness [MeV] */
    double omega_vib;       /**< vibrational frequency ω = √(C₂/B₂) [MeV/ħ] */
    double zero_point;      /**< zero-point energy ½ħω [MeV] */
} BohrHamiltonian;

/**
 * @brief Compute Bohr Hamiltonian vibrational energy
 * @param bh BohrHamiltonian parameters
 * @param n_phonon Number of quadrupole phonons (0, 1, 2, ...)
 * @param lambda_phonon Phonon angular momentum (typically 2)
 * @return E = (n + 5/2)ħω for n quadrupole phonons
 *
 * The 5/2 zero-point energy arises from 5 independent
 * quadrupole degrees of freedom (β and γ vibrations).
 *
 * Multi-phonon states: n=1 → J^π = 2^+ (one-phonon)
 *                       n=2 → J^π = 0^+, 2^+, 4^+ (two-phonon triplet)
 *                       n=3 → J^π = 0^+, 2^+, 3^+, 4^+, 6^+
 */
double bohr_vibrational_energy(const BohrHamiltonian *bh,
                                int n_phonon, int lambda_phonon);

/* ─── Utilities ───────────────────────────────────────────────────────── */

/**
 * @brief Compute reduced matrix element of Y_{λμ}
 * @param l Initial orbital angular momentum
 * @param lp Final orbital angular momentum
 * @param lambda Multipole order
 * @return ⟨l∥Y_λ∥l'⟩ = (−1)^l √[(2l+1)(2l'+1)/4π] · C^{l'0}_{l0,λ0}
 *
 * This is the angular part of electromagnetic transition matrix elements.
 * The triangle condition |l−λ| ≤ l' ≤ l+λ and parity (−1)^{l+l'+λ} = +1
 * give the selection rules.
 *
 * Ref: Edmonds (1957), Eq. (5.4.3)
 */
double reduced_Y_matrix_element(int l, int lp, int lambda);

/**
 * @brief Compute Legendre polynomial P_l(x) via recurrence
 * @param l Order of polynomial (0 ≤ l ≤ 20)
 * @param x Argument (−1 ≤ x ≤ 1)
 * @return P_l(x)
 *
 * Uses the three-term recurrence:
 *   (l+1)P_{l+1} = (2l+1)x P_l − l P_{l-1}
 */
double legendre_p(int l, double x);

/**
 * @brief Compute associated Legendre function P_l^m(x)
 * @param l Order
 * @param m Magnetic quantum number (|m| ≤ l)
 * @param x Argument
 * @return P_l^m(x) — Condon-Shortley phase convention
 *
 * Recurrence: (l−m+1)P_{l+1}^m = (2l+1)x P_l^m − (l+m)P_{l-1}^m
 * with P_m^m = (−1)^m (2m−1)!! (1−x²)^(m/2).
 */
double legendre_p_assoc(int l, int m, double x);

/**
 * @brief Compute spherical harmonic Y_{lm}(θ, φ)
 * @param l Angular momentum
 * @param m Magnetic quantum number
 * @param theta Polar angle [radians]
 * @param phi Azimuthal angle [radians]
 * @param y_real Output Re(Y_{lm})
 * @param y_imag Output Im(Y_{lm})
 *
 * Y_{lm}(θ,φ) = √[(2l+1)/4π · (l−m)!/(l+m)!] · P_l^m(cos θ) · e^{imφ}
 *
 * Condon-Shortley phase convention: Y_{l,−m} = (−1)^m Y_{lm}^*
 */
void spherical_harmonic(int l, int m, double theta, double phi,
                        double *y_real, double *y_imag);

/**
 * @brief Compute small Wigner d-function d^J_{MK}(β)
 * @param J Total angular momentum
 * @param M Projection on lab z-axis
 * @param K Projection on body-fixed z'-axis
 * @param beta Euler angle β [radians]
 * @return d^J_{MK}(β)
 *
 * The d-function is the reduced rotation matrix element.
 * For J=2 (important for quadrupole shapes):
 *   d²₂₀(β) = √(3/8) sin²β
 *   d²₀₀(β) = (3cos²β−1)/2
 */
double wigner_d_small(double J, double M, double K, double beta);

#ifdef __cplusplus
}
#endif

#endif /* NUCLEAR_SHAPES_H */
