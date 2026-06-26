/**
 * @file collective_model.h
 * @brief Collective nuclear models: rotation, vibration, pairing
 *
 * Knowledge coverage:
 *   L1 Definitions: RotationalBand, VibrationalState, PairingGap
 *   L2 Core Concepts: rigid/non-rigid rotor, anharmonic vibrator,
 *                     moment of inertia, backbending, pairing collapse
 *   L3 Math Structures: rotational algebra SO(3), cranking model,
 *                       BCS theory gap equation
 *   L4 Fundamental Laws: I(I+1) rotational rule, BCS gap equation
 *   L5 Computational Methods: BCS iterative solution, HFB method
 *   L6 Canonical Systems: ^238U rotational band, ^120Sn vibrational,
 *                         pairing rotation
 *   L7 Applications: rotational damping, superdeformation,
 *                    identical bands
 *
 * Course alignment:
 *   MIT 22.101 §8–9       (Collective model, pairing)
 *   Krane Ch.5 §7–9       (Rotational & vibrational spectra)
 *   Wong Ch.8–9           (Collective motion, pairing)
 *
 * Nuclear collective models describe the coherent motion of many
 * nucleons. They complement the independent-particle shell model
 * and are essential for deformed nuclei.
 *
 * Rotational spectra: E(J) = (ħ²/2ℐ) · J(J+1)
 * Vibrational spectra: E(n) = n·ħω
 *
 * References:
 *   Bohr & Mottelson, "Nuclear Structure" Vol. II (1975)
 *   Ring & Schuck, "The Nuclear Many-Body Problem" (1980)
 *   Stephens & Simon, Nucl. Phys. A183, 257 (1972) — backbending
 *   Twin et al., Phys. Rev. Lett. 57, 811 (1986) — superdeformation
 */

#ifndef COLLECTIVE_MODEL_H
#define COLLECTIVE_MODEL_H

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
 * @brief Moment of inertia of a deformed nucleus
 *
 * The moment of inertia characterizes the rotational response:
 *   E_rot(J) = (ħ²/2ℐ) · J(J+1)
 *
 * For a rigid rotor with deformation β₂:
 *   ℐ_rigid = (2/5) A M_N R₀² (1 + √(5/16π) β₂ + ...)
 *
 * The hydrodynamic (irrotational flow) moment:
 *   ℐ_irrot = (3/4π) A M_N R₀² β₂²
 *
 * Experimental moments of inertia lie between these two limits
 * (typically 30–60% of rigid-body value), reflecting pairing
 * correlations that reduce the effective moment.
 *
 * Ref: Bohr & Mottelson Vol. II, §4.2
 */
typedef struct {
    double I_rigid;         /**< rigid-body moment of inertia [MeV⁻¹] */
    double I_irrot;         /**< irrotational flow moment [MeV⁻¹] */
    double I_eff;           /**< effective moment (pairing-reduced) [MeV⁻¹] */
    double A_mass;          /**< mass number */
    double beta2;           /**< quadrupole deformation */
    double pairing_gap;     /**< pairing gap Δ [MeV] */
    double cranking_freq;   /**< rotational frequency ω [MeV/ħ] */
} MomentOfInertia;

/**
 * @brief Rotational band
 *
 * A sequence of nuclear states connected by strong E2 transitions
 * following the I(I+1) rule.
 *
 * Ground-state band (g.s.b.) of even-even nuclei:
 *   J^π = 0⁺, 2⁺, 4⁺, 6⁺, ...
 *   E(J) = A·J(J+1)   where A = ħ²/(2ℐ)
 *
 * Deviations from the I(I+1) rule:
 *   E(J) = A·J(J+1) + B·[J(J+1)]² + ...
 * where the B term accounts for centrifugal stretching.
 *
 * Backbending: sudden increase in moment of inertia at high spin,
 * signaling band crossing (alignment of a high-j pair).
 *
 * Ref: Krane §5.7, Wong §8.2
 */
typedef struct {
    int n_states;           /**< number of states in band */
    double *spin;           /**< spin J [ħ] */
    double *energy;         /**< excitation energy [MeV] */
    double *e2_transition;  /**< B(E2; J→J−2) [e²·fm⁴] */
    double A_coeff;         /**< rotational constant A = ħ²/(2ℐ) [MeV] */
    double B_coeff;         /**< centrifugal stretching B [MeV] */
    double I_fitted;        /**< fitted moment of inertia [ħ²/MeV] */
    double e_2plus;         /**< energy of first 2⁺ state [MeV] */
    double r_42;            /**< ratio E(4⁺)/E(2⁺) (ideal rotor = 10/3 ≈ 3.33) */
    int K;                  /**< band head K quantum number */
    int parity;             /**< band parity (+1 or -1) */
} RotationalBand;

/**
 * @brief Vibrational state / phonon spectrum
 *
 * Spherical vibrational nuclei exhibit:
 * - One-phonon 2⁺ state at E = ħω
 * - Two-phonon triplet (0⁺, 2⁺, 4⁺) at E ≈ 2ħω
 * - Three-phonon quintet at E ≈ 3ħω
 *
 * Anharmonicities cause deviations from harmonic spectrum.
 * The U(5) dynamical symmetry of the Interacting Boson Model (IBM)
 * provides the limiting case of an anharmonic vibrator.
 *
 * Ref: Arima & Iachello, Ann. Phys. 99, 253 (1976) — IBM
 */
typedef struct {
    int n_phonon_max;       /**< maximum phonon number */
    double hbar_omega;      /**< phonon energy ħω [MeV] */
    double anharmonicity;   /**< anharmonicity parameter ε */
    double *energies;       /**< energies by phonon number */
    int *spins;             /**< possible spins for each phonon number */
    int *multiplicities;    /**< number of states at each phonon number */
} VibrationalSpectrum;

/**
 * @brief Pairing gap from BCS theory
 *
 * In the BCS treatment, nucleons near the Fermi surface form
 * Cooper pairs, leading to:
 * - A pairing gap Δ in the single-particle spectrum
 * - Diffuse Fermi surface (occupation probability v_k²)
 * - Quasiparticle energies E_k = √[(ε_k−λ)² + Δ²]
 *
 * The gap equation:
 *   1/G = Σ_k 1/[2√((ε_k−λ)² + Δ²)]
 *
 * where G is the pairing strength and the sum runs over
 * single-particle states in the pairing window.
 *
 * Ref: Belyaev, Mat. Fys. Medd. Dan. Vid. Selsk. 31, no.11 (1959)
 *      Kisslinger & Sorensen, Rev. Mod. Phys. 35, 853 (1963)
 */
typedef struct {
    double Delta;           /**< pairing gap [MeV] */
    double lambda;          /**< chemical potential / Fermi energy [MeV] */
    double G;               /**< pairing strength [MeV] */
    int n_levels;           /**< number of single-particle levels */
    double *epsilon;        /**< single-particle energies [MeV] */
    double *v2;             /**< occupation probabilities v_k² */
    double *u2;             /**< emptiness probabilities u_k² = 1−v_k² */
    double *E_qp;           /**< quasiparticle energies [MeV] */
    int iterations;         /**< iterations to converge */
    int converged;          /**< 1 if converged, 0 otherwise */
} BCSPairing;

/* ========================================================================
 * L2: Rotational API
 * ======================================================================== */

/**
 * @brief Compute rigid-body moment of inertia
 * @param A Mass number
 * @param r0 Radius parameter [fm]
 * @param beta2 Quadrupole deformation β₂
 * @return MomentOfInertia with rigid-body and irrotational values
 *
 * ℐ_rigid = (2/5) A M_N R₀² (1 + 0.31 β₂ + 0.44 β₂²)
 *
 * where R₀ = r₀ · A^(1/3) in fm, then converted to MeV⁻¹ units
 * using 1 MeV⁻¹ = ħ²/(1 MeV) in fm².
 *
 * ħ²/(2M_N) ≈ 20.74 MeV·fm²  (useful conversion)
 */
MomentOfInertia moment_of_inertia_compute(double A, double r0, double beta2);

/**
 * @brief Compute effective moment of inertia with pairing reduction
 * @param moi MomentOfInertia with rigid value set
 * @param Delta Pairing gap [MeV]
 * @param hw0 Harmonic oscillator energy [MeV]
 * @return Effective moment ℐ_eff [MeV⁻¹]
 *
 * The pairing reduction for a deformed nucleus:
 *   ℐ_eff ≈ ℐ_rigid · [1 − g(Δ/ħω₀)]
 *
 * where g is a function that increases with Δ.
 * For large Δ (strong pairing), ℐ_eff ≪ ℐ_rigid.
 * For Δ→0 (high spin / heating), ℐ_eff → ℐ_rigid.
 *
 * This explains the observed 30–60% of rigid-body value
 * for low-spin states in rare-earth and actinide nuclei.
 *
 * Ref: Migdal, Nucl. Phys. 13, 655 (1959)
 */
double moment_of_inertia_pairing_reduced(const MomentOfInertia *moi,
                                          double Delta, double hw0);

/**
 * @brief Initialize a rotational band
 * @param n_states Number of states in band
 * @param K Band head K (0 for g.s.b. of even-even)
 * @param parity Band parity
 * @return Allocated RotationalBand
 * @note Caller must call rotational_band_free()
 */
RotationalBand rotational_band_alloc(int n_states, int K, int parity);

/**
 * @brief Free rotational band memory
 */
void rotational_band_free(RotationalBand *band);

/**
 * @brief Compute rigid-rotor energies
 * @param band RotationalBand (I_fitted must be set)
 *
 * Fills band->spin[] and band->energy[] with:
 *   J = K, K+1, K+2, ... (K=0 even-even: J = 0, 2, 4, ...)
 *   E(J) = A·J(J+1)  where A = ħ²/(2ℐ)
 *
 * For K=0 even-even bands, odd spins are forbidden by symmetry.
 * For K=1/2 bands, the Coriolis decoupling term a·(−1)^(J+½)·(J+½)
 * produces signature splitting (staggering in energy).
 */
void rotational_energies_rigid(RotationalBand *band);

/**
 * @brief Compute rotational energies with centrifugal stretching
 * @param band RotationalBand
 * @param A Rotational constant [MeV]
 * @param B Centrifugal stretching constant [MeV]
 *
 * E(J) = A·J(J+1) + B·[J(J+1)]²
 *
 * The B term arises from the increase in moment of inertia
 * as the nucleus stretches at higher rotational frequencies.
 * For well-deformed rare-earth nuclei, B/A is small (~10⁻³).
 */
void rotational_energies_stretching(RotationalBand *band, double A, double B);

/**
 * @brief Compute B(E2) values for rotational band
 * @param band RotationalBand
 * @param Q0 Intrinsic quadrupole moment [e·fm²]
 *
 * B(E2; J→J−2) = (5/16π) Q₀² · ⟨J K 2 0|J−2 K⟩²
 *
 * For K=0 ground-state bands, the Clebsch-Gordan coefficient
 * gives the Alaga rule values.
 *
 * Ref: Alaga et al., Mat. Fys. Medd. Dan. Vid. Selsk. 29, no.9 (1955)
 */
void rotational_e2_transitions(RotationalBand *band, double Q0);

/**
 * @brief Detect backbending in a rotational band
 * @param band RotationalBand with energies filled
 * @return Spin at which backbending occurs, or 0 if none
 *
 * Backbending is detected by the S-shape in ℐ(2) vs ω²:
 *   2ℐ/ħ² = (4J−2) / [E(J)−E(J−2)]
 *   (ħω)² = [E(J)−E(J−2)]² / 4
 *
 * A local minimum in ℐ(2)(ω) indicates backbending,
 * signaling the crossing of the ground-state band with
 * an aligned two-quasiparticle band (s-band).
 *
 * Ref: Stephens & Simon (1972)
 */
double rotational_backbending_spin(const RotationalBand *band);

/* ========================================================================
 * L3: Vibrational API
 * ======================================================================== */

/**
 * @brief Allocate vibrational spectrum
 * @param n_phonon_max Maximum phonon number
 * @return Allocated VibrationalSpectrum
 * @note Caller must call vib_spectrum_free()
 */
VibrationalSpectrum vib_spectrum_alloc(int n_phonon_max);

/**
 * @brief Free vibrational spectrum memory
 */
void vib_spectrum_free(VibrationalSpectrum *spec);

/**
 * @brief Compute harmonic vibrational spectrum
 * @param spec VibrationalSpectrum
 * @param hbar_omega Phonon energy [MeV]
 *
 * E_n = n·ħω  (n = 0, 1, 2, ...)
 *
 * The n-phonon multiplet contains states with spins given by
 * coupling n quadrupole phonons: (2^+)ⁿ → J.
 *
 * n=0: 0⁺
 * n=1: 2⁺
 * n=2: 0⁺, 2⁺, 4⁺  (triplet, E=2ħω)
 * n=3: 0⁺, 2⁺, 3⁺, 4⁺, 6⁺  (quintet, E=3ħω)
 */
void vib_spectrum_harmonic(VibrationalSpectrum *spec, double hbar_omega);

/**
 * @brief Compute anharmonic vibrational spectrum
 * @param spec VibrationalSpectrum
 * @param hbar_omega Harmonic phonon energy [MeV]
 * @param eps Anharmonicity parameter (dimensionless, ~0.02–0.10)
 *
 * E_n = n·ħω + ε·n(n−1)/2
 *
 * The positive anharmonicity term ε·n(n−1)/2 raises the energy
 * of multi-phonon states relative to the harmonic limit.
 *
 * This approaches the U(5) limit of IBM for ε ≪ 1.
 *
 * Ref: Arima & Iachello, Phys. Rev. Lett. 35, 1069 (1975)
 */
void vib_spectrum_anharmonic(VibrationalSpectrum *spec,
                              double hbar_omega, double eps);

/* ========================================================================
 * L4: Pairing & BCS API
 * ======================================================================== */

/**
 * @brief Compute average pairing gap from even-odd mass differences
 * @param A Mass number
 * @return Δ = 12/√A [MeV]
 *
 * This empirical relation captures the general A-dependence
 * of pairing gaps across the nuclear chart.
 *
 * More refined parametrizations include isospin dependence:
 * Δ_n ≈ Δ_p ≈ 12/√A for nuclei not too far from stability.
 *
 * Ref: Bohr & Mottelson Vol. I, §2.4
 */
double pairing_gap_average(double A);

/**
 * @brief Compute five-point pairing gap from masses
 * @param M_Aminus2 Mass of (A−2, Z) nuclide [MeV/c²]
 * @param M_Aminus1 Mass of (A−1, Z) [MeV/c²]
 * @param M_A Mass of (A, Z) [MeV/c²]
 * @param M_Aplus1 Mass of (A+1, Z) [MeV/c²]
 * @param M_Aplus2 Mass of (A+2, Z) [MeV/c²]
 * @return Five-point pairing gap Δ₅ [MeV]
 *
 * Δ₅(A) = (−1)^A/8 · [M(A−2) − 4M(A−1) + 6M(A) − 4M(A+1) + M(A+2)]
 *
 * This finite-difference formula filters out smooth (liquid-drop)
 * contributions and isolates the odd-even staggering from pairing.
 *
 * Ref: Jensen et al., Phys. Rev. C 30, 1800 (1984)
 */
double pairing_gap_five_point(double M_Aminus2, double M_Aminus1,
                               double M_A, double M_Aplus1, double M_Aplus2);

/**
 * @brief Initialize BCS calculation
 * @param n_levels Number of single-particle levels
 * @param G Pairing strength [MeV]
 * @return Allocated BCSPairing
 * @note Caller must call bcs_pairing_free()
 */
BCSPairing bcs_pairing_alloc(int n_levels, double G);

/**
 * @brief Free BCS pairing memory
 */
void bcs_pairing_free(BCSPairing *bcs);

/**
 * @brief Solve BCS gap equation
 * @param bcs BCSPairing with epsilon[] and G set
 * @param pairing_window_hw Half-width of pairing window around λ [MeV]
 * @param max_iter Maximum iterations
 * @param tol Convergence tolerance [MeV]
 * @return 0 if converged, -1 if not
 *
 * Solves the BCS equations:
 *
 * Gap:    Δ = G · Σ_k u_k v_k
 * Number: N = Σ_k v_k²
 * where:
 *   u_k² = ½ [1 + (ε_k−λ)/E_k]
 *   v_k² = ½ [1 − (ε_k−λ)/E_k]
 *   E_k  = √[(ε_k−λ)² + Δ²]
 *
 * Iterative procedure:
 * 1. Guess initial Δ, λ
 * 2. Compute v_k², u_k², E_k
 * 3. Update Δ from gap equation
 * 4. Adjust λ to conserve particle number
 * 5. Repeat until convergence
 *
 * Ref: BCS — Bardeen, Cooper & Schrieffer, Phys. Rev. 108, 1175 (1957)
 *      Nuclear: Belyaev (1959), Kisslinger & Sorensen (1963)
 */
int bcs_solve(BCSPairing *bcs, double pairing_window_hw,
              int max_iter, double tol);

/**
 * @brief Compute pairing condensation energy
 * @param bcs Solved BCSPairing
 * @return E_cond = ½ Σ_k [ε_k − E_k + G·v_k⁴] − ½G Σ_k v_k² [MeV]
 *
 * This is the energy gained by forming Cooper pairs.
 * It measures the extra binding from pairing correlations.
 */
double bcs_condensation_energy(const BCSPairing *bcs);

/**
 * @brief Compute pairing rotational moment of inertia
 * @param bcs Solved BCSPairing
 * @param j2 Single-particle j² values (size = n_levels)
 * @return ℐ_pair = Σ_{k,l} (j²)_{kl} (u_k v_l − v_k u_l)² / (E_k+E_l) [MeV⁻¹]
 *
 * The Inglis cranking formula with BCS correlations gives
 * the pairing-reduced moment of inertia.
 *
 * Ref: Inglis, Phys. Rev. 96, 1059 (1954)
 *      Belyaev (1959) — with pairing
 */
double bcs_cranking_moment(const BCSPairing *bcs, const double *j2);

/* ========================================================================
 * L6: Variable Moment of Inertia (VMI) Model
 * ======================================================================== */

/**
 * @brief Variable Moment of Inertia (VMI) model energies
 *
 * The VMI model parametrizes the rotational spectrum as:
 *   E(J) = J(J+1)/(2ℐ_J) + ½C(ℐ_J − ℐ₀)²
 *
 * where ℐ_J is determined by minimizing E(J) for each J.
 * This yields a transcendental equation:
 *   ℐ_J³ − ℐ₀ ℐ_J² = J(J+1)/(2C)
 *
 * The VMI model reproduces both the rigid-rotor limit (C→∞)
 * and deviations at higher spins (finite C provides softness).
 *
 * @param J Spin
 * @param I0 Ground-state moment of inertia [MeV⁻¹]
 * @param C Stiffness parameter [MeV³]
 * @return Rotational energy E(J) [MeV]
 *
 * Ref: Mariscotti et al., Phys. Rev. 178, 1864 (1969)
 *      Scharff-Goldhaber et al., Phys. Rev. Lett. 26, 133 (1971)
 */
double vmi_energy(double J, double I0, double C);

/**
 * @brief VMI model for a full band
 * @param J_array Spin values
 * @param n Number of states
 * @param I0 Ground-state moment [MeV⁻¹]
 * @param C Stiffness [MeV³]
 * @param E_out Output energies [MeV]
 *
 * Complexity: O(n · max_iter) where each J requires root-finding
 * for the VMI transcendental equation.
 */
void vmi_band(const double *J_array, int n, double I0, double C, double *E_out);

/* ========================================================================
 * L7: Application — Nuclear Compressibility and Breathing Mode
 * ======================================================================== */

/**
 * @brief Isoscalar giant monopole resonance (breathing mode) energy
 * @param A Mass number
 * @return E_GMR ≈ 80/A^(1/3) [MeV]
 *
 * The GMR is a collective compression mode where the nucleus
 * oscillates radially. Its energy provides a direct measure
 * of nuclear incompressibility K_nm.
 *
 *   E_GMR = √(ħ²K_A / (m_N ⟨r²⟩))
 *
 * where K_A is the finite-nucleus incompressibility.
 *
 * Measured values: E_GMR ≈ 80/A^(1/3) MeV, giving K_nm ≈ 230 ± 20 MeV.
 *
 * Ref: Blaizot, Phys. Rep. 64, 171 (1980)
 *      Youngblood et al., Phys. Rev. Lett. 39, 1188 (1977)
 */
double giant_monopole_energy(double A);

/**
 * @brief Isoscalar giant quadrupole resonance energy
 * @param A Mass number
 * @return E_GQR ≈ 63/A^(1/3) [MeV]
 *
 * The GQR is a shape oscillation mode and probes
 * the nuclear restoring force against deformation.
 *
 * Ref: Bertrand, Ann. Rev. Nucl. Sci. 26, 457 (1976)
 */
double giant_quadrupole_energy(double A);

#ifdef __cplusplus
}
#endif

#endif /* COLLECTIVE_MODEL_H */
