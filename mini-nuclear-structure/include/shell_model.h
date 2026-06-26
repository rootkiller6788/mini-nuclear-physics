/**
 * @file shell_model.h
 * @brief Nuclear shell model: magic numbers, spin-orbit coupling, single-particle states
 *
 * Knowledge coverage:
 *   L1 Definitions: ShellModelState, MagicNumbers, energy level labels
 *   L2 Core Concepts: shell closure, spin-orbit splitting, jj-coupling
 *   L3 Math Structures: angular momentum algebra, Clebsch-Gordan coefficients,
 *                       spherical harmonic oscillator wavefunctions
 *   L4 Fundamental Laws: Schrödinger equation with spin-orbit and l² terms
 *   L5 Computational Methods: Numerov integration, shell filling algorithm
 *   L6 Canonical Systems: harmonic oscillator basis, Nilsson deformed shell model
 *
 * Course alignment:
 *   MIT 22.101 §5–7     (Shell model, single-particle states)
 *   Krane Ch.5          (Nuclear shell model)
 *   Wong Ch.6–7         (Shell model, deformed nuclei)
 *
 * The nuclear shell model is one of the two pillars of nuclear structure
 * (alongside the collective model). It explains:
 * - Magic numbers: 2, 8, 20, 28, 50, 82, 126
 * - Ground-state spins and parities
 * - Nuclear isomerism
 * - β-decay systematics
 *
 * Key historical paper: Mayer, Phys. Rev. 75, 1969 (1949)
 *                       Haxel, Jensen & Suess, Phys. Rev. 75, 1766 (1949)
 *
 * References:
 *   Mayer & Jensen, "Elementary Theory of Nuclear Shell Structure" (1955)
 *   Bohr & Mottelson, "Nuclear Structure" Vol. I (1969)
 *   Heyde, "The Nuclear Shell Model" (1994)
 *   Caurier et al., Rev. Mod. Phys. 77, 427 (2005)
 */

#ifndef SHELL_MODEL_H
#define SHELL_MODEL_H

#include "nuclear_constants.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L1: Core Data Types — Shell model quantum numbers and states
 * ======================================================================== */

/**
 * @brief Single-particle quantum numbers in the shell model
 *
 * Each nucleon occupies a state labeled by:
 * - n (principal quantum number, 0, 1, 2, ...)
 * - l (orbital angular momentum, 0, 1, 2, ...)
 * - j (total angular momentum, j = |l ± ½|)
 * - m_j (projection of j, −j, ..., +j)
 * - t_z (isospin projection, +½ for neutron, −½ for proton)
 *
 * The spectroscopic notation: n·ℓ_j, e.g. 0g_{9/2}, 1d_{5/2}
 * where ℓ = s,p,d,f,g,h,i,... for l = 0,1,2,3,4,5,6,...
 *
 * Ref: Mayer & Jensen (1955), Krane §5.2
 */
typedef struct {
    int n;                  /**< principal quantum number (radial nodes = n) */
    int l;                  /**< orbital angular momentum quantum number */
    double j;               /**< total angular momentum (half-integer) */
    double m_j;             /**< projection of j */
    double t_z;             /**< isospin projection (±½) */
    int index;              /**< state index in ordering (0-based) */
} ShellState;

/**
 * @brief Single-particle energy level in the shell model
 *
 * Energy of a harmonic oscillator plus spin-orbit and l² corrections.
 *
 * In the Nilsson model extension:
 *   E_nlj = (N + 3/2)ħω₀ − κ ħω₀ [2l·s + μ(l² − ⟨l²⟩_N)]
 *
 * where N = 2(n−1) + l is the oscillator shell number,
 * l·s = ½[j(j+1) − l(l+1) − ¾],
 * and κ, μ are Nilsson parameters.
 *
 * Ref: Nilsson, Mat. Fys. Medd. Dan. Vid. Selsk. 29, no.16 (1955)
 */
typedef struct {
    int n;                  /**< principal quantum number */
    int l;                  /**< orbital angular momentum */
    double j;               /**< total angular momentum */
    double e_ho;            /**< harmonic oscillator energy [MeV] (N+3/2)ħω₀ */
    double e_ls;            /**< spin-orbit correction [MeV] */
    double e_ll;            /**< l² correction [MeV] */
    double e_total;         /**< total single-particle energy [MeV] */
    int N_shell;            /**< oscillator shell N = 2n+l */
    char label[8];          /**< spectroscopic label like "0g9/2" */
    int degeneracy;         /**< 2j+1 = number of m_j states */
    int cumulative;         /**< cumulative occupancy up to this level */
    int is_magic;           /**< 1 if this level closes a major shell */
} ShellLevel;

/**
 * @brief Shell model energy spectrum for a given mass range
 *
 * Contains ordered single-particle levels with energies.
 * The ordering depends on A through ħω₀(A) and the spin-orbit splitting.
 */
typedef struct {
    int n_levels;           /**< number of single-particle levels */
    ShellLevel *levels;     /**< array of n_levels */
    double hw0;             /**< ħω₀ [MeV] for this mass region */
    double kappa;           /**< spin-orbit strength κ */
    double mu;              /**< l² correction μ (Nilsson parameter) */
    int magic_numbers[8];   /**< extracted magic numbers */
    int n_magic;            /**< number of magic numbers found */
} ShellSpectrum;

/**
 * @brief Magic numbers data
 *
 * The seven canonical nuclear magic numbers:
 *   2, 8, 20, 28, 50, 82, 126
 *
 * These correspond to large shell gaps after filling
 * complete major oscillator shells with spin-orbit splitting.
 *
 * Additional semi-magic numbers (weaker shell closures):
 *   6, 14, 16, 32, 40, 56, 58, 64, ...
 *
 * Ref: Krane §5.2 Table 5.1
 */
typedef struct {
    int numbers[8];         /**< canonical magic numbers */
    int count;              /**< number of magic numbers (7) */
    int semi_magic[12];     /**< semi-magic numbers */
    int semi_count;         /**< number of semi-magic numbers */
} MagicNumbers;

/* ========================================================================
 * L2: Core Concepts — Spin-orbit coupling, angular momentum algebra
 * ======================================================================== */

/**
 * @brief Spin-orbit coupling expectation value ⟨l·s⟩
 *
 * For a state with quantum numbers n, l, j:
 *   ⟨l·s⟩ = ½ [j(j+1) − l(l+1) − s(s+1)]
 *
 * where s = ½ for nucleons.
 *
 * This gives:
 * - ⟨l·s⟩ = +l/2   for j = l + ½ (aligned)
 * - ⟨l·s⟩ = −(l+1)/2 for j = l − ½ (anti-aligned)
 *
 * The spin-orbit splitting is:
 *   ΔE_ls = E_{j=l-½} − E_{j=l+½} = −⟨V_ls⟩ · (2l+1)/2
 *
 * This splitting is crucial: it pushes the j = l+½ state down
 * and brings it into the previous oscillator shell, creating
 * the magic numbers. For example, 1g_{9/2} (j=4.5) drops into
 * the N=4 shell, creating the 50 magic number.
 *
 * Ref: Mayer (1949), Krane §5.2
 */
typedef struct {
    double l;               /**< orbital angular momentum */
    double s;               /**< spin (0.5 for nucleons) */
    double j;               /**< total angular momentum */
    double ls_expect;       /**< ⟨l·s⟩ */
    double ls_splitting;    /**< spin-orbit splitting [MeV] */
} SpinOrbit;

/**
 * @brief Clebsch-Gordan coefficient for angular momentum coupling
 *
 * Couples two angular momenta j₁ and j₂ to total J:
 *   |j₁ m₁⟩ ⊗ |j₂ m₂⟩ = Σ_{JM} C^{JM}_{j₁m₁,j₂m₂} |JM⟩
 *
 * In nuclear structure, these appear in:
 * - Two-nucleon wavefunction coupling
 * - Deformed basis → spherical basis transformation
 * - Electromagnetic transition amplitudes
 *
 * For the common case j₂ = ½ (spin-½ coupling to orbital angular momentum):
 *   C^{j,m+½}_{l,m; ½,+½} = √[(l±m+½)/(2l+1)]  for j = l±½
 *
 * Ref: Edmonds, "Angular Momentum in Quantum Mechanics" (1957)
 *      Rose, "Elementary Theory of Angular Momentum" (1957)
 */
typedef struct {
    double j1, j2, J;       /**< angular momenta being coupled */
    double m1, m2, M;       /**< projections */
    double value;           /**< Clebsch-Gordan coefficient */
} ClebschGordan;

/* ─── Core L1 API ─────────────────────────────────────────────────────── */

/**
 * @brief Get standard magic numbers
 * @return MagicNumbers struct with canonical values
 *
 * Stable nuclei exist only at these numbers because of large shell gaps.
 * Doubly-magic nuclei (Z and N both magic): ^4He, ^16O, ^40Ca, ^48Ca,
 * ^56Ni, ^100Sn, ^132Sn, ^208Pb.
 */
MagicNumbers magic_numbers_get(void);

/**
 * @brief Check if number is magic
 * @param N Neutron or proton number
 * @return 1 if magic, 0 otherwise
 */
int is_magic_number(int N);

/**
 * @brief Check if number is semi-magic
 * @param N Nucleon number
 * @return 1 if semi-magic, 0 otherwise
 */
int is_semi_magic(int N);

/* ─── L2 Spin-Orbit API ───────────────────────────────────────────────── */

/**
 * @brief Compute spin-orbit expectation value
 * @param l Orbital angular momentum
 * @param j Total angular momentum (j = l ± ½)
 * @param s Spin (0.5 for nucleons)
 * @return SpinOrbit struct with ⟨l·s⟩
 *
 * Complexity: O(1)
 * Theorem: ⟨l·s⟩ = ½[j(j+1) − l(l+1) − s(s+1)]
 */
SpinOrbit spin_orbit_compute(int l, double j, double s);

/**
 * @brief Compute spin-orbit energy splitting
 * @param l Orbital angular momentum
 * @param hw0 Harmonic oscillator energy [MeV]
 * @param kappa Spin-orbit coupling strength (default NC_LS_KAPPA)
 * @return Energy splitting ΔE between j = l−½ and j = l+½ [MeV]
 *
 * The spin-orbit potential is:
 *   V_ls = −κ · ħω₀ · (2l·s)/ħ²
 *
 * giving splitting:
 *   ΔE = −κ·ħω₀ · (2l+1)
 */
double spin_orbit_splitting(int l, double hw0, double kappa);

/* ─── L3 Shell Spectrum API ───────────────────────────────────────────── */

/**
 * @brief Compute harmonic oscillator energy for shell N
 * @param N Oscillator shell number N = 0, 1, 2, ...
 * @param hw0 ħω₀ [MeV]
 * @return (N + 3/2) · ħω₀ [MeV]
 *
 * The harmonic oscillator has equally spaced shells.
 * Each shell N contains states with l = N, N−2, N−4, ..., 1 or 0,
 * each with degeneracy 2(2l+1) (spin × orbital).
 * Total degeneracy of shell N: (N+1)(N+2).
 *
 * Ref: Krane §5.2, Eq. (5.14)
 */
double harmonic_oscillator_energy(int N, double hw0);

/**
 * @brief Get degeneracy of harmonic oscillator shell N
 * @param N Shell number
 * @return Total number of nucleons that can occupy shell N = (N+1)(N+2)
 *
 * This gives the cumulative shell filling:
 * N=0: 2  (1s_{1/2}) → magic 2
 * N=1: 6  (1p_{3/2}, 1p_{1/2}) → cumulative 8
 * N=2: 12 (1d, 2s) → cumulative 20
 * N=3: 20 (1f, 2p) → cumulative 40
 * But spin-orbit splitting modifies this to produce the actual magic numbers.
 */
int ho_shell_degeneracy(int N);

/**
 * @brief Compute single-particle energy with Nilsson parametrization
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param j Total angular momentum
 * @param hw0 Harmonic oscillator energy [MeV]
 * @param kappa Spin-orbit strength κ
 * @param mu l² correction parameter μ
 * @return ShellLevel with full energy decomposition
 *
 * E = (N+3/2)ħω₀ − κħω₀[2⟨l·s⟩ + μ⟨l²−⟨l²⟩_N⟩]
 *
 * where ⟨l²⟩_N = N(N+3)/2 is the average l² in shell N.
 *
 * Ref: Nilsson (1955), Bohr & Mottelson Vol. I
 */
ShellLevel shell_level_compute(int n, int l, double j,
                                double hw0, double kappa, double mu);

/**
 * @brief Build the full shell model spectrum
 * @param hw0 Harmonic oscillator energy [MeV]
 * @param kappa Spin-orbit strength
 * @param mu l² strength
 * @param max_N Maximum oscillator shell N
 * @return ShellSpectrum with ordered levels
 * @note Caller must call shell_spectrum_free()
 *
 * Generates all states up to N = max_N, computes energies,
 * sorts by energy, and identifies magic number closures.
 *
 * The shell gaps that produce magic numbers appear when
 * high-j states are pushed down by spin-orbit coupling
 * into the previous oscillator shell.
 */
ShellSpectrum shell_spectrum_build(double hw0, double kappa, double mu, int max_N);

/**
 * @brief Free ShellSpectrum memory
 */
void shell_spectrum_free(ShellSpectrum *spec);

/**
 * @brief Compute shell gap energies
 * @param spec ShellSpectrum
 * @param gaps Output array of gap sizes [MeV] (size = spec->n_levels - 1)
 *
 * Gap between occupied level i and next level i+1:
 *   ΔE_i = E_{i+1} − E_i
 *
 * Magic numbers correspond to large positive gaps.
 * The function fills gaps[] in order of the level sequence.
 */
void shell_gaps(const ShellSpectrum *spec, double *gaps);

/**
 * @brief Fill shells according to Aufbau principle
 *
 * Starting from the lowest energy level, fill with nucleons
 * (protons or neutrons separately), observing Pauli principle
 * (at most one nucleon per m_j state).
 *
 * @param spec ShellSpectrum
 * @param n_nucleons Number of nucleons to fill
 * @param occupancy Output array of occupancy fractions [0,1]
 *                  (size = spec->n_levels)
 *
 * Returns the Fermi level energy and occupied configuration.
 * The last partially filled level defines the valence space.
 *
 * Ref: Krane §5.2, "Filling of shells"
 */
void shell_fill(const ShellSpectrum *spec, int n_nucleons, double *occupancy);

/**
 * @brief Get the j-value of the valence orbital
 * @param spec ShellSpectrum
 * @param occupancy Occupancy array from shell_fill()
 * @return Total angular momentum j of the last occupied level
 *
 * From the shell model, this predicts the ground-state spin
 * for odd-A nuclei (the single-particle estimate).
 * For odd-odd nuclei, Nordheim rules apply.
 *
 * Ref: Brennan & Bernstein, Phys. Rev. 120, 927 (1960) — Nordheim rules
 */
double valence_j(const ShellSpectrum *spec, const double *occupancy);

/* ─── L5 Computational API ────────────────────────────────────────────── */

/**
 * @brief Numerov integration for radial Schrödinger equation
 *
 * Solves: −(ħ²/2m) d²u/dr² + V_eff(r) u = E u
 * for reduced radial wavefunction u(r) = r·R(r).
 *
 * The effective potential includes centrifugal term:
 *   V_eff(r) = V(r) + ħ²l(l+1)/(2mr²)
 *
 * @param V Potential energy array [MeV] (size = n_points)
 * @param r Radial grid [fm] (equally spaced)
 * @param n_points Number of grid points
 * @param l Orbital angular momentum
 * @param E_guess Initial energy guess [MeV]
 * @param u Output reduced wavefunction (size = n_points)
 * @param E_out Output converged energy [MeV]
 * @return 0 on success
 *
 * Uses outward integration from r_min and inward from r_max,
 * matching at classical turning point.
 *
 * Ref: Numerov, Publ. Obs. Central Astrophys. Russ. 2, 188 (1923)
 *      C. Froese Fischer, "The Hartree-Fock Method for Atoms" (1977)
 */
int numerov_radial(const double *V, const double *r, int n_points,
                   int l, double E_guess, double *u, double *E_out);

/* ─── Clebsch-Gordan API ──────────────────────────────────────────────── */

/**
 * @brief Compute Clebsch-Gordan coefficient C^{J,M}_{j1,m1; j2,m2}
 *
 * For spin-½ coupling to orbital angular momentum (j₂ = ½, s = ½):
 *
 * j = l + ½ (stretched):
 *   C^{j, m+½}_{l,m; ½,+½} = √[(l+m+½)/(2l+1)]
 *   C^{j, m+½}_{l,m+1; ½,−½} = √[(l−m+½)/(2l+1)]
 *
 * j = l − ½ (jackknife):
 *   C^{j, m+½}_{l,m; ½,+½} = −√[(l−m+½)/(2l+1)]
 *   C^{j, m+½}_{l,m+1; ½,−½} = √[(l+m+½)/(2l+1)]
 *
 * @param j1 First angular momentum
 * @param m1 First projection
 * @param j2 Second angular momentum (= 0.5 for spin coupling)
 * @param m2 Second projection
 * @param J Total angular momentum
 * @param M Total projection
 * @return ClebschGordan struct
 *
 * This implements the special case j₂ = ½ analytically.
 * For general angular momenta, see Racah algebra methods.
 */
ClebschGordan clebsch_gordan_half(double j1, double m1,
                                   double j2, double m2,
                                   double J, double M);

/**
 * @brief Compute Racah W coefficient (6-j symbol)
 *
 * The 6-j symbol {j₁ j₂ j₁₂; j₃ J j₂₃} describes the recoupling
 * of three angular momenta. It appears in:
 * - Two-particle matrix elements in the shell model
 * - Seniority scheme calculations
 *
 * For small integer/half-integer values, computed via the
 * Racah sum formula.
 *
 * @param j1, j2, j3 Angular momenta
 * @param J12, J23 Intermediate couplings
 * @return 6-j symbol value
 *
 * Ref: Racah, Phys. Rev. 62, 438 (1942)
 */
double six_j_symbol(double j1, double j2, double j3,
                    double J12, double J23);

#ifdef __cplusplus
}
#endif

#endif /* SHELL_MODEL_H */
