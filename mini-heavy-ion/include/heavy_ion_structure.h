#ifndef HEAVY_ION_STRUCTURE_H
#define HEAVY_ION_STRUCTURE_H

/* ================================================================
 * heavy_ion_structure.h — nuclear structure for heavy-ion physics
 *
 * Covers L1 Definitions (liquid drop, shell model, deformations),
 * L2 Core Concepts (macroscopic-microscopic method, pairing),
 * L4 Fundamental Laws (Bethe-Weizsäcker formula, Strutinsky method),
 * L6 Canonical Systems (superheavy island, fission barriers).
 *
 * Reference: A. Bohr & B.R. Mottelson, "Nuclear Structure" Vols. 1-2
 *            S.G. Nilsson & I. Ragnarsson, "Shapes and Shells in
 *            Nuclear Structure" (1995)
 *            W.D. Myers & W.J. Swiatecki, Ann. Phys. 55, 395 (1969)
 * ================================================================ */

#include "heavy_ion_core.h"

/* ------------------------------------------------------------------
 * L1/L4: Liquid drop model and Bethe-Weizsäcker mass formula
 * ------------------------------------------------------------------ */

/**
 * nuclear_binding_energy_BW — semi-empirical mass formula
 *
 * B(A,Z) = a_v·A - a_s·A^{2/3} - a_c·Z(Z-1)/A^{1/3}
 *          - a_a·(A-2Z)²/A + δ(A,Z)
 *
 * where δ = ±a_p/A^{1/2} for even-even/odd-odd nuclei,
 * or 0 for odd-A. Standard coefficients in MeV.
 *
 * Source: C.F. von Weizsäcker, Z. Phys. 96, 431 (1935)
 *         H.A. Bethe & R.F. Bacher, Rev. Mod. Phys. 8, 82 (1936)
 * Complexity: O(1)
 */
double binding_energy_BW_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p);

/**
 * liquid_drop_mass — atomic mass from liquid drop model
 *
 * M(A,Z) = Z·m_p + N·m_n - B(A,Z)
 *
 * Returns the atomic mass in atomic mass units (u).
 *
 * Source: N. Bohr & F. Kalckar, Kgl. Danske Videnskab. Selskab
 *         Mat.-fys. Medd. 14, No. 10 (1937)
 * Complexity: O(1)
 */
double liquid_drop_mass_u(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p);

/**
 * nuclear_mass_excess — Δ = M(A,Z) - A·u [MeV]
 *
 * Returns the mass excess from the liquid drop model.
 *
 * Complexity: O(1)
 */
double mass_excess_liquid_drop_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p);

/**
 * fissility_parameter — x = (Z²/A) / (Z²/A)_crit
 *
 * x = (a_c/2a_s)·(Z²/A) is the fissility parameter.
 * x < 1: nucleus has a fission barrier
 * x ≥ 1: nucleus is unstable against spontaneous fission
 * The critical value (Z²/A)_crit ≈ 50 for the liquid drop model.
 *
 * Source: N. Bohr & J.A. Wheeler, Phys. Rev. 56, 426 (1939)
 * Complexity: O(1)
 */
double fissility_parameter(int Z, int A, double a_c, double a_s);

/* ------------------------------------------------------------------
 * L1/L2: Nuclear shapes and deformations
 * ------------------------------------------------------------------ */

/**
 * nuclear_radius_deformed — radius as function of angle for deformed nucleus
 *
 * R(θ,φ) = R₀·(1 + Σ_{λμ} α_{λμ}·Y_{λμ}(θ,φ))
 *
 * For quadrupole deformation (β₂):
 * R(θ) = R₀·(1 + β₂·Y₂₀(θ) + β₄·Y₄₀(θ) + ...)
 *
 * This is the standard multipole expansion of the nuclear surface.
 *
 * Source: A. Bohr, Mat. Fys. Medd. Dan. Vid. Selsk. 26, No. 14 (1952)
 * Complexity: O(1)
 */
double nuclear_radius_deformed_fm(double theta_rad, double R0_fm,
    double beta2, double beta4, double gamma_deg);

/**
 * deformation_parameter_beta2_estimate — estimate β₂ from mass table
 *
 * β₂ ≈ (5/(4π))^{1/2} · (4π/3ZR₀²) · Q₀
 *
 * where Q₀ is the intrinsic quadrupole moment, or using the
 * Grodzins systematics for the first 2⁺ excitation energy.
 *
 * Source: L. Grodzins, Phys. Lett. 2, 88 (1962)
 * Complexity: O(1)
 */
double beta2_from_E2plus_MeV(double E_2plus_MeV, int A, int Z);

/**
 * nuclear_moment_of_inertia — rigid-body moment of inertia
 *
 * I_rigid = (2/5)·M·R²·(1 + 0.31·β₂ + ...)
 *
 * Rotational moment of inertia for a deformed nucleus. The
 * rigid-body value is an upper bound; the actual value is
 * typically 50-70% for well-deformed nuclei.
 *
 * Source: A. Bohr & B.R. Mottelson, Vol. 2 (1975)
 * Complexity: O(1)
 */
double moment_of_inertia_rigid_MeV_inv(double A, double R0_fm, double beta2);

/* ------------------------------------------------------------------
 * L2/L3: Shell corrections (Strutinsky method)
 * ------------------------------------------------------------------ */

/**
 * shell_correction_energy — Strutinsky shell correction estimate
 *
 * δE_shell = E_shell - Ẽ_shell
 *
 * where E_shell is the sum of single-particle energies and
 * Ẽ_shell is the Strutinsky-averaged energy. Here we provide
 * a parametrization based on the Myers-Swiatecki model.
 *
 * Returns the shell correction in MeV (negative for magic nuclei).
 *
 * Source: V.M. Strutinsky, Nucl. Phys. A95, 420 (1967)
 *         W.D. Myers & W.J. Swiatecki, Nucl. Phys. 81, 1 (1966)
 * Complexity: O(1) for parametrized version
 */
double shell_correction_Myers_Swiatecki_MeV(int Z, int N);

/**
 * pairing_energy — pairing gap from BCS or empirical formula
 *
 * Δ_p = 12/√A MeV (empirical average pairing gap)
 * Δ_n = 12/√A MeV
 *
 * For even-even: δ = +Δ_p+Δ_n (extra binding)
 * For odd-A:    δ = 0
 * For odd-odd:  δ = -(Δ_p+Δ_n)
 *
 * Source: D.G. Madland & J.R. Nix, Nucl. Phys. A476, 1 (1988)
 * Complexity: O(1)
 */
double pairing_energy_MeV(int Z, int N, double delta_MeV);

/* ------------------------------------------------------------------
 * L4/L6: Fission barriers
 * ------------------------------------------------------------------ */

/**
 * fission_barrier_liquid_drop — liquid-drop fission barrier
 *
 * B_f^{LD} ≈ 0.83·(1-x)³  for x < 0.7
 * B_f^{LD} ≈ 0 for x ≥ 0.7
 *
 * This is the simplified parametrization of the rotating liquid
 * drop model fission barrier (Cohen-Plasil-Swiatecki).
 *
 * Source: S. Cohen & W.J. Swiatecki, Ann. Phys. 22, 406 (1963)
 * Complexity: O(1)
 */
double fission_barrier_liquid_drop_MeV(double x_fissility);

/**
 * fission_barrier_shell_corrected — total barrier with shell effects
 *
 * B_f = B_f^{LD} + δE_shell(saddle) - δE_shell(ground)
 *
 * Shell corrections at the ground-state deformation can dramatically
 * increase barriers (e.g., ²⁰⁸Pb has an extra ~5 MeV from shell closure).
 *
 * Source: S. Bjørnholm & J.E. Lynn, Rev. Mod. Phys. 52, 725 (1980)
 * Complexity: O(1)
 */
double fission_barrier_shell_corrected_MeV(double B_f_LD_MeV,
    double deltaE_shell_gs_MeV, double deltaE_shell_saddle_MeV);

/**
 * saddle_point_deformation — estimate of saddle-point β₂
 *
 * β₂^{saddle} ≈ 0.6 for fissility x ≈ 0.7
 * β₂^{saddle} → 0 as x → 1
 *
 * Returns the estimated quadrupole deformation at the saddle point.
 *
 * Source: R.W. Hasse & W.D. Myers, "Geometrical Relationships
 *         of Macroscopic Nuclear Physics" (1988)
 * Complexity: O(1)
 */
double saddle_point_beta2(double x_fissility);

/**
 * spontaneous_fission_half_life — Swiatecki semi-empirical formula
 *
 * log₁₀(T_{1/2}/yr) ≈ k_sf·(Z²/A - (Z²/A)₀)
 *
 * Semi-empirical formula for spontaneous fission lifetimes.
 *
 * Source: W.J. Swiatecki, Phys. Rev. 100, 937 (1955)
 * Complexity: O(1)
 */
double spontaneous_fission_log10_half_life_years(int Z, int A);

/* ------------------------------------------------------------------
 * L6: Superheavy nuclei and island of stability
 * ------------------------------------------------------------------ */

/**
 * superheavy_shell_closure — check for predicted magic numbers
 *
 * Predicted shell closures for superheavy nuclei:
 * Z = 114, 120, 126; N = 184
 *
 * Returns 1 if (Z,N) is a doubly-magic candidate.
 *
 * Source: S.G. Nilsson et al., Nucl. Phys. A131, 1 (1969)
 *         A. Sobiczewski et al., Phys. Lett. 22, 500 (1966)
 * Complexity: O(1)
 */
int is_superheavy_magic(int Z, int N);

/**
 * island_of_stability_score — quantitative "stability score"
 *
 * Combines shell corrections, fission barrier, and N/Z ratio
 * to produce a stability score. Higher = more stable.
 * Positive scores indicate enhanced stability.
 *
 * Source: Recent SHE predictions from M. Bender et al.
 * Complexity: O(1)
 */
double island_of_stability_score(int Z, int N);

/* ------------------------------------------------------------------
 * L6: Neutron-rich nuclei properties
 * ------------------------------------------------------------------ */

/**
 * neutron_skin_thickness — Δr_np = r_n(rms) - r_p(rms)
 *
 * For neutron-rich nuclei, the neutron distribution extends beyond
 * the proton distribution. The skin thickness grows with (N-Z)/A.
 * Parametrization from droplet model.
 *
 * Source: W.D. Myers & W.J. Swiatecki, Ann. Phys. 55, 395 (1969)
 * Complexity: O(1)
 */
double neutron_skin_thickness_fm(int Z, int N, double A);

/**
 * neutron_separation_energy — S_n = B(A,Z) - B(A-1,Z)
 *
 * Energy needed to remove one neutron. Calculated from the
 * liquid drop model mass differences.
 *
 * Complexity: O(1)
 */
double neutron_separation_energy_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p);

/**
 * proton_separation_energy — S_p = B(A,Z) - B(A-1,Z-1)
 *
 * Energy needed to remove one proton.
 *
 * Complexity: O(1)
 */
double proton_separation_energy_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p);

/**
 * two_neutron_separation_energy — S_{2n} = B(A,Z) - B(A-2,Z)
 *
 * Important for identifying shell closures in neutron-rich nuclei.
 *
 * Complexity: O(1)
 */
double two_neutron_separation_energy_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p);

/**
 * drip_line_estimate — approximate neutron drip line N_max(Z)
 *
 * N_drip(Z) ≈ N(Z) + ΔN where S_n(N_drip) ≈ 0.
 * Empirical formula from KUTY mass formula.
 *
 * Source: H. Koura et al., Prog. Theor. Phys. 113, 305 (2005)
 * Complexity: O(1)
 */
int neutron_drip_line_estimate(int Z);

/* ------------------------------------------------------------------
 * L2: Level density and statistical properties
 * ------------------------------------------------------------------ */

/**
 * level_density_fermi_gas — Bethe formula for nuclear level density
 *
 * ρ(E*) = (√π/12)·(exp(2√(a·E*))) / (a^{1/4}·E*^{5/4})
 *
 * The Fermi gas level density is fundamental for statistical model
 * calculations of compound nucleus decay.
 *
 * Source: H.A. Bethe, Phys. Rev. 50, 332 (1936)
 * Complexity: O(1)
 */
double level_density_fermi_gas_per_MeV(double E_star_MeV, double a_MeV_inv);

/**
 * level_density_parameter — a = A/e₀ typical value
 *
 * a ≈ A/8 MeV⁻¹ for Fermi gas model (typical).
 * Shell effects modify a: a ≈ (A/8)·(1 + δS·f(E*))
 * where δS is the shell correction.
 *
 * Complexity: O(1)
 */
double level_density_parameter_per_MeV(int A, double shell_corr_MeV);

/**
 * nuclear_temperature — T = sqrt(E_star / a)
 *
 * Temperature of a Fermi gas nucleus at excitation energy E*.
 *
 * Complexity: O(1)
 */
double nuclear_temperature_MeV(double E_star_MeV, double a_per_MeV);

#endif /* HEAVY_ION_STRUCTURE_H */
