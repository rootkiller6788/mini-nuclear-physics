/**
 * @file nr_cross_section.h
 * @brief Nuclear reaction cross section theory and computation.
 *
 * Covers the microscopic definition of cross sections, partial wave
 * expansion for scattering, differential-to-total integration,
 * and standard parameterizations (optical model, systematics).
 *
 * L1: Cross section as ratio of reaction rate to incident flux.
 * L2: Connection between differential and total cross sections.
 * L3: Partial wave expansion and phase shifts.
 * L4: Optical theorem (unitarity constraint).
 * L5: Numerical angular integration (Gauss-Legendre, Simpson).
 * L6: Standard cross section systematics.
 *
 * Reference: Satchler "Direct Nuclear Reactions" (1983),
 *            Feshbach "Theoretical Nuclear Physics" (1992),
 *            MIT 22.101 Lectures 8-11.
 */

#ifndef NR_CROSS_SECTION_H
#define NR_CROSS_SECTION_H

#include "nuclear_reactions.h"

/* ============================================================================
 * Partial Wave Expansion (L3: Mathematical Structure)
 * ============================================================================
 *
 * The scattering amplitude f(θ) is expanded in partial waves:
 *   f(θ) = (1/2ik) Σ_l (2l+1)(S_l − 1) P_l(cos θ)
 *
 * where S_l = exp(2iδ_l) is the S-matrix element and δ_l the phase shift.
 *
 * Differential cross section:
 *   dσ/dΩ = |f(θ)|²
 *
 * Total elastic cross section:
 *   σ_el = (π/k²) Σ_l (2l+1) |1 − S_l|²
 *
 * Total reaction cross section:
 *   σ_r  = (π/k²) Σ_l (2l+1) (1 − |S_l|²)
 *
 * Optical theorem:
 *   Im[f(0)] = (k/4π) σ_tot
 */

/**
 * @brief Compute scattering amplitude from phase shifts.
 *
 * @param k Wave number (fm⁻¹)
 * @param cos_theta cos(scattering angle)
 * @param phase_shifts Array of δ_l (rad) for l = 0..l_max
 * @param l_max Maximum partial wave
 * @return Complex scattering amplitude (array of 2 doubles: real, imag)
 */
void scattering_amplitude_partial_wave(double k, double cos_theta,
                                        const double *phase_shifts, int l_max,
                                        double *amplitude_re, double *amplitude_im);

/**
 * @brief Compute S-matrix element from phase shift.
 *
 * S_l = exp(2iδ_l)
 *
 * @param delta Phase shift (rad)
 * @param[out] S_re,S_im Real and imaginary parts of S_l
 */
void s_matrix_element(double delta, double *S_re, double *S_im);

/**
 * @brief Compute elastic cross section from phase shifts.
 *
 * σ_el = (4π/k²) Σ_l (2l+1) sin²(δ_l)
 *
 * @param k Wave number (fm⁻¹)
 * @param phase_shifts Array of phase shifts δ_l (rad)
 * @param l_max Maximum partial wave
 * @return Elastic cross section (barn)
 */
double elastic_xs_from_phase_shifts(double k, const double *phase_shifts,
                                     int l_max);

/**
 * @brief Compute reaction cross section from S-matrix elements.
 *
 * σ_r = (π/k²) Σ_l (2l+1) (1 − |S_l|²)
 *
 * Note: |S_l| = 1 for purely elastic scattering (no absorption).
 * Absorption (reaction) reduces |S_l| < 1.
 *
 * @param k Wave number (fm⁻¹)
 * @param S_moduli Array of |S_l| values for l = 0..l_max
 * @param l_max Maximum partial wave
 * @return Reaction cross section (barn)
 */
double reaction_xs_from_smatrix(double k, const double *S_moduli, int l_max);

/**
 * @brief Verify the optical theorem numerically.
 *
 * Checks: |Im[f(0)] − k·σ_tot/(4π)| / max(|Im[f(0)]|, k·σ_tot/(4π)) < tolerance
 *
 * L4: Optical theorem — fundamental consequence of unitarity.
 *
 * @param Im_f0 Im[f(θ=0)]
 * @param k Wave number (fm⁻¹)
 * @param sigma_tot Total cross section (barn)
 * @return Relative violation of optical theorem
 */
double optical_theorem_check(double Im_f0, double k, double sigma_tot);

/* ============================================================================
 * Numerical Angular Integration (L5: Computational Methods)
 * ============================================================================
 */

/**
 * @brief Integrate differential cross section over solid angle.
 *
 * σ = ∫₀²π ∫₀^π (dσ/dΩ) sin θ dθ dφ = 2π ∫₀^π (dσ/dΩ) sin θ dθ
 *
 * Uses Simpson's rule with N_theta points.
 *
 * L5: Numerical quadrature applied to cross section integration.
 *
 * @param dsigmadOmega Array of dσ/dΩ values at N equispaced θ from 0 to π
 * @param N Number of θ points (must be odd for Simpson rule)
 * @return Total cross section (barn) if input in barn/sr
 */
double integrate_dsigma_simpson(const double *dsigmadOmega, int N);

/**
 * @brief Numerically compute the angular distribution (dσ/dΩ vs θ)
 * for a given scattering amplitude function.
 *
 * Evaluates dσ/dΩ at N_theta equally spaced points from 0 to π.
 *
 * @param[out] dsigmadOmega Array of length N_theta, filled with dσ/dΩ (barn/sr)
 * @param[out] theta_vals Array of length N_theta, filled with θ (rad)
 * @param N_theta Number of angular points
 * @param k Wave number (fm⁻¹)
 * @param phase_shifts Array of δ_l (rad)
 * @param l_max Maximum l
 */
void compute_angular_distribution(double *dsigmadOmega, double *theta_vals,
                                   int N_theta, double k,
                                   const double *phase_shifts, int l_max);

/* ============================================================================
 * Cross Section Systematics (L6: Canonical Models)
 * ============================================================================
 */

/**
 * @brief Systematics for total reaction cross section at intermediate energies.
 *
 * Parameterization by Kox et al. (1987):
 *   σ_R = π r₀² (A_p^{1/3} + A_t^{1/3} + a·A_p^{1/3}A_t^{1/3}/(A_p^{1/3}+A_t^{1/3}) − C(E))²
 *        × (1 − B_c/E_cm)
 *
 * where B_c is the Coulomb barrier correction.
 *
 * L6: Empirical cross section systematics for heavy-ion reactions.
 *
 * @param Ap,At Projectile and target mass numbers
 * @param E_cm CM energy per nucleon (MeV/u)
 * @return Total reaction cross section (barn)
 */
double heavy_ion_reaction_xs(int Ap, int At, double E_cm);

/**
 * @brief Total neutron cross section systematics as function of A.
 *
 * Approximate n_total ≈ 2π(R + λ̵)²
 * with R = r₀ A^{1/3}.
 *
 * @param A Target mass number
 * @param E_n Neutron lab energy (MeV)
 * @return Total neutron cross section estimate (barn)
 */
double neutron_total_xs_systematics(int A, double E_n);

/* ============================================================================
 * L4-L6: Ramsauer Effect and Effective Range
 * ============================================================================
 */

/**
 * @brief Ramsauer-Townsend cross section minimum.
 * sigma = (4*pi/k^2) * sin^2(delta_0), delta_0 ~ -k*a_sc
 * L6: Ramsauer effect — quantum interference minimum in low-energy scattering.
 */
double ramsauer_cross_section(double k, double a_scattering_length);

/**
 * @brief Effective range expansion: k*cot(delta_0) = -1/a + 0.5*r_eff*k^2
 * L4: Low-energy scattering parameterization.
 */
double effective_range_cotdelta(double k, double a_sc, double r_eff);

/**
 * @brief s-wave phase shift from scattering length and effective range.
 * L4: Low-energy scattering phase shift.
 */
double s_wave_phase_shift_erf(double k, double a_sc, double r_eff);

/**
 * @brief Gauss-Legendre quadrature nodes and weights.
 * Generate N-point Gauss-Legendre nodes x_i in [-1,1] and weights w_i.
 * L5: High-order numerical integration nodes.
 */
void gauss_legendre_nodes_weights(double *x, double *w, int N);

/**
 * @brief Integrate cross section using Gauss-Legendre quadrature.
 * sigma = 2*pi * sum_i w_i * dsigma/dOmega(acos(-x_i))
 * L5: Gauss-Legendre cross section integration.
 */
double integrate_dsigma_gauss_legendre(const double *dsigmadOmega_cheb,
                                        const double *x_nodes,
                                        const double *w_weights, int N);

#endif /* NR_CROSS_SECTION_H */
