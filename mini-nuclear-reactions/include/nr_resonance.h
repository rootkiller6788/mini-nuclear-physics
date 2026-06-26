/**
 * @file nr_resonance.h
 * @brief Nuclear resonance theory — Breit-Wigner, R-matrix, and level densities.
 *
 * Nuclear resonances are quasi-bound states embedded in the continuum
 * that manifest as peaks in excitation functions (σ vs E).
 *
 * L4: Breit-Wigner formula — fundamental law of resonant nuclear scattering.
 * L8: R-matrix theory — advanced framework for multi-channel resonances.
 * L6: Canonical resonance systems: ¹⁶O+n, ²³⁸U+n resolved resonance region.
 *
 * Reference: Breit & Wigner (1936), Lane & Thomas (1958, R-matrix theory),
 *            Mughabghab "Atlas of Neutron Resonances" (2018),
 *            Wigner & Eisenbud "Higher Angular Momenta" (1947).
 */

#ifndef NR_RESONANCE_H
#define NR_RESONANCE_H

#include "nuclear_reactions.h"

/* ============================================================================
 * Single-Level Breit-Wigner (L4: Fundamental Law)
 * ============================================================================
 */

/**
 * @brief Single-level Breit-Wigner cross section for an isolated resonance.
 *
 * σ_ab(E) = π·λ̵²·g·Γ_a·Γ_b / [(E − E_R)² + (Γ/2)²]
 *
 * where:
 *   λ̵ = 1/k is the reduced wavelength in the entrance channel
 *   g = (2J+1) / ((2I+1)(2i+1)) is the statistical spin factor
 *   Γ_a, Γ_b are the partial widths for entrance and exit channels
 *   Γ = Σ_c Γ_c is the total width
 *
 * This is the simplest realistic model for neutron-induced resonance reactions.
 *
 * L4: Breit-Wigner formula — foundational result from resonance scattering theory.
 * Reference: Breit & Wigner, Physical Review 49, 519 (1936).
 *
 * @param res Resonance parameters
 * @param E Incident energy in CM (MeV)
 * @param k Wave number in entrance channel (fm⁻¹)
 * @return Cross section (barn)
 */
double breit_wigner_single(const ResonanceParams *res, double E, double k);

/**
 * @brief Multi-level Breit-Wigner with interference between resonances.
 *
 * σ_ab(E) = π·λ̵²·g_J·| Σ_λ [√(Γ_{λa}·Γ_{λb}) / (E_λ − E − iΓ_λ/2)] |²
 *
 * The coherent sum (amplitude level) accounts for quantum interference
 * between resonances with the same spin and parity.
 *
 * L4: Multi-level Breit-Wigner — accounts for resonance-resonance interference.
 * L8: Required for accurate cross section evaluation in resolved resonance region.
 *
 * @param resonances Array of ResonanceParams for N interfering resonances
 * @param N Number of resonances in the set
 * @param E Incident energy (MeV)
 * @param k Wave number (fm⁻¹)
 * @return Cross section (barn)
 */
double breit_wigner_multilevel(const ResonanceParams *resonances, int N,
                                double E, double k);

/**
 * @brief Doppler-broadened Breit-Wigner cross section.
 *
 * At finite temperature, thermal motion of target nuclei broadens
 * the effective resonance shape:
 *
 * σ_D(E) = ∫ σ_BW(E') · P(E', E_T, T) dE'
 *
 * where P is a Gaussian with width Δ = √(4E_T·k_B·T/(m_n·c²))
 *
 * L5: Doppler broadening — numerical convolution for finite-temperature cross sections.
 * L7: Essential for nuclear reactor physics (resonance self-shielding).
 *
 * @param res Resonance parameters
 * @param E Incident energy (MeV)
 * @param k Wave number (fm⁻¹)
 * @param T Temperature (K)
 * @param A_target Target mass number
 * @return Doppler-broadened cross section (barn)
 */
double breit_wigner_doppler(const ResonanceParams *res, double E, double k,
                             double T, int A_target);

/**
 * @brief Compute the Reich-Moore multi-level formalism for neutron cross sections.
 *
 * The Reich-Moore formalism (Phys. Rev. 111, 929, 1958) eliminates
 * eliminated channels by transforming to real parameters.
 * Used in ENDF/B evaluated nuclear data libraries.
 *
 * L8: Reich-Moore formalism — advanced resonance parameterization
 *     used in nuclear data evaluation.
 *
 * @param E_R Array of resonance energies (MeV)
 * @param Gamma_n Array of neutron widths (MeV)
 * @param Gamma_g Array of radiative widths (MeV)
 * @param Gamma_f Array of fission widths (MeV)
 * @param N Number of resonances
 * @param E Incident neutron energy (MeV)
 * @param k Wave number (fm⁻¹)
 * @param g Spin statistical factor
 * @param[out] sigma_elastic Elastic cross section (barn)
 * @param[out] sigma_capture Capture cross section (barn)
 * @param[out] sigma_fission Fission cross section (barn)
 */
void reich_moore_xs(const double *E_R, const double *Gamma_n,
                     const double *Gamma_g, const double *Gamma_f,
                     int N, double E, double k, double g,
                     double *sigma_elastic, double *sigma_capture,
                     double *sigma_fission);

/* ============================================================================
 * R-Matrix Theory (L8: Advanced Topics)
 * ============================================================================
 */

/**
 * @brief Compute R-matrix element for a single channel.
 *
 * The R-function is:
 *   R(E) = Σ_λ γ_{λc}² / (E_λ − E)
 *
 * where γ_{λc} is the reduced width amplitude for level λ in channel c.
 *
 * In R-matrix theory, the channel radius a_c separates the internal
 * (compound) region from the external (channel) region.
 *
 * The collision matrix U (related to S-matrix) is:
 *   U = e^{-iφ} [1 + 2i P^{1/2} (1 − R (L − B))^{-1} R P^{1/2}] e^{-iφ}
 *
 * where L = S + iP − B is the complex logarithmic derivative, P is the
 * penetrability, S is the shift factor, and B are boundary condition constants.
 *
 * L8: R-matrix theory — the standard framework for analyzing nuclear
 *     resonance reactions (Wigner & Eisenbud 1947, Lane & Thomas 1958).
 *
 * @param E Resonance energies array (MeV)
 * @param gamma_squared Reduced width amplitudes² (MeV)
 * @param N Number of poles
 * @param E_eval Evaluation energy (MeV)
 * @return R-matrix value (dimensionless)
 */
double r_matrix_single_channel(const double *E_res, const double *gamma_sq,
                                int N, double E_eval);

/**
 * @brief Compute hard-sphere phase shift for a given angular momentum.
 *
 * δ_l^{HS} = arctan(j_l(k·a) / n_l(k·a))   (or −k·a for l=0)
 *
 * where n_l = −y_l is the irregular spherical Bessel function.
 *
 * @param k Wave number (fm⁻¹)
 * @param a Channel radius (fm)
 * @param l Orbital angular momentum
 * @return Hard-sphere phase shift (rad)
 */
double hard_sphere_phase_shift(double k, double a, int l);

/**
 * @brief Compute the penetrability factor P_l for a given channel.
 *
 * P_l = k·a / (F_l² + G_l²)
 *
 * where F_l, G_l are regular and irregular Coulomb wave functions
 * evaluated at the channel radius a.
 *
 * For neutral particles (η = 0):
 *   P_l = k·a / (j_l²(k·a) + n_l²(k·a))
 *
 * @param k Wave number (fm⁻¹)
 * @param a Channel radius (fm)
 * @param l Orbital angular momentum
 * @param eta Sommerfeld parameter (0 for neutrons)
 * @return Penetrability P_l (dimensionless)
 */
double penetrability_factor(double k, double a, int l, double eta);

/**
 * @brief Compute the shift factor S_l.
 *
 * S_l = (F_l F_l' + G_l G_l') / (F_l² + G_l²)  at r = a
 *
 * @param k Wave number (fm⁻¹)
 * @param a Channel radius (fm)
 * @param l Orbital angular momentum
 * @param eta Sommerfeld parameter
 * @return Shift factor (dimensionless)
 */
double shift_factor(double k, double a, int l, double eta);

/* ============================================================================
 * Nuclear Level Density (L8: Statistical Nuclear Physics)
 * ============================================================================
 */

/**
 * @brief Fermi gas level density at excitation energy E_x.
 *
 * Bethe formula (1936):
 *   ρ(E_x) = (√π / 12) · exp(2√(a·E_x)) / (a^{1/4} · E_x^{5/4})
 *
 * where a ≈ A/8 (MeV⁻¹) is the level density parameter.
 *
 * L8: Nuclear level density — bridges microscopic structure and statistical reactions.
 *
 * @param E_x Excitation energy (MeV)
 * @param a Level density parameter (MeV⁻¹)
 * @return Level density (MeV⁻¹)
 */
double level_density_fermi_gas(double E_x, double a);

/**
 * @brief Gilbert-Cameron level density (constant temperature + Fermi gas).
 *
 * At low energy: ρ(E_x) ∝ exp(E_x/T)  (constant temperature model)
 * At high energy: ρ(E_x) ∝ exp(2√(aU))  (Fermi gas model)
 * Matching at energy E_M.
 *
 * L8: Gilbert-Cameron composite level density (Can. J. Phys. 43, 1446, 1965).
 *
 * @param E_x Excitation energy (MeV)
 * @param a Level density parameter (MeV⁻¹)
 * @param T Nuclear temperature (MeV)
 * @param E0 Energy shift (pairing correction, MeV)
 * @param Em Matching energy (MeV)
 * @return Level density (MeV⁻¹)
 */
double level_density_gilbert_cameron(double E_x, double a, double T,
                                      double E0, double Em);

/**
 * @brief Spin-dependent level density.
 *
 * ρ(E_x, J) = ρ(E_x) · (2J+1) / (2√(2π)σ³) · exp(−J(J+1)/2σ²)
 *
 * where σ² = I_rigid·T/ħ² is the spin cutoff parameter.
 *
 * @param E_x Excitation energy (MeV)
 * @param J Spin (dimensionless, in units of ħ)
 * @param a Level density parameter (MeV⁻¹)
 * @param sigma Spin cutoff parameter
 * @return Spin-dependent level density (MeV⁻¹)
 */
double level_density_spin(double E_x, int J, double a, double sigma);

/**
 * @brief Compute the spin cutoff parameter.
 *
 * σ² ≈ 0.0888 · √(a·U) · A^{2/3}   (rigid-body moment of inertia estimate)
 *
 * @param a Level density parameter (MeV⁻¹)
 * @param U Effective excitation energy with pairing correction (MeV)
 * @param A Mass number
 * @return Spin cutoff parameter σ
 */
double spin_cutoff_parameter(double a, double U, int A);

/**
 * @brief Compound nucleus formation probability (transmission coefficient) for light particles.
 *
 * For neutrons with l=0:
 *   T_0 = 4kK/((k+K)²)  where K = √(2m(E+V₀))/ħ inside the potential well.
 *
 * This is the simplest model for transmission through the nuclear surface.
 *
 * @param E_cm CM energy (MeV)
 * @param V0 Nuclear potential depth (MeV, ~50 MeV)
 * @param mu Reduced mass (amu)
 * @return Transmission coefficient T (0 to 1)
 */
double transmission_coefficient_square_well(double E_cm, double V0, double mu);

/**
 * @brief U-238 total cross section in resolved resonance region.
 * Computes neutron total XS from 10 key s-wave resonances.
 * L6: Canonical system — U-238 resolved resonances (ENDF/B-VIII.0).
 */
double u238_total_xs_resonance(double E_eV, int include_doppler, double T_K);

#endif /* NR_RESONANCE_H */
