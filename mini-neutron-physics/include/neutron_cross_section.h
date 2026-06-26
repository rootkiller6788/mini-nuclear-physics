#ifndef NEUTRON_CROSS_SECTION_H
#define NEUTRON_CROSS_SECTION_H

/* ================================================================
 * Neutron Cross Sections & Nuclear Data
 *
 * References:
 *   ENDF/B-VIII.0 evaluated nuclear data library
 *   Lamarsh §3 (2018)
 *   Mughabghab, "Atlas of Neutron Resonances" (2018)
 *
 * Knowledge:
 *   L1: Cross section types (microscopic/macroscopic, total/partial)
 *   L2: 1/v law, resonance phenomena, Doppler broadening
 *   L3: Breit-Wigner resonance formula, Reich-Moore formalism
 *   L4: Neutron balance equation (cross section weighted)
 *   L5: Resonance integral calculation, group constant generation
 *   L6: U-238 resonance absorption, thermal U-235 fission
 * ================================================================ */

#include "neutron_physics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- Basic Cross Section Functions ---------- */

/**
 * Compute macroscopic cross section from composition.
 * Sum over all nuclides: Sigma = sum(N_i * sigma_i)
 *
 * @param mat        Material composition
 * @param energy_eV  Neutron energy [eV]
 * @param xs_out     Output macroscopic cross section set
 */
void np_macro_xs_from_material(const np_material_t* mat,
                               double energy_eV,
                               np_macroscopic_xs_t* xs_out);

/**
 * Thermal neutron cross section (0.0253 eV) lookup for common nuclides.
 * Returns the microscopic thermal cross section in barns.
 *
 * Database includes: H-1, H-2, B-10, C-12, O-16, Na-23, Fe-56,
 * Zr-90, Cd-113, Xe-135, Sm-149, U-235, U-238, Pu-239, Pu-240, Pu-241.
 *
 * L1: Thermal cross section data
 * Ref: Mughabghab (2018)
 */
int np_thermal_xs_lookup(int Z, int A, np_microscopic_xs_t* xs_out);

/**
 * 1/v absorption law with thermal reference:
 * sigma_a(E) = sigma_a(0.0253 eV) * sqrt(0.0253/E)
 *
 * Common for B-10, Li-6, U-235 capture at low energies.
 * L2: 1/v absorption behavior
 */
double np_xs_1v_absorption(double sigma_thermal, double energy_eV);

/**
 * Neutron energy after one elastic scattering collision:
 * E'' = E * (A^2 + 2A*cos(theta_cm) + 1) / (A+1)^2
 *
 * Average logarithmic energy loss per collision:
 * xi = 1 - ((A-1)^2/(2A)) * ln((A+1)/(A-1))
 *   ≈ 2/(A+2/3) for A > 10
 *
 * L1: Kinematics of elastic scattering
 * L2: Slowing down parameter xi
 *
 * @param A Target nucleus mass number
 * @return Average lethargy gain xi [dimensionless]
 */
double np_xi_average_lethargy(double A);

/**
 * Average number of collisions to thermalize from energy E0 to E_th:
 * n_coll = ln(E0/E_th) / xi
 *
 * L2: Slowing down — number of collisions to thermal
 */
double np_collisions_to_thermal(double E0_eV, double E_th_eV, double A_moderator);

/**
 * Slowing down power: xi * Sigma_s
 * Slowing down ratio: xi * Sigma_s / Sigma_a
 * These compare moderator effectiveness.
 * L2: Moderator quality metrics
 *
 * @param xi      Average lethargy gain
 * @param Sigma_s Macroscopic scattering cross section
 * @param Sigma_a Macroscopic absorption cross section
 * @param power_out Output slowing down power
 * @param ratio_out Output slowing down ratio
 */
void np_moderator_quality(double xi, double Sigma_s, double Sigma_a,
                          double* power_out, double* ratio_out);

/* ---------- Resonance Theory ---------- */

/**
 * Single-level Breit-Wigner resonance cross section:
 *
 * sigma_a(E) = sigma_0 * Gamma_gamma/Gamma *
 *              sqrt(E0/E) / (1 + 4*(E-E0)^2/Gamma^2)
 *
 * where sigma_0 = 4*pi*lambda_bar^2 * g * Gamma_n/Gamma
 *
 * L3: Breit-Wigner single-level formula
 * Ref: Lamarsh §3.8
 *
 * @param E0       Resonance energy [eV]
 * @param Gamma_n  Neutron width [eV]
 * @param Gamma_gamma Radiative width [eV]
 * @param Gamma_f  Fission width [eV] (0 for non-fissile)
 * @param g        Statistical spin factor
 * @param E        Neutron energy [eV]
 * @param xs_out   Output cross sections at energy E [barns]
 */
void np_breit_wigner(double E0, double Gamma_n, double Gamma_gamma,
                     double Gamma_f, double g, double E,
                     np_microscopic_xs_t* xs_out);

/**
 * Doppler-broadened cross section at temperature T:
 * sigma(E, T) = integral sigma(E'') * P(E''->E, T) dE''
 *
 * Uses the psi-chi method (Betâ-Placzek):
 * psi(zeta, x) for absorption, chi(zeta, x) for scattering.
 *
 * L3: Doppler broadening of resonances
 * L5: Numerical integration for resonance cross sections
 * Ref: Duderstadt §2-IV
 *
 * @param E0         Resonance energy [eV]
 * @param sigma_0    Peak cross section at 0 K [barns]
 * @param Gamma      Total width [eV]
 * @param temperature_K Fuel temperature [K]
 * @param A_target   Target mass number
 * @param E          Evaluation energy [eV]
 * @return Doppler-broadened cross section [barns]
 */
double np_doppler_broadened_xs(double E0, double sigma_0, double Gamma,
                               double temperature_K, double A_target,
                               double E);

/**
 * Psi function for Doppler broadening (absorption):
 * psi(zeta, x) = zeta/(2*sqrt(pi)) * integral_{-inf}^{inf}
 *                exp(-(x-y)^2*zeta^2/4) / (1+y^2) dy
 *
 * @param zeta Gamma/(4*kT*E0/A)^0.5 dimensionless width
 * @param x    2*(E-E0)/Gamma dimensionless energy offset
 * @return psi(zeta, x)
 */
double np_doppler_psi(double zeta, double x);

/**
 * Chi function for Doppler broadening (interference scattering):
 * chi(zeta, x) = zeta/(2*sqrt(pi)) * integral_{-inf}^{inf}
 *                y * exp(-(x-y)^2*zeta^2/4) / (1+y^2) dy
 *
 * @param zeta Dimensionless width
 * @param x    Dimensionless energy offset
 * @return chi(zeta, x)
 */
double np_doppler_chi(double zeta, double x);

/* ---------- Resonance Integral ---------- */

/**
 * Effective resonance integral:
 * I_eff = integral_{E_cd}^{inf} sigma_a(E) * phi(E)/phi_th * dE
 *
 * For U-238 in a typical PWR lattice:
 * I_eff ≈ 2.73 + 24.6*(S/M)^0.5  barns (Hellstrand correlation)
 *
 * L6: Resonance integral for U-238
 * Ref: Lamarsh §6.7
 *
 * @param S_M_ratio Surface-to-mass ratio of fuel [cm^2/g]
 * @param temperature_K Fuel temperature [K]
 * @return Effective resonance integral [barns]
 */
double np_resonance_integral_U238(double S_M_ratio, double temperature_K);

/**
 * Resonance escape probability from homogeneous model:
 * p = exp(-N_U238 * I_eff / (xi * Sigma_s))
 *
 * L2: Resonance escape probability
 * L4: Four-factor formula component p
 */
double np_resonance_escape_prob(double N_U238, double I_eff_barns,
                                double xi, double Sigma_s_mod);

/* ---------- Fission Yield & Neutron Production ---------- */

/**
 * Average number of neutrons per fission nu_bar(E) for U-235:
 * nu_bar(E) ≈ nu_thermal + a*(E - E_thermal)  (above threshold)
 *
 * L1: Fission neutron yield nu
 */
double np_nu_bar_U235(double incident_energy_eV);

/**
 * Fission spectrum (Watt distribution):
 * chi(E) = C * exp(-E/a) * sinh(sqrt(b*E))
 *
 * For U-235: a ≈ 0.988 MeV, b ≈ 2.249 MeV^-1
 * L1: Prompt fission neutron spectrum
 *
 * @param E    Neutron energy [MeV]
 * @param a    Watt parameter a [MeV]
 * @param b    Watt parameter b [MeV^-1]
 * @return chi(E) probability density
 */
double np_watt_spectrum(double E_MeV, double a_MeV, double b_per_MeV);

/**
 * Fission product yield for mass chain A from U-235 thermal fission.
 * Double-humped yield curve approximated by Gaussian sum.
 * L7: Fission product yield distribution
 *
 * @param A Mass number (67-170 range meaningful)
 * @return Fission yield [%] per fission
 */
double np_fission_yield_U235(int A);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_CROSS_SECTION_H */
