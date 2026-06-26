#ifndef NEUTRON_SLOWING_DOWN_H
#define NEUTRON_SLOWING_DOWN_H

/* ================================================================
 * Neutron Slowing Down & Moderation Theory
 *
 * References:
 *   Duderstadt & Hamilton §2 (1976)
 *   Lamarsh §3, §6 (2018)
 *   Fermi, "Nuclear Physics" — Age Theory
 *
 * Knowledge:
 *   L1: Lethargy, slowing-down density, Fermi age
 *   L2: Moderation process, elastic vs inelastic
 *   L3: Age equation (Fermi), slowing-down kernel
 *   L4: Fermi age theory, Greuling-Goertzel approximation
 *   L5: Multigroup slowing-down, continuous slowing-down
 *   L6: U-238 resonance absorption in PWR lattice
 * ================================================================ */

#include "neutron_physics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- Lethargy & Slowing Down Parameters ---------- */

/**
 * Lethargy: u = ln(E_max/E)
 * A convenient variable for slowing-down problems because
 * elastic scattering produces a constant average increase in u.
 *
 * L1: Lethargy definition
 */
double np_lethargy(double energy_eV, double E_max_eV);

/**
 * Average lethargy gain per elastic collision with nucleus of mass A:
 * xi = 1 + (alpha*ln(alpha))/(1-alpha)
 * where alpha = ((A-1)/(A+1))^2
 *
 * Approximations:
 *   xi ≈ 2/(A+2/3) for A > 10
 *   xi ≈ 1.0 for hydrogen (A=1)
 *
 * L1: Average lethargy gain xi
 */
double np_xi_lethargy_gain(double A);

/**
 * Minimum energy after one elastic scattering:
 * E_min = alpha * E, where alpha = ((A-1)/(A+1))^2
 * This corresponds to a head-on collision in CM frame.
 *
 * L1: Kinematics bounds
 */
double np_min_energy_after_scatter(double E_initial, double A_target);

/**
 * Slowing down density q(E):
 * Number of neutrons slowing down past energy E per cm^3 per second.
 * For a non-absorbing medium with fission source:
 * q(E) = S_fission for E >> E_th (resonance region)
 *
 * L1: Slowing down density
 */
double np_slowing_down_density(double xi, double Sigma_s, double flux_at_E);

/* ---------- Fermi Age Theory ---------- */

/**
 * Fermi age to thermal for a mixture:
 * tau = integral_0^u_th D/(xi*Sigma_s) du
 *
 * Simplified one-group estimate:
 * tau = D/(xi*Sigma_s) * ln(E_source/E_thermal)
 *
 * where D = 1/(3*Sigma_tr)
 *
 * L4: Fermi age (continuous slowing-down model)
 *
 * @param E_source Initial/fission energy [eV] (typically 2 MeV)
 * @param E_thermal Thermal energy [eV] (typically 0.0253 eV)
 * @param D_mean  Average diffusion coefficient over energy range [cm]
 * @param xi_mean Average lethargy gain
 * @param Sigma_s_mean Average scattering cross section [cm^-1]
 * @return Fermi age tau [cm^2]
 */
double np_fermi_age(double E_source, double E_thermal,
                    double D_mean, double xi_mean, double Sigma_s_mean);

/**
 * Fermi age equation (steady-state):
 * nabla^2 q(r, tau) = partial dq/dtau
 *
 * Solution for a point fission source at tau=0 in infinite medium:
 * q(r, tau) = S/(4*pi*tau)^(3/2) * exp(-r^2/(4*tau))
 *
 * L4: Age equation fundamental solution
 *
 * @param r      Distance from source [cm]
 * @param tau    Fermi age [cm^2]
 * @param S      Source strength [n/s]
 * @return Slowing-down density q at (r, tau)
 */
double np_age_kernel_point(double r, double tau, double S);

/**
 * Age kernel in cylindrical geometry (r,z) from a ring source:
 * q(r,z,tau) = S/(8*pi*tau) * exp(-(r^2+z^2)/(4*tau)) * I0(r*r_s/(2*tau))
 *
 * L4: Age kernel for extended sources
 *
 * @param r    Radial distance [cm]
 * @param z    Axial distance [cm]
 * @param r_s  Source ring radius [cm]
 * @param tau  Fermi age [cm^2]
 * @param S    Source strength [n/s per cm of ring]
 * @return Slowing-down density
 */
double np_age_kernel_ring(double r, double z, double r_s, double tau, double S);

/**
 * Moderator comparison — compute age to thermal for common moderators.
 *
 * H2O:  tau ≈ 27 cm^2
 * D2O:  tau ≈ 131 cm^2
 * C (graphite): tau ≈ 368 cm^2
 * Be:   tau ≈ 102 cm^2
 * BeO:  tau ≈ 105 cm^2
 *
 * L6: Canonical moderator properties
 */
typedef enum {
    NP_MOD_H2O = 0,
    NP_MOD_D2O = 1,
    NP_MOD_GRAPHITE = 2,
    NP_MOD_BERYLLIUM = 3,
    NP_MOD_BEO = 4,
    NP_MOD_ZRH2 = 5
} np_moderator_type_t;

/**
 * Get Fermi age for a standard moderator type.
 * L6: Reference moderator data
 */
double np_moderator_age(np_moderator_type_t mod);

/* ---------- Slowing-Down with Absorption ---------- */

/**
 * Resonance escape probability — homogeneous model:
 * p = exp(-(1/xi) * integral N_a * sigma_a(E) / (Sigma_t(E)) dE/E)
 *
 * Simplified (Wigner): p = exp(-N_U238*I_eff/(xi*Sigma_p))
 * where Sigma_p is potential scattering cross section of moderator.
 *
 * L4: Resonance escape from slowing-down equation
 *
 * @param N_absorber  Atom density of absorber [atoms/cm^3]
 * @param I_eff       Effective resonance integral [barns]
 * @param xi          Average lethargy gain of moderator
 * @param Sigma_p     Potential scattering of mixture [cm^-1]
 * @return Resonance escape probability p in [0,1]
 */
double np_resonance_escape_homogeneous(double N_absorber, double I_eff,
                                       double xi, double Sigma_p);

/**
 * Resonance escape probability — heterogeneous lattice (Wigner et al.):
 * p = exp(-N_U238 * V_f/V_c * I_eff / (xi*Sigma_s_mod))
 *
 * where V_f/V_c is fuel-to-cell volume ratio.
 *
 * L6: Heterogeneous resonance escape
 */
double np_resonance_escape_heterogeneous(double N_U238, double I_eff,
                                         double xi, double Sigma_s_mod,
                                         double Vf_over_Vc);

/**
 * Hellstrand correlation for U-238 resonance integral:
 * I_eff = A + B*sqrt(S/M)
 *
 * For UO2 at 300K: A=2.73 barns, B=24.6 barns*(cm^2/g)^(1/2)
 * For U metal:    A=2.83 barns, B=24.4 barns*(cm^2/g)^(1/2)
 *
 * L6: Empirical resonance integral (PWR fuel design)
 * Ref: Hellstrand (1957)
 */
double np_hellstrand_I_eff(double S_over_M, int is_metal);

/* ---------- Multigroup Slowing-Down ---------- */

/**
 * Compute group-to-group scattering matrix Sigma_s(g''->g)
 * for G energy groups using the age-diffusion model.
 *
 * Sigma_s(g''->g) = (1/Delta_u_g) * integral_{u_g}^{u_g+Delta_u_g}
 *                    Sigma_s(u) * P(u|u'') du
 *
 * L5: Multigroup cross section generation from continuous energy
 *
 * @param G               Number of energy groups
 * @param group_boundaries Group boundary energies [eV] (size G+1, decreasing)
 * @param Sigma_s_cont    Continuous Sigma_s(E) function values at boundaries
 * @param xi              Average lethargy gain
 * @param scat_matrix_out Output GxG scattering matrix (row-major, g''->g)
 */
void np_build_scattering_matrix(int G, const double* group_boundaries,
                                const double* Sigma_s_cont, double xi,
                                double* scat_matrix_out);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_SLOWING_DOWN_H */
