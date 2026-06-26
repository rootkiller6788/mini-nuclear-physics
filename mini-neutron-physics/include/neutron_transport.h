#ifndef NEUTRON_TRANSPORT_H
#define NEUTRON_TRANSPORT_H

/* ================================================================
 * Neutron Transport Theory
 *
 * References:
 *   Bell & Glasstone, "Nuclear Reactor Theory" (1970)
 *   Lewis & Miller, "Computational Methods of Neutron Transport" (1993)
 *   Duderstadt & Hamilton §2, §7 (1976)
 *
 * Knowledge:
 *   L1: Angular flux, angular current, phase space
 *   L2: Boltzmann transport equation for neutrons
 *   L3: Integral transport, collision probability, P_N approximation
 *   L4: P1 approximation, diffusion limit
 *   L5: Discrete ordinates (S_N), method of characteristics
 *   L6: Critical slab transport (exact), Milne problem
 *   L8: Monte Carlo analog simulation
 * ================================================================ */

#include "neutron_physics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- Boltzmann Transport Equation ---------- */

/**
 * Steady-state Boltzmann transport equation (integro-differential form):
 *
 * Omega·grad(psi) + Sigma_t * psi =
 *   integral_{4pi} dOmega'' integral_0^inf dE'' Sigma_s(E''->E, Omega''·Omega) * psi(r,E'',Omega'')
 *   + chi(E)/(4pi) * integral_0^inf dE'' nu_Sigma_f(E'') * phi(r,E'') + S_ext(r,E,Omega)
 *
 * L2: Boltzmann transport equation
 * L4: Fundamental equation of neutron transport
 */

/**
 * P1 approximation (spherical harmonics, N=1):
 * Expands angular flux: psi(r,E,Omega) ≈ 1/(4pi)*[phi(r,E) + 3*Omega·J(r,E)]
 *
 * The P1 equations reduce to:
 *   div(J) + Sigma_a*phi = S
 *   (1/3)*grad(phi) + Sigma_tr*J = 0   ->  J = -D*grad(phi)
 *
 * This is Fick''s law with D = 1/(3*Sigma_tr)
 *
 * L3: P1 approximation to transport
 * L4: Derivation of diffusion from P1
 *
 * @param Sigma_t    Total cross section [cm^-1]
 * @param Sigma_s1   P1 scattering moment (mu0*Sigma_s) [cm^-1]
 * @param D_out      Output diffusion coefficient [cm]
 * @param Sigma_tr_out Output transport cross section [cm^-1]
 */
void np_P1_approximation(double Sigma_t, double Sigma_s1,
                         double* D_out, double* Sigma_tr_out);

/**
 * Transport-corrected P0 scattering (consistent-P approximation):
 * Sigma_tr = Sigma_t - mu0*Sigma_s
 * Sigma_s0'' = Sigma_s0
 *
 * Diffusion coefficient: D = 1/(3 * (Sigma_t - mu0*Sigma_s))
 *
 * L3: Transport correction
 * L5: Consistent-P transport approximation
 *
 * @param Sigma_t    Total macroscopic cross section
 * @param Sigma_s    Scattering macroscopic cross section
 * @param mu0        Average scattering cosine in lab frame
 * @return Transport-corrected diffusion coefficient D [cm]
 */
double np_transport_corrected_D(double Sigma_t, double Sigma_s, double mu0);

/* ---------- Discrete Ordinates (S_N) ---------- */

/**
 * 1-D slab discrete ordinates (S_N) for one-group, isotropic scattering:
 *
 * mu_m * d(psi_m)/dx + Sigma_t * psi_m =
 *   Sigma_s/(2) * sum_{m''=1}^N w_m'' * psi_m'' + Q(x)/2
 *
 * Uses diamond-difference spatial discretization.
 *
 * L5: Discrete ordinates S_N method
 * Ref: Lewis & Miller §4
 *
 * @param N         Number of discrete ordinates (even, typically 4, 8, 16)
 * @param mu        Quadrature cosines (size N)
 * @param w         Quadrature weights (size N)
 * @param Sigma_t   Total cross section [cm^-1]
 * @param Sigma_s   Scattering cross section [cm^-1]
 * @param c         Scattering ratio c = Sigma_s/Sigma_t
 * @param Q         Source array [n/(cm^3*s)] (size M)
 * @param dx        Mesh spacing [cm]
 * @param M         Number of spatial mesh cells
 * @param psi_in_left  Incident angular flux at left boundary (mu>0) [size N/2]
 * @param psi_in_right Incident angular flux at right boundary (mu<0) [size N/2]
 * @param psi_out   Output angular flux [N x M, row-major: psi[angle][cell]]
 * @param phi_out   Output scalar flux (size M)
 */
int np_SN_slab_1d(int N, const double* mu, const double* w,
                  double Sigma_t, double Sigma_s, double c,
                  const double* Q, double dx, int M,
                  const double* psi_in_left, const double* psi_in_right,
                  double* psi_out, double* phi_out);

/**
 * Gauss-Legendre quadrature set for S_N in 1-D slab.
 * Generates the N cosine values mu_m and weights w_m.
 *
 * L5: Gauss-Legendre quadrature for S_N
 */
void np_gauss_legendre_SN(int N, double* mu, double* w);

/* ---------- Collision Probability Method ---------- */

/**
 * First-flight collision probability P_ij:
 * Probability that a neutron born uniformly in region i
 * has its first collision in region j.
 *
 * For 1D slab with isotropic source:
 * P_ij = (Sigma_t)_j/(2) * integral_{x_j-dx/2}^{x_j+dx/2}
 *        integral_{-1}^{1} exp(-tau(x,x''))/|mu| dmu dx
 *
 * L5: Collision probability (CP) method
 * Ref: Lewis & Miller §7
 */
void np_collision_probability_1d(int N_regions,
                                 const double* Sigma_t,
                                 const double* widths,
                                 double* P_matrix);

/**
 * Flat-source transport solution using collision probabilities:
 * phi_i = sum_j P_ij * (c_j * phi_j + Q_j/Sigma_t_j)
 *
 * For eigenvalue problems: phi_i = sum_j P_ij * c_j * phi_j / k
 *
 * L5: Integral transport via CP
 *
 * @param N_regions Number of regions
 * @param Sigma_t   Total cross sections (size N)
 * @param Sigma_s   Scattering cross sections (size N)
 * @param nu_Sigma_f Fission production (size N)
 * @param widths    Region widths (size N)
 * @param phi_out   Output scalar flux (size N)
 * @param k_eff_out Output eigenvalue
 * @return Number of power iterations
 */
int np_cp_eigenvalue(int N_regions,
                     const double* Sigma_t,
                     const double* Sigma_s,
                     const double* nu_Sigma_f,
                     const double* widths,
                     double* phi_out, double* k_eff_out);

/* ---------- Milne Problem ---------- */

/**
 * Milne problem: half-space with no source, vacuum boundary.
 * Asymptotic flux extrapolation distance:
 * d_ext = 0.710446 * lambda_tr (transport-corrected)
 *
 * Exact value from Wiener-Hopf factorization of the transport equation.
 *
 * L6: Milne problem — canonical transport benchmark
 *
 * @param Sigma_t   Total cross section [cm^-1]
 * @param c         Scattering ratio = Sigma_s/Sigma_t
 * @return Extrapolation distance / lambda_tr
 */
double np_milne_extrapolation(double c);

/* ---------- Monte Carlo Transport ---------- */

/**
 * Simple Monte Carlo analog simulation of neutron transport
 * in a homogeneous 1-D slab.
 *
 * Tracks individual neutron histories from birth (source or fission)
 * to death (absorption or leakage). No variance reduction.
 *
 * L8: Monte Carlo neutron transport (advanced)
 *
 * @param Sigma_t    Total cross section [cm^-1]
 * @param Sigma_a    Absorption cross section [cm^-1]
 * @param Sigma_s    Scattering cross section [cm^-1]
 * @param slab_width Slab width [cm]
 * @param n_histories Number of neutron histories to simulate
 * @param leakage_out Output: fraction of neutrons leaking
 * @param absorbed_out Output: fraction of neutrons absorbed
 * @param mean_collisions_out Output: mean collisions per history
 */
void np_monte_carlo_slab(double Sigma_t, double Sigma_a, double Sigma_s,
                         double slab_width, int n_histories,
                         double* leakage_out, double* absorbed_out,
                         double* mean_collisions_out);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_TRANSPORT_H */
