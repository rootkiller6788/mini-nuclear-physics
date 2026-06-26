#ifndef NEUTRON_DIFFUSION_H
#define NEUTRON_DIFFUSION_H

/* ================================================================
 * Neutron Diffusion Theory
 *
 * References:
 *   Duderstadt & Hamilton §4-5 (1976)
 *   Lamarsh §5 (2018)
 *   Stacey §3 (2007)
 *
 * Knowledge:
 *   L1: Fick''s law, diffusion coefficient, diffusion length
 *   L2: Diffusion approximation to transport
 *   L3: Helmholtz eigenvalue problem
 *   L4: One-group and two-group diffusion equations
 *   L5: Finite-difference and analytical solutions
 *   L6: Critical slab, sphere, cylinder
 * ================================================================ */

#include "neutron_physics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- One-Group Diffusion ---------- */

/**
 * Fick''s law: J = -D * grad(phi)
 * Computes net current from scalar flux gradient.
 * L1: Fick''s law for neutron diffusion
 *
 * @param D Diffusion coefficient [cm]
 * @param phi_left  Flux at left face [n/(cm^2*s)]
 * @param phi_right Flux at right face [n/(cm^2*s)]
 * @param dx        Mesh spacing [cm]
 * @return J net current (positive to the right) [n/(cm^2*s)]
 */
double np_ficks_law(double D, double phi_left, double phi_right, double dx);

/**
 * One-group diffusion equation in 1D Cartesian steady-state:
 * -D * d^2phi/dx^2 + Sigma_a * phi = S
 *
 * Analytical solution for a homogeneous slab with vacuum BC:
 * phi(x) = C * sin(Bg * x)  where Bg = pi/a_tilde
 * L4: One-group diffusion equation
 *
 * @param D      Diffusion coefficient [cm]
 * @param Sigma_a Absorption cross section [cm^-1]
 * @param source Distributed source [n/(cm^3*s)]
 * @param thick  Slab thickness [cm]
 * @param ext_dist Extrapolation distance [cm] (typically 0.7104*lambda_tr)
 * @param n_pts  Number of output points
 * @param x_out  Output positions [cm] (size n_pts)
 * @param phi_out Output flux [n/(cm^2*s)] (size n_pts)
 */
void np_diffusion_slab_1g(double D, double Sigma_a, double source,
                          double thick, double ext_dist,
                          int n_pts, const double* x_out, double* phi_out);

/**
 * One-group criticality eigenvalue problem:
 * Find Bg^2 and k_eff such that:
 * D*Bg^2 + Sigma_a = (1/k_eff) * nu*Sigma_f
 *
 * k_eff = k_inf / (1 + L^2 * Bg^2)
 *
 * L4: Criticality condition from diffusion
 * L6: Eigenvalue problem for bare homogeneous reactor
 */
double np_k_eff_1g(double k_inf, double L2, double Bg2);

/**
 * Material buckling from one-group parameters:
 * Bm^2 = (nu*Sigma_f - Sigma_a) / D = (k_inf - 1) / L^2
 *
 * Critical when Bm^2 = Bg^2 (material = geometric buckling).
 * L4: Criticality condition Bm^2 = Bg^2
 */
double np_material_buckling_1g(double k_inf, double L2);

/**
 * Migration area: M^2 = L^2 + tau
 * where tau is the Fermi age (moderation area)
 * L1: Migration area
 */
double np_migration_area(double diffusion_area, double fermi_age);

/* ---------- Two-Group Diffusion ---------- */

/**
 * Two-group criticality eigenvalue:
 * k_eff = k_inf / ((1 + L^2*B^2) * (1 + tau*B^2))
 *
 * L4: Two-group critical equation
 * Ref: Lamarsh §6.6
 */
double np_k_eff_2g(double k_inf, double L2, double tau, double Bg2);

/**
 * Solve two-group diffusion for a bare homogeneous reactor.
 *
 * System:
 *   -D1 * nabla^2 phi1 + Sigma_r1 * phi1 = (1/k) * (nu_Sigma_f1*phi1 + nu_Sigma_f2*phi2)
 *   -D2 * nabla^2 phi2 + Sigma_a2 * phi2 = Sigma_s12 * phi1
 *
 * Solution form: phi_i(r) = A_i * psi(r) where psi is the geometric mode.
 * The fast-to-thermal flux ratio is:
 *   phi1/phi2 = Sigma_a2 / (Sigma_s12 * (1 + tau*B^2))
 *
 * L4: Two-group diffusion solution
 * L6: Bare reactor flux shape
 *
 * @param params Two-group constants
 * @param Bg2    Geometric buckling [cm^-2]
 * @param k_eff_out Output effective multiplication factor
 * @param ratio_out Output fast-to-thermal flux ratio phi1/phi2
 */
void np_two_group_solve(const np_two_group_t* params, double Bg2,
                        double* k_eff_out, double* ratio_out);

/**
 * Fast non-leakage probability: P_fnl = 1/(1 + tau*B^2)
 * Thermal non-leakage probability: P_tnl = 1/(1 + L^2*B^2)
 *
 * k_eff = k_inf * P_fnl * P_tnl
 * L2: Non-leakage probabilities in two-group theory
 */
double np_fast_nonleakage(double tau, double Bg2);
double np_thermal_nonleakage(double L2, double Bg2);

/* ---------- Finite Difference Solver ---------- */

/**
 * 1-D finite difference solution of one-group diffusion:
 * -d/dx(D * dphi/dx) + Sigma_a * phi = S
 *
 * Uses central differences on a uniform mesh with N interior nodes.
 * Boundary conditions: phi(0) = phi_left, phi(L) = phi_right
 * (extrapolated boundaries for vacuum: phi = 0 at extrapolated distance)
 *
 * L5: Finite difference method for diffusion equation
 * Complexity: O(N) tridiagonal solve
 *
 * @param D       Diffusion coefficient [cm]
 * @param Sigma_a Absorption [cm^-1]
 * @param S       Source array [n/(cm^3*s)] (size N)
 * @param dx      Mesh spacing [cm]
 * @param N       Number of interior nodes
 * @param phi_0   BC at x=0
 * @param phi_L   BC at x=L
 * @param phi_out Output flux array [n/(cm^2*s)] (size N)
 * @return 0 on success, -1 if tridiagonal solve fails
 */
int np_diffusion_fd_1d(double D, double Sigma_a, const double* S,
                       double dx, int N, double phi_0, double phi_L,
                       double* phi_out);

/**
 * Solve tridiagonal linear system: a_i*x_{i-1} + b_i*x_i + c_i*x_{i+1} = d_i
 * Thomas algorithm, O(N).
 * L5: Tridiagonal matrix solver (Thomas algorithm)
 *
 * @param a Sub-diagonal array (size N, a[0] unused)
 * @param b Diagonal array (size N)
 * @param c Super-diagonal array (size N, c[N-1] unused)
 * @param d RHS array (size N)
 * @param x Output solution (size N)
 * @param N System size
 * @return 0 on success, -1 on singularity
 */
int np_tridiag_solve(const double* a, const double* b, const double* c,
                     const double* d, double* x, int N);

/**
 * Power iteration for finding the fundamental mode eigenvalue (k_eff) and
 * eigenvector (flux shape) of the multigroup diffusion equation.
 *
 * Algorithm:
 *   1. Start with guess phi^(0)
 *   2. Source iteration: solve M*phi^(n+1) = (1/k^(n)) * F*phi^(n)
 *   3. Update k^(n+1) = k^(n) * <F*phi^(n+1)> / <F*phi^(n)>
 *   4. Repeat until convergence |k^(n+1)-k^(n)| < tol
 *
 * L5: Power iteration / source iteration for eigenvalue problems
 * Complexity: O(iterations * N^2) for dense, O(iterations * N) for sparse
 * Ref: Duderstadt §5-IV
 *
 * @param M_loss     Loss operator matrix (NxN, row-major)
 * @param F_prod     Production operator matrix (NxN, row-major)
 * @param N          Number of spatial mesh points
 * @param flux       In/out: initial guess, output: fundamental mode (size N)
 * @param k_eff_out  Output eigenvalue
 * @param max_iter   Maximum iterations
 * @param tol        Convergence tolerance
 * @return Number of iterations, or -1 if not converged
 */
int np_power_iteration(const double* M_loss, const double* F_prod,
                       int N, double* flux, double* k_eff_out,
                       int max_iter, double tol);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_DIFFUSION_H */
