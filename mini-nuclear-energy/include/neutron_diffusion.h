/**
 * neutron_diffusion.h — Neutron Diffusion Theory
 *
 * L3: Neutron diffusion equation — elliptic PDE
 * L4: Fick''s law of neutron diffusion, Helmholtz equation
 * L5: Finite difference discretization, power iteration for k_eff
 * L6: 1D slab criticality, reflected reactors
 *
 * Reference: Lamarsh (2002), Introduction to Nuclear Reactor Theory
 *            Duderstadt & Hamilton (1976), Nuclear Reactor Analysis
 */

#ifndef NEUTRON_DIFFUSION_H
#define NEUTRON_DIFFUSION_H

#include "nuclear_energy.h"

/* ---------- One-group diffusion ---------- */

/** One-group neutron diffusion equation in 1D slab geometry:
 *  -D * d^2(phi)/dx^2 + Sigma_a * phi = (1/k_eff) * nu*Sigma_f * phi
 *
 *  Finite difference discretization on uniform mesh:
 *  -D*(phi_{i+1} - 2*phi_i + phi_{i-1})/dx^2 + Sigma_a*phi_i = F_i/k_eff
 *
 *  This function sets up the coefficient matrix A and fission matrix F.
 *  @param n_nodes      number of interior nodes
 *  @param width        slab width [cm]
 *  @param D            diffusion coefficient [cm]
 *  @param sigma_a      absorption cross section [cm^-1]
 *  @param nu_sigma_f   production cross section [cm^-1]
 *  @param A            output: tridiagonal matrix A (n x n, row-major)
 *  @param F            output: diagonal fission matrix F (n x n, row-major)  */
void diffusion_1d_setup_matrices(int n_nodes, double width,
                                  double D, double sigma_a,
                                  double nu_sigma_f,
                                  double *A, double *F);

/** Power iteration to find k_eff and flux shape.
 *  Solves the eigenvalue problem A*phi = (1/k)*F*phi.
 *  Iterates: phi^(n+1) = k^(n) * A^{-1} * F * phi^(n)
 *           k^(n+1) = k^(n) * ||F*phi^(n+1)|| / ||F*phi^(n)||
 *
 *  @param n_nodes      number of nodes
 *  @param A            coefficient matrix (n x n, row-major)
 *  @param F            fission matrix (n x n, row-major)
 *  @param phi          initial guess / output flux (length n)
 *  @param k_eff        output: effective multiplication factor
 *  @param max_iters    max iterations
 *  @param tol          convergence tolerance for k_eff
 *  @return             number of iterations performed                        */
int diffusion_power_iteration(int n_nodes,
                               const double *A, const double *F,
                               double *phi, double *k_eff,
                               int max_iters, double tol);

/** Solve the 1D one-group diffusion equation for a bare slab reactor.
 *  Returns the full solution including k_eff and flux distribution.
 *  @param width       slab thickness [cm]
 *  @param D           diffusion coefficient [cm]
 *  @param sigma_a     absorption cross section [cm^-1]
 *  @param nu_sigma_f  production cross section [cm^-1]
 *  @param n_nodes     number of mesh points
 *  @return            Diffusion1DSolution (caller must free ->positions, ->flux) */
Diffusion1DSolution *diffusion_1d_solve_bare_slab(
    double width, double D, double sigma_a, double nu_sigma_f,
    int n_nodes);

/** Free memory associated with a Diffusion1DSolution.
 *  @param sol  solution to free                                           */
void diffusion_1d_free(Diffusion1DSolution *sol);

/* ---------- Geometric buckling ---------- */

/** Geometric buckling for a bare rectangular parallelepiped reactor.
 *  B_g^2 = (pi/a)^2 + (pi/b)^2 + (pi/c)^2
 *  @param a,b,c  dimensions [cm]
 *  @return       geometric buckling [cm^-2]                                   */
double buckling_rectangular(double a, double b, double c);

/** Geometric buckling for a bare finite cylinder.
 *  B_g^2 = (2.405/R)^2 + (pi/H)^2
 *  where 2.405 is the first zero of J_0(x).
 *  @param R  cylinder radius [cm]
 *  @param H  cylinder height [cm]
 *  @return    geometric buckling [cm^-2]                                      */
double buckling_cylinder(double R, double H);

/** Geometric buckling for a bare sphere.
 *  B_g^2 = (pi/R)^2
 *  @param R  sphere radius [cm]
 *  @return    geometric buckling [cm^-2]                                      */
double buckling_sphere(double R);

/** Geometric buckling for a bare slab.
 *  B_g^2 = (pi/a)^2
 *  @param a  slab thickness [cm]
 *  @return    geometric buckling [cm^-2]                                      */
double buckling_slab(double a);

/* ---------- Material buckling ---------- */

/** Material buckling (criticality condition).
 *  B_m^2 = (nu*Sigma_f - Sigma_a) / D
 *  A reactor is critical when B_m^2 = B_g^2.
 *  Supercritical if B_m^2 > B_g^2.
 *  @param nu_sigma_f  production cross section [cm^-1]
 *  @param sigma_a     absorption cross section [cm^-1]
 *  @param D            diffusion coefficient [cm]
 *  @return             material buckling [cm^-2]                              */
double material_buckling(double nu_sigma_f, double sigma_a, double D);

/* ---------- Two-group diffusion ---------- */

/** Two-group diffusion equations for a bare homogeneous reactor.
 *
 *  Fast group:   D_1 * d^2(phi_1)/dx^2 - Sigma_r * phi_1 + (1/k)*nu*Sigma_f2*phi_2 = 0
 *  Thermal group: D_2 * d^2(phi_2)/dx^2 - Sigma_a2 * phi_2 + Sigma_s12*phi_1 = 0
 *
 *  where Sigma_r = Sigma_a1 + Sigma_s12 (removal cross section).
 *
 *  This function sets up the 2x2 block matrix system.
 *  @param n_nodes       number of nodes
 *  @param width         slab width [cm]
 *  @param D1, D2        diffusion coefficients [cm]
 *  @param sigma_r       removal (fast) cross section [cm^-1]
 *  @param sigma_a2      thermal absorption [cm^-1]
 *  @param nu_sigma_f2   thermal production [cm^-1]
 *  @param sigma_s12     scattering from fast to thermal [cm^-1]
 *  @param A             output: system matrix (2n x 2n, row-major)
 *  @param F             output: fission matrix (2n x 2n, row-major)          */
void diffusion_2group_setup_matrices(
    int n_nodes, double width,
    double D1, double D2, double sigma_r,
    double sigma_a2, double nu_sigma_f2, double sigma_s12,
    double *A, double *F);

/** Solve 2-group diffusion using power iteration.
 *  @param n_nodes      number of nodes
 *  @param A, F         system matrices
 *  @param phi          output flux array (length 2*n, fast then thermal)
 *  @param k_eff        output: k effective
 *  @param max_iters    max iterations
 *  @param tol          convergence tolerance
 *  @return             number of iterations                                  */
int diffusion_2group_power_iteration(
    int n_nodes, const double *A, const double *F,
    double *phi, double *k_eff, int max_iters, double tol);

/* ---------- Reflected reactor ---------- */

/** Criticality condition for a reflected slab reactor.
 *  Core region (-a/2, a/2) with reflector on both sides.
 *  Uses one-group theory with different cross sections.
 *
 *  Critical condition: D_c*B_c*tan(B_c*a/2) = D_r*B_r*coth(B_r*b/2)
 *  where B_c^2 = (nu*Sigma_fc - Sigma_ac)/D_c
 *        B_r^2 = Sigma_ar/D_r (no fission in reflector)
 *
 *  @param a              core thickness [cm]
 *  @param b              reflector thickness (one side) [cm]
 *  @param D_c, D_r       diffusion coefficients [cm]
 *  @param sigma_ac, sigma_ar  absorption cross sections [cm^-1]
 *  @param nu_sigma_fc    core production cross section [cm^-1]
 *  @return               k_eff for the reflected reactor                       */
double reflected_slab_k_eff(double a, double b,
                             double D_c, double D_r,
                             double sigma_ac, double sigma_ar,
                             double nu_sigma_fc);

/** Compute reflector savings: the reduction in critical size due to
 *  the presence of a reflector.
 *  delta = a_bare/2 - a_reflected/2  [cm]
 *  @param a_bare       critical bare slab thickness [cm]
 *  @param a_reflected  critical reflected core thickness [cm]
 *  @return             reflector savings [cm]                                  */
double reflector_savings(double a_bare, double a_reflected);

/* ---------- Extrapolation distance ---------- */

/** Extrapolation distance in diffusion theory.
 *  d = 0.7104 * lambda_tr in transport theory (Marshak boundary condition).
 *  In diffusion theory d = 2*D is often used (zero flux extrapolation).
 *  @param D               diffusion coefficient [cm]
 *  @param use_transport   1 for transport theory, 0 for diffusion theory
 *  @return                extrapolation distance [cm]                         */
double extrapolation_distance(double D, int use_transport);

/** Vacuum boundary condition: phi(x_boundary) + 2*D*(dphi/dx) = 0.
 *  This is the Marshak boundary condition applied in diffusion codes.
 *  @param phi_boundary   flux at boundary
 *  @param dphi_dx        flux gradient at boundary
 *  @param D              diffusion coefficient
 *  @return               0 if boundary condition satisfied (within tol)       */
int check_vacuum_boundary(double phi_boundary, double dphi_dx, double D);

#endif /* NEUTRON_DIFFUSION_H */
