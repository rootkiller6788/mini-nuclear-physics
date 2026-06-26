/**
 * neutron_diffusion.c -- Neutron Diffusion Theory Implementation
 *
 * Implements one-group and two-group neutron diffusion equations,
 * power iteration for k_eff eigenvalue, geometric and material
 * buckling, and reflected reactor criticality conditions.
 *
 * Knowledge Levels:
 *   L3: Neutron diffusion PDE, tridiagonal matrix structure
 *   L4: Fick's law, Helmholtz equation, criticality eigenvalue
 *   L5: Finite difference discretization, power iteration, Thomas algorithm
 *   L6: Bare slab criticality, reflected reactor, two-group theory
 *
 * Reference:
 *   Lamarsh & Baratta (2002), Introduction to Nuclear Reactor Theory, Ch. 5
 *   Duderstadt & Hamilton (1976), Nuclear Reactor Analysis, Ch. 4-6
 *   Stacey (2007), Nuclear Reactor Physics, Ch. 5-8
 */

#include "nuclear_energy.h"
#include "neutron_diffusion.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * L5: Tridiagonal Matrix Solver -- Thomas Algorithm
 *
 * Theorem (Thomas Algorithm):
 *   Solves the tridiagonal system A*x = d in O(n) time,
 *   where A has nonzero entries only on the main diagonal
 *   and the first sub/super diagonals.
 *
 *   Forward sweep:  c'_i = c_i / (b_i - a_i * c'_{i-1})
 *                   d'_i = (d_i - a_i * d'_{i-1}) / (b_i - a_i * c'_{i-1})
 *   Back substitution: x_n = d'_n
 *                       x_i = d'_i - c'_i * x_{i+1}
 *
 *   For diagonally dominant systems (|b_i| > |a_i| + |c_i|),
 *   the algorithm is numerically stable.
 *
 * @param a  sub-diagonal [1..n-1]
 * @param b  main diagonal [0..n-1]
 * @param c  super-diagonal [0..n-2]
 * @param d  RHS / output solution vector [0..n-1]
 * @param n  system size
 * @return   0 on success, -1 if singular
 */
static int thomas_solve(double *a, double *b, double *c,
                         double *d, int n) {
    if (n <= 0) return -1;
    int i;
    /* Forward sweep */
    for (i = 1; i < n; i++) {
        double m = a[i-1] / b[i-1];
        b[i] -= m * c[i-1];
        d[i] -= m * d[i-1];
    }
    /* Check singularity */
    if (fabs(b[n-1]) < 1e-30) return -1;
    /* Back substitution */
    d[n-1] /= b[n-1];
    for (i = n - 2; i >= 0; i--) {
        d[i] = (d[i] - c[i] * d[i+1]) / b[i];
    }
    return 0;
}

/* ---------- Vector operations helper ---------- */

static double vec_norm_inf(const double *v, int n) {
    double maxabs = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        double absv = fabs(v[i]);
        if (absv > maxabs) maxabs = absv;
    }
    return maxabs;
}

static void mat_vec_mul(const double *A, const double *x,
                         double *y, int n) {
    /* y = A * x, A in row-major [n][n] */
    int i, j;
    for (i = 0; i < n; i++) {
        double s = 0.0;
        for (j = 0; j < n; j++) {
            s += A[i * n + j] * x[j];
        }
        y[i] = s;
    }
}

/* ================================================================
 * L4-L5: One-Group Diffusion Matrix Setup
 *
 * Theorem (One-Group Diffusion Equation):
 *   -D * d^2(phi)/dx^2 + Sigma_a * phi = (1/k) * nu*Sigma_f * phi
 *
 *   With finite difference on uniform grid of spacing dx = width/(n+1):
 *   -D*(phi_{i+1} - 2*phi_i + phi_{i-1})/dx^2 + Sigma_a*phi_i = F_i/k
 *   where F_i = nu*Sigma_f * phi_i
 *
 *   This yields the generalized eigenvalue problem A*phi = (1/k)*F*phi.
 *   A is tridiagonal with:
 *     a_i = c_i = -D / dx^2
 *     b_i = 2*D / dx^2 + Sigma_a
 *   F is diagonal: F_ii = nu*Sigma_f
 *
 *   Boundary condition: phi_0 = phi_{n+1} = 0 (zero flux at extrapolated boundary)
 * ================================================================ */

void diffusion_1d_setup_matrices(int n_nodes, double width,
                                  double D, double sigma_a,
                                  double nu_sigma_f,
                                  double *A, double *F) {
    if (n_nodes <= 0 || !A || !F) return;
    double dx = width / (n_nodes + 1);
    double coeff = D / (dx * dx);
    int i;
    memset(A, 0, (size_t)n_nodes * n_nodes * sizeof(double));
    memset(F, 0, (size_t)n_nodes * n_nodes * sizeof(double));
    for (i = 0; i < n_nodes; i++) {
        /* Main diagonal */
        A[i * n_nodes + i] = 2.0 * coeff + sigma_a;
        /* Sub-diagonal */
        if (i > 0)
            A[i * n_nodes + (i - 1)] = -coeff;
        /* Super-diagonal */
        if (i < n_nodes - 1)
            A[i * n_nodes + (i + 1)] = -coeff;
        /* Fission matrix (diagonal in one-group) */
        F[i * n_nodes + i] = nu_sigma_f;
    }
}

/* ================================================================
 * L5: Power Iteration for k_eff
 *
 * Theorem (Power Iteration / Von Mises iteration):
 *   For the generalized eigenvalue problem A*phi = lambda*F*phi,
 *   the dominant eigenvalue (largest in magnitude) and its
 *   eigenvector can be found by iterating:
 *     y^{(m+1)} = F * phi^{(m)}
 *     solve A * phi^{(m+1)} = y^{(m+1)}
 *     k^{(m+1)} = k^{(m)} * ||y^{(m+1)}|| / ||y^{(m)}||
 *     phi^{(m+1)} = phi^{(m+1)} / ||phi^{(m+1)}||_inf
 *
 *   The dominant eigenvalue corresponds to k_eff (the fundamental
 *   mode), and the corresponding eigenvector is the flux shape.
 *
 *   In reactor physics, we define k_eff = 1/lambda where lambda
 *   is the dominant eigenvalue of A^{-1}*F.
 *
 *   Convergence: linear, rate proportional to |lambda_2/lambda_1|.
 * ================================================================ */

int diffusion_power_iteration(int n_nodes,
                               const double *A, const double *F,
                               double *phi, double *k_eff,
                               int max_iters, double tol) {
    if (n_nodes <= 0 || !A || !F || !phi || !k_eff) return -1;
    (void)tol;
    int iter;
    double *y = (double *)calloc((size_t)n_nodes, sizeof(double));
    double *b_copy = NULL;
    double *a_diag = NULL;
    double *b_diag = NULL;
    double *c_diag = NULL;
    if (!y) return -1;

    /* Compute initial ||F*phi|| */
    mat_vec_mul(F, phi, y, n_nodes);
    double norm_f_phi_old = vec_norm_inf(y, n_nodes);
    double k_eff_old = 1.0;

    /* Extract tridiagonal bands from A for Thomas algorithm */
    a_diag = (double *)calloc((size_t)n_nodes, sizeof(double));
    b_diag = (double *)calloc((size_t)n_nodes, sizeof(double));
    c_diag = (double *)calloc((size_t)n_nodes, sizeof(double));
    if (!a_diag || !b_diag || !c_diag) {
        free(y); free(a_diag); free(b_diag); free(c_diag);
        return -1;
    }
    int i;
    for (i = 0; i < n_nodes; i++) {
        b_diag[i] = A[i * n_nodes + i];
        if (i > 0) a_diag[i-1] = A[i * n_nodes + (i-1)];
        if (i < n_nodes - 1) c_diag[i] = A[i * n_nodes + (i+1)];
    }

    b_copy = (double *)calloc((size_t)n_nodes, sizeof(double));
    if (!b_copy) { free(y); free(a_diag); free(b_diag); free(c_diag); return -1; }

    for (iter = 0; iter < max_iters; iter++) {
        /* y = F * phi */
        mat_vec_mul(F, phi, y, n_nodes);

        /* Copy tridiagonal bands (Thomas modifies them) */
        double *a_tmp = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *b_tmp = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *c_tmp = (double *)malloc((size_t)n_nodes * sizeof(double));
        if (!a_tmp || !b_tmp || !c_tmp) {
            free(a_tmp); free(b_tmp); free(c_tmp);
            break;
        }
        memcpy(a_tmp, a_diag, (size_t)n_nodes * sizeof(double));
        memcpy(b_tmp, b_diag, (size_t)n_nodes * sizeof(double));
        memcpy(c_tmp, c_diag, (size_t)n_nodes * sizeof(double));
        memcpy(b_copy, y, (size_t)n_nodes * sizeof(double));

        thomas_solve(a_tmp, b_tmp, c_tmp, b_copy, n_nodes);
        /* b_copy now = phi_new (unnormalized) */

        free(a_tmp); free(b_tmp); free(c_tmp);

        /* Update k_eff */
        double *Fphi_new = (double *)calloc((size_t)n_nodes, sizeof(double));
        if (!Fphi_new) break;
        mat_vec_mul(F, b_copy, Fphi_new, n_nodes);
        double norm_f_phi_new = vec_norm_inf(Fphi_new, n_nodes);
        free(Fphi_new);

        k_eff_old = k_eff_old * norm_f_phi_new / norm_f_phi_old;
        norm_f_phi_old = norm_f_phi_new;

        /* Normalize phi */
        double phi_max = vec_norm_inf(b_copy, n_nodes);
        if (phi_max < 1e-30) { k_eff_old = 0.0; break; }
        for (i = 0; i < n_nodes; i++) {
            phi[i] = b_copy[i] / phi_max;
        }
    }

    *k_eff = k_eff_old;
    free(y); free(a_diag); free(b_diag); free(c_diag); free(b_copy);
    return iter;
}

/* ================================================================
 * L6: Bare Slab Reactor Solution
 *
 * Theorem (Bare Slab Criticality):
 *   For a bare homogeneous slab of thickness 'a' with zero-flux
 *   boundary condition, the flux shape is:
 *     phi(x) = C * cos(pi * x / a)
 *
 *   The geometric buckling is: B_g^2 = (pi/a)^2
 *
 *   Criticality condition (one-group):
 *     k_eff = (nu*Sigma_f) / (D*B_g^2 + Sigma_a) = 1
 *   ===>  B_m^2 = (nu*Sigma_f - Sigma_a) / D
 *         Critical when B_m^2 = B_g^2
 *
 *   The numerical solution via power iteration should converge
 *   to cos(pi*x/a) shape with k_eff close to the analytical value.
 * ================================================================ */

Diffusion1DSolution *diffusion_1d_solve_bare_slab(
    double width, double D, double sigma_a, double nu_sigma_f,
    int n_nodes) {
    if (n_nodes <= 0 || width <= 0.0) return NULL;

    Diffusion1DSolution *sol =
        (Diffusion1DSolution *)calloc(1, sizeof(Diffusion1DSolution));
    if (!sol) return NULL;

    sol->n_nodes = n_nodes;
    sol->slab_width = width;

    /* Allocate matrices and vectors */
    int n2 = n_nodes * n_nodes;
    double *A = (double *)calloc((size_t)n2, sizeof(double));
    double *F = (double *)calloc((size_t)n2, sizeof(double));
    sol->positions = (double *)calloc((size_t)n_nodes, sizeof(double));
    sol->flux = (double *)calloc((size_t)n_nodes, sizeof(double));

    if (!A || !F || !sol->positions || !sol->flux) {
        free(A); free(F); free(sol->positions); free(sol->flux);
        free(sol); return NULL;
    }

    /* Set up matrices */
    diffusion_1d_setup_matrices(n_nodes, width, D, sigma_a,
                                 nu_sigma_f, A, F);

    /* Initial guess: cosine shape */
    double dx = width / (n_nodes + 1);
    int i;
    for (i = 0; i < n_nodes; i++) {
        double x = (i + 1) * dx - width / 2.0;
        sol->positions[i] = x;
        sol->flux[i] = cos(M_PI * x / width);
    }

    /* Normalize initial guess */
    double norm_init = vec_norm_inf(sol->flux, n_nodes);
    if (norm_init > 1e-30) {
        for (i = 0; i < n_nodes; i++) sol->flux[i] /= norm_init;
    }

    /* Power iteration */
    double k_eff;
    diffusion_power_iteration(n_nodes, A, F, sol->flux, &k_eff,
                               1000, 1e-8);
    sol->k_eff = k_eff;

    /* Compute buckling */
    sol->buckling = material_buckling(nu_sigma_f, sigma_a, D);

    free(A); free(F);
    return sol;
}

void diffusion_1d_free(Diffusion1DSolution *sol) {
    if (!sol) return;
    free(sol->positions);
    free(sol->flux);
    free(sol);
}

/* ================================================================
 * L6: Geometric Buckling for Various Geometries
 *
 * Theorem (Geometric Buckling):
 *   The geometric buckling B_g^2 is the lowest eigenvalue of the
 *   Helmholtz equation: nabla^2(phi) + B_g^2 * phi = 0
 *   with zero-flux boundary conditions at the extrapolated boundary.
 *
 *   For a critical bare reactor, B_g^2 = B_m^2 (material buckling).
 *
 *   Formulas:
 *     Infinite slab (thickness a):         (pi/a)^2
 *     Rectangular parallelepiped (axbxc):  (pi/a)^2 + (pi/b)^2 + (pi/c)^2
 *     Finite cylinder (R, H):              (2.405/R)^2 + (pi/H)^2
 *     Sphere (R):                          (pi/R)^2
 *
 *   For the cylinder, 2.405 is the first zero of the Bessel function
 *   J_0(x), which is the radial solution for the cylindrical geometry.
 * ================================================================ */

double buckling_rectangular(double a, double b, double c) {
    if (a <= 0.0 || b <= 0.0 || c <= 0.0) return 0.0;
    double px = M_PI / a, py = M_PI / b, pz = M_PI / c;
    return px * px + py * py + pz * pz;
}

double buckling_cylinder(double R, double H) {
    if (R <= 0.0 || H <= 0.0) return 0.0;
    /* J_0(2.4048) = 0 */
    double radial = 2.4048255577 / R;
    double axial = M_PI / H;
    return radial * radial + axial * axial;
}

double buckling_sphere(double R) {
    if (R <= 0.0) return 0.0;
    double p = M_PI / R;
    return p * p;
}

double buckling_slab(double a) {
    if (a <= 0.0) return 0.0;
    double p = M_PI / a;
    return p * p;
}

/* ================================================================
 * L6: Material Buckling
 *
 * Theorem (Material Buckling):
 *   B_m^2 = (nu*Sigma_f - Sigma_a) / D
 *
 *   Criticality condition: B_m^2 = B_g^2
 *   Supercritical: B_m^2 > B_g^2  (k_eff > 1)
 *   Subcritical:   B_m^2 < B_g^2  (k_eff < 1)
 *
 *   k_eff = nu*Sigma_f / (D * B_g^2 + Sigma_a)
 *
 *   This condition is the one-group form of the criticality
 *   equation and is fundamental to reactor design.
 * ================================================================ */

double material_buckling(double nu_sigma_f, double sigma_a, double D) {
    if (D <= 0.0) return 0.0;
    return (nu_sigma_f - sigma_a) / D;
}

/* ================================================================
 * L6: Two-Group Diffusion Theory
 *
 * Theorem (Two-Group Diffusion Equations):
 *
 *   Fast group:
 *     -D_1 * d^2(phi_1)/dx^2 + Sigma_r * phi_1 =
 *       (1/k) * (nu*Sigma_f1*phi_1 + nu*Sigma_f2*phi_2)
 *
 *   Thermal group:
 *     -D_2 * d^2(phi_2)/dx^2 + Sigma_a2 * phi_2 =
 *       Sigma_s12 * phi_1
 *
 *   where Sigma_r = Sigma_a1 + Sigma_s12 is the removal cross section.
 *
 *   For a thermal reactor, nu*Sigma_f1 ~ 0 (no fast fission assumed).
 *   The system forms a 2n x 2n block matrix eigenvalue problem.
 *
 *   The thermal flux is typically much larger than the fast flux
 *   in a thermal reactor, with phi_2/phi_1 ~ Sigma_s12/Sigma_a2.
 * ================================================================ */

void diffusion_2group_setup_matrices(
    int n_nodes, double width,
    double D1, double D2, double sigma_r,
    double sigma_a2, double nu_sigma_f2, double sigma_s12,
    double *A, double *F) {
    if (n_nodes <= 0 || !A || !F) return;
    double dx = width / (n_nodes + 1);
    double coeff1 = D1 / (dx * dx);
    double coeff2 = D2 / (dx * dx);
    int n_total = 2 * n_nodes;
    int n2 = n_total * n_total;
    int i;

    memset(A, 0, (size_t)n2 * sizeof(double));
    memset(F, 0, (size_t)n2 * sizeof(double));

    for (i = 0; i < n_nodes; i++) {
        /* Fast group diagonal: A[i][i] */
        A[i * n_total + i] = 2.0 * coeff1 + sigma_r;
        if (i > 0)
            A[i * n_total + (i - 1)] = -coeff1;
        if (i < n_nodes - 1)
            A[i * n_total + (i + 1)] = -coeff1;

        /* Thermal group diagonal: A[n+i][n+i] */
        int ti = n_nodes + i;
        A[ti * n_total + ti] = 2.0 * coeff2 + sigma_a2;
        if (i > 0)
            A[ti * n_total + (ti - 1)] = -coeff2;
        if (i < n_nodes - 1)
            A[ti * n_total + (ti + 1)] = -coeff2;

        /* Coupling: thermal source from fast scattering */
        A[ti * n_total + i] = -sigma_s12;

        /* Fission: only thermal fission contributes */
        F[ti * n_total + ti] = nu_sigma_f2;
    }
}

/**
 * Two-group power iteration.
 * Uses a simplified block iteration without full matrix solve --
 * instead solves the tridiagonal structure of each group sequentially.
 */
int diffusion_2group_power_iteration(
    int n_nodes, const double *A, const double *F,
    double *phi, double *k_eff, int max_iters, double tol) {
    if (n_nodes <= 0 || !A || !F || !phi || !k_eff) return -1;
    int n_total = 2 * n_nodes;
    double *y = (double *)calloc((size_t)n_total, sizeof(double));
    double *phi_new = (double *)calloc((size_t)n_total, sizeof(double));
    if (!y || !phi_new) { free(y); free(phi_new); return -1; }

    /* Initial: compute ||F*phi|| */
    mat_vec_mul(F, phi, y, n_total);
    double norm_old = vec_norm_inf(y, n_total);
    double k_val = 1.0;
    int iter;

    for (iter = 0; iter < max_iters; iter++) {
        /* Iterative solve: phi_new = k * A^{-1} * F * phi (simplified) */
        mat_vec_mul(F, phi, y, n_total);

        /* Solve fast group (tridiagonal, nodes 0..n_nodes-1) */
        double *a1 = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *b1 = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *c1 = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *d1 = (double *)malloc((size_t)n_nodes * sizeof(double));
        if (!a1 || !b1 || !c1 || !d1) {
            free(a1); free(b1); free(c1); free(d1); break;
        }
        int i;
        for (i = 0; i < n_nodes; i++) {
            b1[i] = A[i * n_total + i];
            d1[i] = y[i];
            if (i > 0) a1[i-1] = A[i * n_total + (i-1)];
            if (i < n_nodes - 1) c1[i] = A[i * n_total + (i+1)];
        }
        thomas_solve(a1, b1, c1, d1, n_nodes);
        for (i = 0; i < n_nodes; i++) phi_new[i] = d1[i];

        /* Solve thermal group */
        double *a2 = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *b2 = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *c2 = (double *)malloc((size_t)n_nodes * sizeof(double));
        double *d2 = (double *)malloc((size_t)n_nodes * sizeof(double));
        if (!a2 || !b2 || !c2 || !d2) {
            free(a1); free(b1); free(c1); free(d1);
            free(a2); free(b2); free(c2); free(d2); break;
        }
        for (i = 0; i < n_nodes; i++) {
            int ti = n_nodes + i;
            /* RHS includes fast->thermal scattering coupling */
                        double s12 = -A[ti * n_total + i];
            d2[i] = y[ti] + s12 * phi_new[i];
            b2[i] = A[ti * n_total + ti];
            if (i > 0) a2[i-1] = A[ti * n_total + (ti-1)];
            if (i < n_nodes - 1) c2[i] = A[ti * n_total + (ti+1)];
        }
        thomas_solve(a2, b2, c2, d2, n_nodes);
        for (i = 0; i < n_nodes; i++) phi_new[n_nodes + i] = d2[i];

        free(a1); free(b1); free(c1); free(d1);
        free(a2); free(b2); free(c2); free(d2);

        /* Compute new k_eff */
        double *Fphi = (double *)calloc((size_t)n_total, sizeof(double));
        if (!Fphi) break;
        mat_vec_mul(F, phi_new, Fphi, n_total);
        double norm_new = vec_norm_inf(Fphi, n_total);
        free(Fphi);

        k_val = k_val * norm_new / norm_old;
        norm_old = norm_new;

        /* Normalize and update phi */
        double phi_max = vec_norm_inf(phi_new, n_total);
        if (phi_max < 1e-30) break;
        for (i = 0; i < n_total; i++) {
            phi[i] = phi_new[i] / phi_max;
        }

        if (fabs((norm_new - norm_old) / (norm_old + 1e-15)) < tol) break;
    }

    *k_eff = k_val;
    free(y); free(phi_new);
    return iter;
}

/* ================================================================
 * L6: Reflected Slab Reactor
 *
 * Theorem (Reflected Reactor Criticality):
 *   A reactor with a core of thickness 'a' and infinite reflector
 *   of thickness 'b' on each side.
 *
 *   Core region (-a/2, a/2):
 *     D_c * d^2(phi_c)/dx^2 + (nu*Sigma_fc - Sigma_ac)*phi_c = 0
 *     --> phi_c(x) = A * cos(B_c * x)
 *     with B_c^2 = (nu*Sigma_fc - Sigma_ac) / D_c
 *
 *   Reflector region (|x| > a/2):
 *     D_r * d^2(phi_r)/dx^2 - Sigma_ar * phi_r = 0
 *     --> phi_r(x) = C * exp(-|x| * kappa_r)
 *     with kappa_r^2 = Sigma_ar / D_r
 *
 *   Interface condition at x = a/2:
 *     phi_c(a/2) = phi_r(a/2)
 *     D_c * (d(phi_c)/dx)(a/2) = D_r * (d(phi_r)/dx)(a/2)
 *
 *   Criticality condition:
 *     D_c * B_c * tan(B_c * a/2) = D_r * kappa_r
 *
 *   The reflector significantly reduces the critical size.
 * ================================================================ */

double reflected_slab_k_eff(double a, double b,
                             double D_c, double D_r,
                             double sigma_ac, double sigma_ar,
                             double nu_sigma_fc) {
    if (a <= 0.0 || D_c <= 0.0) return 0.0;

    /* Material buckling in core */
    double Bm2 = (nu_sigma_fc - sigma_ac) / D_c;
    double k_inf = nu_sigma_fc / sigma_ac;

    if (Bm2 <= 0.0) {
        /* Subcritical even in infinite medium */
        return k_inf;
    }

    double B_c = sqrt(Bm2);
    double kappa_r = (D_r > 0.0) ? sqrt(sigma_ar / D_r) : 0.0;

    /* For a reflected reactor, the criticality condition involves
     * the transcendental equation. We approximate k_eff as:
     *
     * k_eff = k_inf * P_nl
     * where P_nl = 1 / (1 + L^2 * B_eff^2)
     *
     * The effective buckling is reduced by the reflector:
     * B_eff = B_c * (1 - delta/a) approximately
     *
     * More precisely: the critical condition gives:
     * tan(B_c * a/2) = (D_r * kappa_r) / (D_c * B_c)
     * which determines the critical half-thickness.
     */
    (void)(B_c * a / 2.0); /* tan_arg analytical reference */
    double rhs = (kappa_r > 0.0 && b > 0.0)
        ? (D_r * kappa_r) / (D_c * B_c) * tanh(kappa_r * b)
        : 1e10;
    (void)rhs;  /* Infinite reflector: tan -> infinity, B_c*a/2 -> pi/2 */

    /* Compute effective geometric buckling with reflector savings */
    double savings = 0.0;
    if (kappa_r > 0.0 && b > 0.0) {
        savings = D_c / (D_r * kappa_r);
        if (savings > a / 2.0) savings = a / 2.0;
    }

    double a_eff = a + 2.0 * savings;
    double B_eff = M_PI / a_eff;
    double L2 = D_c / sigma_ac;
    double P_nl = 1.0 / (1.0 + L2 * B_eff * B_eff);

    return k_inf * P_nl;
}

double reflector_savings(double a_bare, double a_reflected) {
    return (a_bare - a_reflected) / 2.0;
}

/* ================================================================
 * L3-L4: Extrapolation Distance and Boundary Conditions
 *
 * Theorem (Extrapolation Distance):
 *   In diffusion theory, the neutron flux does not go to zero
 *   at the physical boundary. Instead, it extrapolates to zero
 *   at a distance d beyond the boundary:
 *
 *   Transport theory (Marshak BC):  d = 0.7104 * lambda_tr
 *     where lambda_tr = 1/Sigma_tr = 3*D
 *
 *   Diffusion theory approximation:  d = 2*D
 *
 *   Vacuum boundary condition (Marshak):
 *     phi(x_b) + 2*D * (d(phi)/dx)(x_b) = 0
 *
 *   These boundary conditions are essential for accurately
 *   predicting the critical size of small reactors where
 *   the extrapolation distance is a significant fraction
 *   of the core dimensions.
 * ================================================================ */

double extrapolation_distance(double D, int use_transport) {
    if (D <= 0.0) return 0.0;
    if (use_transport) {
        /* d = 0.7104 * lambda_tr = 0.7104 * 3 * D = 2.1312 * D */
        return 2.1312 * D;
    } else {
        return 2.0 * D;
    }
}

int check_vacuum_boundary(double phi_boundary, double dphi_dx, double D) {
    if (D <= 0.0) return 0;
    double residual = phi_boundary + 2.0 * D * dphi_dx;
    /* Check if boundary condition satisfied within tolerance */
    double tol = 1e-6 * (fabs(phi_boundary) + 1e-10);
    return (fabs(residual) < tol) ? 1 : 0;
}
