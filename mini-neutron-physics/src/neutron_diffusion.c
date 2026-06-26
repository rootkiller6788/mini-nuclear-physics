/* ================================================================
 * neutron_diffusion.c — Neutron diffusion equation solvers
 *
 * Knowledge:
 *   L1: Fick''s law, diffusion coefficient
 *   L2: Diffusion approximation validity
 *   L3: Helmholtz eigenvalue problem
 *   L4: One-group and two-group diffusion equations
 *   L5: Finite difference discretization, Thomas algorithm, power iteration
 *   L6: Critical slab solution, flux shapes
 *
 * References:
 *   Duderstadt & Hamilton §4 (1976)
 *   Lamarsh §5 (2018)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_diffusion.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ---------- Fick''s Law ---------- */

double np_ficks_law(double D, double phi_left, double phi_right, double dx)
{
    /* Fick''s law of neutron diffusion:
     * J = -D * grad(phi)
     *
     * 1-D finite difference: J = -D * (phi_right - phi_left) / dx
     * Positive J means net flow to the right.
     *
     * Ref: Lamarsh §5.2, Eq 5.6 */
    if (dx <= 0.0) return 0.0;
    return -D * (phi_right - phi_left) / dx;
}

/* ---------- One-Group Diffusion ---------- */

void np_diffusion_slab_1g(double D, double Sigma_a, double source,
                          double thick, double ext_dist,
                          int n_pts, const double* x_out, double* phi_out)
{
    /* Analytical solution for one-group diffusion in a bare slab:
     *
     * -D*d^2phi/dx^2 + Sigma_a*phi = S
     *
     * Vacuum BC at extrapolated boundaries:
     *   phi(-a_tilde/2) = 0, phi(a_tilde/2) = 0
     *   where a_tilde = a + 2*d_ext
     *
     * Particular + homogeneous solution:
     *   phi(x) = S/Sigma_a + C*cos(Bg*x)
     *   Bg = pi / a_tilde
     *
     * Apply BC: phi(a_tilde/2)=0 => C = -(S/Sigma_a)/cos(Bg*a_tilde/2)
     *
     * Ref: Lamarsh §5.5 */
    if (n_pts <= 0 || !x_out || !phi_out) return;

    double a_tilde = thick + 2.0 * ext_dist;
    if (a_tilde <= 0.0) return;

    double Bg = M_PI / a_tilde;
    double L2 = (Sigma_a > 0.0) ? D / Sigma_a : 1e20;
    double phi_max = source / Sigma_a;

    for (int i = 0; i < n_pts; i++) {
        double x = x_out[i];
        /* Shift origin to center */
        double x_rel = x - thick / 2.0;
        if (fabs(x_rel) > a_tilde / 2.0) {
            phi_out[i] = 0.0; /* outside extrapolated boundary */
        } else {
            phi_out[i] = phi_max * (1.0 - cos(Bg * x_rel) / cos(Bg * a_tilde / 2.0));
        }
    }
}

double np_k_eff_1g(double k_inf, double L2, double Bg2)
{
    /* One-group criticality eigenvalue:
     * k_eff = k_inf / (1 + L^2 * Bg^2)
     *
     * For critical reactor: k_eff = 1 => Bm^2 = Bg^2
     *
     * Ref: Lamarsh §6.5, Eq 6.42 */
    if (L2 < 0.0 || Bg2 < 0.0) return 0.0;
    return k_inf / (1.0 + L2 * Bg2);
}

double np_material_buckling_1g(double k_inf, double L2)
{
    /* Material buckling from one-group parameters:
     * Bm^2 = (k_inf - 1) / L^2
     *
     * Critical when geometric buckling = material buckling.
     * Ref: Lamarsh §6.5, Eq 6.40 */
    if (L2 <= 0.0) return (k_inf > 1.0) ? 1e10 : 0.0;
    return (k_inf - 1.0) / L2;
}

double np_migration_area(double diffusion_area, double fermi_age)
{
    /* Migration area M^2 = L^2 + tau
     * Measures mean squared distance from birth to absorption.
     * Ref: Lamarsh §6.6 */
    return diffusion_area + fermi_age;
}

/* ---------- Two-Group Diffusion ---------- */

double np_k_eff_2g(double k_inf, double L2, double tau, double Bg2)
{
    /* Two-group critical equation:
     * k_eff = k_inf / ((1 + L^2*Bg^2) * (1 + tau*Bg^2))
     *
     * Equivalent to: k_eff = k_inf * P_fnl * P_tnl
     * Ref: Lamarsh §6.6, Eq 6.54 */
    if (L2 < 0.0 || tau < 0.0 || Bg2 < 0.0) return 0.0;
    return k_inf / ((1.0 + L2 * Bg2) * (1.0 + tau * Bg2));
}

void np_two_group_solve(const np_two_group_t* params, double Bg2,
                        double* k_eff_out, double* ratio_out)
{
    /* Two-group diffusion solution for a bare homogeneous reactor.
     *
     * Flux ratio (fast/thermal):
     *   phi1/phi2 = Sigma_a2 / (Sigma_s12 * (1 + tau*Bg^2))
     *
     * k_eff:
     *   k_eff = (nu_Sigma_f1 + nu_Sigma_f2*Sigma_s12/Sigma_a2*(1+tau*Bg^2))
     *           / (Sigma_r1 + D1*Bg^2)
     *
     * Ref: Lamarsh §6.6, Eqs 6.55-6.56 */
    if (!params) return;

    double denom_fast = params->Sigma_r1 + params->D1 * Bg2;
    double tau_effective = (params->Sigma_r1 > 0) ? params->D1 / params->Sigma_r1 : 0;
    double L2 = (params->Sigma_a2 > 0) ? params->D2 / params->Sigma_a2 : 0;

    if (k_eff_out) {
        double fast_to_thermal = (params->Sigma_a2 + params->D2 * Bg2 > 0)
            ? params->Sigma_s12 / (params->Sigma_a2 + params->D2 * Bg2) : 0;
        double production = params->nu_Sigma_f1 + params->nu_Sigma_f2 * fast_to_thermal;
        *k_eff_out = (denom_fast > 0) ? production / denom_fast : 0;
    }
    if (ratio_out) {
        *ratio_out = (params->Sigma_a2 + params->D2 * Bg2 > 0)
            ? params->Sigma_s12 / (params->Sigma_a2 + params->D2 * Bg2) : 0;
    }
}

double np_fast_nonleakage(double tau, double Bg2)
{
    /* Fast non-leakage probability:
     * P_fnl = 1 / (1 + tau*Bg^2)
     *
     * Ref: Lamarsh §6.6, Eq 6.53 */
    if (tau < 0.0 || Bg2 < 0.0) return 1.0;
    return 1.0 / (1.0 + tau * Bg2);
}

double np_thermal_nonleakage(double L2, double Bg2)
{
    /* Thermal non-leakage probability:
     * P_tnl = 1 / (1 + L^2*Bg^2)
     *
     * Ref: Lamarsh §6.6, Eq 6.52 */
    if (L2 < 0.0 || Bg2 < 0.0) return 1.0;
    return 1.0 / (1.0 + L2 * Bg2);
}

/* ---------- Finite Difference Solver (1-D) ---------- */

/**
 * Thomas algorithm for tridiagonal systems:
 * a_i*x_{i-1} + b_i*x_i + c_i*x_{i+1} = d_i
 *
 * Forward elimination: c''_i = c_i/(b_i - a_i*c''_{i-1})
 *                      d''_i = (d_i - a_i*d''_{i-1})/(b_i - a_i*c''_{i-1})
 * Back substitution:   x_i = d''_i - c''_i*x_{i+1}
 */
int np_tridiag_solve(const double* a, const double* b, const double* c,
                     const double* d, double* x, int N)
{
    if (N <= 0 || !a || !b || !c || !d || !x) return -1;

    double* cp = (double*)malloc(N * sizeof(double));
    double* dp = (double*)malloc(N * sizeof(double));
    if (!cp || !dp) { free(cp); free(dp); return -1; }

    /* Forward sweep */
    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];
    for (int i = 1; i < N; i++) {
        double denom = b[i] - a[i] * cp[i-1];
        if (fabs(denom) < 1e-30) { free(cp); free(dp); return -1; }
        cp[i] = (i < N-1) ? c[i] / denom : 0.0;
        dp[i] = (d[i] - a[i] * dp[i-1]) / denom;
    }

    /* Back substitution */
    x[N-1] = dp[N-1];
    for (int i = N-2; i >= 0; i--) {
        x[i] = dp[i] - cp[i] * x[i+1];
    }

    free(cp); free(dp);
    return 0;
}

int np_diffusion_fd_1d(double D, double Sigma_a, const double* S,
                       double dx, int N, double phi_0, double phi_L,
                       double* phi_out)
{
    /* 1-D finite difference discretization of:
     * -d/dx(D * dphi/dx) + Sigma_a * phi = S
     *
     * Central difference (uniform mesh, D constant):
     * -D*(phi_{i-1} - 2*phi_i + phi_{i+1})/dx^2 + Sigma_a*phi_i = S_i
     *
     * Rearranged as tridiagonal system:
     * a_i*phi_{i-1} + b_i*phi_i + c_i*phi_{i+1} = S_i
     *
     * a_i = c_i = -D/dx^2
     * b_i = 2*D/dx^2 + Sigma_a
     *
     * BC: phi[0] = phi_0, phi[N-1] = phi_L (Dirichlet)
     * For vacuum: phi_0 = phi_L = 0 at extrapolated boundary.
     *
     * Ref: Duderstadt §5-III */
    if (N < 2 || dx <= 0.0 || !S || !phi_out) return -1;

    double coeff = D / (dx * dx);
    double* a = (double*)malloc(N * sizeof(double));
    double* b = (double*)malloc(N * sizeof(double));
    double* c = (double*)malloc(N * sizeof(double));
    double* d = (double*)malloc(N * sizeof(double));
    if (!a || !b || !c || !d) {
        free(a); free(b); free(c); free(d);
        return -1;
    }

    for (int i = 0; i < N; i++) {
        a[i] = -coeff;
        b[i] = 2.0 * coeff + Sigma_a;
        c[i] = -coeff;
        d[i] = S[i];
    }

    /* Apply BC */
    b[0] = 1.0; c[0] = 0.0; d[0] = phi_0;
    a[N-1] = 0.0; b[N-1] = 1.0; d[N-1] = phi_L;

    int status = np_tridiag_solve(a, b, c, d, phi_out, N);

    free(a); free(b); free(c); free(d);
    return status;
}

/* ---------- Power Iteration ---------- */

int np_power_iteration(const double* M_loss, const double* F_prod,
                       int N, double* flux, double* k_eff_out,
                       int max_iter, double tol)
{
    /* Power iteration for k-eigenvalue problem: M*phi = (1/k)*F*phi
     *
     * Algorithm:
     * 1. Source: S^(n) = F * phi^(n)
     * 2. Solve:  M * phi_tmp = S^(n)
     * 3. Update k: k^(n+1) = k^(n) * sum(F*phi_tmp) / sum(F*phi^(n))
     * 4. Normalize: phi^(n+1) = phi_tmp / max(phi_tmp)
     * 5. Check convergence: |k^(n+1)-k^(n)| < tol
     *
     * Note: For this simplified version, we assume M is identity
     * plus leakage, and F is fission production, both diagonal.
     * This corresponds to a one-group point model.
     *
     * Ref: Duderstadt §5-IV, Algorithm 5-1 */
    if (N <= 0 || !M_loss || !F_prod || !flux || !k_eff_out) return -1;

    double* S = (double*)malloc(N * sizeof(double));
    double* phi_new = (double*)malloc(N * sizeof(double));
    if (!S || !phi_new) { free(S); free(phi_new); return -1; }

    double k_old = 1.0;
    if (*k_eff_out > 0) k_old = *k_eff_out;

    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        /* Compute fission source */
        double F_sum = 0.0;
        for (int i = 0; i < N; i++) {
            S[i] = F_prod[i] * flux[i];
            F_sum += S[i];
        }
        if (F_sum <= 0.0) { free(S); free(phi_new); return -1; }

        /* Solve one-group: phi_new = S / (Sigma_a + D*Bg^2) */
        /* M_loss contains (Sigma_a + D*Bg^2) values */
        double F_sum_new = 0.0;
        for (int i = 0; i < N; i++) {
            phi_new[i] = S[i] / (M_loss[i] > 0 ? M_loss[i] : 1e-10);
            F_sum_new += F_prod[i] * phi_new[i];
        }

        double k_new = k_old * F_sum_new / F_sum;

        /* Normalize flux */
        double max_phi = 0.0;
        for (int i = 0; i < N; i++) {
            if (phi_new[i] > max_phi) max_phi = phi_new[i];
        }
        if (max_phi <= 0) { free(S); free(phi_new); return -1; }
        for (int i = 0; i < N; i++) {
            flux[i] = phi_new[i] / max_phi;
        }

        /* Check convergence */
        if (fabs(k_new - k_old) / k_new < tol) {
            *k_eff_out = k_new;
            free(S); free(phi_new);
            return iter + 1;
        }
        k_old = k_new;
    }

    *k_eff_out = k_old;
    free(S); free(phi_new);
    return (iter < max_iter) ? iter : -1;
}
