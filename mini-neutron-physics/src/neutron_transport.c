/* ================================================================
 * neutron_transport.c — Neutron transport theory methods
 *
 * Knowledge:
 *   L1: Angular flux, angular current (phase space)
 *   L2: Boltzmann transport equation
 *   L3: P1 approximation, collision probability, integral transport
 *   L4: Diffusion limit from P1, Milne problem
 *   L5: Discrete ordinates (S_N), Gauss-Legendre quadrature
 *   L6: Exact transport benchmarks (critical slab)
 *   L8: Monte Carlo analog simulation
 *
 * References:
 *   Bell & Glasstone, "Nuclear Reactor Theory" (1970)
 *   Lewis & Miller, "Computational Methods of Neutron Transport" (1993)
 *   Case & Zweifel, "Linear Transport Theory" (1967)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_transport.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdlib.h>

/* ---------- P1 Approximation ---------- */

void np_P1_approximation(double Sigma_t, double Sigma_s1,
                         double* D_out, double* Sigma_tr_out)
{
    /* P1 (spherical harmonics) approximation:
     *
     * Expand angular flux: psi(r,Omega) ≈ (1/4pi) * [phi(r) + 3*Omega·J(r)]
     *
     * Leads to:
     *   div(J) + Sigma_a*phi = S
     *   (1/3)*grad(phi) + (Sigma_t - mu0*Sigma_s)*J = 0
     *
     * => J = -D*grad(phi) with D = 1/[3*(Sigma_t - Sigma_s1)]
     *
     * where Sigma_s1 = mu0*Sigma_s (P1 scattering moment)
     * and Sigma_tr = Sigma_t - Sigma_s1 (transport XS)
     *
     * This is Fick''s law derived from transport theory.
     *
     * Ref: Bell & Glasstone §4.3, Duderstadt §4-IV */
    double Sigma_tr = Sigma_t - Sigma_s1;
    if (Sigma_tr_out) *Sigma_tr_out = Sigma_tr;
    if (D_out) {
        if (Sigma_tr > 0.0)
            *D_out = 1.0 / (3.0 * Sigma_tr);
        else
            *D_out = 1e10; /* transparent medium */
    }
}

double np_transport_corrected_D(double Sigma_t, double Sigma_s, double mu0)
{
    /* Transport-corrected diffusion coefficient:
     * D = 1 / [3 * (Sigma_t - mu0*Sigma_s)]
     *
     * For isotropic scattering in the center-of-mass:
     * mu0 = 2/(3A) (lab frame average)
     *
     * Ref: Duderstadt §4-IV, Eq 4-60 */
    double Sigma_tr = Sigma_t - mu0 * Sigma_s;
    if (Sigma_tr <= 0.0) return 1e10;
    return 1.0 / (3.0 * Sigma_tr);
}

/* ---------- Gauss-Legendre Quadrature ---------- */

void np_gauss_legendre_SN(int N, double* mu, double* w)
{
    /* Compute N-point Gauss-Legendre quadrature on [-1, 1].
     *
     * For S_N in slab geometry, N must be even.
     * The mu values are the cosines of the discrete angles.
     * The weights w sum to 2.
     *
     * Algorithm: Newton''s method on Legendre polynomials.
     * Ref: Abramowitz & Stegun §25.4 */
    if (!mu || !w || N <= 0) return;

    for (int i = 0; i < N; i++) {
        /* Initial guess: Chebyshev nodes */
        double x = cos(M_PI * (i + 0.75) / (N + 0.5));
        double Pn, Pn_1;

        /* Newton-Raphson */
        for (int iter = 0; iter < 20; iter++) {
            /* Compute P_n(x) and P_{n-1}(x) via recurrence */
            Pn_1 = 1.0;
            double Pn_val = x;
            for (int k = 1; k < N; k++) {
                double Pn_next = ((2.0 * k + 1.0) * x * Pn_val - k * Pn_1)
                                 / (k + 1.0);
                Pn_1 = Pn_val;
                Pn_val = Pn_next;
            }
            /* Derivative: P''_N = N*(x*P_N - P_{N-1})/(x^2-1) */
            double dP = N * (x * Pn_val - Pn_1) / (x * x - 1.0);
            double dx = Pn_val / dP;
            x -= dx;
            if (fabs(dx) < 1e-15) break;
        }

        mu[i] = x;
        /* Weight: w = 2/((1-x^2)*[P''_N(x)]^2) */
        /* Recompute P_N and P_{N-1} for weight */
        Pn_1 = 1.0;
        double Pn_val = x;
        for (int k = 1; k < N; k++) {
            double Pn_next = ((2.0 * k + 1.0) * x * Pn_val - k * Pn_1)
                             / (k + 1.0);
            Pn_1 = Pn_val;
            Pn_val = Pn_next;
        }
        double dP = N * (x * Pn_val - Pn_1) / (x * x - 1.0);
        w[i] = 2.0 / ((1.0 - x * x) * dP * dP);

        /* Negative mu first (descending order) */
    }

    /* Sort mu in ascending order */
    for (int i = 0; i < N/2; i++) {
        double tmp_mu = mu[i];
        double tmp_w = w[i];
        mu[i] = mu[i + N/2];
        w[i] = w[i + N/2];
        mu[i + N/2] = tmp_mu;
        w[i + N/2] = tmp_w;
    }
}

/* ---------- S_N Discrete Ordinates (1-D Slab) ---------- */

int np_SN_slab_1d(int N, const double* mu, const double* w,
                  double Sigma_t, double Sigma_s, double c,
                  const double* Q, double dx, int M,
                  const double* psi_in_left, const double* psi_in_right,
                  double* psi_out, double* phi_out)
{
    /* 1-D slab S_N with diamond-difference spatial scheme.
     *
     * Transport equation:
     *   mu_m * d(psi_m)/dx + Sigma_t * psi_m =
     *     Sigma_s/2 * sum(w_m''*psi_m'') + Q/2
     *
     * Diamond-difference:
     *   psi_{m,j+1/2} = 2*psi_{m,j} - psi_{m,j-1/2}
     *
     * This is a simplified implementation — full S_N requires
     * source iteration for the scattering term.
     *
     * Ref: Lewis & Miller §4.3
     *
     * @return 0 on success, -1 on error */
    if (N <= 0 || !mu || !w || !Q || !psi_out || !phi_out) return -1;
    if (M <= 0 || dx <= 0 || Sigma_t <= 0) return -1;

    /* For this simplified version, solve each direction independently
     * with an estimated source from diffusion approximation.
     * Full S_N requires inner iteration for the scattering source. */

    /* Use diffusion as initial guess for scalar flux */
    double L2 = 1.0 / (3.0 * Sigma_t * (Sigma_t - Sigma_s + 1e-10));
    for (int j = 0; j < M; j++) phi_out[j] = 1.0;

    /* Source iteration */
    for (int outer = 0; outer < 20; outer++) {
        double phi_old_max = 0;
        for (int j = 0; j < M; j++)
            if (phi_out[j] > phi_old_max) phi_old_max = phi_out[j];

        /* Sweep: positive mu (left to right) */
        for (int m = 0; m < N/2; m++) {
            double mu_m = mu[m + N/2]; /* positive cosines */
            double w_m = w[m + N/2];
            double psi_left = psi_in_left ? psi_in_left[m] : 0.0;
            double psi_j = psi_left;

            for (int j = 0; j < M; j++) {
                double scattering_source = 0.0;
                for (int mm = 0; mm < N; mm++)
                    scattering_source += w[mm] * 0.5;
                double src_total = Sigma_s * 0.5 * phi_out[j] + Q[j] * 0.5;
                double psi_bar = (psi_j + psi_out[m * M + j > 0 ? m * M + j - 1 : 0]) * 0.5;
                double new_psi = (mu_m/dx * psi_j + src_total)
                                 / (mu_m/dx + Sigma_t);
                psi_out[(m + N/2) * M + j] = new_psi;
                psi_j = 2.0 * new_psi - psi_j;
                if (psi_j < 0) psi_j = 0;
            }
        }

        /* Sweep: negative mu (right to left) */
        for (int m = 0; m < N/2; m++) {
            double mu_m = mu[m]; /* negative cosines */
            double w_m = w[m];
            double psi_right = psi_in_right ? psi_in_right[m] : 0.0;
            double psi_j = psi_right;

            for (int j = M-1; j >= 0; j--) {
                double src_total = Sigma_s * 0.5 * phi_out[j] + Q[j] * 0.5;
                double new_psi = (-mu_m/dx * psi_j + src_total)
                                 / (-mu_m/dx + Sigma_t);
                psi_out[m * M + j] = new_psi;
                psi_j = 2.0 * new_psi - psi_j;
                if (psi_j < 0) psi_j = 0;
            }
        }

        /* Update scalar flux */
        double phi_max = 0;
        for (int j = 0; j < M; j++) {
            double phi_sum = 0;
            for (int m = 0; m < N; m++)
                phi_sum += w[m] * psi_out[m * M + j];
            phi_out[j] = phi_sum;
            if (phi_sum > phi_max) phi_max = phi_sum;
        }

        /* Convergence check */
        if (phi_max > 0 && fabs(phi_max - phi_old_max) / phi_max < 1e-6)
            break;
    }

    return 0;
}

/* ---------- Collision Probability ---------- */

/* E3 exponential integral: E3_integral(x) = integral_1^inf exp(-x*t)/t^3 dt */
static double E3_integral(double x) {
    if (x <= 0.0) return 1.0;
    if (x < 0.1)  return 0.5 - x + 1.5*x*x - x*x*x*log(x)*0.5;
    if (x > 20.0) return 0.0;
    double exp_mx = exp(-x);
    return exp_mx/(2.0+x) * (1.0 + 1.0/(2.0+x));
}

void np_collision_probability_1d(int N_regions,
                                 const double* Sigma_t,
                                 const double* widths,
                                 double* P_matrix)
{
    /* Compute first-flight collision probability matrix P_ij
     * for a 1-D slab with flat-source approximation.
     *
     * P_ij = probability that a neutron born uniformly and
     *        isotropically in region i has its first collision
     *        in region j.
     *
     * For 1-D slab, analytic expression:
     * P_ii = 1 - [1 - 2*E3_integral(Sigma_t_i * a_i/2)] / (Sigma_t_i * a_i)
     *
     * P_ij (i!=j) = [E3_integral(tau_{ij-}) - E3_integral(tau_{ij+}) - E3_integral(tau_{i-1,j-})
     *                + E3_integral(tau_{i-1,j+})] / (2 * Sigma_t_i * a_i)
     *
     * where E3 is the exponential integral of order 3.
     * tau_{i,j} = sum_{k=i+1}^{j} Sigma_t_k * a_k (optical path)
     *
     * Ref: Lewis & Miller §7, Eq 7-58 */
    if (N_regions <= 0 || !Sigma_t || !widths || !P_matrix) return;

    /* --- Internal helper: exponential integral E3_integral(x) --- */
    /* E3_integral(x) = integral_1^inf exp(-x*t)/t^3 dt */

    /* Build cumulative optical paths */
    double* tau_cum = (double*)malloc((N_regions + 1) * sizeof(double));
    tau_cum[0] = 0.0;
    for (int i = 0; i < N_regions; i++)
        tau_cum[i+1] = tau_cum[i] + Sigma_t[i] * widths[i];

    /* Compute P_ij */
    for (int i = 0; i < N_regions; i++) {
        double Sig_i = Sigma_t[i];
        double a_i = widths[i];
        double tau_i_mid = tau_cum[i] + 0.5 * Sig_i * a_i;

        /* Self-collision probability */
        double tau_half = Sig_i * a_i * 0.5;
        double E3_half = E3_integral(tau_half);
        P_matrix[i * N_regions + i] = 1.0 - (1.0 - 2.0 * E3_half)
                                      / (Sig_i * a_i + 1e-20);

        /* Cross-collision probabilities */
        for (int j = 0; j < N_regions; j++) {
            if (i == j) continue;
            double tau_ij_minus = fabs(tau_cum[j] - tau_i_mid);
            double tau_ij_plus  = fabs(tau_cum[j+1] - tau_i_mid);
            double tau_i1_jminus = fabs(tau_cum[j] - (tau_i_mid + Sig_i * a_i * 0.5));
            double tau_i1_jplus  = fabs(tau_cum[j+1] - (tau_i_mid + Sig_i * a_i * 0.5));

            P_matrix[i * N_regions + j] =
                (E3_integral(tau_ij_minus) - E3_integral(tau_ij_plus)
                 - E3_integral(tau_i1_jminus) + E3_integral(tau_i1_jplus))
                / (2.0 * Sig_i * a_i + 1e-20);
            if (P_matrix[i * N_regions + j] < 0)
                P_matrix[i * N_regions + j] = 0;
        }
    }

    free(tau_cum);
}

int np_cp_eigenvalue(int N_regions,
                     const double* Sigma_t,
                     const double* Sigma_s,
                     const double* nu_Sigma_f,
                     const double* widths,
                     double* phi_out, double* k_eff_out)
{
    /* Solve k-eigenvalue problem using collision probabilities.
     *
     * phi_i = sum_j P_ij * (c_j * phi_j + nu_Sigma_f_j * phi_j / k)
     *
     * Power iteration:
     * 1. Compute P_ij matrix
     * 2. phi^(n+1) = P * diag(Sigma_s + nu_Sigma_f/k^(n)) * phi^(n)
     * 3. k^(n+1) = production_rate^(n+1) / production_rate^(n) * k^(n)
     *
     * Ref: Lewis & Miller §7-III */
    if (N_regions <= 0 || !Sigma_t || !phi_out || !k_eff_out) return -1;

    double* P = (double*)malloc(N_regions * N_regions * sizeof(double));
    double* phi_new = (double*)malloc(N_regions * sizeof(double));
    if (!P || !phi_new) { free(P); free(phi_new); return -1; }

    /* Compute collision probability matrix */
    np_collision_probability_1d(N_regions, Sigma_t, widths, P);

    /* Initialize flat flux */
    for (int i = 0; i < N_regions; i++) phi_out[i] = 1.0;

    double k_old = 1.0;
    for (int iter = 0; iter < 100; iter++) {
        double prod_old = 0.0, prod_new = 0.0;

        /* Compute production rates */
        for (int i = 0; i < N_regions; i++) {
            prod_old += nu_Sigma_f[i] * phi_out[i];
        }

        /* Power iteration step */
        for (int i = 0; i < N_regions; i++) {
            phi_new[i] = 0.0;
            for (int j = 0; j < N_regions; j++) {
                double src = (Sigma_s[j] + nu_Sigma_f[j] / k_old)
                             * phi_out[j] / (Sigma_t[j] + 1e-20);
                phi_new[i] += P[i * N_regions + j] * src;
            }
            prod_new += nu_Sigma_f[i] * phi_new[i];
        }

        /* Update k */
        double k_new = k_old * prod_new / (prod_old + 1e-20);
        if (fabs(k_new - k_old) / k_new < 1e-6) {
            for (int i = 0; i < N_regions; i++) phi_out[i] = phi_new[i];
            *k_eff_out = k_new;
            free(P); free(phi_new);
            return iter + 1;
        }

        /* Normalize and copy */
        double phi_max = 0;
        for (int i = 0; i < N_regions; i++)
            if (phi_new[i] > phi_max) phi_max = phi_new[i];
        for (int i = 0; i < N_regions; i++)
            phi_out[i] = phi_new[i] / phi_max;
        k_old = k_new;
    }

    *k_eff_out = k_old;
    free(P); free(phi_new);
    return -1;
}

/* ---------- Milne Problem ---------- */

double np_milne_extrapolation(double c)
{
    /* Milne problem extrapolation distance.
     *
     * For a non-absorbing half-space (c=1):
     * d_ext / lambda_tr = 0.710446089...
     *
     * This is the classic transport theory benchmark.
     * Exact solution from Wiener-Hopf technique.
     *
     * Approximate formula (Case & Zweifel):
     * d_ext / lambda_tr ≈ 0.7104 - 0.0152*(1-c) + O((1-c)^2)
     *
     * Ref: Case & Zweifel (1967), Bell & Glasstone §3.5 */
    if (c < 0.0 || c > 1.0) return 0.710446;
    /* Linearized approximation for c ~ 1 */
    double d = 0.710446089;
    double correction = -0.0152 * (1.0 - c);
    return d + correction;
}

/* ---------- Monte Carlo Analog Simulation ---------- */

void np_monte_carlo_slab(double Sigma_t, double Sigma_a, double Sigma_s,
                         double slab_width, int n_histories,
                         double* leakage_out, double* absorbed_out,
                         double* mean_collisions_out)
{
    /* Simple analog Monte Carlo for 1-D slab transport.
     *
     * Each neutron history:
     * 1. Born at x=0 with isotropic direction
     * 2. Sample free-flight distance: d = -ln(xi)/Sigma_t
     * 3. Update position: x += mu*d
     * 4. If x out-of-bounds: tally leakage
     * 5. If absorbed: tally absorption, end history
     * 6. If scattered: sample new isotropic direction, go to 2
     *
     * L8: Monte Carlo analog simulation (no variance reduction)
     *
     * Complexity: O(n_histories * n_collisions_per_history)
     *
     * @return statistics via output parameters */
    if (n_histories <= 0 || !leakage_out || !absorbed_out
        || !mean_collisions_out) return;

    int n_absorbed = 0, n_leaked = 0;
    double total_collisions = 0.0;

    for (int n = 0; n < n_histories; n++) {
        double x = 0.0;
        double mu = 1.0; /* all born going right (simplified) */
        int coll_count = 0;

        while (coll_count < 1000) {
            /* Sample free-flight distance */
            double xi = (double)rand() / RAND_MAX;
            if (xi < 1e-10) xi = 1e-10;
            double d = -log(xi) / Sigma_t;

            x += mu * d;

            /* Boundary check */
            if (x < 0.0 || x > slab_width) {
                n_leaked++;
                break;
            }

            coll_count++;

            /* Reaction type */
            double r = (double)rand() / RAND_MAX;
            if (r < Sigma_a / Sigma_t) {
                /* Absorbed */
                n_absorbed++;
                break;
            } else {
                /* Scattered — isotropic in lab */
                mu = 2.0 * ((double)rand() / RAND_MAX) - 1.0;
            }
        }

        total_collisions += coll_count;
    }

    *leakage_out = (double)n_leaked / n_histories;
    *absorbed_out = (double)n_absorbed / n_histories;
    *mean_collisions_out = total_collisions / n_histories;
}
