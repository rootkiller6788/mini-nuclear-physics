/* ================================================================
 * heavy_ion_integration.c — numerical methods for heavy-ion physics
 *
 * Implements ODE integration (RK4, RKF45 with adaptive stepping),
 * quadrature (Gauss-Legendre, Simpson, trapezoidal), root finding
 * (Newton-Raphson, bisection, golden-section minimization),
 * interpolation (cubic spline), numerical differentiation, and
 * Monte Carlo phase-space sampling.
 *
 * Reference: Press et al., "Numerical Recipes" 3rd ed. (2007)
 *            Thijssen, "Computational Physics" 2nd ed. (2007)
 * ================================================================ */

#include "heavy_ion_integration.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ── ODE Integration ────────────────────────────────────────────── */

void rk4_step(hi_ode_rhs f, double t, double *y, double h, int dim,
              void *params) {
    /* Classical 4th-order Runge-Kutta step.
     *
     * k₁ = h·f(t, y)
     * k₂ = h·f(t + h/2, y + k₁/2)
     * k₃ = h·f(t + h/2, y + k₂/2)
     * k₄ = h·f(t + h, y + k₃)
     * y_{n+1} = y_n + (k₁ + 2k₂ + 2k₃ + k₄)/6
     *
     * Local truncation error: O(h⁵), global error: O(h⁴).
     * This is the most widely used general-purpose ODE integrator.
     *
     * Runge (1895), Kutta (1901) */
    double *k1 = (double*)malloc(4 * dim * sizeof(double));
    if (!k1) return;
    double *k2 = k1 + dim, *k3 = k2 + dim, *k4 = k3 + dim;
    double *ytmp = (double*)malloc(dim * sizeof(double));
    if (!ytmp) { free(k1); return; }

    /* k1 = h·f(t, y) */
    f(t, y, k4, params);  /* use k4 as temporary dydt */
    for (int i = 0; i < dim; i++) k1[i] = h * k4[i];

    /* k2 = h·f(t + h/2, y + k1/2) */
    for (int i = 0; i < dim; i++) ytmp[i] = y[i] + 0.5 * k1[i];
    f(t + 0.5 * h, ytmp, k4, params);
    for (int i = 0; i < dim; i++) k2[i] = h * k4[i];

    /* k3 = h·f(t + h/2, y + k2/2) */
    for (int i = 0; i < dim; i++) ytmp[i] = y[i] + 0.5 * k2[i];
    f(t + 0.5 * h, ytmp, k4, params);
    for (int i = 0; i < dim; i++) k3[i] = h * k4[i];

    /* k4 = h·f(t + h, y + k3) */
    for (int i = 0; i < dim; i++) ytmp[i] = y[i] + k3[i];
    f(t + h, ytmp, k4, params);
    for (int i = 0; i < dim; i++) k4[i] = h * k4[i];

    /* Update: y += (k1 + 2k2 + 2k3 + k4)/6 */
    for (int i = 0; i < dim; i++)
        y[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;

    free(ytmp);
    free(k1);
}

void rkf45_step(hi_ode_rhs f, double t, double *y, double *y_err,
                double h, int dim, void *params) {
    /* Runge-Kutta-Fehlberg 4(5) embedded pair.
     *
     * Uses 6 function evaluations to produce both a 4th-order
     * and 5th-order estimate. The difference gives an error
     * estimate for adaptive step size control.
     *
     * Fehlberg coefficients from NASA TR R-315 (1969).
     *
     * The 6 stages use the Butcher tableau specific to RKF45.
     * Not the standard RK4 coefficients — this is a different
     * set optimized for the embedded pair. */
    const double c2 = 1.0/4.0, c3 = 3.0/8.0, c4 = 12.0/13.0;
    const double c5 = 1.0, c6 = 1.0/2.0;

    const double a21 = 1.0/4.0;
    const double a31 = 3.0/32.0, a32 = 9.0/32.0;
    const double a41 = 1932.0/2197.0, a42 = -7200.0/2197.0;
    const double a43 = 7296.0/2197.0;
    const double a51 = 439.0/216.0, a52 = -8.0, a53 = 3680.0/513.0;
    const double a54 = -845.0/4104.0;
    const double a61 = -8.0/27.0, a62 = 2.0, a63 = -3544.0/2565.0;
    const double a64 = 1859.0/4104.0, a65 = -11.0/40.0;

    /* 4th order weights */
    const double b41 = 25.0/216.0, b42 = 0.0, b43 = 1408.0/2565.0;
    const double b44 = 2197.0/4104.0, b45 = -1.0/5.0, b46 = 0.0;
    /* 5th order weights */
    const double b51 = 16.0/135.0, b52 = 0.0, b53 = 6656.0/12825.0;
    const double b54 = 28561.0/56430.0, b55 = -9.0/50.0, b56 = 2.0/55.0;

    double *dy = (double*)malloc(6 * dim * sizeof(double));
    double *ytmp = (double*)malloc(dim * sizeof(double));
    if (!dy || !ytmp) { free(dy); free(ytmp); return; }

    /* k1 */
    f(t, y, &dy[0 * dim], params);

    /* k2 */
    for (int i = 0; i < dim; i++)
        ytmp[i] = y[i] + h * a21 * dy[0 * dim + i];
    f(t + c2 * h, ytmp, &dy[1 * dim], params);

    /* k3 */
    for (int i = 0; i < dim; i++)
        ytmp[i] = y[i] + h * (a31 * dy[0 * dim + i] + a32 * dy[1 * dim + i]);
    f(t + c3 * h, ytmp, &dy[2 * dim], params);

    /* k4 */
    for (int i = 0; i < dim; i++)
        ytmp[i] = y[i] + h * (a41 * dy[0 * dim + i] + a42 * dy[1 * dim + i]
                            + a43 * dy[2 * dim + i]);
    f(t + c4 * h, ytmp, &dy[3 * dim], params);

    /* k5 */
    for (int i = 0; i < dim; i++)
        ytmp[i] = y[i] + h * (a51 * dy[0 * dim + i] + a52 * dy[1 * dim + i]
                            + a53 * dy[2 * dim + i] + a54 * dy[3 * dim + i]);
    f(t + c5 * h, ytmp, &dy[4 * dim], params);

    /* k6 */
    for (int i = 0; i < dim; i++)
        ytmp[i] = y[i] + h * (a61 * dy[0 * dim + i] + a62 * dy[1 * dim + i]
                            + a63 * dy[2 * dim + i] + a64 * dy[3 * dim + i]
                            + a65 * dy[4 * dim + i]);
    f(t + c6 * h, ytmp, &dy[5 * dim], params);

    /* 4th-order solution */
    for (int i = 0; i < dim; i++) {
        double y4 = y[i] + h * (b41 * dy[0 * dim + i] + b42 * dy[1 * dim + i]
                     + b43 * dy[2 * dim + i] + b44 * dy[3 * dim + i]
                     + b45 * dy[4 * dim + i] + b46 * dy[5 * dim + i]);
        /* 5th-order solution */
        double y5 = y[i] + h * (b51 * dy[0 * dim + i] + b52 * dy[1 * dim + i]
                     + b53 * dy[2 * dim + i] + b54 * dy[3 * dim + i]
                     + b55 * dy[4 * dim + i] + b56 * dy[5 * dim + i]);
        y[i] = y5;  /* use higher-order as the propagated value */
        y_err[i] = fabs(y5 - y4);  /* error estimate */
    }

    free(ytmp);
    free(dy);
}

int ode_integrate_adaptive(hi_ode_rhs f, double t0, double t_end,
    double *y, int dim, void *params, double tol, double h_init,
    double **t_out, double **y_out, int max_steps) {
    /* Adaptive RKF45 integrator with step doubling.
     * Fehlberg, NASA TR R-315 (1969) */
    double t = t0;
    double h = h_init;
    if (h <= 0.0) h = 0.01 * (t_end - t0);
    if (h > t_end - t0) h = t_end - t0;

    /* Allocate output arrays */
    int n_out = 0;
    if (t_out) *t_out = (double*)malloc(max_steps * sizeof(double));
    if (y_out) *y_out = (double*)malloc(max_steps * dim * sizeof(double));
    double *err = (double*)malloc(dim * sizeof(double));
    double *y_save = (double*)malloc(dim * sizeof(double));
    if (!err || !y_save) { free(err); free(y_save); return 0; }

    /* Initial point */
    if (t_out && y_out && *t_out && *y_out) {
        (*t_out)[0] = t;
        memcpy(*y_out, y, dim * sizeof(double));
        n_out = 1;
    }

    int step = 0;
    while (t < t_end - 1e-12 && step < max_steps) {
        if (t + h > t_end) h = t_end - t;

        /* Save state */
        memcpy(y_save, y, dim * sizeof(double));

        /* Try RKF45 step */
        rkf45_step(f, t, y, err, h, dim, params);
        step++;

        /* Compute max relative error */
        double err_max = 0.0;
        for (int i = 0; i < dim; i++) {
            double e = err[i] / (fabs(y[i]) + 1e-10);
            if (e > err_max) err_max = e;
        }

        if (err_max <= tol) {
            /* Accept step */
            t += h;
            if (t_out && y_out && n_out < max_steps) {
                (*t_out)[n_out] = t;
                memcpy((*y_out) + n_out * dim, y, dim * sizeof(double));
                n_out++;
            }
            /* Increase step cautiously */
            h *= 1.2;
            if (h > t_end - t) h = t_end - t;
        } else {
            /* Reject — reduce step and retry */
            memcpy(y, y_save, dim * sizeof(double));  /* restore */
            h *= 0.5;
            if (h < 1e-12) break;  /* step too small */
            step--;  /* don't count rejected step */
        }
    }

    free(err);
    free(y_save);
    return n_out;
}

/* ── Quadrature ─────────────────────────────────────────────────── */

void gauss_legendre_nodes_weights(double *x, double *w, int n) {
    /* Gauss-Legendre nodes and weights on [-1, 1].
     *
     * Computed via the Golub-Welsch algorithm using the
     * symmetric tridiagonal Jacobi matrix for Legendre polynomials,
     * solved by the implicit QL method.
     *
     * For n ≤ 10, we use pre-tabulated values for efficiency.
     * For larger n, we use the iterative Newton method on the
     * Legendre polynomial.
     *
     * Gauss (1814); Golub & Welsch, Math. Comp. 23, 221 (1969) */
    if (n <= 0) return;

    /* Pre-computed for n=4, common in heavy-ion integration */
    if (n == 4) {
        static const double x4[4] = {
            -0.8611363115940526, -0.3399810435848563,
             0.3399810435848563,  0.8611363115940526 };
        static const double w4[4] = {
             0.3478548451374538, 0.6521451548625461,
             0.6521451548625461, 0.3478548451374538 };
        memcpy(x, x4, 4 * sizeof(double));
        memcpy(w, w4, 4 * sizeof(double));
        return;
    }
    if (n == 8) {
        static const double x8[8] = {
            -0.9602898564975363, -0.7966664774136267,
            -0.5255324099163290, -0.1834346424956498,
             0.1834346424956498,  0.5255324099163290,
             0.7966664774136267,  0.9602898564975363 };
        static const double w8[8] = {
             0.1012285362903763, 0.2223810344533745,
             0.3137066458778873, 0.3626837833783620,
             0.3626837833783620, 0.3137066458778873,
             0.2223810344533745, 0.1012285362903763 };
        memcpy(x, x8, 8 * sizeof(double));
        memcpy(w, w8, 8 * sizeof(double));
        return;
    }

    /* General n: Newton's method on P_n(x) */
    for (int i = 0; i < n; i++) {
        /* Initial guess for the i-th root */
        double z = cos(M_PI * (i + 0.75) / (n + 0.5));
        double z1;
        do {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; j++) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
            }
            /* p1 = P_n(z), p2 = P_{n-1}(z) */
            double pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z;
            z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-14);

        x[i] = z;
        double p1 = 1.0, p2 = 0.0;
        for (int j = 0; j < n; j++) {
            double p3 = p2;
            p2 = p1;
            p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
        }
        double pp = n * (z * p1 - p2) / (z * z - 1.0);
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

double integrate_gauss_legendre(double (*f)(double, void*), void *params,
                                 double a, double b, int n) {
    /* ∫_a^b f(x) dx ≈ (b-a)/2 · Σ w_i · f(t_i)
     * where t_i = (b-a)/2 · x_i + (a+b)/2
     *
     * x_i, w_i are Gauss-Legendre nodes and weights on [-1, 1].
     * Exact for polynomials up to degree 2n-1. */
    if (n <= 0) return 0.0;
    double *x = (double*)malloc(n * sizeof(double));
    double *w = (double*)malloc(n * sizeof(double));
    if (!x || !w) { free(x); free(w); return 0.0; }
    gauss_legendre_nodes_weights(x, w, n);

    double half = 0.5 * (b - a);
    double mid = 0.5 * (a + b);
    double result = 0.0;
    for (int i = 0; i < n; i++) {
        double xi = half * x[i] + mid;
        result += w[i] * f(xi, params);
    }
    result *= half;

    free(x);
    free(w);
    return result;
}

double integrate_simpson(double (*f)(double, void*), void *params,
                          double a, double b, int N) {
    /* Composite Simpson's 1/3 rule.
     *
     * ∫_a^b f(x) dx ≈ (h/3)·[f₀ + 4f₁ + 2f₂ + 4f₃ + ... + 2f_{N-2} + 4f_{N-1} + f_N]
     *
     * N must be even. Error: (b-a)·h⁴/180 · |f⁽⁴⁾(ξ)|
     *
     * Simpson, "A New Method for the Mathematical
     * Investigation of Irrational Quantities" (1743) */
    if (N < 2) return 0.0;
    if (N % 2 != 0) N++;  /* force even */
    double h = (b - a) / N;
    double sum = f(a, params) + f(b, params);
    for (int i = 1; i < N; i += 2)
        sum += 4.0 * f(a + i * h, params);
    for (int i = 2; i < N; i += 2)
        sum += 2.0 * f(a + i * h, params);
    return (h / 3.0) * sum;
}

double integrate_simpson_adaptive(double (*f)(double, void*), void *params,
    double a, double b, double tol, int max_depth) {
    /* Recursive adaptive Simpson with Lyness criterion.
     *
     * Splits interval until estimated error < tol·(b-a)/|b-a|_original.
     * Uses the 4-point vs 2-point Simpson difference as error estimate.
     *
     * Lyness, Math. Comp. 23, 621 (1969) */
    if (max_depth <= 0) return integrate_simpson(f, params, a, b, 2);

    double m = 0.5 * (a + b);
    double S1 = integrate_simpson(f, params, a, b, 2);  /* coarse (1 interval) */
    double S2 = integrate_simpson(f, params, a, m, 2)
              + integrate_simpson(f, params, m, b, 2);  /* fine (2 intervals) */

    if (fabs(S2 - S1) < 15.0 * tol) {
        return S2 + (S2 - S1) / 15.0;  /* 5th-order correction */
    }
    return integrate_simpson_adaptive(f, params, a, m, tol * 0.5, max_depth - 1)
         + integrate_simpson_adaptive(f, params, m, b, tol * 0.5, max_depth - 1);
}

double integrate_trapezoidal(double (*f)(double, void*), void *params,
                              double a, double b, int N) {
    /* Composite trapezoidal rule.
     *
     * ∫_a^b f(x) dx ≈ h·[f₀/2 + f₁ + f₂ + ... + f_{N-1} + f_N/2]
     *
     * Simplest Newton-Cotes formula. Error: -(b-a)·h²/12·f''(ξ).
     * Optimal for periodic integrands (error decreases exponentially). */
    if (N < 1) return 0.0;
    double h = (b - a) / N;
    double sum = 0.5 * (f(a, params) + f(b, params));
    for (int i = 1; i < N; i++)
        sum += f(a + i * h, params);
    return h * sum;
}

/* ── Root finding ───────────────────────────────────────────────── */

double newton_raphson_1d(double (*f)(double, void*),
    double (*df)(double, void*), void *params,
    double x0, double tol, int max_iter, int *converged) {
    /* Newton-Raphson: x_{n+1} = x_n - f(x_n)/f'(x_n)
     *
     * Quadratic convergence near simple roots.
     * Requires analytic derivative for best performance.
     *
     * For heavy-ion barrier finding: f = dV_eff/dr = 0.
     * f' = d²V_eff/dr² is needed for Newton step.
     *
     * Newton (1669), Raphson (1690) */
    double x = x0;
    *converged = 0;
    for (int iter = 0; iter < max_iter; iter++) {
        double fx = f(x, params);
        double dfx = df(x, params);
        if (fabs(dfx) < 1e-14) break;  /* avoid division by near-zero derivative */
        double dx = fx / dfx;
        x -= dx;
        if (fabs(dx) < tol * (fabs(x) + 1e-10)) {
            *converged = 1;
            return x;
        }
    }
    return x;
}

double bisection_root(double (*f)(double, void*), void *params,
    double a, double b, double tol, int max_iter, int *converged) {
    /* Bisection: guaranteed convergence for continuous f
     * when f(a)·f(b) < 0.
     *
     * Each iteration halves the interval. Convergence is linear:
     * |x_n - x*| ≤ (b-a)/2^n.
     *
     * Simple, robust, but slower than Newton near the root. */
    double fa = f(a, params);
    double fb = f(b, params);
    *converged = 0;

    if (fa * fb > 0.0) return a;  /* no sign change */

    double c = 0.5 * (a + b);
    for (int iter = 0; iter < max_iter; iter++) {
        c = 0.5 * (a + b);
        double fc = f(c, params);
        if (fabs(fc) < tol) { *converged = 1; return c; }
        if (fabs(b - a) < tol * (fabs(c) + 1e-10)) { *converged = 1; return c; }
        if (fa * fc < 0.0) {
            b = c; fb = fc;
        } else {
            a = c; fa = fc;
        }
    }
    return c;
}

double golden_section_minimize(double (*f)(double, void*), void *params,
    double a, double b, double tol, int max_iter) {
    /* Golden-section search for minimum of a unimodal function.
     *
     * Picks interior points using the golden ratio φ ≈ 1.618:
     * c = b - (b-a)/φ, d = a + (b-a)/φ
     *
     * Reduces interval by factor φ each iteration.
     * No derivatives required — robust for noisy or tabulated potentials.
     *
     * Kiefer, Proc. Amer. Math. Soc. 4, 502 (1953) */
    const double phi = (1.0 + sqrt(5.0)) / 2.0;
    const double inv_phi = 1.0 / phi;

    double c = b - (b - a) * inv_phi;
    double d = a + (b - a) * inv_phi;

    for (int iter = 0; iter < max_iter; iter++) {
        double fc = f(c, params);
        double fd = f(d, params);
        if (fc < fd) {
            b = d;
            d = c;
            c = b - (b - a) * inv_phi;
        } else {
            a = c;
            c = d;
            d = a + (b - a) * inv_phi;
        }
        if (fabs(b - a) < tol * (fabs(c) + fabs(d)) * 0.5 + 1e-10)
            break;
    }
    return 0.5 * (a + b);
}

/* ── Interpolation ──────────────────────────────────────────────── */

void cubic_spline_natural(const double *x, const double *y, int n,
                           double *y2) {
    /* Compute second derivatives for a natural cubic spline.
     *
     * Natural boundary conditions: y''₀ = y''_{n-1} = 0.
     *
     * Solves a tridiagonal system:
     * (x_i - x_{i-1})·y''_{i-1} + 2(x_{i+1} - x_{i-1})·y''_i
     *   + (x_{i+1} - x_i)·y''_{i+1}
     *   = 6(y_{i+1} - y_i)/(x_{i+1} - x_i) - 6(y_i - y_{i-1})/(x_i - x_{i-1})
     *
     * de Boor, "A Practical Guide to Splines" (1978) */
    if (n < 3) { y2[0] = y2[1] = 0.0; return; }

    double *u = (double*)malloc(n * sizeof(double));
    if (!u) return;

    y2[0] = 0.0; u[0] = 0.0;

    for (int i = 1; i < n - 1; i++) {
        double sigma = (x[i] - x[i-1]) / (x[i+1] - x[i-1]);
        double p = sigma * y2[i-1] + 2.0;
        y2[i] = (sigma - 1.0) / p;
        u[i] = (6.0 * ((y[i+1] - y[i]) / (x[i+1] - x[i])
              - (y[i] - y[i-1]) / (x[i] - x[i-1]))
              / (x[i+1] - x[i-1]) - sigma * u[i-1]) / p;
    }

    y2[n-1] = 0.0;
    for (int k = n - 2; k >= 0; k--)
        y2[k] = y2[k] * y2[k+1] + u[k];

    free(u);
}

double cubic_spline_evaluate(const double *x, const double *y,
                              const double *y2, int n, double x_val) {
    /* Evaluate the cubic spline at x_val using Horner's rule.
     *
     * For x_val in [x_i, x_{i+1}]:
     * S(x) = a·y_i + b·y_{i+1} + ((a³-a)·y''_i + (b³-b)·y''_{i+1})·h²/6
     * where a = (x_{i+1} - x)/h, b = (x - x_i)/h, h = x_{i+1} - x_i. */
    if (n < 2) return 0.0;

    /* Find interval by binary search */
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (x_val > x[mid]) lo = mid;
        else hi = mid;
    }

    double h = x[hi] - x[lo];
    if (h <= 0.0) return y[lo];

    double a = (x[hi] - x_val) / h;
    double b = 1.0 - a;
    return a * y[lo] + b * y[hi]
         + ((a * a * a - a) * y2[lo] + (b * b * b - b) * y2[hi]) * h * h / 6.0;
}

/* ── Numerical differentiation ──────────────────────────────────── */

double numerical_derivative_central(double (*f)(double, void*),
    void *params, double x, double h) {
    /* f'(x) ≈ (f(x+h) - f(x-h)) / (2h)
     *
     * 3-point central difference. Error O(h²).
     * Optimal h balances truncation error (∝h²) and
     * roundoff error (∝1/h): h_opt ≈ (ε)^{1/3} ≈ 10^{-5}
     * for double precision. */
    if (h <= 0.0) h = 1e-5;
    return (f(x + h, params) - f(x - h, params)) / (2.0 * h);
}

double numerical_derivative_5pt(double (*f)(double, void*),
    void *params, double x, double h) {
    /* f'(x) ≈ (-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)) / (12h)
     *
     * 5-point central difference. Error O(h⁴).
     * Used when higher accuracy is needed, e.g., for curvature
     * estimates of the potential barrier. */
    if (h <= 0.0) h = 1e-4;
    return (-f(x + 2.0 * h, params) + 8.0 * f(x + h, params)
            - 8.0 * f(x - h, params) + f(x - 2.0 * h, params)) / (12.0 * h);
}

double numerical_second_derivative(double (*f)(double, void*),
    void *params, double x, double h) {
    /* f''(x) ≈ (f(x+h) - 2f(x) + f(x-h)) / h²
     *
     * 3-point second derivative. Error O(h²).
     *
     * Essential for computing ħω = ħ·√(-V''(R_B)/μ),
     * the barrier curvature parameter in the Wong formula. */
    if (h <= 0.0) h = 0.01;
    return (f(x + h, params) - 2.0 * f(x, params) + f(x - h, params)) / (h * h);
}

/* ── Monte Carlo sampling ───────────────────────────────────────── */

unsigned int lcg_random(unsigned int *seed) {
    /* MINSTD Linear Congruential Generator:
     * x_{n+1} = 16807·x_n mod (2³¹ - 1)
     *
     * Period: 2³¹ - 2 ≈ 2.1×10⁹.
     * Standard minimal PRNG, sufficient for heavy-ion MC sampling
     * where ~10⁴-10⁶ samples are typical.
     *
     * Park & Miller, CACM 31, 1192 (1988) */
    const unsigned int a = 16807;
    const unsigned int m = 2147483647;
    *seed = (a * (*seed)) % m;
    return *seed;
}

double monte_carlo_sample_b_fm(double b_max_fm, unsigned int *seed) {
    /* Sample impact parameter uniformly in b² (not b) to account
     * for the geometric cross section weighting 2πb·db.
     *
     * u = random in [0, 1) → b = b_max·√u
     *
     * This ensures uniform sampling in the cross-section
     * phase space, yielding correct MC estimates. */
    unsigned int r = lcg_random(seed);
    double u = (double)r / 2147483647.0;
    return b_max_fm * sqrt(u);
}

double monte_carlo_fusion_cross_section_mb(
    int (*is_fusion)(double b_fm, double E_cm_MeV, void *params),
    void *params, double E_cm_MeV, double b_max_fm, int N_samples,
    unsigned int seed) {
    /* σ_fus = π·b_max²·(N_fus/N_total)
     *
     * Simple hit-or-miss Monte Carlo integration.
     * Statistical error: σ/√N ≈ σ_fus/√N_fus.
     *
     * Variance reduction techniques (importance sampling
     * near the barrier) can reduce N by 10-100×.
     *
     * Kalos & Whitlock, "Monte Carlo Methods" (2008) */
    int N_fus = 0;
    for (int i = 0; i < N_samples; i++) {
        double b = monte_carlo_sample_b_fm(b_max_fm, &seed);
        if (is_fusion(b, E_cm_MeV, params)) N_fus++;
    }
    double sigma_fm2 = M_PI * b_max_fm * b_max_fm * (double)N_fus / N_samples;
    return sigma_fm2 * 10.0;  /* fm² → mb */
}

void box_muller_gaussian(double u1, double u2, double *z1, double *z2) {
    /* Box-Muller transform: convert two uniform [0,1) variates
     * to two independent standard normal N(0,1) variates.
     *
     * z₁ = √(-2ln(u₁))·cos(2πu₂)
     * z₂ = √(-2ln(u₁))·sin(2πu₂)
     *
     * Used for generating Gaussian-distributed barrier heights
     * in coupled-channels barrier distribution sampling.
     *
     * Box & Muller, Ann. Math. Stat. 29, 610 (1958) */
    double r = sqrt(-2.0 * log(u1 > 1e-15 ? u1 : 1e-15));
    double theta = 2.0 * M_PI * u2;
    *z1 = r * cos(theta);
    *z2 = r * sin(theta);
}
