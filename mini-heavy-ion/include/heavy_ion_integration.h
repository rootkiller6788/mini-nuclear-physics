#ifndef HEAVY_ION_INTEGRATION_H
#define HEAVY_ION_INTEGRATION_H

/* ================================================================
 * heavy_ion_integration.h — numerical methods for heavy-ion physics
 *
 * Covers L5 Computational Methods: trajectory integration (RK4/RKF45),
 * quadrature (Gauss-Legendre, Simpson), barrier finding (Newton-Raphson,
 * bisection), interpolation (cubic spline), and Monte Carlo phase-space
 * sampling for heavy-ion reaction simulations.
 *
 * Reference: W.H. Press et al., "Numerical Recipes" 3rd ed. (2007)
 *            J.M. Thijssen, "Computational Physics" 2nd ed. (2007)
 * ================================================================ */

#include "heavy_ion_core.h"

/* ------------------------------------------------------------------
 * L5: ODE integration for classical trajectories
 * ------------------------------------------------------------------ */

/**
 * ODE right-hand side function prototype
 *
 * dy/dt = f(t, y, params)
 * y: state vector [r, dr/dt, theta, dtheta/dt, ...]
 */
typedef void (*hi_ode_rhs)(double t, const double *y, double *dydt, void *params);

/**
 * rk4_step — single classical Runge-Kutta 4th order step
 *
 * Standard RK4 method. Global error O(h⁴). Most commonly used
 * integration method for classical trajectory calculations in
 * heavy-ion physics (distance of closest approach, deflection
 * function, fusion probability).
 *
 * Source: C. Runge, Math. Ann. 46, 167 (1895)
 *         W. Kutta, Z. Math. Phys. 46, 435 (1901)
 * Complexity: O(N) per step, N = dimensionality of y
 */
void rk4_step(hi_ode_rhs f, double t, double *y, double h, int dim, void *params);

/**
 * rkf45_step — Runge-Kutta-Fehlberg 4/5 adaptive step
 *
 * 6-stage embedded RK method. Returns estimated error for adaptive
 * step size control. Uses Fehlberg coefficients.
 *
 * Source: E. Fehlberg, NASA TR R-315 (1969)
 * Complexity: O(N) per step
 */
void rkf45_step(hi_ode_rhs f, double t, double *y, double *y_err,
                double h, int dim, void *params);

/**
 * ode_integrate_adaptive — adaptive ODE integration with RKF45
 *
 * Integrates from t0 to t_end with tolerance tol. Steps are
 * adjusted to maintain local error < tol.
 *
 * Returns number of steps taken.
 *
 * Complexity: O(N_steps · N_dim)
 */
int ode_integrate_adaptive(hi_ode_rhs f, double t0, double t_end,
    double *y, int dim, void *params, double tol, double h_init,
    double **t_out, double **y_out, int max_steps);

/* ------------------------------------------------------------------
 * L5: Quadrature methods for cross section integration
 * ------------------------------------------------------------------ */

/**
 * gauss_legendre_quadrature — n-point Gauss-Legendre on [-1, 1]
 *
 * Returns nodes x_i and weights w_i for n-point Gauss-Legendre
 * quadrature. For integration on [a,b], map:
 * ∫_a^b f(x) dx = (b-a)/2 · Σ_i w_i·f((b-a)/2·x_i + (a+b)/2)
 *
 * Source: C.F. Gauss, "Methodus nova integralium valores per
 *         approximationem inveniendi" (1814)
 * Complexity: O(n²) for node computation (Newton's method)
 */
void gauss_legendre_nodes_weights(double *x, double *w, int n);

/**
 * integrate_gauss_legendre — definite integral using Gauss-Legendre
 *
 * ∫_a^b f(x) dx using n-point Gauss-Legendre quadrature.
 * Exact for polynomials of degree ≤ 2n-1.
 *
 * Complexity: O(n) eval of f
 */
double integrate_gauss_legendre(double (*f)(double, void*), void *params,
                                 double a, double b, int n);

/**
 * simpson_rule — composite Simpson's 1/3 rule
 *
 * ∫_a^b f(x) dx ≈ (h/3)·[f₀ + 4f₁ + 2f₂ + 4f₃ + ... + f_N]
 * where h = (b-a)/N, N even.
 *
 * Error: O(h⁴) for smooth f.
 *
 * Complexity: O(N) eval of f
 */
double integrate_simpson(double (*f)(double, void*), void *params,
                          double a, double b, int N);

/**
 * simpson_adaptive — recursive adaptive Simpson integration
 *
 * Subdivides interval until error estimate < tol. Uses the
 * Simpson/Lyness criterion.
 *
 * Complexity: O(N_evals) adaptive
 */
double integrate_simpson_adaptive(double (*f)(double, void*), void *params,
    double a, double b, double tol, int max_depth);

/**
 * trapezoidal_rule — composite trapezoidal rule
 *
 * ∫_a^b f(x) dx ≈ (h/2)·[f₀ + 2f₁ + 2f₂ + ... + f_N]
 *
 * Simplest integration rule. Useful for quickly converging integrands.
 *
 * Complexity: O(N) eval of f
 */
double integrate_trapezoidal(double (*f)(double, void*), void *params,
                              double a, double b, int N);

/* ------------------------------------------------------------------
 * L5: Root finding for barrier location
 * ------------------------------------------------------------------ */

/**
 * newton_raphson_1d — Newton's method for f(x) = 0
 *
 * x_{n+1} = x_n - f(x_n)/f'(x_n)
 *
 * With derivative supplied analytically. Quadratic convergence
 * near root.
 *
 * Source: I. Newton, "De analysi per aequationes numero terminorum
 *         infinitas" (1669); J. Raphson (1690)
 * Complexity: O(N_iter)
 */
double newton_raphson_1d(double (*f)(double, void*),
    double (*df)(double, void*), void *params,
    double x0, double tol, int max_iter, int *converged);

/**
 * bisection_root — bisection method for f(x) = 0
 *
 * Guaranteed to converge for continuous f where f(a)·f(b) < 0.
 * Convergence is linear (1 bit per iteration).
 *
 * Complexity: O(log((b-a)/tol))
 */
double bisection_root(double (*f)(double, void*), void *params,
    double a, double b, double tol, int max_iter, int *converged);

/**
 * golden_section_minimize — find minimum of unimodal f on [a,b]
 *
 * Uses the golden ratio φ = (1+√5)/2 to reduce interval at each step.
 * No derivatives needed.
 *
 * Complexity: O(log((b-a)/tol))
 */
double golden_section_minimize(double (*f)(double, void*), void *params,
    double a, double b, double tol, int max_iter);

/* ------------------------------------------------------------------
 * L5: Interpolation and differentiation
 * ------------------------------------------------------------------ */

/**
 * cubic_spline_natural — compute coefficients for natural cubic spline
 *
 * Given (x_i, y_i) for i=0..n-1, compute the second derivatives
 * y''_i such that the resulting piecewise cubic is C² continuous
 * with y''_0 = y''_{n-1} = 0 (natural boundary).
 *
 * Source: C. de Boor, "A Practical Guide to Splines" (1978)
 * Complexity: O(n) (tridiagonal solve)
 */
void cubic_spline_natural(const double *x, const double *y, int n,
                           double *y2);

/**
 * cubic_spline_evaluate — evaluate spline at point x_val
 *
 * Given spline knot data and second derivatives from
 * cubic_spline_natural(), returns interpolated value.
 *
 * Complexity: O(log n) for bisection search + O(1) eval
 */
double cubic_spline_evaluate(const double *x, const double *y,
                              const double *y2, int n, double x_val);

/**
 * numerical_derivative_central — central finite difference f'(x)
 *
 * f'(x) ≈ (f(x+h) - f(x-h))/(2h)  with error O(h²)
 *
 * Standard 3-point central difference.
 *
 * Complexity: O(1)
 */
double numerical_derivative_central(double (*f)(double, void*),
    void *params, double x, double h);

/**
 * numerical_derivative_5pt — 5-point central difference
 *
 * f'(x) ≈ (-f(x+2h)+8f(x+h)-8f(x-h)+f(x-2h))/(12h)
 * Error: O(h⁴)
 *
 * Higher accuracy for smooth functions.
 *
 * Complexity: O(1)
 */
double numerical_derivative_5pt(double (*f)(double, void*),
    void *params, double x, double h);

/**
 * numerical_second_derivative — 3-point second derivative
 *
 * f''(x) ≈ (f(x+h) - 2f(x) + f(x-h)) / h²
 * Error: O(h²)
 *
 * Needed for barrier curvature (ħω) calculations.
 *
 * Complexity: O(1)
 */
double numerical_second_derivative(double (*f)(double, void*),
    void *params, double x, double h);

/* ------------------------------------------------------------------
 * L5: Monte Carlo phase-space sampling
 * ------------------------------------------------------------------ */

/**
 * monte_carlo_impact_parameter — sample b uniformly in [0, b_max]
 *
 * For cross section sampling, sample b² uniformly to account
 * for the 2πb·db phase space volume.
 *
 * Returns sampled impact parameter and its probability weight.
 *
 * Complexity: O(1)
 */
double monte_carlo_sample_b_fm(double b_max_fm, unsigned int *seed);

/**
 * monte_carlo_fusion_cross_section — MC estimate of fusion σ
 *
 * σ_fus = π·b_max² · N_fus/N_total
 *
 * Monte Carlo integration of fusion probability over impact
 * parameter space: sample N b-values, count fusions.
 *
 * Complexity: O(N)
 */
double monte_carlo_fusion_cross_section_mb(
    int (*is_fusion)(double b_fm, double E_cm_MeV, void *params),
    void *params, double E_cm_MeV, double b_max_fm, int N_samples,
    unsigned int seed);

/**
 * lcg_random — Linear Congruential Generator
 *
 * x_{n+1} = (a·x_n + c) mod m
 *
 * Simple portable PRNG for MC simulations. Uses MINSTD parameters.
 *
 * Source: S.K. Park & K.W. Miller, CACM 31, 1192 (1988)
 * Complexity: O(1)
 */
unsigned int lcg_random(unsigned int *seed);

/**
 * box_muller_gaussian — Box-Muller transform for Gaussian RNG
 *
 * Generate a pair of independent N(0,1) random variables from
 * uniform [0,1) inputs.
 *
 * Source: G.E.P. Box & M.E. Muller, Ann. Math. Stat. 29, 610 (1958)
 * Complexity: O(1)
 */
void box_muller_gaussian(double u1, double u2, double *z1, double *z2);

#endif /* HEAVY_ION_INTEGRATION_H */
