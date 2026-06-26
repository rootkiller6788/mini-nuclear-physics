/**
 * @file nr_cross_section.c
 * @brief Cross section theory: partial wave expansion, angular integration,
 *        optical theorem verification, cross section systematics.
 *
 * L3: Partial wave expansion and phase shifts.
 * L4: Optical theorem (unitarity constraint).
 * L5: Numerical angular integration (Simpson, Gauss-Legendre).
 * L6: Standard cross section systematics.
 *
 * Reference: Satchler "Direct Nuclear Reactions" (1983),
 *            Feshbach "Theoretical Nuclear Physics" (1992).
 */

#include "../include/nr_cross_section.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * L5: Legendre Polynomials — Numerical computation
 * ============================================================================
 */

/**
 * @brief Compute Legendre polynomial P_l(x) using recurrence.
 *
 * P_0(x) = 1
 * P_1(x) = x
 * P_l(x) = ((2l-1)*x*P_{l-1}(x) - (l-1)*P_{l-2}(x)) / l
 *
 * L3: Legendre polynomials — basis for angular distribution expansion.
 */
static double legendre_p(int l, double x)
{
    if (l == 0) return 1.0;
    if (l == 1) return x;
    double p0 = 1.0, p1 = x, p2;
    for (int n = 2; n <= l; n++) {
        p2 = ((2.0*n - 1.0) * x * p1 - (n - 1.0) * p0) / (double)n;
        p0 = p1;
        p1 = p2;
    }
    return p1;
}

/**
 * @brief Compute associated Legendre polynomial P_l^m(x).
 *
 * L3: Spherical harmonics — complete angular basis for scattering.
 */
static double legendre_plm(int l, int m, double x)
{
    if (m < 0 || m > l) return 0.0;
    /* P_l^m(x) = (-1)^m (1-x^2)^{m/2} d^m/dx^m P_l(x) */
    double p = legendre_p(l, x);
    if (m == 0) return p;
    /* For m = 1: simple derivative-based calculation */
    /* P_l^1(x) = sqrt(1-x^2) * dP_l/dx
     * dP_l/dx = l*(x*P_l(x) - P_{l-1}(x)) / (x^2 - 1) for |x| != 1
     */
    double pl1 = legendre_p(l-1, x);
    double sqrt_term = sqrt(1.0 - x*x);
    double denom = x*x - 1.0;
    if (fabs(denom) < 1e-15) {
        /* At x = +/-1, P_l^1(+/-1) = 0 */
        return 0.0;
    }
    double dP = (double)l * (x * p - pl1) / denom;
    if (m == 1) return -sqrt_term * dP;
    /* Higher m: further recursion for specific use cases (not needed for s-wave)*/
    double plm = -sqrt_term * dP;  /* for |m|=1 */
    for (int mp = 1; mp < m; mp++) {
        plm = ((double)(l - mp) * x * plm - (double)(l + mp) * pl1) / sqrt_term;
    }
    return plm;
}

/**
 * @brief Spherical Bessel function j_l(x) for low l.
 *
 * Uses the standard recurrence relation:
 * j_0(x) = sin(x)/x
 * j_1(x) = sin(x)/x^2 - cos(x)/x
 * j_{l+1}(x) = (2l+1)/x * j_l(x) - j_{l-1}(x)
 *
 * L3: Spherical Bessel functions — radial solutions for free-particle scattering.
 */
static double spherical_j(int l, double x)
{
    if (x < 1e-10) {
        if (l == 0) return 1.0;
        return 0.0;
    }
    if (l == 0) return sin(x) / x;
    if (l == 1) return sin(x)/(x*x) - cos(x)/x;
    double j0 = sin(x) / x;
    double j1 = sin(x)/(x*x) - cos(x)/x;
    double j2;
    for (int n = 1; n < l; n++) {
        j2 = (2.0*n + 1.0)/x * j1 - j0;
        j0 = j1;
        j1 = j2;
    }
    return j1;
}

/**
 * @brief Spherical Neumann function n_l(x).
 *
 * n_0(x) = -cos(x)/x
 * n_1(x) = -cos(x)/x^2 - sin(x)/x
 * n_{l+1}(x) = (2l+1)/x * n_l(x) - n_{l-1}(x)
 *
 * L3: Irregular solutions for scattering boundary conditions.
 */
static double spherical_n(int l, double x)
{
    if (x < 1e-10) return -1e100;
    if (l == 0) return -cos(x) / x;
    if (l == 1) return -cos(x)/(x*x) - sin(x)/x;
    double n0 = -cos(x) / x;
    double n1 = -cos(x)/(x*x) - sin(x)/x;
    double n2;
    for (int n = 1; n < l; n++) {
        n2 = (2.0*n + 1.0)/x * n1 - n0;
        n0 = n1;
        n1 = n2;
    }
    return n1;
}

/* ============================================================================
 * L3-L4: Partial Wave Expansion
 * ============================================================================
 */

void scattering_amplitude_partial_wave(double k, double cos_theta,
                                        const double *phase_shifts, int l_max,
                                        double *amplitude_re, double *amplitude_im)
{
    if (!phase_shifts || !amplitude_re || !amplitude_im) return;
    *amplitude_re = 0.0;
    *amplitude_im = 0.0;

    /* f(theta) = (1/2ik) * sum_l (2l+1) * (exp(2i*delta_l) - 1) * P_l(cos_theta) */
    for (int l = 0; l <= l_max; l++) {
        double delta = phase_shifts[l];
        double sin2d = sin(2.0 * delta);
        double cos2d_m1 = cos(2.0 * delta) - 1.0;
        double Pl = legendre_p(l, cos_theta);
        double coeff = (2.0*l + 1.0) / (2.0 * k);
        *amplitude_re += coeff * sin2d * Pl;
        *amplitude_im += coeff * (-cos2d_m1) * Pl;
    }
}

void s_matrix_element(double delta, double *S_re, double *S_im)
{
    if (!S_re || !S_im) return;
    *S_re = cos(2.0 * delta);
    *S_im = sin(2.0 * delta);
}

double elastic_xs_from_phase_shifts(double k, const double *phase_shifts,
                                     int l_max)
{
    if (!phase_shifts || k <= 0.0) return 0.0;
    double sigma_el_fm2 = 0.0;
    for (int l = 0; l <= l_max; l++) {
        double sin_d = sin(phase_shifts[l]);
        sigma_el_fm2 += (2.0*l + 1.0) * sin_d * sin_d;
    }
    sigma_el_fm2 *= 4.0 * M_PI / (k * k);
    return sigma_el_fm2 * 0.01;  /* fm^2 -> barn */
}

double reaction_xs_from_smatrix(double k, const double *S_moduli, int l_max)
{
    if (!S_moduli || k <= 0.0) return 0.0;
    double sigma_r_fm2 = 0.0;
    for (int l = 0; l <= l_max; l++) {
        double abs_S_sq = S_moduli[l] * S_moduli[l];
        if (abs_S_sq > 1.0) abs_S_sq = 1.0;
        sigma_r_fm2 += (2.0*l + 1.0) * (1.0 - abs_S_sq);
    }
    sigma_r_fm2 *= M_PI / (k * k);
    return sigma_r_fm2 * 0.01;
}

double optical_theorem_check(double Im_f0, double k, double sigma_tot)
{
    /* Optical theorem: Im[f(0)] = (k/4*pi) * sigma_tot
     * sigma_tot in barn, convert to fm^2: *100
     */
    double sigma_tot_fm2 = sigma_tot * 100.0;
    double rhs = k * sigma_tot_fm2 / (4.0 * M_PI);
    double max_val = (fabs(Im_f0) > fabs(rhs)) ? fabs(Im_f0) : fabs(rhs);
    if (max_val < 1e-15) return 0.0;
    return fabs(Im_f0 - rhs) / max_val;
}

/* ============================================================================
 * L5: Numerical Angular Integration
 * ============================================================================
 */

double integrate_dsigma_simpson(const double *dsigmadOmega, int N)
{
    if (!dsigmadOmega || N < 3 || N % 2 == 0) return 0.0;

    /* sigma = 2*pi * integral_0^pi dsigma/dOmega * sin(theta) dtheta
     * Use composite Simpson on theta array from 0 to pi
     */
    double h = M_PI / (double)(N - 1);
    double sum = 0.0;
    sum += dsigmadOmega[0] * sin(0.0);  /* sin(0) = 0 */
    for (int i = 1; i < N - 1; i++) {
        double theta = (double)i * h;
        double w = (i % 2 == 0) ? 2.0 : 4.0;
        sum += w * dsigmadOmega[i] * sin(theta);
    }
    sum += dsigmadOmega[N-1] * sin(M_PI);  /* sin(pi) = 0 */

    return 2.0 * M_PI * (h / 3.0) * sum;
}

void compute_angular_distribution(double *dsigmadOmega, double *theta_vals,
                                   int N_theta, double k,
                                   const double *phase_shifts, int l_max)
{
    if (!dsigmadOmega || !theta_vals || !phase_shifts) return;
    for (int i = 0; i < N_theta; i++) {
        theta_vals[i] = (double)i * M_PI / (double)(N_theta - 1);
        double amp_re, amp_im;
        scattering_amplitude_partial_wave(k, cos(theta_vals[i]),
                                           phase_shifts, l_max,
                                           &amp_re, &amp_im);
        double dsig_fm2 = amp_re*amp_re + amp_im*amp_im;
        dsigmadOmega[i] = dsig_fm2 * 0.01;  /* fm^2 -> barn/sr */
    }
}

/**
 * @brief Integrate cross section using Gauss-Legendre quadrature.
 *
 * More accurate than Simpson for smooth integrands.
 * N-point quadrature on [-1,1] then mapped to [0,pi].
 *
 * L5: Gauss-Legendre quadrature — high-order numerical integration.
 */
double integrate_dsigma_gauss_legendre(const double *dsigmadOmega_cheb,
                                        const double *x_nodes,
                                        const double *w_weights, int N)
{
    if (!dsigmadOmega_cheb || !x_nodes || !w_weights || N < 1) return 0.0;
    /* x in [-1,1] maps to theta = acos(-x) (or theta domain mapping)
     * sigma = integral_0^2pi integral_0^pi dsigma/dOmega sin(theta) dtheta dphi
     *       = 2*pi integral_{-1}^{1} dsigma/dOmega(acos(-x)) dx
     *
     * With Gauss-Legendre: integral_{-1}^1 f(x)dx ~ sum w_i f(x_i)
     */
    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        sum += w_weights[i] * dsigmadOmega_cheb[i];
    }
    return 2.0 * M_PI * sum;
}

/**
 * @brief Generate Gauss-Legendre nodes and weights for N points.
 *
 * Uses the Newton method on Legendre polynomials.
 *
 * L5: Root finding for Gauss quadrature nodes.
 */
void gauss_legendre_nodes_weights(double *x, double *w, int N)
{
    if (!x || !w || N < 1) return;
    /* Initial guess: symmetric about 0 using Chebyshev nodes */
    for (int i = 0; i < N; i++) {
        double z = cos(M_PI * ((double)i + 0.75) / ((double)N + 0.5));
        /* Newton iteration to find root of P_N(x) */
        for (int iter = 0; iter < 30; iter++) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < N; j++) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0*j + 1.0) * z * p2 - (double)j * p3) / (double)(j + 1);
            }
            /* Derivative: P_N' = N*(x*P_N - P_{N-1})/(x^2-1) */
            double pp = (double)N * (z * p1 - p2) / (z*z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (fabs(z - z1) < 1e-15) break;
        }
        x[i] = z;
        /* Weight: 2 / ((1-x^2) * P_N'(x)^2) */
        double p1 = 1.0, p2 = 0.0;
        for (int j = 0; j < N; j++) {
            double p3 = p2;
            p2 = p1;
            p1 = ((2.0*j + 1.0) * z * p2 - (double)j * p3) / (double)(j + 1);
        }
        double pp = (double)N * (z * p1 - p2) / (z*z - 1.0);
        w[i] = 2.0 / ((1.0 - z*z) * pp * pp);
    }
}

/* ============================================================================
 * L6: Cross Section Systematics
 * ============================================================================
 */

/**
 * @brief Heavy-ion reaction cross section (Kox 1987 systematics).
 *
 * sigma_R = pi*r0^2 * [A_p^{1/3} + A_t^{1/3}
 *           + a*A_p^{1/3}*A_t^{1/3}/(A_p^{1/3}+A_t^{1/3}) - C(E)]^2
 *           * (1 - B_c/E_cm)
 *
 * L6: Empirical systematics for heavy-ion reactions.
 */
double heavy_ion_reaction_xs(int Ap, int At, double E_cm)
{
    double r0 = 1.2;
    double a  = 1.85;
    double Ap13 = pow((double)Ap, 1.0/3.0);
    double At13 = pow((double)At, 1.0/3.0);

    /* Coulomb barrier correction */
    double B_c = (double)(Ap * At) / (double)(Ap + At);
    /* Energy-dependent transparency C(E) */
    double C_E = 0.5;

    double R_eff = Ap13 + At13
                 + a * Ap13 * At13 / (Ap13 + At13)
                 - C_E;

    double sigma_fm2 = M_PI * r0 * r0 * R_eff * R_eff;

    /* Coulomb correction */
    double coul_corr = 1.0;
    if (E_cm > 0.0) {
        coul_corr = 1.0 - B_c / (E_cm * (double)(Ap + At));
        if (coul_corr < 0.0) coul_corr = 0.0;
    }

    return sigma_fm2 * 0.01 * coul_corr;
}

double neutron_total_xs_systematics(int A, double E_n)
{
    /* sigma_total ~ 2*pi*(R + lambda_bar)^2
     * R = r0*A^{1/3}, lambda_bar = hbar/p
     * E_n in MeV, neutron mass = 939.565 MeV
     */
    if (E_n <= 0.0) return 0.0;
    double m_n = 939.565;
    double p_n = sqrt(2.0 * m_n * E_n);
    double lambda_bar = HBARC_MEV_FM / p_n;
    double R = 1.25 * pow((double)A, 1.0/3.0);
    double sigma_fm2 = 2.0 * M_PI * (R + lambda_bar) * (R + lambda_bar);
    return sigma_fm2 * 0.01;
}

/**
 * @brief Ramsauer-Townsend effect for neutron scattering.
 *
 * At specific energies, the s-wave phase shift crosses zero,
 * causing a deep minimum in the elastic cross section.
 *
 * sigma_el = (4*pi/k^2) * sin^2(delta_0)
 * delta_0 ~ -k*a_sc for low energy (effective range expansion)
 *
 * L6: Ramsauer effect — quantum interference in low-energy scattering.
 */
double ramsauer_cross_section(double k, double a_scattering_length)
{
    if (k <= 0.0) return 0.0;
    double delta0 = -k * a_scattering_length;
    double sin_d = sin(delta0);
    double sigma_fm2 = 4.0 * M_PI * sin_d * sin_d / (k * k);
    return sigma_fm2 * 0.01;
}

/**
 * @brief Effective range expansion for s-wave scattering.
 *
 * k*cot(delta_0) = -1/a + 0.5*r_eff*k^2
 *
 * L4: Effective range — parameterizes low-energy scattering.
 */
double effective_range_cotdelta(double k, double a_sc, double r_eff)
{
    if (k <= 0.0 || fabs(a_sc) < 1e-15) return 0.0;
    return -1.0/a_sc + 0.5 * r_eff * k * k;
}

/**
 * @brief s-wave phase shift from scattering length and effective range.
 *
 * delta_0 = arccot([-1/a + 0.5*r_eff*k^2] / k)
 *
 * L4: Low-energy scattering parameterization.
 */
double s_wave_phase_shift_erf(double k, double a_sc, double r_eff)
{
    if (k <= 0.0) return 0.0;
    double k_cot = effective_range_cotdelta(k, a_sc, r_eff);
    return atan2(k, k_cot);  /* delta = atan(k / k_cot) */
}