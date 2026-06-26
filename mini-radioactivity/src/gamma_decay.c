#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "gamma_decay.h"

/**
 * gamma_decay.c -- Gamma Decay & Electromagnetic Transitions
 *
 * Implements Weisskopf single-particle estimates, internal conversion,
 * multipole selection rules, gamma attenuation, and angular correlations.
 */

static double factorial2(int n) {
    /* Double factorial: n!! = n*(n-2)*(n-4)*... */
    double result = 1.0;
    for (int i = n; i > 1; i -= 2) result *= (double)i;
    return result;
}

double weisskopf_lambda(double E_MeV, int A, int L, MultipoleType type) {
    /* Weisskopf single-particle transition probability [s^-1]
     * Reference: Blatt & Weisskopf (1952), Krane Ch.10
     *
     * lambda(EL) = 2*(L+1)/(L*(2L+1)!!^2) * (3/(L+3))^2
     *               * e^2/(4pi*eps0*hbar*c) * c * k^(2L+1) * R^(2L)
     * lambda(ML) = 20*(L+1)/(L*(2L+1)!!^2) * (3/(L+3))^2
     *               * (hbar/(mp*c))^2 * e^2/(4pi*eps0*hbar*c) * c
     *               * k^(2L+1) * R^(2L-2)
     */
    if (E_MeV <= 0.0 || A <= 0 || L < 1 || L > 5) return 0.0;

    /* Nuclear radius */
    double R = 1.2e-15 * pow((double)A, 1.0/3.0); /* m */

    /* Wave number */
    double k = E_MeV * 1.0e6 * RAD_E / (RAD_HBAR * RAD_C); /* m^-1 */

    /* Common factor */
    double df = factorial2(2 * L + 1);
    double common = 2.0 * (double)(L + 1) / ((double)L * df * df);
    double factor = 3.0 / (double)(L + 3);
    common *= factor * factor;

    /* Alpha = e^2/(4*pi*eps0*hbar*c) = 1/137.036 */
    double alpha_fs = RAD_ALPHA_FS;

    double lambda;
    if (type == MULTIPOLE_ELECTRIC) {
        lambda = common * alpha_fs * RAD_C * pow(k, 2*L+1) * pow(R, 2*L);
    } else {
        /* Magnetic: extra factor of (hbar/(mp*c))^2 */
        double mp_MeV = RAD_MP_U * RAD_U_MEV;
        double hbar_over_mpc = RAD_HBAR / (mp_MeV * 1.0e6 * RAD_E / RAD_C);
        lambda = 20.0 * common * alpha_fs * RAD_C
                 * pow(k, 2*L+1) * pow(R, 2*L-2)
                 * hbar_over_mpc * hbar_over_mpc;
    }

    return lambda > 0.0 ? lambda : 0.0;
}

double weisskopf_half_life(double E_MeV, int A, int L, MultipoleType type) {
    double lam = weisskopf_lambda(E_MeV, A, L, type);
    if (lam <= 0.0) return INFINITY;
    return RAD_LN2 / lam;
}

void weisskopf_electric_rates(double E_MeV, int A, double lambda_out[5]) {
    for (int L = 1; L <= 5; L++) {
        lambda_out[L-1] = weisskopf_lambda(E_MeV, A, L, MULTIPOLE_ELECTRIC);
    }
}

void weisskopf_magnetic_rates(double E_MeV, int A, double lambda_out[5]) {
    for (int L = 1; L <= 5; L++) {
        lambda_out[L-1] = weisskopf_lambda(E_MeV, A, L, MULTIPOLE_MAGNETIC);
    }
}

double internal_conversion_coefficient_K(double E_MeV, int Z,
                                          int L, MultipoleType type) {
    /* Butterworth semi-empirical formula for K-shell IC coefficient */
    if (E_MeV <= 0.0 || Z <= 0 || L < 1) return 0.0;

    double alpha_fs = RAD_ALPHA_FS;
    double Z3 = (double)Z * (double)Z * (double)Z;
    double L_fac = (double)L / (double)(L + 1);
    double E_ratio = 2.0 * RAD_ME_MEV / E_MeV;

    double alpha_K = Z3 * pow(alpha_fs, 4.0) * L_fac * pow(E_ratio, L + 2.5);

    return alpha_K;
}

double internal_conversion_total(double E_MeV, int Z, int L,
                                  MultipoleType type) {
    /* Total IC approx: alpha_tot = alpha_K * (1 + 0.25 + 0.05 + 0.01) */
    double aK = internal_conversion_coefficient_K(E_MeV, Z, L, type);
    return aK * 1.31;
}

double gamma_total_lambda(double E_MeV, int A, int Z, int L,
                          MultipoleType type) {
    double lam_gamma = weisskopf_lambda(E_MeV, A, L, type);
    double alpha_tot = internal_conversion_total(E_MeV, Z, L, type);
    return lam_gamma * (1.0 + alpha_tot);
}

double gamma_emission_probability(double E_MeV, int Z, int L,
                                   MultipoleType type) {
    double alpha_tot = internal_conversion_total(E_MeV, Z, L, type);
    return 1.0 / (1.0 + alpha_tot);
}

int gamma_selection_rule(int Ji_x2, int Jf_x2, int pi_i, int pi_f,
                         int L, MultipoleType type) {
    /* Angular momentum: |Ji-Jf| <= L <= Ji+Jf */
    int Ji = Ji_x2, Jf = Jf_x2;
    int Jdiff = abs(Ji - Jf);
    int Jsum  = Ji + Jf;

    if (L * 2 < Jdiff || L * 2 > Jsum) return 0;

    /* Parity:
     * EL: pi_i * pi_f = (-1)^L
     * ML: pi_i * pi_f = (-1)^(L+1)
     */
    int parity_product = pi_i * pi_f;
    if (type == MULTIPOLE_ELECTRIC) {
        if (L % 2 == 0 && parity_product != 1) return 0;
        if (L % 2 == 1 && parity_product != -1) return 0;
    } else {
        if (L % 2 == 0 && parity_product != -1) return 0;
        if (L % 2 == 1 && parity_product != 1) return 0;
    }

    return 1;
}

int gamma_dominant_multipole(int Ji_x2, int Jf_x2, int pi_i, int pi_f,
                             int *L_out, MultipoleType *type_out) {
    /* No transition possible for 0->0 */
    if (Ji_x2 == 0 && Jf_x2 == 0 && pi_i == pi_f) return -1;

    /* Search lowest L, prefer E over M of same L */
    for (int L = 1; L <= 5; L++) {
        if (gamma_selection_rule(Ji_x2, Jf_x2, pi_i, pi_f, L, MULTIPOLE_ELECTRIC)) {
            if (L_out) *L_out = L;
            if (type_out) *type_out = MULTIPOLE_ELECTRIC;
            return 0;
        }
        if (gamma_selection_rule(Ji_x2, Jf_x2, pi_i, pi_f, L, MULTIPOLE_MAGNETIC)) {
            if (L_out) *L_out = L;
            if (type_out) *type_out = MULTIPOLE_MAGNETIC;
            return 0;
        }
    }
    return -1;
}

double mu_lead_approx_cm_inv(double E_MeV) {
    /* Approximate linear attenuation coefficient for lead (rho=11.34 g/cm^3)
     * Piecewise interpolation from NIST XCOM data.
     */
    if (E_MeV <= 0.0) return INFINITY;
    if (E_MeV < 0.1) return 60.0;
    if (E_MeV < 0.2) return 38.0;
    if (E_MeV < 0.5) return 8.5;
    if (E_MeV < 1.0) return 2.5;
    if (E_MeV < 2.0) return 1.2;
    if (E_MeV < 5.0) return 0.8;
    return 0.6;
}

double mu_water_approx_cm_inv(double E_MeV) {
    if (E_MeV <= 0.0) return INFINITY;
    if (E_MeV < 0.1) return 0.17;
    if (E_MeV < 0.3) return 0.11;
    if (E_MeV < 0.6) return 0.09;
    if (E_MeV < 1.0) return 0.07;
    if (E_MeV < 3.0) return 0.05;
    return 0.04;
}

double isomer_half_life_estimate(double E_MeV, int A, int L,
                                  MultipoleType type,
                                  double hindrance_per_k_unit,
                                  int delta_K) {
    double weisskopf_t12 = weisskopf_half_life(E_MeV, A, L, type);
    if (weisskopf_t12 <= 0.0) return INFINITY;

    /* K-hindrance: HF = (hindrance_per_k_unit)^(nu)
     * where nu = |delta_K| - L is the degree of K-forbiddenness */
    int nu = abs(delta_K) - L;
    if (nu < 0) nu = 0;

    double hindrance = 1.0;
    for (int i = 0; i < nu; i++) hindrance *= hindrance_per_k_unit;

    return weisskopf_t12 * hindrance;
}

double gamma_gamma_angular_correlation(double cos_theta,
                                        int Ji_x2, int J_int_x2, int Jf_x2,
                                        int L1, int L2) {
    /* Gamma-gamma angular correlation for cascade J_i ->^L1 J ->^L2 J_f.
     * W(theta) = 1 + A2*P2(cos_theta) + A4*P4(cos_theta) + ...
     *
     * For pure dipole-dipole 0->1->0 cascade: W(theta) = 1 + cos^2(theta).
     */
    /* Simplest case: 0->1->0 */
    if (Ji_x2 == 0 && J_int_x2 == 2 && Jf_x2 == 0 && L1 == 1 && L2 == 1) {
        return 1.0 + cos_theta * cos_theta;
    }

    /* General normalized correlation (simplified): return isotropic */
    return 1.0;
}

