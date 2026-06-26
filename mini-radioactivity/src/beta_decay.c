#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "beta_decay.h"

/**
 * beta_decay.c -- Beta Decay Physics
 *
 * Implements Fermi theory: Fermi function, phase-space integral,
 * Kurie plot, Sargent rule, selection rules, and neutrino mass effects.
 */

double beta_minus_qvalue_keV(double pm, double dm) {
    return pm - dm;
}

double beta_plus_qvalue_keV(double pm, double dm) {
    return pm - dm - 1022.0;
}

double ec_qvalue_keV(double pm, double dm, double Be) {
    return pm - dm - Be;
}

double k_shell_binding_energy_keV(int Z) {
    /* Hydrogenic approximation: E_K = -13.6 * (Z-1)^2 eV */
    if (Z <= 0) return 0.0;
    return 0.0136 * (double)((Z - 1) * (Z - 1));
}

double fermi_function(int Z_daughter, double w, int is_beta_plus) {
    /* Fermi function F(Z,w) for beta decay
     * w = E_e/(m_e*c^2) + 1 is total electron energy in m_e units
     * For beta-: nu = +Z*alpha_fs*w/sqrt(w^2-1), F = 2*pi*nu/(1-exp(-2*pi*nu))
     * For beta+: nu = -Z*alpha_fs*w/sqrt(w^2-1), F = 2*pi*nu/(exp(2*pi*nu)-1)
     */
    if (w <= 1.0) return 1.0;
    double p = sqrt(w * w - 1.0); /* momentum in m_e*c units */
    double nu = RAD_ALPHA_FS * (double)Z_daughter * w / p;
    if (is_beta_plus) nu = -nu;

    if (fabs(nu) < 1.0e-10) return 1.0;

    if (nu > 0.0) {
        return 2.0 * M_PI * nu / (1.0 - exp(-2.0 * M_PI * nu));
    } else {
        return -2.0 * M_PI * nu / (exp(-2.0 * M_PI * nu) - 1.0);
    }
}

double fermi_function_lowZ(int Z_daughter, double w, int is_beta_plus) {
    /* Low-Z approximation: v ~ p/w, non-relativistic limit */
    if (w <= 1.0) return 1.0;
    double p = sqrt(w * w - 1.0);
    double nu = RAD_ALPHA_FS * (double)Z_daughter * w / p;
    if (is_beta_plus) nu = -nu;
    if (fabs(nu) < 1.0e-10) return 1.0;
    return fabs(nu > 0.0
        ? 2.0 * M_PI * nu / (1.0 - exp(-2.0 * M_PI * nu))
        : -2.0 * M_PI * nu / (exp(-2.0 * M_PI * nu) - 1.0));
}

double fermi_integral_f(int Z_daughter, double Q_MeV,
                        int is_beta_plus, int n_points) {
    /* Phase-space integral f(Z,w0) = int_1^w0 F(Z,w)*w*sqrt(w^2-1)*(w0-w)^2 dw
     * where w0 = 1 + Q/(m_e*c^2), w = E_e/(m_e*c^2)+1
     * Uses Simpson rule integration.
     */
    if (Q_MeV <= 0.0) return 0.0;
    double w0 = 1.0 + Q_MeV / RAD_ME_MEV;
    if (w0 <= 1.0) return 0.0;

    if (n_points < 10) n_points = 100;
    if (n_points % 2 == 0) n_points++; /* odd for Simpson */

    double h = (w0 - 1.0) / (double)(n_points - 1);
    double integral = 0.0;

    for (int i = 0; i < n_points; i++) {
        double w = 1.0 + i * h;
        if (w >= w0) w = w0 - 1.0e-12;
        double F = fermi_function(Z_daughter, w, is_beta_plus);
        double p = sqrt(w * w - 1.0);
        double integrand = F * w * p * (w0 - w) * (w0 - w);

        if (i == 0 || i == n_points - 1) {
            integral += integrand;
        } else if (i % 2 == 1) {
            integral += 4.0 * integrand;
        } else {
            integral += 2.0 * integrand;
        }
    }

    return integral * h / 3.0;
}

double log_ft_value(int Z_daughter, double Q_MeV, double t12_s,
                    int is_beta_plus, int n_points) {
    double f = fermi_integral_f(Z_daughter, Q_MeV, is_beta_plus, n_points);
    if (f <= 0.0 || t12_s <= 0.0) return 0.0;
    return log10(f * t12_s);
}

const char *beta_transition_class(double log_ft) {
    if (log_ft < 0.0) return "invalid";
    if (log_ft < 6.0)  return "allowed";
    if (log_ft < 10.0) return "1st-forbidden";
    if (log_ft < 13.0) return "2nd-forbidden";
    if (log_ft < 18.0) return "3rd-forbidden";
    return "4th+-forbidden";
}

double beta_spectrum_shape(double E_keV, int Z_daughter,
                           double Q_keV, int is_beta_plus) {
    /* dN/dE proportional to F(Z,w)*w*sqrt(w^2-1)*(w0-w)^2 */
    if (E_keV < 0.0 || E_keV >= Q_keV) return 0.0;
    double E_MeV = E_keV * 1.0e-3;
    double Q_MeV = Q_keV * 1.0e-3;
    double w = 1.0 + E_MeV / RAD_ME_MEV;
    double w0 = 1.0 + Q_MeV / RAD_ME_MEV;
    double p = sqrt(w * w - 1.0);
    double F = fermi_function(Z_daughter, w, is_beta_plus);
    return F * w * p * (w0 - w) * (w0 - w);
}

double kurie_plot_value(double E_keV, int Z_daughter,
                        double Q_keV, int is_beta_plus) {
    /* Kurie: K(E) = sqrt(dN/dE / (F*w*p)) proportional to (w0-w) */
    double dNdE = beta_spectrum_shape(E_keV, Z_daughter, Q_keV, is_beta_plus);
    if (dNdE <= 0.0) return 0.0;
    double E_MeV = E_keV * 1.0e-3;
    double w = 1.0 + E_MeV / RAD_ME_MEV;
    double p = sqrt(w * w - 1.0);
    double F = fermi_function(Z_daughter, w, is_beta_plus);
    if (F * w * p <= 0.0) return 0.0;
    return sqrt(dNdE / (F * w * p));
}

double kurie_fit_endpoint(const double *E_keV, const double *K, int n,
                          double *Q_out, double *slope_out) {
    /* Linear regression: K = m * E + b, Q = -b/m */
    if (!E_keV || !K || n < 3) {
        if (Q_out) *Q_out = 0.0;
        if (slope_out) *slope_out = 0.0;
        return 0.0;
    }
    double sum_x = 0, sum_y = 0, sum_xx = 0, sum_xy = 0, sum_yy = 0;
    for (int i = 0; i < n; i++) {
        sum_x  += E_keV[i];
        sum_y  += K[i];
        sum_xx += E_keV[i] * E_keV[i];
        sum_xy += E_keV[i] * K[i];
        sum_yy += K[i] * K[i];
    }
    double denom = n * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1.0e-15) {
        if (Q_out) *Q_out = 0.0;
        if (slope_out) *slope_out = 0.0;
        return 0.0;
    }
    double m = (n * sum_xy - sum_x * sum_y) / denom;
    double b = (sum_xx * sum_y - sum_x * sum_xy) / denom;
    if (slope_out) *slope_out = m;
    if (Q_out) {
        if (fabs(m) > 1.0e-15) *Q_out = -b / m;
        else *Q_out = 0.0;
    }
    /* R^2 */
    double ss_res = 0, ss_tot = 0;
    double y_mean = sum_y / n;
    for (int i = 0; i < n; i++) {
        double y_pred = m * E_keV[i] + b;
        ss_res += (K[i] - y_pred) * (K[i] - y_pred);
        ss_tot += (K[i] - y_mean) * (K[i] - y_mean);
    }
    return (ss_tot > 1.0e-15) ? 1.0 - ss_res / ss_tot : 0.0;
}

int beta_forbiddenness(int Ji_half, int Jf_half, int pi_i, int pi_f) {
    /* Determine forbiddenness degree from spin-parity changes.
     * Allowed: dJ <= 1 (with restrictions), pi_i = pi_f
     * nth forbidden: dJ <= n+1, pi_i = (-1)^n * pi_f
     */
    int dJ = abs(Ji_half - Jf_half) / 2; /* integer spin change */
    if (dJ < 0) dJ = abs(Ji_half - Jf_half); /* handle half-integer */

    /* Special case: 0->0 forbidden for Fermi transitions */
    if (Ji_half == 0 && Jf_half == 0 && pi_i == pi_f) return 1;

    for (int n = 0; n < 5; n++) {
        int max_dJ_n = n + 1;
        int parity_sign = (n % 2 == 0) ? 1 : -1;
        if (dJ <= max_dJ_n && pi_i * pi_f == parity_sign) return n;
    }
    return 5; /* highly forbidden */
}

const char *beta_forbiddenness_name(int degree) {
    switch (degree) {
        case 0: return "allowed";
        case 1: return "1st-forbidden";
        case 2: return "2nd-forbidden";
        case 3: return "3rd-forbidden";
        case 4: return "4th-forbidden";
    }
    return "highly-forbidden";
}

double sargent_rule_lambda(double Q_ref_MeV, double lam_ref,
                           double Q_new_MeV) {
    /* Sargent rule: lambda ~ Q^5 for allowed transitions */
    if (Q_ref_MeV <= 0.0) return 0.0;
    return lam_ref * pow(Q_new_MeV / Q_ref_MeV, 5.0);
}

double beta_spectrum_massive_nu(double E_keV, double Q_keV,
                                 double neutrino_mass_eV,
                                 int Z_daughter, int is_beta_plus) {
    /* Spectrum with non-zero neutrino mass m_nu.
     * Modification: (w0-w)^2 -> (w0-w)*sqrt((w0-w)^2 - (m_nu/m_e)^2)
     * near endpoint, the spectrum is suppressed.
     */
    if (E_keV < 0.0 || E_keV >= Q_keV) return 0.0;
    double E_MeV = E_keV * 1.0e-3;
    double Q_MeV = Q_keV * 1.0e-3;
    double w = 1.0 + E_MeV / RAD_ME_MEV;
    double w0 = 1.0 + Q_MeV / RAD_ME_MEV;

    double m_nu_MeV = neutrino_mass_eV * 1.0e-6;
    double m_e_MeV = RAD_ME_MEV;
    double eta = m_nu_MeV / m_e_MeV;

    double dw = w0 - w;
    double dw2_eff = dw * dw - eta * eta;
    if (dw2_eff < 0.0) return 0.0; /* kinematically forbidden */

    double p = sqrt(w * w - 1.0);
    double F = fermi_function(Z_daughter, w, is_beta_plus);
    return F * w * p * sqrt(dw2_eff) * dw;
}

