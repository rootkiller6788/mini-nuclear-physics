#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "radioactive_dating.h"

/**
 * radioactive_dating.c -- Radioactive Dating Methods
 *
 * Implements radiocarbon (14C) dating, U-Th-Pb dating,
 * K-Ar dating, Rb-Sr isochron, fission track dating,
 * and general dating equation with uncertainty propagation.
 */

double radiocarbon_age_yr(double fraction_modern_C14,
                          int use_cambridge_half_life) {
    double t12 = use_cambridge_half_life ? C14_HALF_LIFE_CAMBRIDGE_YR
                                          : C14_HALF_LIFE_LIBBY_YR;
    double tau = t12 / RAD_LN2;
    if (fraction_modern_C14 <= 0.0) return INFINITY;
    return -tau * log(fraction_modern_C14);
}

double radiocarbon_fraction_from_age(double age_yr,
                                      int use_cambridge_half_life) {
    double t12 = use_cambridge_half_life ? C14_HALF_LIFE_CAMBRIDGE_YR
                                          : C14_HALF_LIFE_LIBBY_YR;
    double tau = t12 / RAD_LN2;
    return exp(-age_yr / tau);
}

double radiocarbon_calibrate_approx(double conventional_age_yr) {
    /* Simplified IntCal calibration:
     * For ages < 20000 yr BP, a quadratic correction:
     *   cal_age = conv_age + 0.000012 * conv_age^2 - 300
     * where cal_age = calendar years BP, conv_age = Libby years BP.
     * This approximates the atmospheric 14C production variations.
     */
    if (conventional_age_yr <= 0.0) return 0.0;
    double cal = conventional_age_yr + 0.000012
                 * conventional_age_yr * conventional_age_yr - 300.0;
    return cal > 0.0 ? cal : 0.0;
}

double radiocarbon_age_with_uncertainty(double F_modern,
                                         double sigma_F_modern,
                                         int use_cambridge,
                                         double *sigma_t_out) {
    double t12 = use_cambridge ? C14_HALF_LIFE_CAMBRIDGE_YR
                                : C14_HALF_LIFE_LIBBY_YR;
    double tau = t12 / RAD_LN2;
    double age = -tau * log(F_modern);
    if (sigma_t_out) {
        *sigma_t_out = tau * sigma_F_modern / F_modern;
    }
    return age;
}

double upb_age_yr(double daughter_parent_ratio, double half_life_yr) {
    if (half_life_yr <= 0.0) return 0.0;
    double lam = RAD_LN2 / half_life_yr;
    if (daughter_parent_ratio <= -1.0) return INFINITY;
    return log(1.0 + daughter_parent_ratio) / lam;
}

void concordia_ages(double pb206_U238_ratio, double pb207_U235_ratio,
                    double *age238_yr, double *age235_yr,
                    int *is_concordant) {
    double age238 = upb_age_yr(pb206_U238_ratio, U238_HALF_LIFE_YR);
    double age235 = upb_age_yr(pb207_U235_ratio, U235_HALF_LIFE_YR);

    if (age238_yr) *age238_yr = age238;
    if (age235_yr) *age235_yr = age235;

    if (is_concordant) {
        /* Concordant if ages agree within 5% */
        if (age238 > 0 && age235 > 0) {
            double diff = fabs(age238 - age235) / fmax(age238, age235);
            *is_concordant = (diff < 0.05) ? 1 : 0;
        } else {
            *is_concordant = 0;
        }
    }
}

double pb_pb_isochron_age(const double *pb207_204_ratio,
                          const double *pb206_204_ratio, int n,
                          double *initial_207_204,
                          double *initial_206_204) {
    /* Pb-Pb isochron: slope m = (exp(lambda235*t)-1)/(exp(lambda238*t)-1),
     * solve iteratively for t. */
    if (!pb207_204_ratio || !pb206_204_ratio || n < 2) return -1.0;

    /* Linear regression: y = m*x + b where
     * y = 207Pb/204Pb, x = 206Pb/204Pb */
    double sum_x = 0, sum_y = 0, sum_xx = 0, sum_xy = 0;
    for (int i = 0; i < n; i++) {
        sum_x  += pb206_204_ratio[i];
        sum_y  += pb207_204_ratio[i];
        sum_xx += pb206_204_ratio[i] * pb206_204_ratio[i];
        sum_xy += pb206_204_ratio[i] * pb207_204_ratio[i];
    }
    double denom = n * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1.0e-15) return -1.0;

    double m = (n * sum_xy - sum_x * sum_y) / denom;
    double b = (sum_xx * sum_y - sum_x * sum_xy) / denom;

    if (initial_207_204) *initial_207_204 = b;
    if (initial_206_204) *initial_206_204 = 0.0;

    /* Solve m = (exp(l235*t)-1)/(exp(l238*t)-1) */
    double l235 = RAD_LN2 / U235_HALF_LIFE_YR;
    double l238 = RAD_LN2 / U238_HALF_LIFE_YR;

    /* Newton iteration */
    double t = 1.0e9; /* initial guess: 1 Ga */
    for (int iter = 0; iter < 50; iter++) {
        double e235 = exp(l235 * t);
        double e238 = exp(l238 * t);
        double num = e235 - 1.0;
        double den = e238 - 1.0;
        double f = num / den - m;

        double dnum = l235 * e235;
        double dden = l238 * e238;
        double df = (dnum * den - num * dden) / (den * den);
        if (fabs(df) < 1.0e-20) break;

        double dt = -f / df;
        t += dt;
        if (t < 0.0) t = 1.0e6;
        if (fabs(dt) < 1.0) break;
    }
    return t;
}

double k_ar_age_yr(double Ar40_radiogenic_mol, double K40_present_mol) {
    /* K-Ar age equation.
     * 40K -> 40Ar (EC, 10.72%), 40K -> 40Ca (beta-, 89.28%)
     * lambda_total = ln(2)/t1/2_total
     * lambda_EC = branching_EC * lambda_total
     *
     * 40Ar* = (lambda_EC/lambda_total) * 40K * (exp(lambda_total*t) - 1)
     * t = 1/lambda_total * ln(1 + (lambda_total/lambda_EC) * 40Ar-rad/40K)
     */
    if (K40_present_mol <= 0.0) return 0.0;
    double lam_total = RAD_LN2 / K40_HALF_LIFE_YR;
    double lam_EC = K40_BRANCH_EC * lam_total;
    double ratio = lam_total / lam_EC;
    double ArK = Ar40_radiogenic_mol / K40_present_mol;
    return log(1.0 + ratio * ArK) / lam_total;
}

double rb_sr_isochron(const double *sr87_sr86, const double *rb87_sr86,
                      int n, double *initial_ratio, double *age_out) {
    /* Rb-Sr isochron: 87Sr/86Sr = (87Sr/86Sr)_0 + 87Rb/86Sr * (e^(lam*t) - 1)
     * y = b + m * x, where m = e^(lam*t) - 1 */
    if (!sr87_sr86 || !rb87_sr86 || n < 2) {
        if (initial_ratio) *initial_ratio = 0.0;
        if (age_out) *age_out = 0.0;
        return 0.0;
    }

    double sum_x = 0, sum_y = 0, sum_xx = 0, sum_xy = 0, sum_yy = 0;
    for (int i = 0; i < n; i++) {
        sum_x  += rb87_sr86[i];
        sum_y  += sr87_sr86[i];
        sum_xx += rb87_sr86[i] * rb87_sr86[i];
        sum_xy += rb87_sr86[i] * sr87_sr86[i];
        sum_yy += sr87_sr86[i] * sr87_sr86[i];
    }
    double denom = n * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1.0e-15) return -1.0;

    double m = (n * sum_xy - sum_x * sum_y) / denom;
    double b = (sum_xx * sum_y - sum_x * sum_xy) / denom;

    if (initial_ratio) *initial_ratio = b;

    /* m = e^(lam*t) - 1 => t = ln(1+m)/lam */
    double lam = RAD_LN2 / RB87_HALF_LIFE_YR;
    double age = (m > -1.0 && fabs(lam) > 1.0e-20) ? log(1.0 + m) / lam : 0.0;
    if (age_out) *age_out = age > 0.0 ? age : 0.0;

    /* R^2 */
    double ss_res = 0, ss_tot = 0, y_mean = sum_y / n;
    for (int i = 0; i < n; i++) {
        double y_pred = m * rb87_sr86[i] + b;
        ss_res += (sr87_sr86[i] - y_pred) * (sr87_sr86[i] - y_pred);
        ss_tot += (sr87_sr86[i] - y_mean) * (sr87_sr86[i] - y_mean);
    }
    return (ss_tot > 1.0e-15) ? 1.0 - ss_res / ss_tot : 0.0;
}

double fission_track_age_yr(double spontaneous_track_density,
                             double induced_track_density,
                             double neutron_fluence) {
    /* Simplified fission track age:
     * t = (1/lam_alpha)*ln(1 + (lam_alpha/lam_f)*(rho_s/rho_i)*Phi*sigma)
     *
     * where lam_f = 8.46e-17 yr^-1 (spontaneous fission of 238U),
     *       lam_alpha = 1.55125e-10 yr^-1 (alpha decay of 238U),
     *       sigma = 580e-24 cm^2 (235U fission cross section for thermal neutrons)
     */
    if (induced_track_density <= 0.0) return 0.0;

    double lam_alpha = RAD_LN2 / U238_HALF_LIFE_YR;
    double lam_f = 8.46e-17; /* SF decay constant for 238U */
    double sigma_f = 580.0e-24; /* cm^2 */

    double ratio = spontaneous_track_density / induced_track_density;
    double factor = (lam_alpha / lam_f) * ratio * neutron_fluence * sigma_f;

    return log(1.0 + factor) / lam_alpha;
}

double general_dating_age_uncertainty(double D_P, double sigma_D_P,
                                       double t12_yr) {
    if (t12_yr <= 0.0) return 0.0;
    double tau = t12_yr / RAD_LN2;
    return tau * sigma_D_P / (1.0 + D_P);
}

double minimum_detectable_age(double detection_limit_D_P,
                               double half_life_yr) {
    if (half_life_yr <= 0.0) return 0.0;
    double tau = half_life_yr / RAD_LN2;
    return tau * detection_limit_D_P;
}

