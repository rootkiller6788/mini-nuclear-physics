#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "alpha_decay.h"

/**
 * alpha_decay.c -- Alpha Decay Physics
 *
 * Implements Gamow theory, Geiger-Nuttall law,
 * Coulomb barrier penetration, and alpha spectroscopy.
 */

/* Coulomb constant in MeV*fm units: e^2/(4*pi*eps0) = 1.43996448 MeV*fm */
#define COULOMB_MEV_FM 1.43996448

double alpha_qvalue_MeV(double M_parent_u, double M_daughter_u) {
    double M_alpha_u = 4.00260325413;
    return (M_parent_u - M_daughter_u - M_alpha_u) * RAD_U_MEV;
}

double alpha_qvalue_from_me_keV(double pme, double dme) {
    const double alpha_me_keV = 2424.915;
    return (pme - dme - alpha_me_keV) * 1.0e-3;
}

double alpha_kinetic_energy_MeV(double Q_MeV, int A_parent) {
    if (A_parent <= 4) return 0.0;
    return Q_MeV * (double)(A_parent - 4) / (double)A_parent;
}

double alpha_recoil_energy_MeV(double Q_MeV, int A_parent) {
    if (A_parent <= 4) return 0.0;
    return Q_MeV * 4.0 / (double)A_parent;
}

double nuclear_radius_fm(int A, double r0) {
    if (A <= 0 || r0 <= 0.0) return 0.0;
    return r0 * pow((double)A, 1.0/3.0);
}

double coulomb_barrier_MeV(int Z_daughter, double R_fm) {
    if (R_fm <= 0.0) return 0.0;
    return 2.0 * Z_daughter * COULOMB_MEV_FM / R_fm;
}

double alpha_outer_turning_point_fm(int Z_daughter, double Q_MeV) {
    if (Q_MeV <= 0.0) return INFINITY;
    return 2.0 * Z_daughter * COULOMB_MEV_FM / Q_MeV;
}

double gamow_factor_full(int Z_daughter, int A_parent, double Q_MeV) {
    /* Full Gamow factor: G = integral_{R}^{b} sqrt(2*mu*(V(r)-Q)/hbar^2) dr
     * For Coulomb barrier:
     *   G = (2*Z*a/137)*(c/v)*[arccos(sqrt(x)) - sqrt(x*(1-x))]
     *   where x = R/b = Q/V_Coul(R)
     */
    if (Z_daughter <= 0 || Q_MeV <= 0.0 || A_parent <= 4) return 0.0;
    double R = nuclear_radius_standard_fm(A_parent);
    double b = alpha_outer_turning_point_fm(Z_daughter, Q_MeV);
    if (b <= R) return 0.0;
    double x = R / b; /* Q / V_C(R) */
    if (x <= 0.0 || x >= 1.0) return 0.0;

    /* Reduced mass: mu = m_alpha * (A-4)/A */
    double m_alpha_MeV = RAD_MALPHA_U * RAD_U_MEV;
    double mu_MeV = m_alpha_MeV * (double)(A_parent - 4) / (double)A_parent;

    /* v/c = sqrt(2Q/(mu*c^2)) */
    double beta = sqrt(2.0 * Q_MeV / mu_MeV);

    /* Fine structure constant alpha_fs = e^2/(hbar*c) */
    double alpha_fs = RAD_ALPHA_FS;

    double arccos_term = acos(sqrt(x));
    double sqrt_term = sqrt(x * (1.0 - x));

    return (2.0 * Z_daughter * alpha_fs / beta) * (arccos_term - sqrt_term);
}

double gamow_factor_approx(int Z_daughter, int A_parent, double Q_MeV) {
    if (Z_daughter <= 0 || Q_MeV <= 0.0 || A_parent <= 4) return 0.0;
    double m_alpha_MeV = RAD_MALPHA_U * RAD_U_MEV;
    double mu_MeV = m_alpha_MeV * (double)(A_parent - 4) / (double)A_parent;
    double beta = sqrt(2.0 * Q_MeV / mu_MeV);
    return 2.0 * M_PI * Z_daughter * RAD_ALPHA_FS / beta;
}

double alpha_half_life_estimate(int Z_daughter, int A_parent,
                                double Q_MeV, double R0_fm) {
    if (Z_daughter <= 0 || Q_MeV <= 0.0 || A_parent <= 4) return INFINITY;

    double R = nuclear_radius_fm(A_parent, R0_fm);
    double G = gamow_factor_full(Z_daughter, A_parent, Q_MeV);
    double P = exp(-2.0 * G); /* barrier penetration */

    /* Knock frequency: v/(2R) */
    double m_alpha_kg = RAD_MALPHA_U * 1.66053906660e-27;
    double Q_J = Q_MeV * 1.602176634e-13;
    double v = sqrt(2.0 * Q_J / m_alpha_kg); /* m/s */
    double R_m = R * 1.0e-15; /* fm -> m */
    double f = v / (2.0 * R_m); /* Hz */

    /* Decay width: Gamma = hbar * f * P [J] */
    double Gamma_J = RAD_HBAR * f * P;
    double Gamma_MeV = Gamma_J / 1.602176634e-13;

    if (Gamma_MeV <= 0.0) return INFINITY;
    return RAD_LN2 * RAD_HBAR / Gamma_MeV / 1.602176634e-13; /* s */
}

double hindrance_factor(double t12_exp, double t12_theory) {
    if (t12_theory <= 0.0) return 0.0;
    return t12_exp / t12_theory;
}

double geiger_nuttall_log10_t12(int Z_daughter, double Q_MeV) {
    /* Coefficients from Buchmann-Gallagher-Rasmussen systematics
     * log10(t12[s]) = a * Z_d / sqrt(Q_MeV) + b
     * For even-even nuclei: a ~ 1.60, b ~ -28.4
     * For odd-A:          a ~ 1.60, b ~ -28.0
     * For odd-odd:        a ~ 1.60, b ~ -27.0
     */
    if (Q_MeV <= 0.0) return INFINITY;
    double a = 1.60;
    double b = -28.4; /* even-even default */
    return a * (double)Z_daughter / sqrt(Q_MeV) + b;
}

double geiger_nuttall_half_life(int Z_daughter, double Q_MeV) {
    double log10t12 = geiger_nuttall_log10_t12(Z_daughter, Q_MeV);
    return pow(10.0, log10t12);
}

double geiger_nuttall_Q_from_half_life(int Z_daughter, double t12_s) {
    if (t12_s <= 0.0) return 0.0;
    double log10t12 = log10(t12_s);
    double a = 1.60;
    double b = -28.4;
    double Z_by_sqrtQ = (log10t12 - b) / a;
    if (Z_by_sqrtQ <= 0.0) return 0.0;
    double sqrtQ = (double)Z_daughter / Z_by_sqrtQ;
    return sqrtQ * sqrtQ;
}

double alpha_range_air_cm(double E_MeV) {
    /* Geiger rule: R[cm] = 0.318 * E_MeV^(3/2) for air at STP */
    if (E_MeV <= 0.0) return 0.0;
    return 0.318 * pow(E_MeV, 1.5);
}

double alpha_range_medium_cm(double E_MeV, double rho_g_cm3, double A_medium) {
    /* Bragg-Kleeman rule */
    if (E_MeV <= 0.0 || rho_g_cm3 <= 0.0 || A_medium <= 0.0) return 0.0;
    double R_air = alpha_range_air_cm(E_MeV);
    double rho_air = 1.225e-3; /* g/cm^3 */
    double A_air = 14.4; /* effective A for air */
    return R_air * (rho_air / rho_g_cm3) * sqrt(A_medium / A_air);
}

double alpha_velocity_m_per_s(double E_MeV) {
    if (E_MeV <= 0.0) return 0.0;
    double m_alpha_kg = RAD_MALPHA_U * 1.66053906660e-27;
    double E_J = E_MeV * 1.602176634e-13;
    return sqrt(2.0 * E_J / m_alpha_kg);
}

