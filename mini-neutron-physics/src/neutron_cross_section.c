/* ================================================================
 * neutron_cross_section.c — Cross section physics
 *
 * Knowledge:
 *   L1: 1/v law, resonance cross sections
 *   L2: Doppler broadening mechanism
 *   L3: Breit-Wigner formula, psi-chi functions
 *   L5: Gauss-Hermite quadrature for Doppler integral
 *   L6: U-238 resonance integral, Hellstrand correlation
 *
 * References:
 *   Breit & Wigner, Phys. Rev. 49, 519 (1936)
 *   Bethe & Placzek, Phys. Rev. 51, 450 (1937)
 *   ENDF/B-VIII.0 resonance parameter formalism
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_cross_section.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

/* ---------- 1/v Law ---------- */

double np_xs_1v_absorption(double sigma_thermal, double energy_eV)
{
    /* Strict 1/v behavior:
     * sigma_a(E) = sigma_thermal * sqrt(E_thermal/E)
     * Valid for E < ~1 eV for most nuclei.
     * For epithermal/fast energies, resonance structure dominates. */
    if (energy_eV <= 0.0) return sigma_thermal;
    if (energy_eV > 1.0) {
        /* Above 1 eV, 1/v law overestimates — clip */
        energy_eV = 1.0;
    }
    return sigma_thermal * sqrt(NP_THERMAL_ENERGY / energy_eV);
}

/* ---------- Scattering Kinematics ---------- */

double np_min_energy_after_scatter(double E_initial, double A_target)
{
    /* After one elastic scattering, minimum neutron energy:
     * E_min = ((A-1)/(A+1))^2 * E_initial
     *
     * Corresponds to theta_cm = pi (head-on collision).
     * For hydrogen (A=1): E_min = 0 (complete energy loss possible). */
    if (A_target <= 1.0) return 0.0; /* H — can lose all energy */
    double alpha = (A_target - 1.0) / (A_target + 1.0);
    return alpha * alpha * E_initial;
}

/* ---------- Breit-Wigner Resonance Formula ---------- */

void np_breit_wigner(double E0, double Gamma_n, double Gamma_gamma,
                     double Gamma_f, double g, double E,
                     np_microscopic_xs_t* xs_out)
{
    /* Single-Level Breit-Wigner (SLBW) formula.
     *
     * Total width:        Gamma = Gamma_n + Gamma_gamma + Gamma_f
     * Reduced wavelength: lambda_bar = 4.55e-10 * sqrt(1 eV / E)
     *                     [cm] = [4.55e-10 cm * sqrt(1eV)] / sqrt(E[eV])
     * Peak cross section: sigma_0 = 4*pi*lambda_bar^2 * g * Gamma_n/Gamma
     *
     * Cross sections at energy E:
     *   sigma_n(E) = sigma_0 * sqrt(E0/E) * Gamma_n/Gamma *
     *                (Gamma^2/4) / ((E-E0)^2 + Gamma^2/4)
     *   sigma_gamma(E) = sigma_0 * sqrt(E0/E) * Gamma_gamma/Gamma *
     *                    (Gamma^2/4) / ((E-E0)^2 + Gamma^2/4)
     *   sigma_f(E) = sigma_0 * sqrt(E0/E) * Gamma_f/Gamma *
     *                (Gamma^2/4) / ((E-E0)^2 + Gamma^2/4)
     *
     * Ref: Lamarsh §3.8, Eq 3.52-3.54 */
    if (!xs_out || E0 <= 0.0) return;

    double Gamma = Gamma_n + Gamma_gamma + Gamma_f;
    if (Gamma <= 0.0) { memset(xs_out, 0, sizeof(*xs_out)); return; }

    /* Reduced de Broglie wavelength at 1 eV: lambda_0 = h/sqrt(2mE) */
    double lambda_bar = 4.55e-10 / sqrt(E0); /* cm */
    double sigma_0 = 4.0 * M_PI * lambda_bar * lambda_bar * g
                     * Gamma_n / Gamma * 1e24; /* convert cm^2 to barns */

    double psi = (Gamma * Gamma / 4.0) / ((E - E0)*(E - E0) + Gamma*Gamma/4.0);
    double shape_factor = sigma_0 * sqrt(E0 / (E > 0.0 ? E : 1e-6)) * psi;

    xs_out->sigma_elastic   = shape_factor * Gamma_n / Gamma;
    xs_out->sigma_inelastic = 0.0; /* SLBW doesn''t separate inelastic */
    xs_out->sigma_capture   = shape_factor * Gamma_gamma / Gamma;
    xs_out->sigma_fission   = shape_factor * Gamma_f / Gamma;
    xs_out->sigma_alpha     = 0.0;
    xs_out->sigma_total     = xs_out->sigma_elastic + xs_out->sigma_capture
                            + xs_out->sigma_fission;
}

/* ---------- Doppler Broadening (Psi-Chi Method) ---------- */

double np_doppler_psi(double zeta, double x)
{
    /* Psi function for Doppler-broadened absorption cross section.
     *
     * psi(zeta,x) = zeta/(2*sqrt(pi)) *
     *   integral_{-inf}^{inf} exp(-(x-y)^2*zeta^2/4) / (1+y^2) dy
     *
     * This integral is evaluated numerically using 20-point
     * Gauss-Hermite quadrature adapted for the rational factor.
     *
     * For small zeta (low temperature), psi reduces to the
     * natural line shape: psi -> 1/(1+x^2).
     *
     * For large zeta (high temperature), psi -> sqrt(pi)*zeta/2 * exp(-x^2*zeta^2/4).
     *
     * Ref: Bethe & Placzek (1937), Duderstadt §2-IV */
    if (zeta <= 0.0) return 1.0 / (1.0 + x * x);

    /* 20-point Gauss-Hermite quadrature */
    static const double gh_x[20] = {
        -5.38748089001, -4.60368244955, -3.94476404012, -3.34785456738,
        -2.78880605843, -2.25497400209, -1.73853771212, -1.2340762154,
        -0.737473728545, -0.245340708301, 0.245340708301, 0.737473728545,
        1.2340762154, 1.73853771212, 2.25497400209, 2.78880605843,
        3.34785456738, 3.94476404012, 4.60368244955, 5.38748089001
    };
    static const double gh_w[20] = {
        2.22939364554e-13, 4.39934099226e-10, 1.08606937077e-7,
        7.8025564785e-6, 0.000228338636017, 0.00324377334224,
        0.0248105208875, 0.10901720602, 0.286675505363,
        0.462243669601, 0.462243669601, 0.286675505363,
        0.10901720602, 0.0248105208875, 0.00324377334224,
        0.000228338636017, 7.8025564785e-6, 1.08606937077e-7,
        4.39934099226e-10, 2.22939364554e-13
    };

    double sum = 0.0;
    double half_zeta2 = zeta * zeta / 4.0;
    for (int i = 0; i < 20; i++) {
        double y = gh_x[i];
        double kernel_y = exp(-(x - y)*(x - y) * half_zeta2);
        double denom = 1.0 + y * y;
        sum += gh_w[i] * kernel_y / denom;
    }
    return zeta / (2.0 * sqrt(M_PI)) * sum;
}

double np_doppler_chi(double zeta, double x)
{
    /* Chi function for Doppler-broadened interference scattering.
     *
     * chi(zeta,x) = zeta/(2*sqrt(pi)) *
     *   integral_{-inf}^{inf} y * exp(-(x-y)^2*zeta^2/4) / (1+y^2) dy
     *
     * This term represents potential-resonance interference.
     * It is zero at exact resonance (x=0) and antisymmetric.
     * Ref: Bethe & Placzek (1937) */
    if (zeta <= 0.0) return x / (1.0 + x * x); /* un-broadened limit */

    static const double gh_x[20] = {
        -5.38748089001, -4.60368244955, -3.94476404012, -3.34785456738,
        -2.78880605843, -2.25497400209, -1.73853771212, -1.2340762154,
        -0.737473728545, -0.245340708301, 0.245340708301, 0.737473728545,
        1.2340762154, 1.73853771212, 2.25497400209, 2.78880605843,
        3.34785456738, 3.94476404012, 4.60368244955, 5.38748089001
    };
    static const double gh_w[20] = {
        2.22939364554e-13, 4.39934099226e-10, 1.08606937077e-7,
        7.8025564785e-6, 0.000228338636017, 0.00324377334224,
        0.0248105208875, 0.10901720602, 0.286675505363,
        0.462243669601, 0.462243669601, 0.286675505363,
        0.10901720602, 0.0248105208875, 0.00324377334224,
        0.000228338636017, 7.8025564785e-6, 1.08606937077e-7,
        4.39934099226e-10, 2.22939364554e-13
    };

    double sum = 0.0;
    double half_zeta2 = zeta * zeta / 4.0;
    for (int i = 0; i < 20; i++) {
        double y = gh_x[i];
        double kernel_y = exp(-(x - y)*(x - y) * half_zeta2);
        double denom = 1.0 + y * y;
        sum += gh_w[i] * y * kernel_y / denom;
    }
    return zeta / (2.0 * sqrt(M_PI)) * sum;
}

double np_doppler_broadened_xs(double E0, double sigma_0, double Gamma,
                               double temperature_K, double A_target,
                               double E)
{
    /* Doppler-broadened cross section at temperature T.
     *
     * The parameter zeta characterizes the ratio of natural to
     * Doppler width:
     *   Delta_D = sqrt(4*E0*kT/A)    — Doppler width
     *   zeta = Gamma / Delta_D
     *   x = 2*(E - E0) / Gamma
     *
     * sigma(E,T) = sigma_0 * sqrt(E0/E) * psi(zeta, x)
     *
     * Note: Uses psi form only (no chi for pure absorption).
     *
     * Ref: Duderstadt §2-IV, Eq 2-178 */
    if (E0 <= 0.0 || Gamma <= 0.0 || temperature_K <= 0.0
        || A_target <= 0.0 || E <= 0.0)
        return 0.0;

    /* Doppler width [eV] */
    double kT = NP_KB_EV * temperature_K;
    double doppler_width = sqrt(4.0 * E0 * kT / A_target);

    double zeta = Gamma / doppler_width;
    double x = 2.0 * (E - E0) / Gamma;

    double psi_val = np_doppler_psi(zeta, x);
    return sigma_0 * sqrt(E0 / E) * psi_val;
}

/* ---------- Resonance Integral ---------- */

double np_resonance_integral_U238(double S_M_ratio, double temperature_K)
{
    /* U-238 effective resonance integral — Hellstrand correlation.
     *
     * For UO2 fuel rods:
     *   I_eff = A + B * sqrt(S/M)   [barns]
     *
     * where A = 2.73 barns, B = 24.6 barns*(cm^2/g)^(1/2) at 300 K.
     * Includes temperature correction:
     *   I_eff(T) = I_eff(300K) * [1 + alpha*(sqrt(T)-sqrt(300))]
     *   alpha ≈ 0.0059 for UO2
     *
     * Ref: Hellstrand, J. Appl. Phys. 28, 1493 (1957) */
    if (S_M_ratio < 0.0) return 0.0;
    double A = 2.73;
    double B = 24.6;
    double I_300 = A + B * sqrt(S_M_ratio);

    /* Temperature correction */
    double alpha_T = 0.0059;
    double T_corr = 1.0 + alpha_T * (sqrt(temperature_K) - sqrt(300.0));
    return I_300 * T_corr;
}

double np_resonance_escape_prob(double N_U238, double I_eff_barns,
                                double xi, double Sigma_s_mod)
{
    /* Resonance escape probability — homogeneous approximation:
     * p = exp(-N_U238 * I_eff / (xi * Sigma_s_mod))
     *
     * This formula is derived from the slowing-down equation
     * with a single resonance absorber in a moderating medium.
     *
     * Ref: Lamarsh §6.7, Eq 6.71 */
    if (xi <= 0.0 || Sigma_s_mod <= 0.0) return 0.0;
    double arg = -N_U238 * I_eff_barns * NP_BARN_TO_CM2
                 / (xi * Sigma_s_mod);
    return exp(arg);
}

/* np_thermal_xs_lookup() — implemented in neutron_constants.c */

/* ---------- Hellstrand & S/M Ratio ---------- */

double np_hellstrand_I_eff(double S_over_M, int is_metal)
{
    /* Hellstrand resonance integral correlation for single UO2 or U-metal pins.
     *
     * UO2 (is_metal=0): I_eff = 2.73 + 24.6*sqrt(S/M)
     * U metal (is_metal=1): I_eff = 2.83 + 24.4*sqrt(S/M)
     *
     * Valid range: S/M in [0, 1] cm^2/g.
     * Ref: Hellstrand (1957) */
    double A = is_metal ? 2.83 : 2.73;
    double B = is_metal ? 24.4 : 24.6;
    if (S_over_M < 0.0) S_over_M = 0.0;
    return A + B * sqrt(S_over_M);
}
