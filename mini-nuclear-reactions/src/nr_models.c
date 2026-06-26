/**
 * @file nr_models.c
 * @brief Nuclear reaction models: Optical model, Hauser-Feshbach, DWBA, Coupled-Channels.
 *
 * Classification (Wong 7.1):
 *   Direct reactions:   tau ~ 10^{-22} s
 *   Compound-nucleus:   tau ~ 10^{-16} s
 *   Pre-equilibrium:    tau ~ 10^{-20}-10^{-17} s
 *
 * L2: Bohr independence hypothesis.
 * L4: Optical model, Hauser-Feshbach, DWBA.
 * L8: Coupled-channels.
 *
 * Reference: Feshbach "Theoretical Nuclear Physics" (1992),
 *            Satchler "Direct Nuclear Reactions" (1983).
 */

#include "../include/nr_models.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * L4: Optical Model Potential
 * ============================================================================
 */

double woods_saxon(double r, double R, double a)
{
    if (a <= 0.0) return (r < R) ? 1.0 : 0.0;
    return 1.0 / (1.0 + exp((r - R) / a));
}

double woods_saxon_derivative(double r, double R, double a)
{
    if (a <= 0.0) return 0.0;
    double f = woods_saxon(r, R, a);
    return 4.0 * f * (1.0 - f);
}

double coulomb_potential_uniform(double r, double R_c, int Z1, int Z2)
{
    if (r < 0.0) return 0.0;
    double V0 = Z1 * Z2 * E2_MEV_FM / R_c;
    if (r >= R_c) {
        return V0 * R_c / r;  /* point charge outside */
    } else {
        /* Uniform charged sphere inside */
        double ratio = r / R_c;
        return V0 * 0.5 * (3.0 - ratio * ratio);
    }
}

void optical_potential(double r, const OpticalPotential *opt,
                        double *V_re, double *V_im)
{
    if (!opt || !V_re || !V_im) return;

    /* Geometry radii: R_i = r_i * A^{1/3} */
    double A13 = pow((double)opt->A_target, 1.0/3.0);
    double R_R = opt->r_R * A13;
    double a_R = opt->a_R;
    double R_I = opt->r_I * A13;
    double a_I = opt->a_I;
    double R_C = opt->r_C * A13;

    /* Real volume: Woods-Saxon */
    *V_re = -opt->V_R * woods_saxon(r, R_R, a_R);

    /* Imaginary volume + surface */
    double f_surf = woods_saxon_derivative(r, R_I, a_I);
    *V_im = -opt->W_V * woods_saxon(r, R_I, a_I)
            - opt->W_D * f_surf;

    /* Coulomb if within range and projectile is charged (r_C > 0 for protons) */
    if (opt->r_C > 0.0 && opt->Z_target > 0) {
        double V_coul = coulomb_potential_uniform(r, R_C, 1, opt->Z_target);
        *V_re += V_coul;
    }

    /* Note: Spin-orbit term omitted in scalar version.
     * Full form: V_SO*(l*s)*(hbar/m_pi c)^2 * (1/r) * d/dr[f(r,R_SO,a_SO)]
     */
}

double strength_function_s0(double avg_reduced_width, double avg_level_spacing)
{
    if (avg_level_spacing <= 0.0) return 0.0;
    return avg_reduced_width / avg_level_spacing;
}

double volume_integral_per_nucleon(const OpticalPotential *opt)
{
    if (!opt || opt->A_target <= 0) return 0.0;

    /* J_V/A = (1/A) * integral V(r) d^3r
     * Approximate: V_R * (4*pi*R^3/3) * density_integral / A
     *
     * For Woods-Saxon: integral f(r,R,a) d^3r ~ (4*pi/3)*R^3 * (1 + (pi*a/R)^2)
     * More precisely, numerical integration.
     */
    double A13 = pow((double)opt->A_target, 1.0/3.0);
    double R_R = opt->r_R * A13;
    double a_R = opt->a_R;

    /* Simpson integration from 0 to 3*R_R */
    double sum = 0.0;
    int N = 200;
    double dr = 3.0 * R_R / (double)N;
    for (int i = 0; i <= N; i++) {
        double r = (double)i * dr;
        double f = woods_saxon(r, R_R, a_R);
        double integrand = r * r * f;
        double w;
        if (i == 0 || i == N) w = 1.0;
        else if (i % 2 == 0)  w = 2.0;
        else                  w = 4.0;
        sum += w * integrand;
    }
    double J_V = 4.0 * M_PI * opt->V_R * (dr / 3.0) * sum;
    return J_V / (double)opt->A_target;
}

double rms_radius_optical(const OpticalPotential *opt)
{
    if (!opt || opt->A_target <= 0) return 0.0;

    double A13 = pow((double)opt->A_target, 1.0/3.0);
    double R_R = opt->r_R * A13;
    double a_R = opt->a_R;

    /* <r^2> = integral r^4*V(r) dr / integral r^2*V(r) dr */
    double sum_num = 0.0, sum_den = 0.0;
    int N = 200;
    double dr = 4.0 * R_R / (double)N;
    for (int i = 0; i <= N; i++) {
        double r = (double)i * dr;
        double f = woods_saxon(r, R_R, a_R);
        double w;
        if (i == 0 || i == N) w = 1.0;
        else if (i % 2 == 0)  w = 2.0;
        else                  w = 4.0;
        sum_num += w * r*r*r*r * f;
        sum_den += w * r*r * f;
    }
    if (sum_den <= 0.0) return 0.0;
    return sqrt(sum_num / sum_den);
}

/* ============================================================================
 * L4: Hauser-Feshbach Statistical Model
 * ============================================================================
 */

double hauser_feshbach_cross_section(double k_a, double T_a, double T_b,
                                      double sum_T_c, double g_J, double W_ab)
{
    if (k_a <= 0.0 || sum_T_c <= 0.0) return 0.0;

    /* sigma_ab = (pi/k_a^2) * g_J * T_a*T_b / sum_T_c * W_ab */
    double factor = M_PI / (k_a * k_a);
    double sigma_fm2 = factor * g_J * T_a * T_b / sum_T_c * W_ab;
    return sigma_fm2 * 0.01;
}

double width_fluctuation_correction(double T_a, double T_b,
                                     double sum_T_c, int is_elastic)
{
    (void)T_a; (void)T_b; (void)sum_T_c;

    /* Moldauer (1980) approximation:
     * For non-elastic: W_ab ~ 1
     * For elastic: W_aa ~ 1 + 2/(nu_a + 2) where nu_a ~ 1 + 2*T_a/...
     *
     * Simplified version:
     */
    if (is_elastic) {
        double nu_eff = 2.0;
        return 1.0 + 2.0 / (nu_eff + 2.0);
    }
    return 1.0;
}

double effective_open_channels(const double *T, int n_channels)
{
    if (!T || n_channels <= 0) return 0.0;
    double sum_T = 0.0, sum_T2 = 0.0;
    for (int i = 0; i < n_channels; i++) {
        sum_T  += T[i];
        sum_T2 += T[i] * T[i];
    }
    if (sum_T2 <= 0.0) return 0.0;
    return sum_T * sum_T / sum_T2;
}

/**
 * @brief Hauser-Feshbach with multiple entrance/exit channels.
 *
 * For a given compound nucleus Jpi, computes the full cross section
 * from entrance channel a to exit channel b, summing over all
 * contributing spins and parities.
 *
 * sigma_ab = (pi/k_a^2) * sum_{Jpi} g_J * T_a(Jpi) * T_b(Jpi) /
 *            (T_a(Jpi) + sum_{c != a} T_c(Jpi)) * W_ab
 *
 * L4: Full Hauser-Feshbach — essential for nuclear data evaluation.
 */
double hauser_feshbach_full(double k_a,
                             const double *T_a_J,  /* entrance T for each Jpi */
                             const double *T_b_J,  /* exit T for each Jpi */
                             const double **T_all_J,  /* all channels, T_all_J[J][c] */
                             const double *g_J,    /* spin factor per Jpi */
                             int n_Jpi, int n_channels,
                             int channel_a, int channel_b)
{
    (void)channel_a; (void)channel_b;  /* identified by position in arrays */
    if (!T_a_J || !T_b_J || !T_all_J || !g_J || n_Jpi <= 0 || n_channels <= 0)
        return 0.0;

    double sigma_fm2 = 0.0;
    double pref = M_PI / (k_a * k_a);

    for (int j = 0; j < n_Jpi; j++) {
        double Ta = T_a_J[j];
        double Tb = T_b_J[j];

        double sum_T = 0.0;
        for (int c = 0; c < n_channels; c++) {
            sum_T += T_all_J[j][c];
        }
        if (sum_T <= 0.0) continue;

        sigma_fm2 += pref * g_J[j] * Ta * Tb / sum_T;
    }
    return sigma_fm2 * 0.01;
}

/* ============================================================================
 * L4: DWBA — Distorted Wave Born Approximation
 * ============================================================================
 */

double dwba_form_factor_stripping(double r, double S, int n, int l,
                                   double binding_energy, double r0, double a)
{
    /* Zero-range DWBA form factor for (d,p) stripping:
     * F_{lj}(r) ~ sqrt(S) * phi_{nlj}(r)
     *
     * phi_{nlj}(r) is the single-particle bound state wave function.
     * For a Woods-Saxon well, approximate by asymptotic Hankel function:
     *
     * phi(r) ~ N * h_l^{(1)}(i*kappa*r) for r > R
     * where kappa = sqrt(2*mu*B)/hbar
     *
     * Simplified form: exponential tail times r^l
     */
    if (r <= 0.0) return 0.0;
    (void)n;
    (void)r0;
    (void)a;

    double mu = 939.0;  /* neutron reduced mass ~ m_n * A_core/(m_n+A_core) ~ m_n */
    double kappa = 0.2187 * sqrt(mu * binding_energy);  /* fm^{-1} */

    /* Asymptotic form: r^l * exp(-kappa*r) / r */
    double phi = pow(r, (double)l) * exp(-kappa * r) / r;
    if (phi < 1e-100) phi = 1e-100;

    return sqrt(fabs(S)) * phi;
}

double dwba_matching_radius(int A1, int A2, double r0)
{
    return r0 * (pow((double)A1, 1.0/3.0) + pow((double)A2, 1.0/3.0));
}

void dwba_transition_amplitude(double r_match, double F,
                                double chi_i, double chi_f,
                                double mu_i, double mu_f,
                                double k_i, double k_f,
                                DWBA_Result *result)
{
    if (!result) return;

    /* Zero-range DWBA transition amplitude:
     * T_fi ~ chi_f*(r_match) * F(r_match) * chi_i(r_match) * (volume element)
     *
     * Cross section:
     * dsigma/dOmega = (mu_i*mu_f/(4*pi^2*hbar^4)) * (k_f/k_i) * |T_fi|^2
     *
     * The factor mu_i*mu_f/(hbar^4) = mu_i*mu_f * (2/hbar^2)^2 / 4
     * with hbar^2/(2*amu) in MeV*fm^2 units.
     */
    result->form_factor = F;
    result->chi_i = chi_i;
    result->chi_f = chi_f;

    /* Simplified: T = chi_f * F * chi_i * (r_match^3) */
    double T_amp = chi_f * F * chi_i * r_match * r_match * r_match;

    /* hbar^2/(2*amu) = 1/(2*mu_over_hbar2_factor)
     * = 1/0.04785 = 20.9 MeV*fm^2 per amu
     *
     * prefactor = (mu_i*mu_f)/(4*pi^2*hbar^4) * (k_f/k_i)
     *           = (mu_i*mu_f)/(4*pi^2) * (2/hbar^2)^2 * (k_f/k_i) * 1/4
     */
    double hbar2_factor_i = 20.9 / mu_i;  /* hbar^2/(2*mu_i) */
    double hbar2_factor_f = 20.9 / mu_f;
    double pref = (k_f/k_i) / (4.0*M_PI*M_PI * hbar2_factor_i * hbar2_factor_f);

    double dsig_fm2 = pref * T_amp * T_amp;
    result->cross_section = dsig_fm2 * 0.01;  /* fm^2 -> barn -> mb: *10 */
    result->cross_section *= 1000.0;  /* barn -> mb */

    result->radial_integral = T_amp;
    /* Spectroscopic factor extracted from (d,p) analysis */
    result->spectroscopic_factor = F * F;  /* approximate */
}

/* ============================================================================
 * L8: Coupled-Channels — Collective Excitations
 * ============================================================================
 */

double rotational_coupling_element(double beta_lambda, double R,
                                    double dVdr, double cg_coeff)
{
    /* V_coup = -beta_lambda * R * (dV/dr) * CG_coeff / sqrt(4*pi)
     *
     * This is the matrix element for coupling channel I to I'
     * via the deformed nuclear shape.
     */
    return -beta_lambda * R * dVdr * cg_coeff / sqrt(4.0 * M_PI);
}

double clebsch_gordan_rotational(int I, int I_final)
{
    /* Simplified CG for K=0 band, lambda=2 (E2 transitions):
     * <I+2 0 2 0 | I 0> = sqrt(3/2) * sqrt( I*(I-1) / ((2I-1)*(2I+3)) )
     *
     * This is for I_final = I+2.
     * For I_final = I-2 (not applicable for K=0 ground band).
     */
    if (I_final == I + 2) {
        if (I == 0) return 1.0;  /* <2 0 2 0 | 0 0> = 1 */
        if (I <= 1) return 0.0;
        double numer = (double)(I * (I - 1));
        double denom = (double)((2*I - 1) * (2*I + 3));
        return sqrt(1.5) * sqrt(numer / denom);
    }
    if (I_final == I) {
        /* Diagonal: <I 0 2 0 | I 0>
         * = I*(I+1) / sqrt((2I-1)*2I*(2I+1)*(2I+2)*(2I+3))
         *   * ... (non-trivial)
         * Approximate: ~ 0.2 * I for large I
         */
        return 0.2 * (double)I;
    }
    return 0.0;
}

/**
 * @brief Vibrational coupling matrix element for one-phonon states.
 *
 * For spherical nuclei with quadrupole vibrations (lambda=2):
 * coupling ~ beta_2 * R * dV/dr / sqrt(2*lambda+1)
 *
 * L8: Vibrational coupling — essential for collective nuclear excitations.
 */
double vibrational_coupling_element(double beta_lambda, double R,
                                     double dVdr, int lambda)
{
    double norm = 1.0 / sqrt((double)(2*lambda + 1));
    return -beta_lambda * R * dVdr * norm / sqrt(4.0 * M_PI);
}

/* ============================================================================
 * L5: Optical Model Parameterization — Global Systematics
 * ============================================================================
 */

/**
 * @brief Becchetti-Greenlees (1969) global optical potential for nucleons.
 *
 * Sets standard optical model parameters for proton/neutron scattering
 * based on target mass A, Z, and incident energy E.
 *
 * L5: Global optical model parameterization.
 * L6: Canonical system — single-particle states in nuclei.
 */
void optical_potential_bg(OpticalPotential *opt, int is_proton,
                           double E_lab, int A, int Z)
{
    if (!opt) return;
    memset(opt, 0, sizeof(OpticalPotential));

    opt->A_target = A;
    opt->Z_target = Z;

    if (is_proton) {
        /* Proton parameters (BG 1969) */
        opt->V_R = 54.0 - 0.32 * E_lab + 0.4 * (double)Z / pow((double)A, 1.0/3.0)
                   + 24.0 * ((double)(A - 2*Z) / (double)A);
        opt->r_R = 1.17;
        opt->a_R = 0.75;
        opt->W_V = (E_lab > 10.0) ? 0.22 * (E_lab - 10.0) : 0.0;
        if (opt->W_V < 0.0) opt->W_V = 0.0;
        opt->W_D = 13.5 - 0.25 * E_lab;
        if (opt->W_D < 0.0) opt->W_D = 0.0;
        opt->r_I = 1.32;
        opt->a_I = 0.51 + 0.7 * (double)(A - 2*Z) / (double)A;
        opt->V_SO = 6.2;
        opt->r_SO = 1.01;
        opt->a_SO = 0.75;
        opt->r_C = 1.25;
    } else {
        /* Neutron parameters (BG 1969) */
        opt->V_R = 56.3 - 0.32 * E_lab - 24.0 * ((double)(A - 2*Z) / (double)A);
        opt->r_R = 1.17;
        opt->a_R = 0.75;
        opt->W_V = (E_lab > 10.0) ? 0.22 * (E_lab - 10.0) : 0.0;
        if (opt->W_V < 0.0) opt->W_V = 0.0;
        opt->W_D = 13.5 - 0.25 * E_lab;
        if (opt->W_D < 0.0) opt->W_D = 0.0;
        opt->r_I = 1.26;
        opt->a_I = 0.58;
        opt->V_SO = 6.2;
        opt->r_SO = 1.01;
        opt->a_SO = 0.75;
        opt->r_C = 0.0;  /* no Coulomb for neutrons */
    }
}

/**
 * @brief Compute transmission coefficient for a given partial wave.
 *
 * T_l = 1 - |S_l|^2 where S_l computed from optical model.
 *
 * Simplified: sharp cutoff at the grazing angular momentum.
 *
 * L5: Transmission coefficients — bridge between optical model and
 *     Hauser-Feshbach.
 */
double transmission_coefficient_optical(double k, double R,
                                         int l, double V_abs, double E_cm)
{
    /* Crude model: T_l ~ 1 / (1 + exp((l - l_max)/d))
     * where l_max = k*R and d ~ k*D (diffuseness in l-space)
     */
    double l_max = k * R;
    double diffuseness = k * 0.65;  /* ~ a_I in angular momentum */
    double arg = ((double)l - l_max) / diffuseness;
    /* Absorption strength factor */
    (void)V_abs;
    (void)E_cm;
    if (arg > 50.0) return 0.0;
    if (arg < -50.0) return 1.0;
    return 1.0 / (1.0 + exp(arg));
}