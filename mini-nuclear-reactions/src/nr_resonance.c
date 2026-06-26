/**
 * @file nr_resonance.c
 * @brief Nuclear resonance theory: Breit-Wigner, R-matrix, level densities.
 *
 * L4: Breit-Wigner formula — fundamental resonant scattering law.
 * L8: R-matrix theory — advanced multi-channel resonance framework.
 * L6: Canonical resonance systems.
 *
 * Reference: Breit & Wigner (1936), Lane & Thomas (1958),
 *            Mughabghab "Atlas of Neutron Resonances" (2018).
 */

#include "../include/nr_resonance.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * L4: Single-Level Breit-Wigner
 * ============================================================================
 */

double breit_wigner_single(const ResonanceParams *res, double E, double k)
{
    if (!res) return 0.0;

    /* sigma(E) = pi * lambda_bar^2 * g * Gamma_a * Gamma_b /
     *            ((E - E_R)^2 + (Gamma/2)^2)
     */
    double lambda_bar = (k > 0.0) ? 1.0 / k : 1.0;
    double lambda_bar_sq = lambda_bar * lambda_bar;

    double dE = E - res->E_R;
    double Gamma = res->Gamma_total;
    double Gamma_half = Gamma / 2.0;

    double sigma_fm2 = M_PI * lambda_bar_sq * res->g_factor
                     * res->Gamma_a * res->Gamma_b
                     / (dE*dE + Gamma_half*Gamma_half);

    return sigma_fm2 * 0.01;  /* fm^2 -> barn */
}

/* ============================================================================
 * L4: Multi-Level Breit-Wigner with Interference
 * ============================================================================
 */

double breit_wigner_multilevel(const ResonanceParams *resonances, int N,
                                double E, double k)
{
    if (!resonances || N <= 0) return 0.0;

    /* Coherent sum over resonances:
     * A(E) = sum_lambda sqrt(Gamma_{lambda,a} * Gamma_{lambda,b}) /
     *        (E_lambda - E - i*Gamma_lambda/2)
     *
     * sigma(E) = pi*lambda_bar^2 * g * |A(E)|^2
     */

    double sum_re = 0.0, sum_im = 0.0;

    for (int i = 0; i < N; i++) {
        double dE = E - resonances[i].E_R;
        double Gamma = resonances[i].Gamma_total;
        double Gamma_half = Gamma / 2.0;

        /* Denominator: (E_R - E - i*Gamma/2)
         * Amplitude = sqrt(Gamma_a*Gamma_b) / (dE - i*Gamma/2)
         *           = sqrt(Gamma_a*Gamma_b) * (dE + i*Gamma/2) / (dE^2 + (Gamma/2)^2)
         */
        double denom = dE*dE + Gamma_half*Gamma_half;
        if (denom <= 0.0) continue;

        double amp = sqrt(resonances[i].Gamma_a * resonances[i].Gamma_b);

        sum_re += amp * dE / denom;
        sum_im += amp * Gamma_half / denom;
    }

    double A_sq = sum_re*sum_re + sum_im*sum_im;
    double lambda_bar = (k > 0.0) ? 1.0 / k : 1.0;

    /* Use average g_factor */
    double g_avg = (N > 0) ? resonances[0].g_factor : 1.0;

    double sigma_fm2 = M_PI * lambda_bar * lambda_bar * g_avg * A_sq;
    return sigma_fm2 * 0.01;
}

/* ============================================================================
 * L5: Doppler Broadening
 * ============================================================================
 */

/**
 * @brief Gaussian convolution for Doppler broadening.
 *
 * The thermal motion of target nuclei causes a Gaussian smearing
 * of the Breit-Wigner resonance shape.
 *
 * Width of the Gaussian: Delta = sqrt(4*E*k_B*T/(m_n*c^2))
 *                           ~ 0.0288 * sqrt(E * T / A)
 *
 * L5: Numerical convolution for Doppler-broadened cross sections.
 * L7: Essential for nuclear reactor physics.
 */
static double doppler_gaussian_width(double E, double T, int A_target)
{
    /* Delta = sqrt(4*E*k_B*T / (m_n*c^2))
     * k_B = 8.617333262e-11 MeV/K
     * m_n*c^2 = 939.565 MeV
     * E in MeV
     *
     * Delta_MeV ~ sqrt(4*E*8.617e-11*T/939.565)
     *           ~ sqrt(3.67e-13 * E*T)
     *           ~ 6.06e-7 * sqrt(E*T)
     *
     * For E ~ 1 eV = 1e-6 MeV, T ~ 300 K:
     * Delta ~ 6e-7 * sqrt(1e-6*300) ~ 6e-7 * 1.7e-2 ~ 1e-8 MeV
     * This is very small but crucial for resonance self-shielding.
     *
     * Scaling for target mass: Delta scales as 1/sqrt(A_target/A_neutron)
     * i.e., Delta = Delta_n * sqrt(1/A_target)
     */
    double kb = 8.617333262e-11;  /* MeV/K */
    double mn = 939.565;          /* MeV/c^2 */
    double delta_E = sqrt(4.0 * E * kb * T / mn);
    /* Target mass correction */
    if (A_target > 1) {
        delta_E /= sqrt((double)A_target);
    }
    return delta_E;
}

double breit_wigner_doppler(const ResonanceParams *res, double E, double k,
                             double T, int A_target)
{
    if (!res) return 0.0;

    double delta = doppler_gaussian_width(res->E_R, T, A_target);
    if (delta <= 0.0) {
        /* No Doppler broadening at T=0 or very low E */
        return breit_wigner_single(res, E, k);
    }

    /* Convolve Breit-Wigner with Gaussian using Simpson integration.
     * Integral over E' from E_R - 5*Gamma to E_R + 5*Gamma
     */
    double Gamma = res->Gamma_total;
    double E_min_conv = res->E_R - 5.0 * Gamma;
    double E_max_conv = res->E_R + 5.0 * Gamma;
    if (E_min_conv < 0.0) E_min_conv = 0.0;

    int N_int = 201;
    double dEp = (E_max_conv - E_min_conv) / (double)(N_int - 1);

    double sigma_conv = 0.0;
    double norm_sum = 0.0;
    for (int i = 0; i < N_int; i++) {
        double Ep = E_min_conv + (double)i * dEp;
        double sigma_bw = breit_wigner_single(res, Ep, k);
        double gauss = exp(-(Ep - E)*(Ep - E) / (2.0*delta*delta));

        double w;
        if (i == 0 || i == N_int - 1) w = 1.0;
        else if (i % 2 == 0)          w = 2.0;
        else                          w = 4.0;

        sigma_conv += w * sigma_bw * gauss;
        norm_sum   += w * gauss;
    }
    sigma_conv *= (dEp / 3.0);
    norm_sum   *= (dEp / 3.0);

    if (norm_sum <= 0.0) return 0.0;
    return sigma_conv / norm_sum;
}

/* ============================================================================
 * L8: Reich-Moore Formalism
 * ============================================================================
 */

void reich_moore_xs(const double *E_R, const double *Gamma_n,
                     const double *Gamma_g, const double *Gamma_f,
                     int N, double E, double k, double g,
                     double *sigma_elastic, double *sigma_capture,
                     double *sigma_fission)
{
    if (!E_R || !Gamma_n || !Gamma_g || !Gamma_f
        || !sigma_elastic || !sigma_capture || !sigma_fission) return;

    /* Reich-Moore: sum over resonances with level-level interference.
     *
     * For each resonance lambda, the partial amplitudes are:
     * A_n,lambda = sqrt(g*Gamma_n,lambda) / (E_lambda - E - i*Gamma_lambda/2)
     *
     * sigma_n = pi*lambda_bar^2 * |sum_lambda A_n,lambda|^2
     * sigma_gamma, sigma_f similar with their partial widths.
     */
    double lambda_bar = (k > 0.0) ? 1.0/k : 1.0;
    double pref = M_PI * lambda_bar * lambda_bar * g;

    double An_re = 0.0, An_im = 0.0;
    double Ag_re = 0.0, Ag_im = 0.0;
    double Af_re = 0.0, Af_im = 0.0;

    for (int i = 0; i < N; i++) {
        double dE = E - E_R[i];
        double Gn = Gamma_n[i];
        double Gg = Gamma_g[i];
        double Gf = Gamma_f[i];
        double Gtotal = Gn + Gg + Gf;
        double Ghalf = Gtotal / 2.0;
        double denom = dE*dE + Ghalf*Ghalf;

        if (denom <= 0.0) continue;

        /* Phase factor = (dE + i*Ghalf)/denom */
        double phase_re = dE / denom;
        double phase_im = Ghalf / denom;

        An_re += sqrt(Gn) * phase_re;
        An_im += sqrt(Gn) * phase_im;

        Ag_re += sqrt(Gg) * phase_re;
        Ag_im += sqrt(Gg) * phase_im;

        Af_re += sqrt(Gf) * phase_re;
        Af_im += sqrt(Gf) * phase_im;
    }

    *sigma_elastic = pref * (An_re*An_re + An_im*An_im) * 0.01;
    *sigma_capture = pref * (Ag_re*Ag_re + Ag_im*Ag_im) * 0.01;
    *sigma_fission = pref * (Af_re*Af_re + Af_im*Af_im) * 0.01;
}

/* ============================================================================
 * L8: R-Matrix Theory
 * ============================================================================
 */

double r_matrix_single_channel(const double *E_res, const double *gamma_sq,
                                int N, double E_eval)
{
    if (!E_res || !gamma_sq || N <= 0) return 0.0;

    /* R(E) = sum_lambda gamma_lambda^2 / (E_lambda - E) */
    double R = 0.0;
    for (int i = 0; i < N; i++) {
        double dE = E_res[i] - E_eval;
        if (fabs(dE) < 1e-15) dE = 1e-15;  /* avoid exact pole */
        R += gamma_sq[i] / dE;
    }
    return R;
}

double hard_sphere_phase_shift(double k, double a, int l)
{
    if (k <= 0.0 || a <= 0.0) return 0.0;
    double x = k * a;

    if (x < 1e-10) {
        /* Small argument expansion: delta_l ~ (k*a)^{2l+1} / ((2l+1)!! * (2l-1)!!) */
        double result = pow(x, 2.0*l + 1.0);
        double denom = 1.0;
        for (int j = 1; j <= 2*l+1; j += 2) denom *= (double)j;
        for (int j = 2*l-1; j >= 1; j -= 2) denom *= (double)j;
        return result / denom;
    }

    /* delta_l = arctan(j_l(x) / n_l(x)) */
    double jl = sin(x) / x;
    double nl = -cos(x) / x;
    if (l == 0) {
        return atan2(jl, nl);
    }
    if (l == 1) {
        double j1 = sin(x)/(x*x) - cos(x)/x;
        double n1 = -cos(x)/(x*x) - sin(x)/x;
        return atan2(j1, n1);
    }
    /* For higher l: use recurrence
     * j_{l+1} = (2l+1)/x * j_l - j_{l-1}
     */
    double j_ll = jl;
    double j_l1 = sin(x)/(x*x) - cos(x)/x;
    double n_ll = nl;
    double n_l1 = -cos(x)/(x*x) - sin(x)/x;
    for (int ll = 1; ll < l; ll++) {
        double j_next = (2.0*ll + 1.0)/x * j_l1 - j_ll;
        double n_next = (2.0*ll + 1.0)/x * n_l1 - n_ll;
        j_ll = j_l1; n_ll = n_l1;
        j_l1 = j_next; n_l1 = n_next;
    }
    return atan2(j_l1, n_l1);
}

/**
 * @brief Penetrability for neutrons (eta = 0).
 *
 * P_l = k*a / (j_l^2(k*a) + n_l^2(k*a))
 *
 * L8: Penetrability factor — key R-matrix quantity.
 */
double penetrability_factor(double k, double a, int l, double eta)
{
    if (k <= 0.0 || a <= 0.0) return 0.0;
    double x = k * a;

    if (eta > 0.0) {
        /* For charged particles, use Coulomb wave functions.
         * Approximate for low energy: P_l ~ exp(-2*pi*eta) * ...
         * Simplified: multiply neutron P_l by Gamow factor.
         */
        double P_neutron = penetrability_factor(k, a, l, 0.0);
        double gamow = exp(-2.0 * M_PI * eta);
        return P_neutron * gamow;
    }

    /* Neutron case */
    double jl = (l == 0) ? sin(x)/x : 0.0;
    double nl = (l == 0) ? -cos(x)/x : 0.0;

    if (l == 0) {
        jl = sin(x) / x;
        nl = -cos(x) / x;
    } else if (l == 1) {
        jl = sin(x)/(x*x) - cos(x)/x;
        nl = -cos(x)/(x*x) - sin(x)/x;
    } else {
        /* Recurrence for higher l */
        double j0 = sin(x)/x, j1 = sin(x)/(x*x) - cos(x)/x;
        double n0 = -cos(x)/x, n1 = -cos(x)/(x*x) - sin(x)/x;
        for (int ll = 1; ll < l; ll++) {
            double j2 = (2.0*ll + 1.0)/x * j1 - j0;
            double n2 = (2.0*ll + 1.0)/x * n1 - n0;
            j0 = j1; n0 = n1;
            j1 = j2; n1 = n2;
        }
        jl = j1; nl = n1;
    }

    double denom = jl*jl + nl*nl;
    if (denom <= 0.0) return 1.0;
    return x / denom;
}

double shift_factor(double k, double a, int l, double eta)
{
    if (k <= 0.0 || a <= 0.0) return 0.0;
    double x = k * a;

    if (eta > 0.0) {
        /* Charged particle shift: simplify as neutron shift */
        return shift_factor(k, a, l, 0.0);
    }

    /* S_l = (F_l F_l' + G_l G_l') / (F_l^2 + G_l^2) at r=a
     * For neutrons (F=j, G=n): approximate using derivative
     * S_l ~ -l for k*a << 1
     */
    if (x < 0.1) return -(double)l;

    /* Simple approximation: S_l ~ -(l+1) for bound-like states */
    return -(double)(l + 1);
}

/* ============================================================================
 * L8: Nuclear Level Density
 * ============================================================================
 */

double level_density_fermi_gas(double E_x, double a)
{
    if (E_x <= 0.0 || a <= 0.0) return 0.0;

    /* Bethe formula (1936):
     * rho(E_x) = sqrt(pi)/12 * exp(2*sqrt(a*E_x)) / (a^{1/4} * E_x^{5/4})
     */
    double sqrt_aE = sqrt(a * E_x);
    if (sqrt_aE > 350.0) return 1e100;  /* overflow */

    double rho = sqrt(M_PI) / 12.0
               * exp(2.0 * sqrt_aE)
               / (pow(a, 0.25) * pow(E_x, 1.25));
    return rho;
}

double level_density_gilbert_cameron(double E_x, double a, double T,
                                      double E0, double Em)
{
    if (E_x <= 0.0) return 0.0;

    /* Constant temperature at low energies:
     * rho(E_x) = (1/T) * exp((E_x - E0)/T)
     *
     * Fermi gas at high energies:
     * rho(E_x) = exp(2*sqrt(a*(E_x - delta))) / ... 
     *
     * Matching at energy Em.
     */
    double delta = 0.0;  /* pairing gap, can be set via E0 */
    /* Simple composite: */
    if (E_x <= Em) {
        /* Constant temperature form */
        if (T <= 0.0) return 0.0;
        return exp((E_x - E0) / T) / T;
    } else {
        /* Fermi gas at matching point */
        double rho_m = exp((Em - E0) / T) / T;
        if (a <= 0.0) return rho_m;
        double U = E_x - delta;
        if (U <= 0.0) return rho_m;
        double rho_fg = level_density_fermi_gas(U, a);
        /* Scale to match at Em */
        double Um = Em - delta;
        if (Um <= 0.0) return rho_fg;
        double rho_fg_m = level_density_fermi_gas(Um, a);
        if (rho_fg_m <= 0.0) return rho_fg;
        return rho_fg * (rho_m / rho_fg_m);
    }
}

double level_density_spin(double E_x, int J, double a, double sigma)
{
    if (E_x <= 0.0 || a <= 0.0 || sigma <= 0.0) return 0.0;

    double rho_total = level_density_fermi_gas(E_x, a);
    if (rho_total <= 0.0) return 0.0;

    /* Spin distribution: Gaussian
     * rho(E_x, J) = rho_total * (2J+1) / (2*sqrt(2*pi)*sigma^3)
     *             * exp(-J(J+1)/(2*sigma^2))
     */
    double pref = (2.0*J + 1.0) / (2.0 * sqrt(2.0*M_PI) * sigma*sigma*sigma);
    double exponent = -(double)(J*(J+1)) / (2.0 * sigma*sigma);

    if (exponent < -700.0) return 0.0;
    return rho_total * pref * exp(exponent);
}

double spin_cutoff_parameter(double a, double U, int A)
{
    if (a <= 0.0 || U <= 0.0 || A <= 0) return 0.0;

    /* sigma^2 = 0.0888 * sqrt(a*U) * A^{2/3}
     * (rigid-body moment of inertia estimate)
     */
    return sqrt(0.0888 * sqrt(a * U) * pow((double)A, 2.0/3.0));
}

double transmission_coefficient_square_well(double E_cm, double V0, double mu)
{
    if (E_cm <= 0.0 || mu <= 0.0) return 0.0;

    /* T = 4*k*K / (k+K)^2
     * k = sqrt(2*mu*E_cm)/hbar   [outside]
     * K = sqrt(2*mu*(E_cm+V0))/hbar  [inside]
     */
    double k = 0.2187 * sqrt(mu * E_cm);
    double K = 0.2187 * sqrt(mu * (E_cm + V0));

    if (k + K <= 0.0) return 0.0;
    return 4.0 * k * K / ((k + K) * (k + K));
}

/* ============================================================================
 * L6: Canonical Resonance Systems
 * ============================================================================
 */

/**
 * @brief U-238 total cross section in resolved resonance region.
 *
 * For incident neutron energies ~1 eV to ~10 keV, the cross section
 * is dominated by s-wave resonances.
 *
 * L6: 238U resolved resonances — canonical system for neutron cross sections.
 */
double u238_total_xs_resonance(double E_eV, int include_doppler, double T_K)
{
    /* Key U-238 s-wave resonances from ENDF/B-VIII.0
     * Energies in eV, widths in meV.
     */
    static const double E_r[] = {6.67, 20.9, 36.8, 66.15, 80.74,
                                  102.5, 116.9, 145.6, 165.3, 189.7};
    static const double Gn[] = {1.52, 10.2, 32.5, 24.5, 2.14,
                                 71.0, 25.0, 6.5, 3.1, 150.0};
    static const double Gg[] = {23.0, 23.0, 23.0, 23.0, 23.0,
                                 23.0, 23.0, 23.0, 23.0, 23.0};

    const int n_res = 10;
    double sigma = 0.0;
    double E_MeV = E_eV * 1e-6;
    double k = 0.2187 * sqrt(939.0 * 238.0/239.0 * E_MeV);

    for (int i = 0; i < n_res; i++) {
        ResonanceParams res;
        memset(&res, 0, sizeof(res));
        res.E_R = E_r[i] * 1e-6;  /* eV -> MeV */
        /* Gamma_a = neutron width (entrance channel for n-induced reactions) */
        res.Gamma_a = Gn[i] * 1e-9;  /* meV -> MeV */
        res.Gamma_b = Gn[i] * 1e-9;  /* exit elastic */
        res.Gamma_gamma = Gg[i] * 1e-9;
        res.Gamma_total = res.Gamma_a + res.Gamma_gamma;
        res.g_factor = 1.0;  /* for U-238, I=0, neutron s=1/2 -> g=1 */
        res.J = 1;
        res.l = 0;

        double sigma_i;
        if (include_doppler && T_K > 0.0) {
            sigma_i = breit_wigner_doppler(&res, E_MeV, k, T_K, 238);
        } else {
            sigma_i = breit_wigner_single(&res, E_MeV, k);
        }
        sigma += sigma_i;
    }
    return sigma;
}