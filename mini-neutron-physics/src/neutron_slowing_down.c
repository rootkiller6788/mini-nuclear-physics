/* ================================================================
 * neutron_slowing_down.c — Neutron moderation & slowing-down theory
 *
 * Knowledge:
 *   L1: Lethargy, xi, slowing-down density, Fermi age
 *   L2: Moderation process, moderator comparison
 *   L3: Age equation (diffusion in lethargy)
 *   L4: Fermi age theory, age kernel
 *   L5: Multigroup slowing-down, group-to-group scattering
 *   L6: Canonical moderator properties, resonance escape
 *   L7: PWR moderator temperature coefficient
 *
 * References:
 *   Duderstadt & Hamilton §2 (1976)
 *   Lamarsh §3, §6 (2018)
 *   Fermi, "Nuclear Physics" (1950)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_slowing_down.h"
#include "neutron_cross_section.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------- Lethargy ---------- */

double np_lethargy(double energy_eV, double E_max_eV)
{
    /* Lethargy: u = ln(E_max / E)
     *
     * Lethargy increases as neutrons slow down.
     * At birth (E=E_max): u=0.
     * At thermal (E=E_th): u_th = ln(E_max/E_th) ~ 18.2 for fission. */
    if (energy_eV <= 0.0 || E_max_eV <= 0.0) return 0.0;
    return log(E_max_eV / energy_eV);
}

double np_xi_lethargy_gain(double A)
{
    /* Average lethargy gain xi per elastic collision.
     *
     * Exact: xi = 1 + (alpha/(1-alpha))*ln(alpha), alpha = ((A-1)/(A+1))^2
     *
     * Special cases:
     *   A=1 (H):   xi = 1.000  (can lose all energy in one collision)
     *   A=2 (D):   xi = 0.726
     *   A=9 (Be):  xi = 0.209
     *   A=12 (C):  xi = 0.158
     *   A=238 (U): xi = 0.00838
     *
     * Ref: Lamarsh §3.5, Eq 3.31 */
    if (A <= 1.0) return 1.0;
    double alpha = ((A - 1.0) / (A + 1.0));
    alpha *= alpha;
    if (alpha <= 1e-30) return 2.0 / A; /* large A limit */
    return 1.0 + alpha * log(alpha) / (1.0 - alpha);
}

double np_slowing_down_density(double xi, double Sigma_s, double flux_at_E)
{
    /* Slowing-down density q(E):
     * q(E) = xi * Sigma_s * phi(E)
     *
     * Number of neutrons per cm^3 per second crossing energy E
     * from above during slowing down.
     *
     * Ref: Lamarsh §6.4, Eq 6.37 */
    return xi * Sigma_s * flux_at_E;
}

/* ---------- Fermi Age ---------- */

double np_fermi_age(double E_source, double E_thermal,
                    double D_mean, double xi_mean, double Sigma_s_mean)
{
    /* Fermi age to thermal:
     * tau = integral_{E_th}^{E_src} D/(xi*Sigma_s) * dE/E
     *     = D/(xi*Sigma_s) * ln(E_src/E_th)
     *
     * This is the continuous slowing-down model (age theory).
     *
     * tau has units of cm^2 and represents 1/6 of the mean squared
     * distance traveled during moderation.
     *
     * Ref: Lamarsh §6.6, Eq 6.57 */
    if (xi_mean <= 0.0 || Sigma_s_mean <= 0.0 || E_thermal <= 0.0) return 0.0;
    return D_mean / (xi_mean * Sigma_s_mean) * log(E_source / E_thermal);
}

double np_age_kernel_point(double r, double tau, double S)
{
    /* Point source age kernel (infinite medium):
     * q(r, tau) = S / (4*pi*tau)^(3/2) * exp(-r^2/(4*tau))
     *
     * This is a Gaussian in r with variance 2*tau.
     * The mean squared distance from a point source is <r^2> = 6*tau.
     *
     * Ref: Duderstadt §2-V, Eq 2-105 */
    if (tau <= 0.0) return (r < 1e-10) ? S : 0.0; /* delta function */
    double norm = S / pow(4.0 * M_PI * tau, 1.5);
    return norm * exp(-r * r / (4.0 * tau));
}

double np_age_kernel_ring(double r, double z, double r_s, double tau, double S)
{
    /* Ring source age kernel in cylindrical geometry:
     * q(r,z,tau) = S/(8*pi*tau) * exp(-(r^2+r_s^2+z^2)/(4*tau)) *
     *              I0(r*r_s/(2*tau))
     *
     * I0 is the modified Bessel function of first kind, order 0.
     *
     * Ref: Duderstadt §2-V, Eq 2-108 */
    if (tau <= 0.0) return 0.0;
    double factor = S / (8.0 * M_PI * tau);
    double exp_arg = -(r*r + r_s*r_s + z*z) / (4.0 * tau);
    double bessel_arg = r * r_s / (2.0 * tau);

    /* I0 approximation (Abramowitz §9.8) */
    double I0;
    double t = bessel_arg;
    if (t < 3.75) {
        double x = t / 3.75;
        I0 = 1.0 + 3.5156229*x*x + 3.0899424*x*x*x*x
             + 1.2067492*x*x*x*x*x*x + 0.2659732*x*x*x*x*x*x*x*x
             + 0.0360768*pow(x,8) + 0.0045813*pow(x,10);
    } else {
        double x = 3.75 / t;
        I0 = exp(t) / sqrt(t) * (0.39894228 + 0.01328592*x
             + 0.00225319*x*x - 0.00157565*x*x*x
             + 0.00916281*x*x*x*x - 0.02057706*x*x*x*x*x
             + 0.02635537*x*x*x*x*x*x - 0.01647633*pow(x,7)
             + 0.00392377*pow(x,8));
    }

    return factor * exp(exp_arg) * I0;
}

/* ---------- Moderator Database ---------- */

double np_moderator_age(np_moderator_type_t mod)
{
    /* Fermi age to indium resonance (1.46 eV) for common moderators.
     *
     * Values from Lamarsh Table 6.5 and Duderstadt:
     *   H2O:     27 cm^2 (tight lattice) ~ 33 cm^2 (loose)
     *   D2O:     131 cm^2
     *   Graphite: 368 cm^2
     *   Be:       102 cm^2
     *   BeO:      105 cm^2
     *   ZrH2:     50 cm^2 (estimated)
     */
    switch (mod) {
    case NP_MOD_H2O:      return 27.0;
    case NP_MOD_D2O:      return 131.0;
    case NP_MOD_GRAPHITE: return 368.0;
    case NP_MOD_BERYLLIUM: return 102.0;
    case NP_MOD_BEO:      return 105.0;
    case NP_MOD_ZRH2:     return 50.0;
    default:              return 0.0;
    }
}

/* ---------- Resonance Escape ---------- */

double np_resonance_escape_homogeneous(double N_absorber, double I_eff,
                                       double xi, double Sigma_p)
{
    /* Homogeneous resonance escape probability (Wigner):
     * p = exp(-N_a * I_eff / (xi * Sigma_p))
     *
     * Derived from slowing-down equation assuming narrow
     * resonances in a homogeneous mixture of absorber and moderator.
     *
     * Ref: Lamarsh §6.7, Eq 6.71 */
    if (xi <= 0.0 || Sigma_p <= 0.0) return 0.0;
    double arg = -N_absorber * I_eff * NP_BARN_TO_CM2 / (xi * Sigma_p);
    return exp(arg);
}

double np_resonance_escape_heterogeneous(double N_U238, double I_eff,
                                         double xi, double Sigma_s_mod,
                                         double Vf_over_Vc)
{
    /* Heterogeneous resonance escape for fuel pins in moderator.
     *
     * The effective cross section seen by neutrons is reduced
     * by the ratio of fuel to cell volume: a neutron in the
     * moderator is less likely to interact with U-238.
     *
     * p = exp(-Vf/Vc * N_U238 * I_eff / (xi * Sigma_s_mod))
     *
     * Ref: Lamarsh §6.7 */
    if (xi <= 0.0 || Sigma_s_mod <= 0.0) return 0.0;
    double effective_N = N_U238 * Vf_over_Vc;
    double arg = -effective_N * I_eff * NP_BARN_TO_CM2 / (xi * Sigma_s_mod);
    return exp(arg);
}

/* ---------- Multigroup Scattering Matrix ---------- */

void np_build_scattering_matrix(int G, const double* group_boundaries,
                                const double* Sigma_s_cont, double xi,
                                double* scat_matrix_out)
{
    /* Build energy group-to-group scattering matrix.
     *
     * Uses the consistent-P approximation:
     * - Down-scattering probability from group g'' to g (g'' > g):
     *   P(g''->g) = delta_u_g / (xi * (g'' - g))
     *   if g'' > g (neutrons lose energy, u increases)
     * - Self-scattering: P(g''->g'') = 1 - sum_{g<g''} P(g''->g)
     *
     * The scattering matrix is:
     *   Sigma_s(g''->g) = Sigma_s(g'') * P(g''->g)
     *
     * This is a simplified model; full ENDF processing uses
     * detailed scattering kernels.
     *
     * Ref: Duderstadt §5-II, Lewis & Miller §5
     *
     * @param G Number of groups (g=0 is fastest, g=G-1 is thermal)
     * @param group_boundaries Energies [eV] of group boundaries, size G+1
     *                         (from high E at [0] to low E at [G])
     * @param Sigma_s_cont Scattering XS at each group midpoint, size G
     * @param xi Average lethargy gain per collision
     * @param scat_matrix_out GxG scattering matrix (row-major, from g_src to g_dest)
     */
    if (G <= 0 || !group_boundaries || !scat_matrix_out) return;

    memset(scat_matrix_out, 0, G * G * sizeof(double));

    /* Compute group widths in lethargy */
    double* du = (double*)malloc(G * sizeof(double));
    for (int g = 0; g < G; g++) {
        double E_U = group_boundaries[g];     /* upper energy */
        double E_L = group_boundaries[g + 1]; /* lower energy */
        du[g] = log(E_U / E_L);
    }

    /* Build down-scattering probabilities */
    for (int g_src = 0; g_src < G; g_src++) {
        double total_prob = 0.0;
        for (int g_dest = g_src + 1; g_dest < G; g_dest++) {
            /* Average number of collisions to cross this group gap */
            double du_gap = 0.0;
            for (int g_mid = g_src; g_mid < g_dest; g_mid++)
                du_gap += du[g_mid];
            double n_coll = du_gap / xi;
            /* Probability of landing in group g_dest */
            double prob = du[g_dest] / (xi * (g_dest - g_src));
            if (prob > 1.0) prob = 1.0;
            scat_matrix_out[g_src * G + g_dest] = Sigma_s_cont[g_src] * prob;
            total_prob += prob;
        }
        /* Self-scattering: remain in same group */
        if (total_prob < 1.0) {
            scat_matrix_out[g_src * G + g_src] = Sigma_s_cont[g_src]
                                                 * (1.0 - total_prob);
        }
    }

    free(du);
}
