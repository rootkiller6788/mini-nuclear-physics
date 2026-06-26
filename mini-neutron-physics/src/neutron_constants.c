/* ================================================================
 * neutron_constants.c — Physical constants & material database
 *
 * Knowledge:
 *   L1: Physical constants, thermal cross section database
 *   L2: Material composition and macroscopic cross sections
 *   L6: Canonical nuclear data for common isotopes
 *
 * References:
 *   Mughabghab, "Atlas of Neutron Resonances" (2018)
 *   ENDF/B-VIII.0 (2018)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_cross_section.h"
#include <string.h>
#include <stdio.h>

/* ================================================================
 * Core physical functions
 * ================================================================ */

double np_xs_1v(double sigma_thermal, double energy_eV)
{
    /* sigma(E) = sigma_0 * sqrt(E0/E)
     * Valid for most absorption cross sections below ~1 eV.
     * Ref: Lamarsh §3.3, Eq 3.28 */
    if (energy_eV <= 0.0) return sigma_thermal; /* guard */
    return sigma_thermal * sqrt(NP_THERMAL_ENERGY / energy_eV);
}

double np_atom_density(double density, double atomic_mass)
{
    /* N = rho * N_A / A
     * rho [g/cm^3], A [g/mol], N_A [atoms/mol]
     * Returns N [atoms/cm^3] */
    if (atomic_mass <= 0.0) return 0.0;
    return density * NP_AVOGADRO / atomic_mass;
}

double np_macroscopic_xs(double atom_density, double sigma_barns)
{
    /* Sigma = N * sigma
     * sigma in barns (1 barn = 1e-24 cm^2) */
    return atom_density * sigma_barns * NP_BARN_TO_CM2;
}

double np_mean_free_path(double Sigma)
{
    /* lambda = 1/Sigma [cm]
     * Distance between successive interactions */
    if (Sigma <= 0.0) return 1.0 / 1e-20; /* effectively infinite */
    return 1.0 / Sigma;
}

double np_diffusion_coeff_from_transport(double Sigma_tr)
{
    /* D = 1/(3*Sigma_tr) [cm]
     * Transport-corrected diffusion coefficient.
     * Ref: Duderstadt Eq 4-45 */
    if (Sigma_tr <= 0.0) return 0.0;
    return 1.0 / (3.0 * Sigma_tr);
}

double np_neutron_speed(double energy_eV)
{
    /* v = sqrt(2*E/m_n)
     * E in eV, convert to J: E_J = E * 1.602e-19 J/eV
     * m_n = 1.6749e-27 kg
     * v_cm_s = sqrt(2*E_J/m_n) * 100 cm/m */
    if (energy_eV <= 0.0) return 0.0;
    double E_J = energy_eV * NP_EV_TO_J;
    return sqrt(2.0 * E_J / NP_M_N) * 100.0; /* m/s -> cm/s */
}

double np_maxwell_boltzmann(double energy_eV, double temperature_K)
{
    /* Maxwell-Boltzmann distribution for neutrons in thermal equilibrium:
     * f(E) = (2*pi/(pi*kT)^(3/2)) * sqrt(E) * exp(-E/(kT))
     *
     * Normalized so integral_0^inf f(E) dE = 1.
     * Ref: Lamarsh §3.7 */
    if (temperature_K <= 0.0 || energy_eV < 0.0) return 0.0;
    double kT = NP_KB_EV * temperature_K;  /* kT in eV */
    double coeff = 2.0 / sqrt(M_PI) * pow(kT, -1.5);
    return coeff * sqrt(energy_eV) * exp(-energy_eV / kT);
}

double np_flux_weighted_xs(const double* sigma_E, const double* flux_E,
                           int n_energy_points)
{
    /* Flux-weighted group cross section:
     * sigma_group = integral(sigma(E)*phi(E) dE) / integral(phi(E) dE)
     *
     * Trapezoidal rule approximation.
     * L5: Energy group collapsing */
    if (n_energy_points < 2 || !sigma_E || !flux_E) return 0.0;
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n_energy_points - 1; i++) {
        double dE = 1.0; /* assume uniform energy grid */
        double sig_avg = 0.5 * (sigma_E[i] + sigma_E[i+1]);
        double phi_avg = 0.5 * (flux_E[i] + flux_E[i+1]);
        num += sig_avg * phi_avg * dE;
        den += phi_avg * dE;
    }
    if (den <= 0.0) return 0.0;
    return num / den;
}

/* ================================================================
 * Moderation kinematics
 * ================================================================ */

double np_xi_average_lethargy(double A)
{
    /* xi = average lethargy gain per elastic collision
     *
     * Exact formula:
     * xi = 1 + (alpha/(1-alpha)) * ln(alpha)
     * where alpha = ((A-1)/(A+1))^2
     *
     * For A=1 (hydrogen): xi = 1 (all energy can be lost in one collision)
     * For A>>1: xi ~ 2/(A+2/3)
     *
     * Ref: Lamarsh §3.5 */
    if (A <= 1.0) return 1.0; /* hydrogen */
    double alpha = ((A - 1.0) / (A + 1.0));
    alpha = alpha * alpha;
    if (alpha <= 0.0 || alpha >= 1.0) return 2.0 / (A + 2.0/3.0);
    return 1.0 + (alpha / (1.0 - alpha)) * log(alpha);
}

double np_collisions_to_thermal(double E0_eV, double E_th_eV, double A_moderator)
{
    /* Average number of elastic collisions to thermalize:
     * n = ln(E0/E_th) / xi
     *
     * Example: 2 MeV -> 0.0253 eV in H2O (xi~0.92): n ~ 18
     *          2 MeV -> 0.0253 eV in graphite (xi~0.158): n ~ 114
     *
     * Ref: Lamarsh Table 3.2 */
    if (E0_eV <= E_th_eV || A_moderator < 1.0) return 0.0;
    double xi = np_xi_average_lethargy(A_moderator);
    if (xi <= 0.0) return 0.0;
    return log(E0_eV / E_th_eV) / xi;
}

void np_moderator_quality(double xi, double Sigma_s, double Sigma_a,
                          double* power_out, double* ratio_out)
{
    /* Slowing-down power: xi * Sigma_s [cm^-1]
     * Slowing-down ratio: xi * Sigma_s / Sigma_a [dimensionless]
     *
     * H2O: xi*Sigma_s ~ 1.35, ratio ~ 70
     * D2O: xi*Sigma_s ~ 0.18, ratio ~ 2100
     * C:   xi*Sigma_s ~ 0.064, ratio ~ 170
     *
     * Ref: Lamarsh §6.3 */
    if (power_out)  *power_out = xi * Sigma_s;
    if (ratio_out) {
        if (Sigma_a > 0.0)
            *ratio_out = xi * Sigma_s / Sigma_a;
        else
            *ratio_out = 1e10; /* effectively infinite */
    }
}

/* ================================================================
 * Nuclear data library — thermal cross sections (0.0253 eV)
 * ================================================================ */

typedef struct {
    int Z, A;
    double sig_el, sig_inel, sig_cap, sig_fis;
} thermal_xs_entry_t;

static const thermal_xs_entry_t thermal_data[] = {
    /* Z    A     sigma_elastic  sigma_inelastic  sigma_capture  sigma_fission */
    {  1,   1,    20.49,         0.0,              0.3326,        0.0      }, /* H-1  */
    {  1,   2,     3.39,         0.0,              0.000519,      0.0      }, /* H-2  */
    {  5,  10,     2.23,         0.0,            767.0,           0.0      }, /* B-10 */
    {  6,  12,     4.74,         0.0,              0.00353,       0.0      }, /* C-12 */
    {  8,  16,     3.76,         0.0,              0.000190,      0.0      }, /* O-16 */
    { 11,  23,     3.02,         0.0,              0.530,         0.0      }, /* Na-23*/
    { 26,  56,    11.20,         0.0,              2.59,          0.0      }, /* Fe-56*/
    { 40,  90,     6.40,         0.0,              0.185,         0.0      }, /* Zr-90*/
    { 48, 113,     5.40,         0.0,          20600.0,           0.0      }, /* Cd-113*/
    { 54, 135,     4.30,         0.0,          2.65e6,           0.0      }, /* Xe-135*/
    { 62, 149,     4.50,         0.0,          40140.0,           0.0      }, /* Sm-149*/
    { 92, 235,    10.49,         0.0,             98.8,         582.6      }, /* U-235 */
    { 92, 238,     8.90,         0.0,              2.683,         0.0000118},/* U-238 */
    { 94, 239,     7.80,         0.0,            269.3,         748.1      }, /* Pu-239*/
    { 94, 240,     1.54,         0.0,            289.5,           0.056    }, /* Pu-240*/
    { 94, 241,     9.00,         0.0,            363.0,        1012.0      }, /* Pu-241*/
    {  0,   0,     0.0,          0.0,              0.0,           0.0      }  /* sentinel */
};

int np_thermal_xs_lookup(int Z, int A, np_microscopic_xs_t* xs_out)
{
    /* Lookup thermal (0.0253 eV) microscopic cross sections
     * from Mughabghab/ENDF data.
     * Returns 0 on success, -1 if isotope not found. */
    if (!xs_out) return -1;
    for (int i = 0; thermal_data[i].A != 0; i++) {
        if (thermal_data[i].Z == Z && thermal_data[i].A == A) {
            xs_out->sigma_elastic    = thermal_data[i].sig_el;
            xs_out->sigma_inelastic  = thermal_data[i].sig_inel;
            xs_out->sigma_capture    = thermal_data[i].sig_cap;
            xs_out->sigma_fission    = thermal_data[i].sig_fis;
            xs_out->sigma_alpha      = 0.0;
            xs_out->sigma_total      = thermal_data[i].sig_el
                                     + thermal_data[i].sig_inel
                                     + thermal_data[i].sig_cap
                                     + thermal_data[i].sig_fis;
            return 0;
        }
    }
    return -1; /* not found */
}

void np_macro_xs_from_material(const np_material_t* mat,
                               double energy_eV,
                               np_macroscopic_xs_t* xs_out)
{
    /* Compute macroscopic cross sections from material composition.
     * Sums over all nuclides: Sigma = sum(N_i * sigma_i(E))
     * For simplicity uses thermal (0.0253 eV) data with 1/v correction
     * for absorption. Scattering assumed constant below 1 MeV. */
    if (!mat || !xs_out) return;
    memset(xs_out, 0, sizeof(np_macroscopic_xs_t));

    for (int i = 0; i < mat->n_nuclides; i++) {
        np_microscopic_xs_t micro;
        int found = np_thermal_xs_lookup(mat->nuclides[i].Z,
                                         mat->nuclides[i].A, &micro);
        double N = mat->nuclides[i].atom_density;
        if (found < 0) continue; /* skip unknown */

        /* 1/v correction for capture and fission below 1 eV */
        double e_corr = 1.0;
        if (energy_eV > 0.0 && energy_eV < 1.0) {
            e_corr = sqrt(NP_THERMAL_ENERGY / energy_eV);
        } else if (energy_eV >= 1.0) {
            e_corr = sqrt(NP_THERMAL_ENERGY / 1.0); /* cap at 1 eV */
        }

        xs_out->Sigma_scattering += N * (micro.sigma_elastic +
                                        micro.sigma_inelastic) * NP_BARN_TO_CM2;
        xs_out->Sigma_fission   += N * micro.sigma_fission * e_corr * NP_BARN_TO_CM2;
        double abs_cap = N * micro.sigma_capture * e_corr * NP_BARN_TO_CM2;
        xs_out->Sigma_total     += N * (micro.sigma_elastic +
                                        micro.sigma_inelastic) * NP_BARN_TO_CM2
                                 + abs_cap
                                 + N * micro.sigma_fission * e_corr * NP_BARN_TO_CM2;
        xs_out->Sigma_absorption += abs_cap + N * micro.sigma_fission
                                    * e_corr * NP_BARN_TO_CM2;
    }
    xs_out->Sigma_transport = xs_out->Sigma_total; /* isotropic scattering approx */
}

/* ================================================================
 * Fission physics
 * ================================================================ */

double np_nu_bar_U235(double incident_energy_eV)
{
    /* nu_bar for U-235 as function of incident neutron energy.
     * Thermal (0.0253 eV): nu_bar ≈ 2.4355
     * Fast (2 MeV):       nu_bar ≈ 2.64
     * Linear approximation:
     * nu(E) = nu_th + 0.1 * E_MeV
     * Ref: ENDF/B-VIII.0 MF=1 MT=452 */
    double E_MeV = incident_energy_eV * 1e-6;
    if (E_MeV <= 0.0) return 2.4355;
    return 2.4355 + 0.1 * E_MeV;
}

double np_watt_spectrum(double E_MeV, double a_MeV, double b_per_MeV)
{
    /* Watt fission spectrum:
     * chi(E) = C * exp(-E/a) * sinh(sqrt(b*E))
     *
     * For U-235 thermal fission:
     *   a = 0.988 MeV, b = 2.249 MeV^-1
     *
     * Ref: ENDF/B-VIII.0, Watt (1952) */
    if (E_MeV < 0.0 || a_MeV <= 0.0 || b_per_MeV <= 0.0) return 0.0;
    double arg = b_per_MeV * E_MeV;
    double sinh_root;
    if (arg > 700.0) {
        sinh_root = 0.5 * exp(sqrt(arg)); /* avoid overflow in sinh */
    } else {
        sinh_root = sinh(sqrt(arg));
    }
    /* Normalization constant computed approximately */
    double C = 1.0 / (a_MeV * sqrt(M_PI * a_MeV * b_per_MeV / 4.0));
    return C * exp(-E_MeV / a_MeV) * sinh_root;
}

double np_fission_yield_U235(int A)
{
    /* Thermal fission product yield for U-235.
     * Double-humped mass distribution with peaks at A~95 and A~140.
     * Simplified Gaussian sum:
     * Y(A) = 0.06*exp(-(A-140)^2/50) + 0.06*exp(-(A-95)^2/50)
     *        for 70 < A < 170, normalized.
     * 
     * This is a simplified model; real ENDF data has 100+ yield entries.
     * Ref: England & Rider, LA-UR-94-3106 (1994) */
    if (A < 70 || A > 170) return 0.0;
    double y1 = 0.06 * exp(-(A-140.0)*(A-140.0) / 50.0);
    double y2 = 0.06 * exp(-(A-95.0)*(A-95.0) / 50.0);
    double y_valley = 0.002 * exp(-(A-117.5)*(A-117.5) / 100.0);
    return y1 + y2 + y_valley;
}
