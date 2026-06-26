/* example_sphere_critical.c - Spherical critical mass calculation
 *
 * Demonstrates:
 *   1. Bare spherical reactor criticality
 *   2. Critical mass for U-235 and Pu-239 systems
 *   3. Reflector savings
 *   4. Comparison with historical data
 *
 * L6: Canonical spherical reactor problem
 * L4: Critical equation
 */

#include <stdio.h>
#include <math.h>
#include "../include/neutron_physics.h"
#include "../include/neutron_cross_section.h"
#include "../include/neutron_diffusion.h"
#include "../include/neutron_criticality.h"
#include "../include/neutron_slowing_down.h"

int main(void)
{
    printf("=== Spherical Reactor Critical Mass ===\n\n");

    /* --- Bare U-235 metal sphere --- */
    printf("--- Case 1: Bare U-235 metal sphere ---\n");

    double rho_U = 19.1;    /* g/cm^3 */
    double M_U = 235.0;     /* g/mol */
    double N_U = np_atom_density(rho_U, M_U);
    double sigma_f = 582.6; /* barns (avg) */
    double sigma_a = 98.8 + 582.6;
    double sigma_el = 10.49;
    double sigma_s = 10.49; /* roughly elastic */
    double nu = 2.44;

    double Sigma_f = np_macroscopic_xs(N_U, sigma_f);
    double Sigma_a = np_macroscopic_xs(N_U, sigma_a);
    double Sigma_s = np_macroscopic_xs(N_U, sigma_s);
    double Sigma_t = Sigma_a + Sigma_s;
    double Sigma_tr = Sigma_t - 2.0/(3.0*235.0) * Sigma_s;

    double D = np_diffusion_coeff_from_transport(Sigma_tr);
    double L2 = D / Sigma_a;
    double k_inf = nu * Sigma_f / Sigma_a;

    printf("  N(U-235):       %.3e atoms/cm^3\n", N_U);
    printf("  Sigma_f:        %.5f cm^-1\n", Sigma_f);
    printf("  Sigma_a:        %.5f cm^-1\n", Sigma_a);
    printf("  D:              %.4f cm\n", D);
    printf("  L:              %.2f cm\n", sqrt(L2));
    printf("  k_inf:          %.4f\n", k_inf);

    double d_ext = 0.7104 / Sigma_tr;
    double Bm2 = (k_inf - 1.0) / L2;

    printf("  Extrap distance: %.3f cm\n", d_ext);
    printf("  Bm^2:           %.6f cm^-2\n", Bm2);

    np_geometry_dims_t geom;
    geom.geom = NP_GEOM_SPHERE;
    geom.R = 10.0; /* initial guess */

    double R_crit = M_PI / sqrt(Bm2);
    double R_phys = R_crit - d_ext;
    double M_crit = np_critical_mass_sphere(rho_U, R_phys);

    printf("  R_crit(extrap): %.2f cm\n", R_crit);
    printf("  R_crit(phys):   %.2f cm\n", R_phys);
    printf("  Critical mass:  %.1f kg\n", M_crit / 1000.0);

    printf("\n  Historical note:\n");
    printf("  Actual bare U-235 critical mass ~ 48-52 kg.\n");
    printf("  Our one-group diffusion estimate is approximate.\n");

    /* --- Pu-239 sphere comparison --- */
    printf("\n--- Case 2: Bare Pu-239 (delta-phase) metal sphere ---\n");

    double rho_Pu = 15.8;
    double M_Pu = 239.0;
    double N_Pu = np_atom_density(rho_Pu, M_Pu);
    double sigma_f_pu = 748.1;
    double sigma_a_pu = 269.3 + 748.1;
    double sigma_el_pu = 7.80;
    double nu_pu = 2.89;

    Sigma_f = np_macroscopic_xs(N_Pu, sigma_f_pu);
    Sigma_a = np_macroscopic_xs(N_Pu, sigma_a_pu);
    Sigma_s = np_macroscopic_xs(N_Pu, sigma_el_pu);
    Sigma_t = Sigma_a + Sigma_s;
    Sigma_tr = Sigma_t - 2.0/(3.0*239.0) * Sigma_s;

    D = np_diffusion_coeff_from_transport(Sigma_tr);
    L2 = D / Sigma_a;
    k_inf = nu_pu * Sigma_f / Sigma_a;
    d_ext = 0.7104 / Sigma_tr;
    Bm2 = (k_inf - 1.0) / L2;

    R_crit = M_PI / sqrt(Bm2);
    R_phys = R_crit - d_ext;
    M_crit = np_critical_mass_sphere(rho_Pu, R_phys);

    printf("  k_inf (Pu-239): %.4f\n", k_inf);
    printf("  R_crit(phys):   %.2f cm\n", R_phys);
    printf("  Critical mass:  %.1f kg\n", M_crit / 1000.0);

    printf("\n  Historical note:\n");
    printf("  Actual bare Pu-239 critical mass ~ 10 kg (alpha-phase).\n");
    printf("  The Manhattan Project's Trinity device used ~6 kg.\n");

    /* --- Reflector effect --- */
    printf("\n--- Case 3: U-235 sphere with Be reflector ---\n");

    double D_refl = 0.5;
    double L_refl = 24.0;
    double R_refl_thick = 10.0;

    double delta_refl = np_reflector_savings_sphere(D, D_refl, L_refl, R_refl_thick);
    double R_with_refl = R_phys - delta_refl;
    double M_with_refl = np_critical_mass_sphere(rho_U, R_with_refl);

    printf("  Reflector savings: %.2f cm\n", delta_refl);
    printf("  Core radius with reflector: %.2f cm\n", R_with_refl);
    printf("  Critical mass with reflector: %.1f kg\n", M_with_refl / 1000.0);
    printf("  Mass reduction: %.0f%%\n",
           100.0 * (1.0 - M_with_refl / M_crit * rho_U / rho_U));

    printf("\n=== Spherical criticality complete ===\n");
    return 0;
}
