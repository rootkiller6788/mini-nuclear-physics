/* example_slab_critical.c — Critical slab reactor calculation
 *
 * Demonstrates:
 *   1. Setting up fuel and moderator materials
 *   2. Computing four-factor formula
 *   3. Solving one-group and two-group critical equations
 *   4. Finding critical dimensions
 *   5. Computing flux shape
 *
 * L6: Canonical slab reactor problem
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
    printf("=== Bare Slab Reactor Criticality ===\n\n");

    /* --- Step 1: Define materials --- */
    /* UO2 fuel with 3% enrichment + light water moderator */
    double enrichment = 0.03;
    double fuel_density = 10.4;  /* g/cm^3 */
    double M_fuel = 270.0;       /* g/mol average */

    double N_fuel = np_atom_density(fuel_density, M_fuel);
    double N_U235 = N_fuel * enrichment;
    double N_U238 = N_fuel * (1.0 - enrichment);

    printf("Step 1 — Material properties:\n");
    printf("  UO2 density: %.1f g/cm^3\n", fuel_density);
    printf("  Enrichment:  %.1f%%\n", enrichment * 100);
    printf("  N(U-235):    %.3e atoms/cm^3\n", N_U235);
    printf("  N(U-238):    %.3e atoms/cm^3\n", N_U238);

    /* --- Step 2: Cross sections --- */
    /* Macroscopic thermal cross sections */
    double sigma_f25 = 582.6;   /* barns */
    double sigma_a25 = 98.8 + 582.6;  /* capture + fission */
    double sigma_a28 = 2.683;   /* barns (capture only) */

    double Sigma_f = np_macroscopic_xs(N_U235, sigma_f25);
    double Sigma_a = np_macroscopic_xs(N_U235, sigma_a25)
                   + np_macroscopic_xs(N_U238, sigma_a28);
    /* Moderator: H2O scattering ~ 3 cm^-1, absorption ~ 0.022 cm^-1 */
    double Sigma_s_mod = 3.0;
    double Sigma_a_mod = 0.022;

    /* Diffusion coefficient (homogenized) */
    double Sigma_tr = Sigma_a + Sigma_a_mod + Sigma_s_mod * (1.0 - 2.0/3.0);
    double D = np_diffusion_coeff_from_transport(Sigma_tr);
    double L2 = D / (Sigma_a + Sigma_a_mod);

    printf("\nStep 2 — Homogenized one-group constants:\n");
    printf("  Sigma_f:    %.5f cm^-1\n", Sigma_f);
    printf("  Sigma_a:    %.5f cm^-1\n", Sigma_a);
    printf("  D:          %.4f cm\n", D);
    printf("  L^2:        %.2f cm^2\n", L2);
    printf("  L:          %.2f cm\n", sqrt(L2));

    /* --- Step 3: Multiplication factor --- */
    double nu = 2.44;
    double k_inf = nu * Sigma_f / (Sigma_a + Sigma_a_mod);
    printf("\nStep 3 — Infinite multiplication factor:\n");
    printf("  k_inf = nu*Sigma_f / Sigma_a = %.4f\n", k_inf);

    if (k_inf <= 1.0) {
        printf("  WARNING: k_inf < 1, system cannot go critical!\n");
    } else {
        printf("  System is supercritical in infinite medium.\n");
    }

    /* --- Step 4: Critical size search --- */
    double a_test[10];
    double k_test[10];
    printf("\nStep 4 — Critical slab thickness search:\n");
    printf("  %-10s  %-10s  %-10s\n", "a [cm]", "B^2 [cm^-2]", "k_eff");

    for (int i = 0; i < 5; i++) {
        a_test[i] = 20.0 + i * 40.0;
        np_geometry_dims_t geom;
        geom.geom = NP_GEOM_INFINITE_SLAB;
        geom.a = a_test[i];

        double d_ext = 0.7104 * (1.0 / Sigma_tr);
        double Bg2 = np_geometric_buckling(&geom, d_ext);
        k_test[i] = np_keff_1g(k_inf, L2, Bg2);
        printf("  %10.1f  %10.6f  %10.6f\n", a_test[i], Bg2, k_test[i]);
    }

    /* --- Step 5: Critical thickness --- */
    double Bm2 = np_material_buckling_1g(k_inf, L2);
    double d_ext = 0.7104 * (1.0 / Sigma_tr);
    double a_crit = M_PI / sqrt(Bm2) - 2.0 * d_ext;

    printf("\nStep 5 — Critical condition:\n");
    printf("  Material buckling Bm^2 = %.6f cm^-2\n", Bm2);
    printf("  Extrapolation distance = %.3f cm\n", d_ext);
    printf("  Critical slab thickness = %.1f cm\n", a_crit);

    /* --- Step 6: Flux shape --- */
    if (a_crit > 0) {
        int n_pts = 21;
        double x[21], phi[21];
        double source = 1.0;
        for (int i = 0; i < n_pts; i++)
            x[i] = a_crit * i / (n_pts - 1);

        np_diffusion_slab_1g(D, Sigma_a, source, a_crit, d_ext,
                             n_pts, x, phi);

        printf("\nStep 6 — Critical flux shape:\n");
        printf("  x [cm]        phi(x)/phi_max\n");
        for (int i = 0; i < n_pts; i += 2) {
            printf("  %8.2f     %.6f\n", x[i], phi[i]);
        }
    }

    printf("\n=== End-to-end slab criticality complete ===\n");
    return 0;
}
