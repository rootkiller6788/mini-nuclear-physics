/* example_four_factor.c - Four-factor formula analysis for PWR
 *
 * Demonstrates:
 *   1. Computing each four-factor component
 *   2. Sensitivity of k_inf to each factor
 *   3. Fuel enrichment effect on k_inf
 *   4. Neutron life cycle in a thermal reactor
 *
 * L2: Neutron life cycle
 * L4: Four-factor formula
 * L6: Canonical PWR fuel analysis
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/neutron_physics.h"
#include "../include/neutron_cross_section.h"
#include "../include/neutron_criticality.h"
#include "../include/neutron_slowing_down.h"

int main(void)
{
    printf("=== Four-Factor Formula Analysis ===\n\n");

    printf("The neutron life cycle in a thermal reactor:\n");
    printf("  k_eff = eta * epsilon * p * f * P_fnl * P_tnl\n\n");
    printf("  eta     = reproduction factor (neutrons per absorption in fuel)\n");
    printf("  epsilon = fast fission factor\n");
    printf("  p       = resonance escape probability\n");
    printf("  f       = thermal utilization\n");
    printf("  P_fnl   = fast non-leakage probability\n");
    printf("  P_tnl   = thermal non-leakage probability\n\n");

    /* --- Typical PWR values --- */
    double eta_arr[] = {1.65, 2.0, 2.2};
    double eps_arr[] = {1.04, 1.06, 1.08};
    double p_arr[]   = {0.75, 0.87, 0.95};
    double f_arr[]   = {0.70, 0.89, 0.95};

    printf("=== Parameter Sensitivity ===\n");
    printf("Base values: eta=%.2f, eps=%.2f, p=%.2f, f=%.2f\n",
           eta_arr[1], eps_arr[1], p_arr[1], f_arr[1]);

    double k_base = eta_arr[1] * eps_arr[1] * p_arr[1] * f_arr[1];
    printf("Base k_inf = %.4f\n\n", k_base);

    printf("Sensitivity to each factor (+/- variation):\n");
    printf("  Factor   low     k_inf_low   high    k_inf_high   delta_k/k\n");

    for (int fac = 0; fac < 4; fac++) {
        const char* names[] = {"eta", "eps", "p  ", "f  "};
        double low, base, high;
        if (fac == 0) { low = eta_arr[0]; base = eta_arr[1]; high = eta_arr[2]; }
        if (fac == 1) { low = eps_arr[0]; base = eps_arr[1]; high = eps_arr[2]; }
        if (fac == 2) { low = p_arr[0];   base = p_arr[1];   high = p_arr[2]; }
        if (fac == 3) { low = f_arr[0];   base = f_arr[1];   high = f_arr[2]; }

        double k_low  = eta_arr[1] * eps_arr[1] * p_arr[1] * f_arr[1];
        double k_high = eta_arr[1] * eps_arr[1] * p_arr[1] * f_arr[1];

        if (fac == 0) { k_low = low * eps_arr[1]*p_arr[1]*f_arr[1]; k_high = high * eps_arr[1]*p_arr[1]*f_arr[1]; }
        if (fac == 1) { k_low = eta_arr[1] * low * p_arr[1]*f_arr[1]; k_high = eta_arr[1] * high * p_arr[1]*f_arr[1]; }
        if (fac == 2) { k_low = eta_arr[1]*eps_arr[1] * low * f_arr[1]; k_high = eta_arr[1]*eps_arr[1] * high * f_arr[1]; }
        if (fac == 3) { k_low = eta_arr[1]*eps_arr[1]*p_arr[1] * low; k_high = eta_arr[1]*eps_arr[1]*p_arr[1] * high; }

        double sens = (k_high - k_low) / k_base;
        printf("  %s     %.2f    %.4f      %.2f    %.4f      %.3f\n",
               names[fac], low, k_low, high, k_high, sens);
    }

    /* --- Enrichment effect on k_inf --- */
    printf("\n=== Enrichment vs k_inf ===\n");
    printf("Using one-group model with H2O moderator.\n\n");

    double Sigma_f_base = 5.0; /* rough one-group fission XS per unit enrichment */
    double Sigma_a_base = 6.0; /* rough one-group absorption XS */

    printf("  Enrichment   Sigma_f     k_inf      Status\n");

    for (int e = 0; e <= 10; e++) {
        double enrich = e * 0.01;
        if (e == 0) enrich = 0.007; /* natural uranium */
        if (e == 1) enrich = 0.02;
        if (e > 1) enrich = 0.01 * e;

        double Sigma_f = Sigma_f_base * enrich / 0.03; /* scale with enrichment */
        double Sigma_a = Sigma_a_base * enrich / 0.03;
        double nu = 2.44;
        double k_inf = nu * Sigma_f / (Sigma_a + 0.05); /* +moderator absorption */

        const char* status;
        if (k_inf < 0.8) status = "deeply subcritical";
        else if (k_inf < 1.0) status = "subcritical";
        else if (k_inf < 1.3) status = "slightly supercrit";
        else status = "very supercritical";

        printf("  %.1f%%         %.4f      %.4f     %s\n",
               enrich * 100, Sigma_f, k_inf, status);
    }

    /* --- Summary --- */
    printf("\n=== Life Cycle Summary ===\n");
    printf("100 fast neutrons from fission\n");

    double eps = 1.04;
    double p = 0.87;
    double f = 0.89;
    double P_fnl = 0.98;
    double P_tnl = 0.99;

    double n_fast_after_ff = 100.0 * eps;
    double n_leak_fast = n_fast_after_ff * (1.0 - P_fnl);
    double n_enter_resonance = n_fast_after_ff * P_fnl;
    double n_escape_resonance = n_enter_resonance * p;
    double n_thermal = n_escape_resonance;
    double n_leak_thermal = n_thermal * (1.0 - P_tnl);
    double n_absorb_in_fuel = n_thermal * P_tnl * f;
    double neutrons_produced = n_absorb_in_fuel * 1.65;

    printf("  After fast fission:        %.1f\n", n_fast_after_ff);
    printf("  Fast leakage:              %.1f\n", n_leak_fast);
    printf("  Enter resonance region:    %.1f\n", n_enter_resonance);
    printf("  Escape resonance:          %.1f\n", n_escape_resonance);
    printf("  Reach thermal:             %.1f\n", n_thermal);
    printf("  Thermal leakage:           %.1f\n", n_leak_thermal);
    printf("  Absorb in fuel:            %.1f\n", n_absorb_in_fuel);
    printf("  New fission neutrons:      %.1f\n", neutrons_produced);
    printf("  k_eff = %.1f / 100 = %.4f\n", neutrons_produced, neutrons_produced/100.0);

    printf("\n=== Four-factor analysis complete ===\n");
    return 0;
}
