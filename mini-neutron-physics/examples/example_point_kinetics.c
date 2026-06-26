/* example_point_kinetics.c — Point kinetics transient simulation
 *
 * Demonstrates:
 *   1. Setting up delayed neutron data
 *   2. Step reactivity insertion (subcritical, supercritical scenarios)
 *   3. Inhour equation solution
 *   4. Reactor period calculation
 *   5. Power transient analysis
 *
 * L6: Point kinetics canonical problem
 * L7: Reactivity insertion accident (safety analysis)
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/neutron_physics.h"
#include "../include/neutron_kinetics.h"

/* Callback for time-dependent reactivity */
static double reactivity_ramp(double t, void* data)
{
    double* params = (double*)data;
    double rho_max = params[0];
    double tau = params[1];
    return rho_max * (1.0 - exp(-t / tau));
}

int main(void)
{
    printf("=== Point Kinetics Transient Analysis ===\n\n");

    /* --- Setup: U-235 thermal reactor --- */
    np_delayed_neutron_t dn;
    np_delayed_neutron_init("U-235", &dn);

    printf("Delayed neutron data (U-235, 6-group Keepin):\n");
    printf("  Group  beta_i     lambda_i [1/s]\n");
    for (int i = 0; i < dn.num_groups; i++) {
        printf("  %d      %.6f   %.4f\n", i+1, dn.beta_i[i], dn.lambda_i[i]);
    }
    printf("  Beta_eff = %.6f (%.0f pcm)\n",
           dn.beta_effective, dn.beta_effective * 1e5);
    printf("  Mean lambda = %.4f s^-1\n", dn.mean_lambda);

    /* --- Reactor period vs reactivity --- */
    printf("\n=== Asymptotic Period vs Reactivity ===\n");
    printf("  rho [pcm]   rho [$]       T [s]          regime\n");

    double Lambda = 1e-4; /* PWR generation time */
    double rho_values[] = {10, 50, 100, 200, 500, 650};
    for (int i = 0; i < 6; i++) {
        double rho = rho_values[i] * NP_PCM;
        double rho_dollar = np_reactivity_dollars(rho, dn.beta_effective);
        double omega;
        int ok = np_inhour_solve(rho, &dn, Lambda, &omega);
        double T = ok == 0 ? np_reactor_period(omega) : NAN;

        const char* regime;
        if (rho <= 0) regime = "subcritical";
        else if (rho < dn.beta_effective) regime = "delayed-supercritical";
        else if (fabs(rho - dn.beta_effective) < 1e-8) regime = "prompt-critical";
        else regime = "prompt-supercritical";

        printf("  %8.0f     %7.3f    %12.2f     %s\n",
               rho_values[i], rho_dollar, T, regime);
    }

    /* --- Step reactivity insertion simulation --- */
    printf("\n=== Step Reactivity Insertion ===\n");

    np_kinetics_state_t state;
    memset(&state, 0, sizeof(state));
    state.neutron_density = 1.0;
    state.num_precursor_groups = dn.num_groups;
    state.generation_time = Lambda;

    /* Equilibrium precursors */
    double beta = dn.beta_effective;
    for (int i = 0; i < 6; i++)
        state.precursor_density[i] = dn.beta_i[i] /
                                     (dn.lambda_i[i] * Lambda);

    /* Case 1: 100 pcm step (delayed supercritical — slow rise) */
    printf("\nCase 1: +100 pcm (17% of 1 dollar) — slow transient\n");
    printf("  t [s]        P/P0\n");
    memset(&state.precursor_density, 0, sizeof(state.precursor_density));
    state.neutron_density = 1.0;
    state.reactivity = 0.0;
    for (int i = 0; i < 6; i++)
        state.precursor_density[i] = dn.beta_i[i] / (dn.lambda_i[i] * Lambda);

    for (int step = 0; step <= 20; step++) {
        double t_print = step * 5.0;
        /* Simulate to this time */
        double rho = 100.0 * NP_PCM; /* constant 100 pcm */
        int steps = np_point_kinetics_step(&state, rho, Lambda, &dn, 5.0);
        printf("  %6.1f     %.4f\n",
               t_print + 5.0, state.neutron_density);
    }

    /* Case 2: 700 pcm step (above prompt critical — very fast) */
    printf("\nCase 2: +700 pcm (>1 dollar) — prompt supercritical!\n");
    printf("  t [s]        P/P0\n");
    memset(&state, 0, sizeof(state));
    state.neutron_density = 1.0;
    state.reactivity = 0.0;
    for (int i = 0; i < 6; i++)
        state.precursor_density[i] = dn.beta_i[i] / (dn.lambda_i[i] * Lambda);

    double rho_pc = 700.0 * NP_PCM;
    for (int step = 0; step <= 10; step++) {
        double dt = 0.01; /* smaller steps for prompt critical */
        double t = step * dt;
        np_point_kinetics_step(&state, rho_pc, Lambda, &dn, dt);
        printf("  %8.3f   %10.2f\n", t + dt, state.neutron_density);
    }

    printf("\n=== End-to-end point kinetics complete ===\n");
    return 0;
}
