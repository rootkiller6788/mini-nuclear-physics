/* example_fukushima.c - Fukushima Daiichi Unit 1 SCRAM simulation
 *
 * L7: Nuclear reactor safety application
 * Ref: INPO 11-005, NAS Fukushima Report (2014)
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/neutron_physics.h"
#include "../include/neutron_kinetics.h"
#include "../include/neutron_criticality.h"

int main(void)
{
    printf("=== Fukushima Daiichi Unit 1 SCRAM Simulation ===\n");
    printf("Reference: INPO 11-005, NAS Fukushima Report\n\n");

    double thermal_power = 1380.0;
    double Lambda = 5e-5;

    np_delayed_neutron_t dn;
    np_delayed_neutron_init("U-235", &dn);

    printf("Fukushima Daiichi Unit 1 parameters:\n");
    printf("  Type:              BWR/3, Mark I\n");
    printf("  Thermal power:     %.0f MW\n", thermal_power);
    printf("  Generation time:   %.1e s\n", Lambda);
    printf("  Beta effective:    %.6f (%.0f pcm)\n\n",
           dn.beta_effective, dn.beta_effective * 1e5);

    np_kinetics_state_t state;
    memset(&state, 0, sizeof(state));
    state.neutron_density = 1.0;
    state.num_precursor_groups = 6;
    state.generation_time = Lambda;
    state.reactivity = 0.0;

    for (int i = 0; i < 6; i++)
        state.precursor_density[i] = dn.beta_i[i] / (dn.lambda_i[i] * Lambda);

    printf("Initial condition: critical reactor at rated power.\n\n");
    printf("Sequence of events:\n");
    printf("  t=0.00s  Earthquake detected.\n");
    printf("  t=1.00s  Automatic SCRAM initiated.\n");
    printf("  t=3.00s  All control rods fully inserted.\n\n");

    double rho_scram = -0.05;
    double tau_scram = 2.0;

    printf("Power evolution during SCRAM:\n");
    printf("  t [s]        P/P0        rho [pcm]    state\n");

    double t = 0.0;

    while (t < 60.0) {
        double rho_t;
        if (t < 1.0) rho_t = 0.0;
        else if (t < 8.0) {
            double t_rod = t - 1.0;
            rho_t = rho_scram * (1.0 - exp(-t_rod / tau_scram));
        } else {
            rho_t = rho_scram;
        }

        double dt;
        if (t < 1.0) dt = 0.1;
        else if (t < 3.0) dt = 0.01;
        else if (t < 10.0) dt = 0.05;
        else dt = 0.5;

        np_point_kinetics_step(&state, rho_t, Lambda, &dn, dt);
        t += dt;

        if (t < 1.5 || (t > 2.9 && t < 3.1) || (t > 9.9 && t < 10.1) || (t > 59.9)) {
            const char* state_str;
            if (state.neutron_density > 0.5) state_str = "rated power";
            else if (state.neutron_density > 0.1) state_str = "power decaying";
            else state_str = "shutdown";
            printf("  %8.2f   %10.6f   %8.0f      %s\n",
                   t, state.neutron_density, rho_t * 1e5, state_str);
        }
    }

    printf("\n--- After 60 seconds ---\n");
    printf("  Power level:       %.2e of rated\n", state.neutron_density);
    printf("  Decay heat:        ~7%% of rated = %.0f MW\n", 0.07 * thermal_power);
    printf("\nKey insight from Fukushima:\n");
    printf("  SCRAM worked correctly - fission chain reaction stopped.\n");
    printf("  BUT: decay heat (~100 MW after shutdown for 1380 MW reactor)\n");
    printf("       requires continuous cooling. Station blackout led to\n");
    printf("       loss of cooling => core melt.\n");
    printf("  This was NOT a nuclear criticality accident.\n");
    printf("  It was a decay heat removal failure.\n\n");

    printf("=== Fukushima SCRAM simulation complete ===\n");
    return 0;
}
