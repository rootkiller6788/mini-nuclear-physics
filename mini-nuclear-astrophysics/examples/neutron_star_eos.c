/**
 * neutron_star_eos.c — Neutron Star Equation of State Demo
 *
 * Example: Explore the nuclear equation of state for
 * neutron star matter, compute the mass-radius relation
 * using the TOV equations, and analyze stability.
 *
 * Reference: Lattimer & Prakash (2007), Shapiro & Teukolsky (1983)
 */

#include <math.h>
#include <stdio.h>
#include "nuclear_astro.h"

/* Simple polytropic EOS for TOV integration demo:
 * ε(P) = P/(Γ-1) + ρ_rest for Γ=2 polytrope */
static double polytrope_epsilon(double P) {
    double Gamma = 2.0;
    double K = 100.0; /* MeV·fm^3 polytropic constant */
    if (P <= 0) return 0.0;
    double n = 1.0 / (Gamma - 1.0); /* = 1 for Γ=2 */
    return pow(P / K, 1.0 / Gamma) * (1.0 + P / (K * (Gamma - 1.0)));
}

int main(void) {
    printf("=== Neutron Star Equation of State & Structure ===\n\n");

    /* ---- 1. Nuclear Matter Properties ---- */
    printf("1. Nuclear Matter Properties at Saturation:\n");
    double n0 = nuclear_saturation_density();
    double rho0 = nuclear_saturation_mass_density();
    double K0 = nuclear_incompressibility();
    double S0 = symmetry_energy_at_saturation();
    double L = symmetry_energy_slope();

    printf("   Saturation density n0      = %.2f fm^{-3}\n", n0);
    printf("   Mass density ρ0            = %.2e g/cm^3\n", rho0);
    printf("   Incompressibility K0       = %.0f MeV\n", K0);
    printf("   Symmetry energy S0        = %.1f MeV\n", S0);
    printf("   Symmetry energy slope L   = %.1f MeV\n\n", L);

    /* ---- 2. Fermi Gas Model ---- */
    printf("2. Free Fermi Gas at n0:\n");
    double E_F_n = 20.7355 / 939.565
                   * pow(3.0 * M_PI * M_PI * n0 / 2.0, 2.0/3.0);
    printf("   Neutron Fermi energy E_F   = %.1f MeV\n", E_F_n);
    printf("   (non-relativistic, k_F ≈ %.1f fm^{-1})\n",
           pow(3.0 * M_PI * M_PI * n0 / 2.0, 1.0/3.0));

    double P_FG = fermi_gas_pressure(n0, 939.565, 2);
    printf("   Fermi gas pressure P_FG    = %.2f MeV/fm^3\n", P_FG);
    printf("                               ≈ %.1e dyn/cm^2\n\n",
           P_FG * 1.602e33);

    /* ---- 3. Skyrme-type EOS ---- */
    printf("3. Skyrme-type EOS:\n");
    printf("   %-8s %12s %12s %12s %12s\n",
           "n [fm^-3]", "n/n0", "E/A [MeV]", "P [MeV/fm^3]", "cs^2/c^2");

    double densities[] = {0.04, 0.08, 0.12, n0, 0.24, 0.32, 0.48, 0.64, 0.80};
    for (int i = 0; i < 9; i++) {
        double n = densities[i];
        double E_A = skyrme_energy_per_nucleon(n);
        double P   = skyrme_pressure(n);
        double cs2 = sound_speed_squared(n);
        printf("   %.4f   %8.2f  %12.2f  %12.3f  %12.3f\n",
               n, n / n0, E_A, P, cs2);
    }
    printf("\n");

    /* ---- 4. Mass-Radius Relation Demo ---- */
    printf("4. TOV Integration (Polytropic EOS, Γ=2):\n");
    printf("   Integrating from center outward...\n");

    /* Central conditions */
    double r  = 1.0;      /* start at r = 1 km (avoid singularity) */
    double dr = 0.1;      /* integration step [km] */
    double P_c = 500.0;   /* central pressure [MeV/fm^3] */
    double M  = 0.0;      /* enclosed mass [M_sun] */
    double P  = P_c;

    /* Convert units:
     * 1 km = 5.068 × 10^{18} MeV^{-1} (in G=c=1)
     * 1 M_sun = 1.477 km (in G=c=1)
     * We do a crude demonstration with proper units below. */

    int max_steps = 500;
    int step = 0;
    double R_star = 0.0;
    double M_star = 0.0;

    for (step = 0; step < max_steps && P > 0.01; step++) {
        tov_rk4_step(&r, &M, &P, dr, polytrope_epsilon);
        if (P <= 0.01) {
            R_star = r;
            M_star = M;
            break;
        }
    }

    printf("   Integration stopped after %d steps.\n", step);
    printf("   Stellar radius R  = %.1f km\n", R_star);
    printf("   Gravitational mass M = %.2f M_sun\n", M_star);
    printf("   (results approximate — units simplified for demo)\n\n");

    /* ---- 5. Neutron Star Observables ---- */
    printf("5. Neutron Star Observables:\n");

    double M_obs = maximum_neutron_star_mass();
    double R_can = canonical_neutron_star_radius();
    printf("   Observed maximum mass (PSR J0740+6620): %.2f M_sun\n", M_obs);
    printf("   Canonical 1.4 M_sun radius: ~%.0f km\n", R_can);

    /* Tidal deformability for GW170817 */
    double Lambda_14 = tidal_deformability(1.4, 12.5, 0.1);
    printf("   Tidal deformability Λ(1.4 M_sun) ≈ %.0f\n", Lambda_14);
    printf("   GW170817 constraint: Λ(1.4) ≤ 800\n\n");

    /* ---- 6. Moment of Inertia ---- */
    double I_crab = neutron_star_moment_of_inertia(1.4, 12.0);
    printf("6. Crab Pulsar Moments:\n");
    printf("   Moment of inertia I  = %.2e g·cm^2\n", I_crab);
    printf("   (for comparison: ~1.0-1.5 × 10^{45} g·cm^2 expected)\n\n");

    /* ---- 7. Binding Energy ---- */
    printf("7. Gravitational Binding Energy:\n");
    double E_bind = neutron_star_binding_energy(1.4, 12.0);
    printf("   |Ω| = %.2e erg\n", E_bind);
    printf("   = %.2f M_sun c^2 (released in SN as neutrinos)\n\n",
           E_bind / (1.989e33 * 8.987e20));

    /* ---- 8. Crust Properties ---- */
    printf("8. Neutron Star Crust:\n");
    double rho_crust = 1.0e11; /* g/cm^3 (crust-core boundary) */
    double P_crust = neutron_star_crust_pressure(rho_crust);
    printf("   Outer crust pressure at 10^{11} g/cm^3: %.2e dyn/cm^2\n",
           P_crust);
    printf("   Crust thickness ~1 km, mass ~0.01 M_sun\n\n");

    /* ---- 9. Neutrino Cooling ---- */
    printf("9. Neutrino Cooling in NS:\n");
    printf("   Direct Urca threshold: ρ > %.1e g/cm^3\t(Y_p > 1/9)\n",
           direct_urca_threshold_density());
    double eps_nu = modified_urca_emissivity(0.3);
    printf("   Modified Urca at T9=0.3: ε_ν = %.2e erg cm^{-3} s^{-1}\n",
           eps_nu);
    printf("   NS cools from ~10^{11} K → 10^9 K in ~10^6 yr\n\n");

    /* ---- 10. Beta Equilibrium ---- */
    printf("10. Beta Equilibrium in NS Core:\n");
    double Y_p_sat = beta_equilibrium_proton_fraction(n0, 32.0);
    double Y_p_high = beta_equilibrium_proton_fraction(0.6, 32.0);
    printf("    At n0=0.16: Y_p = %.3f  (%%.1f%% protons)\n",
           Y_p_sat, Y_p_sat * 100);
    printf("    At 4×n0:    Y_p = %.3f  (%%.1f%% protons)\n",
           Y_p_high, Y_p_high * 100);
    printf("    Higher density → more protons (μ_e grows faster than symmetry energy)\n");

    printf("\n=== Done ===\n");
    return 0;
}
