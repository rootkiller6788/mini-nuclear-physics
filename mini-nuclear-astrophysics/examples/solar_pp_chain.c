/**
 * solar_pp_chain.c — Solar PP Chain Energy Generation
 *
 * Example: Calculate the Gamow peak and reaction rates
 * for the solar pp chain at solar core conditions.
 *
 * This demonstrates the full pipeline:
 *   Gamow peak → S-factor → reaction rate → energy generation
 *
 * Reference: Bahcall (1989), Iliadis §5.1
 */

#include <math.h>
#include <stdio.h>
#include "nuclear_astro.h"

int main(void) {
    printf("=== Solar PP Chain Energy Generation ===\n\n");

    /* Solar core conditions (BS05 Standard Solar Model) */
    double T9_core = 0.0155;    /* 15.5 MK */
    double rho_core = 150.0;    /* g/cm^3 */
    double X_H  = 0.7381;       /* hydrogen mass fraction */
    double X_He = 0.2485;       /* helium mass fraction */
    double X_CNO = 0.015;       /* CNO catalyst abundance */

    printf("Solar Core Conditions:\n");
    printf("  T = %.1f MK (T9 = %.4f)\n", T9_core * 1000.0, T9_core);
    printf("  ρ = %.0f g/cm^3\n", rho_core);
    printf("  X_H = %.4f, X_He = %.4f\n\n", X_H, X_He);

    /* ---- Step 1: Gamow Peak for p+p ---- */
    double mu_pp = 0.5; /* A_red = 1*1/(1+1) */
    double E0_pp = gamow_peak_energy(1.0, 1.0, mu_pp, T9_core);
    double Delta_pp = gamow_window_width(1.0, 1.0, mu_pp, T9_core);

    printf("p + p reaction:\n");
    printf("  Gamow peak energy E0  = %.3f keV\n", E0_pp * 1000.0);
    printf("  Gamow window width Δ  = %.3f keV\n", Delta_pp * 1000.0);

    /* The Gamow peak for p+p is at ~5.9 keV, width ~6.2 keV.
     * Solar core kT ~ 1.3 keV, so the reaction happens far
     * in the tail of the Maxwell-Boltzmann distribution. */
    double kT_keV = NA_K_BOLTZMANN_EV * T9_core * 1.0e9 / 1000.0;
    printf("  kT = %.2f keV\n", kT_keV);
    printf("  E0/kT = %.1f (far in tail!)\n", E0_pp * 1000.0 / kT_keV);
    printf("   Most reactions occur at E >> kT due to Coulomb barrier.\n\n");

    /* ---- Step 2: S-factor and reaction rate for p+p ---- */
    /* p+p S-factor: S(0) ≈ 4.0×10^{-22} MeV·barn (very small!) */
    double S_pp = 4.0e-22; /* MeV·barn */

    double rate_pp = reaction_rate_gamow_approx(1.0, 1.0, mu_pp, T9_core, S_pp);
    printf("p+p reaction rate <σv>:\n");
    printf("  N_A<σv> = %.2e cm^3 mol^{-1} s^{-1}\n", rate_pp);

    /* The p+p rate is extremely small because:
     * 1. Weak interaction (beta decay) is involved
     * 2. Coulomb barrier at low energy
     * This is why the Sun burns for ~10 billion years! */

    /* ---- Step 3: Compare with 3He+3He ---- */
    /* 3He+3He rate (after p+p has produced enough 3He) */
    double mu_33 = 1.5; /* A_red = 3*3/6 */
    double S_33 = 5.0e3; /* MeV·barn (much larger!) */
    double E0_33 = gamow_peak_energy(2.0, 2.0, mu_33, T9_core);

    double rate_33 = reaction_rate_gamow_approx(2.0, 2.0, mu_33, T9_core, S_33);
    printf("\n^3He + ^3He reaction:\n");
    printf("  Gamow peak E0 = %.0f keV\n", E0_33 * 1000.0);
    printf("  N_A<σv> = %.2e cm^3 mol^{-1} s^{-1}\n", rate_33);
    printf("  Rate relative to p+p: %.1e\n\n", rate_33 / rate_pp);

    /* ---- Step 4: Energy generation ---- */
    double eps_pp = pp_chain_energy_release(T9_core, rho_core, X_H, X_He);
    double eps_cno = cno_cycle_energy_rate(T9_core, rho_core, X_H, X_CNO);

    printf("Energy generation rates:\n");
    printf("  ε_pp  = %.2e erg g^{-1} s^{-1}\n", eps_pp);
    printf("  ε_CNO = %.2e erg g^{-1} s^{-1}\n", eps_cno);
    printf("  ε_pp / ε_CNO = %.1f\n", eps_pp / (eps_cno + 1.0e-300));

    if (eps_pp > eps_cno) {
        printf("  → pp chain dominates (solar-type star)\n");
    } else {
        printf("  → CNO cycle dominates (massive star)\n");
    }

    /* ---- Step 5: PP-CNO crossover ---- */
    double T_cross = pp_cno_crossover_temperature();
    printf("\nPP-CNO crossover: T_cross = %.1f MK (T9 = %.3f)\n",
           T_cross * 1000.0, T_cross);

    /* ---- Step 6: Solar neutrino summary ---- */
    NeutrinoFlux fluxes[NA_NEUTRINO_N_SOURCES];
    solar_neutrino_fluxes(fluxes);

    printf("\nSolar Neutrino Fluxes at Earth:\n");
    printf("%-16s %12s %10s %s\n", "Source", "Flux (cm^-2 s^-1)", "E_max (MeV)", "Type");
    printf("--------------------------------------------------\n");
    for (int i = 0; i < NA_NEUTRINO_N_SOURCES; i++) {
        const char *ctype = fluxes[i].is_continuous ? "continuous" : "line";
        printf("%-16s %12.2e %10.3f %s\n",
               fluxes[i].source, fluxes[i].flux_cm2_s,
               fluxes[i].E_max, ctype);
    }

    /* Total pp-chain energy: verify 26.73 MeV per 4p */
    printf("\nNet PP Chain: 4p → ^4He + 2e⁺ + 2ν_e + 26.73 MeV\n");
    printf("Of which ~0.53 MeV (2%%) carried away by neutrinos.\n");

    printf("\n=== Done ===\n");
    return 0;
}
