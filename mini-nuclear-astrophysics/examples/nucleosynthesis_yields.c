/**
 * nucleosynthesis_yields.c — Compare Nucleosynthesis Sites
 *
 * Example: Compare the nucleosynthetic yields from different
 * astrophysical sites: Big Bang, AGB stars, core-collapse
 * supernovae, Type Ia supernovae, and neutron star mergers.
 *
 * Reference: B2FH (1957), Arnett (1996)
 */

#include <math.h>
#include <stdio.h>
#include "nuclear_astro.h"
#include "nucleosynthesis.h"

static void print_element(const char *name, int Z, double mass_frac) {
    printf("  %-6s (Z=%2d): mass fraction = %.2e", name, Z, mass_frac);
    if (mass_frac > 0.001) printf(" ***");
    printf("\n");
}

int main(void) {
    printf("=== Nucleosynthesis Yields: Major Astrophysical Sites ===\n\n");

    /* ---- 1. Big Bang Nucleosynthesis ---- */
    printf("1. Big Bang Nucleosynthesis (BBN):\n");
    printf("   Conditions: T9 ~ 1.0 → 0.01 (T ~ 10^9 → 10^7 K)\n");
    printf("   Timescale: ~3 minutes\n");
    printf("   Products:\n");
    double Y_p = bbn_helium_mass_fraction(6.0e-10);
    double D_H = bbn_deuterium_abundance(6.0e-10);
    double Li_H = bbn_lithium_abundance();
    printf("     ^4He mass fraction Y_p = %.4f\n", Y_p);
    printf("     D/H  = %.2e\n", D_H);
    printf("     ^7Li/H = %.2e\n", Li_H);
    printf("   Note: ^7Li prediction > observed (lithium problem)\n\n");

    /* ---- 2. Hydrostatic Burning in Massive Stars ---- */
    printf("2. Pre-Supernova Burning Stages (25 M_sun star):\n");
    printf("   %-12s %10s %12s %14s\n", "Stage", "T9", "ρ (g/cm^3)", "Duration");
    printf("   ----------------------------------------------------\n");

    double T9_stages[8], rho_stages[8];
    massive_star_burning_stages(25.0, T9_stages, rho_stages);

    const char *stage_names[] = {
        "H burning", "He burning", "C burning",
        "Ne burning", "O burning", "Si burning",
        "Core collapse", "Explosive"
    };

    for (int i = 0; i < 8; i++) {
        double dur_s = burning_stage_duration(25.0, i);
        const char *dur_str;
        if (dur_s > 3.156e13) dur_str = "Myr";
        else if (dur_s > 3.156e10) dur_str = "kyr";
        else if (dur_s > 3.156e7) dur_str = "yr";
        else if (dur_s > 86400) dur_str = "days";
        else dur_str = "s";

        printf("   %-12s %10.3f %12.1e %10.1f %s\n",
               stage_names[i], T9_stages[i], rho_stages[i],
               dur_s / ((dur_s > 3.156e13) ? 3.156e13 :
                        (dur_s > 3.156e10) ? 3.156e10 :
                        (dur_s > 3.156e7) ? 3.156e7 :
                        (dur_s > 86400) ? 86400.0 : 1.0),
               dur_str);
    }
    printf("\n");

    /* ---- 3. Pre-SN Onion Structure ---- */
    printf("3. Pre-Supernova Onion Shell Structure:\n");
    double M_shell[8];
    presupernova_onion_structure(M_shell);
    const char *shell_names[] = {
        "Fe core", "Si shell", "O shell", "Ne shell",
        "C shell", "He shell", "H envelope", "Surface"
    };
    for (int i = 0; i < 8; i++) {
        printf("   %-14s up to %.1f M_sun\n", shell_names[i], M_shell[i]);
    }
    printf("\n");

    /* ---- 4. Explosive Nucleosynthesis ---- */
    printf("4. Explosive Si Burning Yields:\n");

    double yields_complete[6], yields_incomplete[6], yields_alpha[6];

    printf("   Complete Si burning (T9=5.5):\n");
    explosive_si_burning_yields(5.5, 0.5, yields_complete);
    printf("     ^56Ni: %.2f  ^54Fe: %.2f  others: %.2f\n",
           yields_complete[0], yields_complete[1],
           yields_complete[2] + yields_complete[3] + yields_complete[4] + yields_complete[5]);

    printf("   Incomplete Si burning (T9=4.5):\n");
    explosive_si_burning_yields(4.5, 0.5, yields_incomplete);
    printf("     ^56Ni: %.2f  ^54Fe: %.2f  α-elements: %.2f\n",
           yields_incomplete[0], yields_incomplete[1],
           yields_incomplete[3] + yields_incomplete[4]);

    printf("   α-rich freezeout (T9=3.5):\n");
    explosive_si_burning_yields(3.5, 0.5, yields_alpha);
    printf("     Iron-peak: %.2f  Si-group: %.2f\n\n",
           yields_alpha[0],
           yields_alpha[1] + yields_alpha[2] + yields_alpha[3] + yields_alpha[4]);

    /* ---- 5. Supernova Iron Yields ---- */
    printf("5. Iron Production per Event:\n");
    double Fe_SNII = type_ii_sn_iron_yield();
    double Fe_SNIa = type_ia_sn_iron_yield();
    printf("   SN II:   %.2f M_sun of ^56Fe\n", Fe_SNII);
    printf("   SN Ia:   %.2f M_sun of ^56Fe  (dominant Fe source!)\n", Fe_SNIa);
    printf("   Ratio SN Ia / SN II = %.1f\n\n", Fe_SNIa / Fe_SNII);

    /* ---- 6. r-Process in Neutron Star Mergers ---- */
    printf("6. r-Process in Neutron Star Mergers (GW170817):\n");
    double M_rproc = ns_merger_rprocess_ejecta_mass();
    double L_kn = kilonova_peak_luminosity();
    double T_kn = kilonova_peak_temperature();

    printf("   Ejecta mass: %.2f M_sun\n", M_rproc);
    printf("   Kilonova peak luminosity: %.1e erg/s\n", L_kn);
    printf("   Peak temperature: %.0f K (red, due to lanthanide opacity)\n\n", T_kn);

    /* ---- 7. Solar Abundance Summary ---- */
    printf("7. Solar Photospheric Abundances (key elements):\n");
    int key_Z[] = {1, 2, 6, 7, 8, 14, 26};
    const char *key_names[] = {"H", "He", "C", "N", "O", "Si", "Fe"};
    for (int i = 0; i < 7; i++) {
        double X = solar_mass_fraction(key_Z[i]);
        double N_num = solar_number_abundance(key_Z[i]);
        printf("   %-3s: X = %.4f, N/N_H = %.2e\n", key_names[i], X, N_num / 1.0e12);
    }

    /* ---- 8. Galactic Chemical Evolution ---- */
    printf("\n8. Closed-Box Chemical Evolution Model:\n");
    double gas_fracs[] = {1.0, 0.5, 0.2, 0.05};
    for (int i = 0; i < 4; i++) {
        double Z = closed_box_metallicity(gas_fracs[i], 0.015);
        printf("   Gas fraction = %.2f → Z = %.4f ([Fe/H] ≈ %.1f)\n",
               gas_fracs[i], Z,
               metallicity_to_fe_h(Z, 0.014));
    }

    printf("\n=== Done ===\n");
    return 0;
}
