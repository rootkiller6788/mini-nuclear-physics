/**
 * example_bag_model.c — MIT Bag Model Hadron Spectrum
 *
 * Demonstrates:
 *   - Bag energy as a function of radius (pressure balance)
 *   - Equilibrium radius determination
 *   - Baryon octet and decuplet mass predictions
 *   - N-Δ mass splitting from one-gluon exchange
 *   - Proton charge radius and g_A in the bag model
 *
 * Reference: Chodos et al. (1974), DeGrand et al. (1975)
 */

#include <stdio.h>
#include <math.h>
#include "bag_model.h"
#include "hadron.h"

int main(void)
{
    printf("==========================================================\n");
    printf("  MIT Bag Model — Hadron Mass Spectrum\n");
    printf("==========================================================\n\n");

    /* ─── Bag Model Parameters ───────────────────────────────────── */

    MITBagParams bp;
    bp.B_GeV4 = 1.54e-3;  /* B ≈ (145 MeV)^4 */
    bp.Z0 = 1.84;          /* zero-point energy parameter */
    bp.alpha_s = 0.55;     /* effective strong coupling */
    bp.sigma_s = 0.0;

    printf("--- Bag Model Parameters ---\n");
    printf("  B      = %.2e GeV^4 ≈ (%.0f MeV)^4\n",
           bp.B_GeV4, pow(bp.B_GeV4, 0.25) * 1000.0);
    printf("  Z_0    = %.2f\n", bp.Z0);
    printf("  α_s    = %.2f\n", bp.alpha_s);
    printf("\n");

    /* ─── Pressure Balance ────────────────────────────────────────── */

    printf("--- Pressure Balance: E(R) vs R ---\n");
    double m_light[3] = {0.0, 0.0, 0.0};  /* massless u,d quarks */
    double R_values[] = {2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0};

    printf("  %8s  %12s  %12s  %12s  %12s\n",
           "R(fm)", "R(GeV^-1)", "E_kin(GeV)", "E_vol(GeV)", "E_tot(GeV)");
    printf("  ---------------------------------------------------------------\n");

    for (int i = 0; i < 8; i++) {
        double R = R_values[i];
        double R_fm = R * HADRON_HBAR_C_GEV_FM;
        double E_kin = 3.0 * bag_quark_kinetic_energy_GeV(R, 0.0, bag_x0_massless());
        double E_vol = bag_volume_energy_GeV(R, bp.B_GeV4);
        double E_Z0  = bag_zero_point_energy_GeV(R, bp.Z0);
        double E_tot = E_kin + E_vol + E_Z0;

        printf("  %8.3f  %12.2f  %12.4f  %12.4f  %12.4f\n",
               R_fm, R, E_kin, E_vol, E_tot);
    }

    /* Find equilibrium radius */
    double R_star;
    int rc = bag_equilibrium_radius(3, m_light, &bp, -2.0, -3.0,
                                     2.0, 30.0, 1e-6, 200, &R_star);
    if (rc == 0) {
        double R_star_fm = R_star * HADRON_HBAR_C_GEV_FM;
        printf("\n  Equilibrium radius R* = %.2f GeV^-1 = %.3f fm\n",
               R_star, R_star_fm);
        printf("  At R*: E_total = %.4f GeV\n",
               bag_total_energy_GeV(3, m_light, R_star, &bp, -2.0, -3.0));
    }

    /* ─── Baryon Octet ────────────────────────────────────────────── */

    printf("\n--- Baryon Octet (J^P = 1/2^+) ---\n");
    double octet_masses[8];
    int rc_oct = bag_model_baryon_spectrum(&bp, octet_masses, NULL);

    if (rc_oct == 0) {
        const char *names[] = {"p", "n", "Λ", "Σ+", "Σ0", "Σ-", "Ξ0", "Ξ-"};
        double exp_mass[] = {0.938, 0.940, 1.116, 1.189, 1.193, 1.197,
                             1.315, 1.322};
        printf("  %-6s  %12s  %12s  %8s\n",
               "Baryon", "M_bag(GeV)", "M_exp(GeV)", "Δ(MeV)");
        printf("  -------------------------------------------------\n");
        for (int i = 0; i < 8; i++) {
            double diff = (octet_masses[i] - exp_mass[i]) * 1000.0;
            printf("  %-6s  %12.4f  %12.4f  %+8.1f\n",
                   names[i], octet_masses[i], exp_mass[i], diff);
        }
    }

    /* ─── Baryon Decuplet ─────────────────────────────────────────── */

    printf("\n--- Baryon Decuplet (J^P = 3/2^+) ---\n");
    double dec_masses[9];
    int rc_dec = bag_model_baryon_spectrum(&bp, NULL, dec_masses);

    if (rc_dec == 0) {
        const char *names[] = {"Δ++","Δ+","Δ0","Δ-","Σ*+","Σ*0","Σ*-","Ξ*0","Ω-"};
        double exp_mass[] = {1.232,1.232,1.232,1.232, 1.383,1.384,1.387,
                             1.532,1.672};
        printf("  %-6s  %12s  %12s  %8s\n",
               "Baryon", "M_bag(GeV)", "M_exp(GeV)", "Δ(MeV)");
        printf("  -------------------------------------------------\n");
        for (int i = 0; i < 9; i++) {
            double diff = (dec_masses[i] - exp_mass[i]) * 1000.0;
            printf("  %-6s  %12.4f  %12.4f  %+8.1f\n",
                   names[i], dec_masses[i], exp_mass[i], diff);
        }

        /* N-Δ mass splitting */
        double delta_M = dec_masses[1] - octet_masses[0]; /* Δ+ - p */
        printf("\n  N-Δ mass splitting: %.0f MeV (expt: ~294 MeV)\n",
               delta_M * 1000.0);
    }

    /* ─── Proton Properties ───────────────────────────────────────── */

    printf("\n--- Proton Properties in Bag Model ---\n");
    double R_p_fm = bag_model_charge_radius_fm(R_star);
    double gA = bag_model_gA(R_star);
    printf("  Charge radius:  %.3f fm  (expt: ~0.84 fm)\n", R_p_fm);
    printf("  g_A:            %.3f      (expt: 1.276)\n", gA);

    printf("\n==========================================================\n");
    printf("  The MIT bag model captures the qualitative features\n");
    printf("  of hadron spectroscopy but has systematic deficiencies:\n");
    printf("    - Chiral symmetry is violated at the bag surface\n");
    printf("    - g_A is systematically low (missing pion cloud)\n");
    printf("    - Meson masses require additional OGE terms\n");
    printf("  The chiral bag model addresses some of these issues.\n");
    printf("==========================================================\n");

    return 0;
}
