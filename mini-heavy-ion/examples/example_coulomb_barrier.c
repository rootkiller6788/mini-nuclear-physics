/* example_coulomb_barrier.c — Coulomb barrier systematics
 *
 * Calculates and tabulates Coulomb barrier properties for a range
 * of heavy-ion systems. Demonstrates the Bass model, proximity
 * potential, and barrier distributions.
 *
 * Reference: L.C. Vaz et al., Phys. Rep. 69, 373 (1981)
 *            Bass, "Nuclear Reactions with Heavy Ions" (1980)
 */
#include <stdio.h>
#include <math.h>
#include "heavy_ion_core.h"
#include "heavy_ion_potential.h"
#include "heavy_ion_cross_section.h"
#include "heavy_ion_structure.h"

int main(void) {
    printf("========================================================\n");
    printf(" Coulomb Barrier Systematics\n");
    printf("========================================================\n\n");

    /* Table of projectile-target systems */
    struct { int Z1, A1, Z2, A2; const char *name; } systems[] = {
        {6, 12,  6, 12,   "¹²C + ¹²C"},
        {8, 16,  8, 16,   "¹⁶O + ¹⁶O"},
        {14,28, 14,28,    "²⁸Si + ²⁸Si"},
        {20,40, 20,40,    "⁴⁰Ca + ⁴⁰Ca"},
        {20,48, 20,48,    "⁴⁸Ca + ⁴⁸Ca"},
        {28,58, 28,58,    "⁵⁸Ni + ⁵⁸Ni"},
        {36,84, 36,84,    "⁸⁴Kr + ⁸⁴Kr"},
        {20,48, 92,238,   "⁴⁸Ca + ²³⁸U"},
        {20,48, 94,244,   "⁴⁸Ca + ²⁴⁴Pu"},
        {20,48, 96,248,   "⁴⁸Ca + ²⁴⁸Cm"},
        {30,70, 82,208,   "⁷⁰Zn + ²⁰⁸Pb"},
        {24,54, 83,209,   "⁵⁴Cr + ²⁰⁹Bi"},
        {26,58, 82,208,   "⁵⁸Fe + ²⁰⁸Pb"},
        {28,64, 82,208,   "⁶⁴Ni + ²⁰⁸Pb"},
        {54,136,54,136,   "¹³⁶Xe + ¹³⁶Xe"},
        {92,238,92,238,   "²³⁸U + ²³⁸U"},
    };
    int n_sys = 16;

    printf("%-20s %5s %8s %8s %8s %8s %8s %8s\n",
           "System", "Z1Z2", "R_t(fm)", "V_C", "V_B(Bass)",
           "R_B(fm)", "ħω", "η");
    printf("--------------------------------------------------"
           "--------------------------------\n");

    for (int i = 0; i < n_sys; i++) {
        int Z1 = systems[i].Z1, A1 = systems[i].A1;
        int Z2 = systems[i].Z2, A2 = systems[i].A2;

        double mu = reduced_mass_amu(A1, A2);

        /* Touching distance and Coulomb barrier */
        double r0 = 1.36;  /* Bass radius constant */
        double R_t = touching_distance(A1, A2, r0);
        double V_C = coulomb_barrier_MeV(Z1, Z2, A1, A2, 1.2);

        /* Bass-80 estimate */
        double R1 = 1.07 * cbrt(A1);
        double R2 = 1.07 * cbrt(A2);
        double V_bass = bass_potential_80_MeV(R_t + 0.95, R1, R2);
        double V_B = V_C + V_bass;  /* total barrier */
        double R_B = R_t + 0.95;

        /* ħω estimate */
        double hw = 5.5 - 0.015 * Z1 * Z2;
        if (hw < 2.0) hw = 2.0;

        /* Sommerfeld parameter at barrier energy */
        double E_above = V_B + 1.0;
        double eta = (E_above > 0) ? sommerfeld_parameter(Z1, Z2, E_above, mu) : 0.0;

        printf("%-20s %5d %8.2f %8.1f %8.1f %8.2f %8.2f %8.2f\n",
               systems[i].name, Z1*Z2, R_t, V_C, V_B, R_B, hw, eta);
    }

    /* ── Barrier distribution for ⁴⁸Ca + ²⁴⁴Pu ── */
    printf("\n\nBarrier Distribution — ⁴⁸Ca + ²⁴⁴Pu:\n");
    printf("(Gaussian D(V) reflecting coupled-channels effects)\n\n");

    double V0 = 197.0;   /* centroid barrier */
    double sigma_B = 2.5; /* width from couplings */
    printf("%8s  %12s\n", "V (MeV)", "D(V)");
    for (int i = 0; i < 15; i++) {
        double V = V0 - 7.0 + i;
        printf("%8.1f  %12.4f\n", V, barrier_distribution_gaussian(V, V0, sigma_B));
    }

    /* ── Fusion barrier vs fissility ── */
    printf("\n\nFusion Barrier vs Fissility Parameter:\n");
    printf("%12s %12s %12s %12s\n", "System", "x", "B_f(LD)", "B_f(+shell)");
    for (int i = 0; i < n_sys; i++) {
        int Z_CN = systems[i].Z1 + systems[i].Z2;
        int A_CN = systems[i].A1 + systems[i].A2;
        double x = fissility_parameter(Z_CN, A_CN, 0.711, 17.80);
        if (x > 1.0) continue;
        double B_ld = fission_barrier_liquid_drop_MeV(x);
        double shell = shell_correction_Myers_Swiatecki_MeV(Z_CN, A_CN - Z_CN);
        double B_tot = fission_barrier_shell_corrected_MeV(B_ld, shell, 0.0);
        printf("%12s %12.3f %12.2f %12.2f\n", systems[i].name, x, B_ld, B_tot);
    }

    return 0;
}
