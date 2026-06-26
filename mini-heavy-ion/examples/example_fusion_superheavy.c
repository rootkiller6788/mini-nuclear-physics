/* example_fusion_superheavy.c — superheavy element fusion simulation
 *
 * Simulates ⁴⁸Ca + ²⁴⁴Pu → ²⁹²114* → ²⁸⁹114 + 3n (hot fusion)
 * and ⁷⁰Zn + ²⁰⁸Pb → ²⁷⁸112* → ²⁷⁷112 + n (cold fusion)
 *
 * Demonstrates: Wong fusion formula, compound nucleus formation,
 * survival probability, fusion-evaporation cross section prediction.
 *
 * Reference: Oganessian et al., Phys. Rev. C 74, 044602 (2006)
 *            Hofmann & Münzenberg, Rev. Mod. Phys. 72, 733 (2000)
 */
#include <stdio.h>
#include <math.h>
#include "heavy_ion_core.h"
#include "heavy_ion_cross_section.h"
#include "heavy_ion_reaction.h"
#include "heavy_ion_structure.h"
#include "heavy_ion_potential.h"

int main(void) {
    printf("========================================================\n");
    printf(" Superheavy Element Fusion — Example Calculation\n");
    printf("========================================================\n\n");

    /* ── Reaction 1: ⁴⁸Ca + ²⁴⁴Pu → ²⁹²114 (hot fusion) ── */
    printf("Reaction 1: ⁴⁸Ca + ²⁴⁴Pu → ²⁹²114* → ²⁸⁹114 + 3n\n");
    printf("(Hot fusion — Oganessian et al., Dubna)\n\n");

    int Z1 = 20, A1 = 48;
    int Z2 = 94, A2 = 244;
    int Z_CN = Z1 + Z2, A_CN = A1 + A2;
    double mu = reduced_mass_amu(A1, A2);

    /* Coulomb barrier */
    double r_B = 1.16;
    double R_touch = touching_distance(A1, A2, r_B);
    double V_C = coulomb_barrier_MeV(Z1, Z2, A1, A2, r_B);
    /* Nuclear reduction of barrier (empirical) */
    double V_B = V_C - 8.0;  /* ~8 MeV nuclear attraction */
    double hbar_omega = 3.5; /* MeV, typical for Ca-induced */
    double R_B = R_touch;

    printf("  Projectile: Z=%d A=%d\n", Z1, A1);
    printf("  Target:     Z=%d A=%d\n", Z2, A2);
    printf("  Compound:   Z=%d A=%d\n", Z_CN, A_CN);
    printf("  Reduced mass: %.1f u\n", mu);
    printf("  Touching distance: %.2f fm\n", R_touch);
    printf("  Coulomb barrier (point): %.1f MeV\n", V_C);
    printf("  Effective barrier V_B: %.1f MeV\n", V_B);
    printf("  Barrier curvature ħω: %.1f MeV\n\n", hbar_omega);

    /* Fusion excitation function near the barrier */
    printf("  Fusion excitation function:\n");
    printf("  %8s  %12s  %16s\n", "E_cm(MeV)", "σ_fus(mb)", "σ_ER(mb)");
    printf("  ------------------------------------\n");

    for (int i = 0; i < 7; i++) {
        double E_cm = V_B - 3.0 + i * 1.0;
        double sigma_fus = wong_fusion_cross_section_mb(E_cm, V_B, R_B, hbar_omega);
        double E_star = excitation_energy_MeV(E_cm, -30.0); /* Q_gg ~ -30 MeV */
        double P_CN = compound_nucleus_formation_prob(Z1, Z2, E_star);
        double a_n = A_CN / 8.0;
        double a_f = a_n * 1.03;
        /* Fission barrier for ²⁹²114 */
        double x = fissility_parameter(Z_CN, A_CN, 0.711, 17.80);
        double B_f_LD = fission_barrier_liquid_drop_MeV(x);
        double shell = shell_correction_Myers_Swiatecki_MeV(Z_CN, 184);
        double B_f = fission_barrier_shell_corrected_MeV(B_f_LD, shell, 0.0);
        if (B_f < 0.0) B_f = 0.5;
        double P_surv = survival_probability_simple(E_star, B_f, a_n, a_f);
        double sigma_ER = fusion_evaporation_cross_section_mb(sigma_fus, P_CN, P_surv);

        printf("  %8.1f  %12.3e  %16.3e\n", E_cm, sigma_fus, sigma_ER);
    }

    /* ── Reaction 2: ⁷⁰Zn + ²⁰⁸Pb → ²⁷⁸112 (cold fusion) ── */
    printf("\nReaction 2: ⁷⁰Zn + ²⁰⁸Pb → ²⁷⁸112* → ²⁷⁷112 + 1n\n");
    printf("(Cold fusion — Hofmann et al., GSI)\n\n");

    Z1 = 30; A1 = 70;
    Z2 = 82; A2 = 208;
    Z_CN = Z1 + Z2; A_CN = A1 + A2;
    mu = reduced_mass_amu(A1, A2);
    R_touch = touching_distance(A1, A2, r_B);
    V_C = coulomb_barrier_MeV(Z1, Z2, A1, A2, r_B);
    V_B = V_C - 4.0;
    hbar_omega = 4.5;
    R_B = R_touch;

    printf("  Projectile: Z=%d A=%d\n", Z1, A1);
    printf("  Target:     Z=%d A=%d\n", Z2, A2);
    printf("  Compound:   Z=%d A=%d\n", Z_CN, A_CN);
    printf("  Coulomb barrier: %.1f MeV\n", V_C);
    printf("  Effective barrier: %.1f MeV\n\n", V_B);

    printf("  Cold fusion — single-neutron evaporation:\n");
    double E_cm_cold = V_B + 5.0;
    double sigma_fus_cold = wong_fusion_cross_section_mb(E_cm_cold, V_B, R_B, hbar_omega);
    double E_star_cold = excitation_energy_MeV(E_cm_cold, -20.0);
    double P_CN_cold = compound_nucleus_formation_prob(Z1, Z2, E_star_cold);
    double a_n_cold = A_CN / 8.0;
    double a_f_cold = a_n_cold * 1.03;
    double x_cold = fissility_parameter(Z_CN, A_CN, 0.711, 17.80);
    double B_f_LD_cold = fission_barrier_liquid_drop_MeV(x_cold);
    double shell_cold = shell_correction_Myers_Swiatecki_MeV(Z_CN, 166);
    double B_f_cold = fission_barrier_shell_corrected_MeV(B_f_LD_cold, shell_cold, 0.0);
    if (B_f_cold < 0.0) B_f_cold = 0.5;
    double P_surv_cold = survival_probability_simple(E_star_cold, B_f_cold, a_n_cold, a_f_cold);
    double sigma_ER_cold = fusion_evaporation_cross_section_mb(sigma_fus_cold, P_CN_cold, P_surv_cold);

    printf("  E_cm = %.1f MeV (E* = %.1f MeV)\n", E_cm_cold, E_star_cold);
    printf("  σ_fus = %.3e mb\n", sigma_fus_cold);
    printf("  P_CN = %.3e\n", P_CN_cold);
    printf("  P_surv = %.3e\n", P_surv_cold);
    printf("  σ_ER = %.3e mb ≈ %.0f pb\n", sigma_ER_cold, sigma_ER_cold * 1e9);

    /* ── Island of stability ── */
    printf("\nIsland of Stability Assessment:\n");
    const int Z_list[] = {108, 110, 112, 114, 116, 118, 120, 122, 124, 126};
    const int N_aim = 184;
    for (int i = 0; i < 10; i++) {
        int Z = Z_list[i];
        double score = island_of_stability_score(Z, N_aim);
        const char *marker = (score > 3.0) ? " ★" : "  ";
        printf("  Z=%3d N=%3d  score=%+.2f%s\n", Z, N_aim, score, marker);
    }

    printf("\nNote: Cross sections in picobarns (pb) or femtobarns (fb)\n");
    printf("      for SHE synthesis are typical experimental values.\n");
    printf("      1 mb = 10^9 pb = 10^12 fb.\n");

    return 0;
}
