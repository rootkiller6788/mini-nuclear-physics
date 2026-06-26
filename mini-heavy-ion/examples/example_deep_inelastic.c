/* example_deep_inelastic.c — deep inelastic collision simulation
 *
 * Demonstrates deep inelastic scattering (damped collisions)
 * using the Viola systematics, Wilczynski deflection function,
 * and multi-nucleon transfer probabilities.
 *
 * Models a ¹³⁶Xe + ²⁰⁹Bi collision at E_lab = 1130 MeV (8.3 MeV/u),
 * a classic system studied by Schröder, Huizenga, and collaborators.
 *
 * Reference: W.U. Schröder & J.R. Huizenga, Ann. Rev. Nucl. Sci. 27, 465 (1977)
 *            J. Wilczynski, Phys. Lett. 47B, 484 (1973)
 */
#include <stdio.h>
#include <math.h>
#include "heavy_ion_core.h"
#include "heavy_ion_cross_section.h"
#include "heavy_ion_reaction.h"
#include "heavy_ion_potential.h"
#include "heavy_ion_structure.h"

int main(void) {
    printf("========================================================\n");
    printf(" Deep Inelastic Collisions — ¹³⁶Xe + ²⁰⁹Bi\n");
    printf("========================================================\n\n");

    int Z1 = 54, A1 = 136;  /* ¹³⁶Xe */
    int Z2 = 83, A2 = 209;  /* ²⁰⁹Bi */
    double E_lab = 1130.0;  /* MeV */

    printf("Projectile: ¹³⁶Xe (Z=%d, A=%d)\n", Z1, A1);
    printf("Target:     ²⁰⁹Bi (Z=%d, A=%d)\n", Z2, A2);
    printf("E_lab = %.0f MeV (%.1f MeV/u)\n", E_lab, E_lab / A1);

    /* Kinematics */
    double mu = reduced_mass_amu(A1, A2);
    double E_cm = cm_energy_from_lab_MeV(E_lab, A1, A2);
    double k = wave_number_cm(E_cm, mu);
    double k_inv = 1.0 / k;
    double eta = sommerfeld_parameter(Z1, Z2, E_cm, mu);
    double v_cm = velocity_cm_m_per_s(E_cm, mu);

    printf("\nKinematics:\n");
    printf("  μ = %.1f u\n", mu);
    printf("  E_cm = %.1f MeV\n", E_cm);
    printf("  k = %.2f fm⁻¹\n", k);
    printf("  η = %.2f\n", eta);
    printf("  v_cm = %.2e m/s\n", v_cm);

    /* Grazing angular momentum */
    double L_graz = grazing_angular_momentum(E_cm, mu, Z1, Z2, A1, A2, 1.44);
    printf("  L_graz = %.1f ħ\n", L_graz);

    /* Viola TKEL systematics for fully damped events */
    double TKEL_full = viola_systematics_TKEL_MeV(Z1, Z2, A1, A2);
    printf("\nViola systematics:\n");
    printf("  TKEL (fully damped) = %.1f MeV\n", TKEL_full);
    printf("  Fraction of E_cm dissipated = %.1f%%\n",
           100.0 * TKEL_full / E_cm);

    /* ── Wilczynski plot — deflection function ── */
    printf("\nWilczynski deflection function Θ(L):\n");
    printf("  %8s  %12s  %12s\n", "L (ħ)", "Θ_C (°)", "Θ_total (°)");

    double Lambda_c = L_graz * 0.7;
    double delta = 6.0;
    for (int L = (int)L_graz - 20; L <= (int)L_graz + 20; L += 5) {
        if (L < 0) continue;
        double th_C = 2.0 * atan(eta / (L + 0.5));
        double th_tot = wilczynski_deflection_angle_rad(L, eta, Lambda_c, delta);
        printf("  %8d  %12.1f  %12.1f\n", L,
               th_C * 180.0 / M_PI, th_tot * 180.0 / M_PI);
    }

    /* ── Charge equilibration ── */
    printf("\nCharge distribution (deep inelastic):\n");
    printf("  %10s  %12s  %12s\n", "TKEL(MeV)", "σ_Z", "Z_UCD");

    /* UCD for the projectile-like fragment at symmetric split */
    int Z_total = Z1 + Z2;
    double A_total = A1 + A2;
    for (int i = 0; i <= 10; i++) {
        double tkel = i * 20.0;
        double sigma_Z = sqrt(charge_variance_deep_inelastic(tkel, 0.05));
        double z_ucd = unchanged_charge_distribution_Z(Z_total,
                         A1 * (1.0 - 0.05 * i), A_total);
        printf("  %10.0f  %12.2f  %12.1f\n", tkel, sigma_Z, z_ucd);
    }

    /* ── Multi-nucleon transfer probabilities ── */
    printf("\nMulti-nucleon transfer probabilities:\n");
    printf("  %8s  %12s\n", "ΔA", "P(ΔA)");
    for (int dA = -6; dA <= 6; dA++) {
        double P = multinucleon_transfer_prob(dA, 3.5, 0.0);
        printf("  %8d  %12.4f\n", dA, P);
    }

    /* ── Fusion vs deep inelastic partition ── */
    double V_C = coulomb_barrier_MeV(Z1, Z2, A1, A2, 1.2);
    double R_C = 1.2 * (cbrt(A1) + cbrt(A2));
    double V_B = V_C - 5.0;
    double hw = 4.0;

    /* Critical L for fusion */
    double L_crit = critical_angular_momentum_hbar(E_cm, Z1, Z2, A1, A2,
                                                    V_B, R_C);

    /* Cross sections */
    double sig_total = total_reaction_cross_section_mb(E_cm, Z1, Z2, A1, A2, 1.44);
    double sig_fus = wong_fusion_cross_section_mb(E_cm, V_B, R_C, hw);
    double sig_DI = deep_inelastic_cross_section_geometric_mb(L_crit, L_graz, k_inv);

    printf("\nCross section partition at this energy:\n");
    printf("  L_crit = %.1f ħ, L_graz = %.1f ħ\n", L_crit, L_graz);
    printf("  σ_total = %.0f mb\n", sig_total);
    printf("  σ_fus = %.0f mb (%.1f%%)\n", sig_fus, 100.0*sig_fus/sig_total);
    printf("  σ_DI  ≈ %.0f mb (%.1f%%)\n", sig_DI, 100.0*sig_DI/sig_total);

    /* Reaction regime */
    double E_per_u = E_lab / A1;
    HI_ReactionRegime regime = reaction_regime_classify(E_per_u);
    const char *regime_names[] = {
        "Coulomb Excitation", "Fusion", "Deep Inelastic",
        "Multifragmentation", "Spallation", "Relativistic"
    };
    printf("\nReaction regime: %s (%.1f MeV/u)\n",
           regime_names[regime], E_per_u);

    return 0;
}
