/**
 * example_quarkonium.c — Heavy Quarkonium Spectroscopy Example
 *
 * Demonstrates:
 *   - QCD running coupling at different scales
 *   - Cornell potential for charm-anticharm system
 *   - Mass predictions for charmonium states (η_c, J/ψ, ψ(2S), χ_c)
 *   - Comparison with experimental data from PDG
 *
 * Reference: Eichten et al. (1975, 1980), PDG 2024
 */

#include <stdio.h>
#include <math.h>
#include "qcd_potentials.h"

int main(void)
{
    printf("==========================================================\n");
    printf("  Heavy Quarkonium Spectroscopy\n");
    printf("  Charmonium (c̄c) and Bottomonium (b̄b) systems\n");
    printf("==========================================================\n\n");

    /* ─── QCD Parameters ──────────────────────────────────────────── */

    printf("--- QCD Running Coupling ---\n");
    double scales[] = {2.0, 3.0, 5.0, 10.0, 91.2, 200.0};
    for (int i = 0; i < 6; i++) {
        double Q = scales[i];
        int nf = active_flavors_at_scale(Q);
        double a_s_1l = alpha_s_1loop(Q, nf);
        double a_s_2l = alpha_s_2loop(Q, nf);
        printf("  α_s(Q=%.1f GeV, n_f=%d): 1-loop = %.4f, 2-loop = %.4f\n",
               Q, nf, a_s_1l, a_s_2l);
    }
    printf("\n");

    /* ─── Charmonium (cc̄) ─────────────────────────────────────────── */

    printf("--- Charmonium Spectroscopy ---\n");
    double m_c = 1.55;  /* charm quark mass (GeV) */

    /* Cornell potential parameters fit to charmonium */
    CornellParams cp_charm;
    cp_charm.kappa = 0.52;      /* 4α_s/3, α_s ≈ 0.39 */
    cp_charm.sigma_GeV2 = 0.18;  /* string tension */
    cp_charm.V0_GeV = -0.30;     /* constant offset */

    double mu_c = reduced_mass_GeV(m_c, m_c);
    double a0 = quarkonium_bohr_radius_GeVinv(mu_c, cp_charm.kappa);
    double a0_fm = a0 * 0.197327;  /* convert GeV^-1 to fm */

    printf("  Reduced mass: %.4f GeV\n", mu_c);
    printf("  Bohr radius:  %.4f GeV^-1 ≈ %.3f fm\n", a0, a0_fm);
    printf("\n");

    /* Hyperfine splitting */
    double delta_SS = 0.12;  /* spin-spin coupling (GeV) */

    /* State listing */
    printf("  %-16s %3s %3s %3s  %10s  %10s  %8s\n",
           "State", "n", "L", "S", "M_pred(GeV)", "M_exp(GeV)", "Diff(MeV)");
    printf("  -----------------------------------------------------------------\n");

    /* Known charmonium states */
    struct {
        const char *name;
        int n, L, S;
        double M_exp;
    } charmonia[] = {
        {"η_c(1S)",   1, 0, 0, 2.9839},
        {"J/ψ(1S)",   1, 0, 1, 3.0969},
        {"χ_c0(1P)",  1, 1, 0, 3.4147},
        {"χ_c1(1P)",  1, 1, 1, 3.5107},
        {"χ_c2(1P)",  1, 1, 1, 3.5562},  /* S=1,L=1 → J=2 */
        {"ψ(2S)",     2, 0, 1, 3.6861},
        {"ψ(3770)",   1, 2, 1, 3.7737},
    };

    int n_states = sizeof(charmonia) / sizeof(charmonia[0]);
    for (int i = 0; i < n_states; i++) {
        double M_pred = quarkonium_mass_GeV(charmonia[i].n, charmonia[i].L,
                                              charmonia[i].S, m_c,
                                              &cp_charm, delta_SS);
        double diff_MeV = (M_pred - charmonia[i].M_exp) * 1000.0;
        printf("  %-16s %3d %3d %3d  %10.4f  %10.4f  %+8.1f\n",
               charmonia[i].name,
               charmonia[i].n, charmonia[i].L, charmonia[i].S,
               M_pred, charmonia[i].M_exp, diff_MeV);
    }

    printf("\n  Note: Spin-orbit and tensor effects not included;\n");
    printf("        simplified model gives qualitative spectrum.\n\n");

    /* ─── Bottomonium (b̄b) ────────────────────────────────────────── */

    printf("--- Bottomonium Spectroscopy ---\n");
    double m_b = 4.73;  /* bottom quark mass (GeV) */

    CornellParams cp_bot;
    cp_bot.kappa = 0.38;       /* smaller α_s at the b mass scale */
    cp_bot.sigma_GeV2 = 0.18;
    cp_bot.V0_GeV = -0.20;

    double mu_b = reduced_mass_GeV(m_b, m_b);
    printf("  Reduced mass: %.4f GeV\n", mu_b);

    struct {
        const char *name;
        int n, L, S;
        double M_exp;
    } bottomonia[] = {
        {"η_b(1S)",   1, 0, 0, 9.3987},
        {"Υ(1S)",     1, 0, 1, 9.4603},
        {"χ_b0(1P)",  1, 1, 0, 9.8594},
        {"χ_b1(1P)",  1, 1, 1, 9.8928},
        {"χ_b2(1P)",  1, 1, 1, 9.9122},
        {"Υ(2S)",     2, 0, 1, 10.0233},
        {"Υ(3S)",     3, 0, 1, 10.3552},
        {"Υ(4S)",     4, 0, 1, 10.5794},
    };

    printf("\n  %-16s %3s %3s %3s  %10s  %10s  %8s\n",
           "State", "n", "L", "S", "M_pred(GeV)", "M_exp(GeV)", "Diff(MeV)");
    printf("  -----------------------------------------------------------------\n");

    n_states = sizeof(bottomonia) / sizeof(bottomonia[0]);
    for (int i = 0; i < n_states; i++) {
        double M_pred = quarkonium_mass_GeV(bottomonia[i].n, bottomonia[i].L,
                                              bottomonia[i].S, m_b,
                                              &cp_bot, delta_SS * 0.3);
        double diff_MeV = (M_pred - bottomonia[i].M_exp) * 1000.0;
        printf("  %-16s %3d %3d %3d  %10.4f  %10.4f  %+8.1f\n",
               bottomonia[i].name,
               bottomonia[i].n, bottomonia[i].L, bottomonia[i].S,
               M_pred, bottomonia[i].M_exp, diff_MeV);
    }

    printf("\n==========================================================\n");
    printf("  Quarkonium spectrum provides clean tests of QCD\n");
    printf("  potential models. Full precision requires:\n");
    printf("    - Relativistic corrections (v^2/c^2 ~ 0.3 for cc̄)\n");
    printf("    - Spin-spin, spin-orbit, tensor interactions\n");
    printf("    - Running coupling effects\n");
    printf("    - Coupled-channel effects near thresholds\n");
    printf("==========================================================\n");

    return 0;
}
