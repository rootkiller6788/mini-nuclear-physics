/**
 * example_chiral.c — Chiral Symmetry and Pion Physics
 *
 * Demonstrates:
 *   - GMOR relation: light quark masses → pion/kaon/eta masses
 *   - Pion-pion scattering at threshold (Weinberg's low-energy theorems)
 *   - Goldberger-Treiman relation for πN coupling
 *   - Chiral Lagrangian construction for SU(2)
 *   - Nucleon sigma term and strangeness content
 *
 * Reference: Gell-Mann, Oakes, Renner (1968),
 *            Weinberg (1966, 1979),
 *            Gasser & Leutwyler (1984)
 */

#include <stdio.h>
#include <math.h>
#include "chiral_symmetry.h"
#include "hadron.h"

int main(void)
{
    printf("==========================================================\n");
    printf("  Chiral Symmetry, PCAC, and Low-Energy Pion Physics\n");
    printf("==========================================================\n\n");

    /* ─── Chiral Symmetry Parameters ──────────────────────────────── */

    double fpi = 0.0922;     /* pion decay constant (GeV) */
    double f0  = 0.0860;     /* f_π in the chiral limit (GeV) */
    double B0  = 2.6;        /* chiral condensate parameter (GeV) */
    double mu  = 0.00216;    /* m_u at μ=2 GeV (GeV) */
    double md  = 0.00467;    /* m_d at μ=2 GeV (GeV) */
    double ms  = 0.0934;     /* m_s at μ=2 GeV (GeV) */

    double m_l = (mu + md) / 2.0;  /* average light quark mass */

    printf("--- Chiral Symmetry Parameters ---\n");
    printf("  f_π    = %.4f GeV (physical)\n", fpi);
    printf("  f_0    = %.4f GeV (chiral limit)\n", f0);
    printf("  B_0    = %.2f GeV\n", B0);
    printf("  m_u    = %.1f MeV\n", mu * 1000.0);
    printf("  m_d    = %.1f MeV\n", md * 1000.0);
    printf("  m_s    = %.1f MeV\n", ms * 1000.0);
    printf("  m_l    = %.1f MeV (average light)\n", m_l * 1000.0);
    printf("\n");

    /* ─── Chiral Condensate ──────────────────────────────────────── */

    printf("--- Chiral Condensate ---\n");
    double c0 = chiral_condensate_chiral_limit_GeV3();
    double c1 = chiral_condensate_GeV3(m_l);
    printf("  ⟨q̄q⟩_0      = %.6f GeV^3 = -(%.0f MeV)^3\n",
           c0, pow(-c0, 1.0/3.0) * 1000.0);
    printf("  ⟨q̄q⟩_{m_q}  = %.6f GeV^3\n", c1);
    printf("\n");

    /* ─── GMOR: Meson Masses from Quark Masses ───────────────────── */

    printf("--- GMOR Relation: Quark Masses → Meson Masses ---\n");
    double m_pi  = gmor_pion_mass_GeV(mu, md, B0);
    double m_K   = gmor_kaon_mass_GeV(ms, m_l, B0);
    double m_eta = gmor_eta_mass_GeV(m_l, ms, B0);

    printf("  m_π  = %.3f GeV = %.0f MeV  (expt: ~139 MeV)\n",
           m_pi, m_pi * 1000.0);
    printf("  m_K  = %.3f GeV = %.0f MeV  (expt: ~494 MeV)\n",
           m_K, m_K * 1000.0);
    printf("  m_η  = %.3f GeV = %.0f MeV  (expt: ~548 MeV)\n",
           m_eta, m_eta * 1000.0);

    /* GMO check */
    double gmo_val = gmo_pseudoscalar_check(m_pi, m_K, m_eta);
    printf("\n  GMO relation: 3 m_η^2 + m_π^2 - 4 m_K^2 = %.4f GeV^2\n", gmo_val);
    printf("  (Should be ~0 for exact SU(3) symmetry)\n\n");

    /* ─── ππ Scattering at Threshold ──────────────────────────────── */

    printf("--- ππ Scattering: Weinberg Low-Energy Theorems (O(p^2)) ---\n");

    double a00 = pipi_scattering_length_I0_LO(m_pi, fpi);
    double a02 = pipi_scattering_length_I2_LO(m_pi, fpi);
    double a00_m_pi_inv = a00 / m_pi;
    double a02_m_pi_inv = a02 / m_pi;

    printf("  Scattering lengths (in units of m_π^(-1)):\n");
    printf("    a_0^0 = %.4f  (expt: 0.220 ± 0.005)\n", a00_m_pi_inv);
    printf("    a_0^2 = %.4f  (expt: -0.0444 ± 0.0010)\n", a02_m_pi_inv);

    /* Weinberg ratio */
    double ratio = a00 / a02;
    printf("\n  Weinberg ratio a_0^0 / a_0^2 = %.2f (prediction: -7/2 = -3.5)\n",
           ratio);

    /* Threshold amplitudes */
    printf("\n  Threshold isospin amplitudes:\n");
    for (int I = 0; I <= 2; I++) {
        double T_I = pipi_isospin_amplitude_threshold(I, m_pi, fpi);
        const char *sign = (T_I > 0) ? "attractive" :
                          (T_I < 0) ? "repulsive" : "zero";
        printf("    T^%d(s=4m_π^2) = %+.4f  (%s)\n", I, T_I, sign);
    }

    /* ─── Goldberger-Treiman ──────────────────────────────────────── */

    printf("\n--- Goldberger-Treiman Relation ---\n");
    double gA = 1.276;
    double MN = 0.938;
    double g_piNN_pred = goldberger_treiman_g_piNN(gA, MN, fpi);
    double g_piNN_exp = 13.1;

    printf("  g_A       = %.3f\n", gA);
    printf("  M_N       = %.3f GeV\n", MN);
    printf("  f_π       = %.4f GeV\n", fpi);
    printf("  g_πNN(pred) = %.4f  (expt: %.1f)\n", g_piNN_pred, g_piNN_exp);
    printf("  GT test:   deviation = %.2f%%\n",
           100.0 * goldberger_treiman_test(gA, MN, g_piNN_exp, fpi));

    /* ─── Nucleon Sigma Term ──────────────────────────────────────── */

    printf("\n--- Nucleon Sigma Term and Strangeness ---\n");
    double c1_val = -0.9;  /* LEC (GeV^-1) */
    double sigma_piN = nucleon_sigma_term_GeV(fpi, m_pi, c1_val);
    printf("  σ_πN (from c1) = %.1f MeV\n", sigma_piN * 1000.0);

    double sigma0 = 0.035;  /* sigma term without strangeness (GeV) */
    double y = strangeness_content_y(sigma_piN, sigma0);
    printf("  Strangeness content y = %.3f\n", y);
    printf("  (y ≈ 0.1-0.2 from lattice QCD + phenomenology)\n");

    /* ─── Chiral Lagrangian Construction ──────────────────────────── */

    printf("\n--- SU(2) Chiral Lagrangian ---\n");
    /* Ground state: π = 0 → U = I */
    double pi_vac[3] = {0.0, 0.0, 0.0};
    double U_re[4], U_im[4];
    chiral_field_u2(pi_vac, fpi, U_re, U_im);
    printf("  U(π=0) = I (identity): U_re = [%.2f, %.2f; %.2f, %.2f]\n",
           U_re[0], U_re[1], U_re[2], U_re[3]);

    /* Small pion field */
    double pi_small[3] = {0.01, 0.0, 0.0};
    chiral_field_u2(pi_small, fpi, U_re, U_im);
    printf("  U(π₁=0.01) = [%.4f + i%.4f,  %.4f + i%.4f;\n",
           U_re[0], U_im[0], U_re[1], U_im[1]);
    printf("                %.4f + i%.4f,  %.4f + i%.4f]\n",
           U_re[2], U_im[2], U_re[3], U_im[3]);

    /* Mass term */
    double L_mass = chiral_lagrangian_mass_O_p2(mu, md, fpi, B0, U_re, U_im);
    printf("\n  L_mass = %.6f GeV^4 (mass term of chiral Lagrangian)\n", L_mass);

    /* ─── Chiral Group ─────────────────────────────────────────────── */

    printf("\n--- Chiral Group Counting ---\n");
    printf("  N_f  N_GB  SU(N_f)_L × SU(N_f)_R → SU(N_f)_V\n");
    printf("  ---  ----  -----------------------------------\n");
    for (int nf = 2; nf <= 5; nf++) {
        int ngb = chiral_n_goldstone_bosons(nf);
        printf("  %3d   %3d   SU(%d)×SU(%d) → SU(%d)\n", nf, ngb, nf, nf, nf);
    }

    printf("\n==========================================================\n");
    printf("  Chiral symmetry provides a systematic framework for\n");
    printf("  low-energy QCD. Key predictions:\n");
    printf("    - Pion is the (pseudo-)Goldstone boson of χSB\n");
    printf("    - Meson masses from GMOR relate to quark masses\n");
    printf("    - ππ scattering at LO involves no free parameters\n");
    printf("    - ChPT provides a systematic expansion in p/Λ_χ\n");
    printf("==========================================================\n");

    return 0;
}
