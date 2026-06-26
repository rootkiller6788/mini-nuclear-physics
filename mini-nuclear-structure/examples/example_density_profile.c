/**
 * @file example_density_profile.c
 * @brief Example: Nuclear density profiles, form factors, and radial moments
 *
 * Computes Woods-Saxon density distributions for several nuclei,
 * their charge form factors (Fourier transforms), and radial moments.
 * Produces data suitable for plotting nuclear density profiles.
 *
 * Compile: gcc -o example_density_profile example_density_profile.c ../src/nuclear_structure.c -I../include -lm
 */
#include <stdio.h>
#include <math.h>
#include "../include/nuclear_structure.h"
#include "../include/nuclear_constants.h"

int main(void) {
    printf("=== Nuclear Density Profiles and Form Factors ===\n\n");

    /* Select representative nuclei across mass table */
    double nuclei[][2] = {
        {16.0, 8.0},    /* ^16O  - light magic */
        {40.0, 20.0},   /* ^40Ca - medium magic */
        {90.0, 40.0},   /* ^90Zr - semi-magic */
        {120.0, 50.0},  /* ^120Sn - magic Z */
        {208.0, 82.0},  /* ^208Pb - doubly magic */
    };
    const char *names[] = {"^16O", "^40Ca", "^90Zr", "^120Sn", "^208Pb"};
    int n_nuclei = 5;

    /* --- Nuclear radii --- */
    printf("Nuclear Radii (r0 = %.2f fm):\n", NC_R0);
    printf("%-10s %-6s %-12s %-12s %-12s\n",
           "Nucleus", "A", "R [fm]", "R_n [fm]", "Skin [fm]");
    printf("------------------------------------------------------\n");
    for (int i = 0; i < n_nuclei; i++) {
        double A = nuclei[i][0];
        double Z = nuclei[i][1];
        NuclearRadius nr = nuclear_radius_with_skin(A, Z);
        double skin = nr.radius_neutron_fm - nr.radius_fm;
        printf("%-10s %-6.0f %-12.3f %-12.3f %-12.4f\n",
               names[i], A, nr.radius_fm, nr.radius_neutron_fm, skin);
    }

    /* --- Binding energies --- */
    printf("\nBinding Energies (SEMF):\n");
    printf("%-10s %-12s %-8s %-8s %-8s %-8s %-12s\n",
           "Nucleus", "B_total[MeV]", "Vol", "Surf", "Coul", "Asym",
           "B/A [MeV]");
    printf("-----------------------------------------------------------------\n");
    for (int i = 0; i < n_nuclei; i++) {
        double A = nuclei[i][0];
        double Z = nuclei[i][1];
        BindingEnergy be = binding_energy_semi_empirical(A, Z);
        printf("%-10s %-12.1f %-8.0f %-8.0f %-8.0f %-8.0f %-12.3f\n",
               names[i], be.total_binding,
               be.volume_term, be.surface_term,
               be.coulomb_term, be.asymmetry_term,
               be.binding_per_nucleon);
    }

    /* --- Woods-Saxon density profiles --- */
    printf("\nWoods-Saxon Density at r=0 and r=R (should be rho0 and rho0/2):\n");
    printf("%-10s %-8s %-12s %-12s %-12s\n",
           "Nucleus", "rho0", "rho(0)", "rho(R)", "t [fm]");
    printf("----------------------------------------------------------\n");
    for (int i = 0; i < n_nuclei; i++) {
        double A = nuclei[i][0];
        WoodsSaxon ws = woods_saxon_init(A, NC_R0, NC_DIFFUSENESS_A);
        double rho_0 = woods_saxon_density(&ws, 0.0);
        double rho_R = woods_saxon_density(&ws, ws.R);
        printf("%-10s %-8.4f %-12.4f %-12.4f %-12.3f\n",
               names[i], ws.rho0, rho_0, rho_R, ws.t);
    }

    /* --- Radial moments for ^208Pb --- */
    printf("\nRadial Moments for ^208Pb (Woods-Saxon):\n");
    WoodsSaxon ws_pb = woods_saxon_init(208.0, NC_R0, NC_DIFFUSENESS_A);
    RadialMoments rm = radial_moments_alloc(6);
    radial_moments_woods_saxon(&ws_pb, &rm);

    printf("  <r^0> (norm) = %.6f\n", rm.moments[0]);
    printf("  <r^2>        = %.3f fm^2\n", rm.moments[2]);
    printf("  RMS radius    = %.3f fm (exp ~5.50 fm)\n", rm.rms);
    printf("  RMS charge    = %.3f fm (exp ~5.50 fm)\n", rm.rms_ch);
    printf("  <r^4>        = %.1f fm^4\n", rm.moments[4]);
    printf("  <r^6>        = %.1f fm^6\n", rm.moments[6]);
    radial_moments_free(&rm);

    /* --- Form factor for ^208Pb --- */
    printf("\nCharge Form Factor |F(q)|^2 for ^208Pb:\n");
    printf("  q [fm^-1]    |F(q)|^2\n");
    printf("  ----------------------\n");

    int nq = 20;
    FormFactor ff = form_factor_alloc(nq);
    for (int i = 0; i < nq; i++) {
        ff.q_values[i] = 0.2 * (double)i; /* q from 0 to 3.8 fm^-1 */
    }
    form_factor_woods_saxon(&ws_pb, &ff);

    for (int i = 0; i < nq; i++) {
        printf("  %-12.3f %-12.6f\n", ff.q_values[i], ff.F2[i]);
        /* Locate first diffraction minimum (F^2 ~ 0) */
        if (i > 0 && ff.F2[i] < 0.01 && ff.F2[i-1] > 0.01) {
            printf("  *** First minimum near q = %.2f fm^-1 ***\n",
                   ff.q_values[i]);
            double R_eff = 4.49 / ff.q_values[i];
            printf("  *** Effective radius ~ %.2f fm (cf. 7.1 fm) ***\n", R_eff);
        }
    }
    form_factor_free(&ff);

    /* --- Nuclear matter EOS --- */
    printf("\nNuclear Matter Equation of State:\n");
    NuclearMatter nm = nuclear_matter_init();
    printf("  Saturation density: %.3f fm^-3\n", nm.rho_sat);
    printf("  E/A at saturation:  %.1f MeV\n", nm.E_per_A_sat);
    printf("  Incompressibility:  %.0f MeV\n", nm.K_inf);
    printf("  Symmetry energy J:  %.0f MeV\n", nm.J_sym);
    printf("  Slope L:            %.0f MeV\n", nm.L_sym);

    printf("\n  E/A(rho, delta=0):\n");
    for (int i = 0; i < 10; i++) {
        double rho = 0.08 + 0.02 * (double)i;
        double E = nuclear_matter_E_per_A(&nm, rho, 0.0);
        double P = nuclear_matter_pressure(&nm, rho, 0.0);
        printf("    rho=%.2f  E/A=%.2f MeV  P=%.3f MeV/fm^3\n", rho, E, P);
    }

    /* --- 3-parameter Fermi for light nucleus ^16O --- */
    printf("\n3-parameter Fermi density for ^16O (w=0.2):\n");
    Fermi3P f3p = fermi_3p_init(16.0, NC_R0, NC_DIFFUSENESS_A, 0.2);
    printf("  r [fm]    rho(r) [fm^-3]\n");
    printf("  --------------------------\n");
    for (int i = 0; i <= 10; i++) {
        double r = 0.5 * (double)i;
        double rho = fermi_3p_density(&f3p, r);
        printf("  %-9.1f %-14.5f\n", r, rho);
    }

    return 0;
}
