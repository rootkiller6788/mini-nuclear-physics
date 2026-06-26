/**
 * @file example_rotational_band.c
 * @brief Example: Rotational band of ^238U and comparison with data
 *
 * Demonstrates rigid-rotor, centrifugal stretching, and VMI models
 * for a well-deformed nucleus. Compares R_42 ratio to experimental value.
 *
 * Compile: gcc -o example_rotational_band example_rotational_band.c ../src/collective_model.c -I../include -lm
 */
#include <stdio.h>
#include <math.h>
#include "../include/collective_model.h"
#include "../include/nuclear_constants.h"

int main(void) {
    printf("=== Rotational Band of ^238U ===\n\n");

    /* ^238U: well-deformed actinide, beta2 ~ 0.29, ground-state band */
    double A = 238.0;
    double beta2 = 0.29;
    double r0 = NC_R0;

    /* Moment of inertia */
    MomentOfInertia moi = moment_of_inertia_compute(A, r0, beta2);
    printf("Moment of inertia for ^238U (beta2=%.2f):\n", beta2);
    printf("  I_rigid  = %.2f MeV^-1\n", moi.I_rigid);
    printf("  I_irrot  = %.2f MeV^-1\n", moi.I_irrot);
    printf("  I_irrot/I_rigid = %.3f\n\n", moi.I_irrot / moi.I_rigid);

    /* Pairing reduction */
    double Delta = pairing_gap_average(A);
    double hw0 = NC_HW0(A);
    double I_eff = moment_of_inertia_pairing_reduced(&moi, Delta, hw0);
    printf("Pairing gap Delta = %.2f MeV\n", Delta);
    printf("hw0 = %.2f MeV\n", hw0);
    printf("I_eff (pairing-reduced) = %.2f MeV^-1\n", I_eff);
    printf("I_eff/I_rigid = %.3f (experimental ~0.5-0.6)\n\n", I_eff / moi.I_rigid);

    /* Rotational band with effective moment */
    RotationalBand band = rotational_band_alloc(8, 0, +1);
    band.I_fitted = I_eff;
    rotational_energies_rigid(&band);

    printf("Rigid-rotor energies:\n");
    printf("  J^pi     E [MeV]    E_exp [MeV]\n");
    printf("  ---------------------------------\n");
    double E_exp[] = {0.0, 0.045, 0.148, 0.307, 0.518, 0.776, 1.077, 1.416};
    for (int i = 0; i < band.n_states; i++) {
        printf("  %.0f^+     %.3f       %.3f\n",
               band.spin[i], band.energy[i],
               (i < 8) ? E_exp[i] : 0.0);
    }

    printf("\nR_42 = E(4+)/E(2+) = %.3f (ideal rigid = %.3f, exp ~3.30)\n",
           band.r_42, 10.0/3.0);

    /* Centrifugal stretching */
    RotationalBand band_stretch = rotational_band_alloc(8, 0, +1);
    double A_coeff = 1.0 / (2.0 * I_eff);
    double B_coeff = -0.0005; /* small negative B */
    rotational_energies_stretching(&band_stretch, A_coeff, B_coeff);
    printf("\nWith centrifugal stretching (B=%.6f):\n", B_coeff);
    printf("  J^pi     E [MeV]\n");
    printf("  -----------------\n");
    for (int i = 0; i < band_stretch.n_states; i++) {
        printf("  %.0f^+     %.3f\n",
               band_stretch.spin[i], band_stretch.energy[i]);
    }

    /* VMI model */
    printf("\nVMI model (I0=%.1f, C=%.1f):\n", I_eff * 0.8, 100.0);
    double J_vals[] = {0, 2, 4, 6, 8, 10};
    double E_vmi[6];
    vmi_band(J_vals, 6, I_eff * 0.8, 100.0, E_vmi);
    for (int i = 0; i < 6; i++) {
        if (J_vals[i] > 0)
            printf("  %.0f^+     %.3f MeV\n", J_vals[i], E_vmi[i]);
    }

    /* E2 transitions */
    double Q0 = 11.0; /* intrinsic quadrupole moment [e*barn] ~ 1100 e*fm^2 */
    rotational_e2_transitions(&band, Q0 * 100.0); /* convert barn->fm^2 */
    printf("\nB(E2) transitions (Q0 = %.0f e*fm^2):\n", Q0 * 100.0);
    for (int i = 1; i < band.n_states; i++) {
        if (band.e2_transition[i] > 0.0)
            printf("  B(E2; %.0f->%.0f) = %.1f e^2*fm^4\n",
                   band.spin[i], band.spin[i]-2.0,
                   band.e2_transition[i]);
    }

    /* Giant resonances for ^238U */
    printf("\nGiant Resonances for ^238U:\n");
    printf("  GMR (breathing mode): %.1f MeV\n", giant_monopole_energy(A));
    printf("  GQR (quadrupole):     %.1f MeV\n", giant_quadrupole_energy(A));

    rotational_band_free(&band);
    rotational_band_free(&band_stretch);
    return 0;
}
