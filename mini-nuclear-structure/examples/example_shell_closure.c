/**
 * @file example_shell_closure.c
 * @brief Example: Nuclear shell model magic numbers and shell closures
 *
 * Demonstrates shell spectrum generation from harmonic oscillator +
 * spin-orbit coupling, showing how magic numbers 2,8,20,28,50,82,126
 * emerge from the Nilsson Hamiltonian.
 *
 * Compile: gcc -o example_shell_closure example_shell_closure.c ../src/shell_model.c -I../include -lm
 */
#include <stdio.h>
#include <math.h>
#include "../include/shell_model.h"
#include "../include/nuclear_constants.h"

int main(void) {
    printf("=== Nuclear Shell Model: Magic Numbers ===\n\n");

    /* Show canonical magic numbers */
    MagicNumbers mn = magic_numbers_get();
    printf("Canonical magic numbers: ");
    for (int i = 0; i < mn.count; i++)
        printf("%d ", mn.numbers[i]);
    printf("\n\n");

    /* Shell spectrum for A ~ 208 (heavy nuclei) */
    double hw0 = NC_HW0(208);
    printf("Harmonic oscillator energy hw0(A=208) = %.2f MeV\n", hw0);

    ShellSpectrum spec = shell_spectrum_build(hw0, NC_LS_KAPPA, 0.32, 6);
    printf("\nSingle-particle levels (Nilsson model, kappa=%.4f, mu=0.32):\n", NC_LS_KAPPA);
    printf("%-8s %-8s %-10s %-10s %-10s %-8s\n",
           "Label", "N", "E_total", "E_HO", "E_LS", "Occ");
    printf("--------------------------------------------------------------\n");

    int cum = 0;
    for (int i = 0; i < spec.n_levels && i < 40; i++) {
        ShellLevel *sl = &spec.levels[i];
        cum += sl->degeneracy;
        printf("%-8s %-8d %-10.2f %-10.2f %-10.2f %-8d",
               sl->label, sl->N_shell,
               sl->e_total, sl->e_ho, sl->e_ls, cum);
        if (sl->is_magic) printf(" <-- MAGIC");
        printf("\n");
    }

    /* Identify large shell gaps */
    printf("\nShell gaps > 0.5*hw0 (potential magic number closures):\n");
    for (int i = 0; i < spec.n_levels - 1; i++) {
        double gap = spec.levels[i+1].e_total - spec.levels[i].e_total;
        if (gap > 0.5 * hw0) {
            printf("  After %s (cumulative %d): gap = %.2f MeV\n",
                   spec.levels[i].label,
                   spec.levels[i].cumulative, gap);
        }
    }

    /* Fill shells for ^208Pb */
    printf("\n--- Shell filling for ^208Pb (Z=82, N=126) ---\n");
    double *occ_p = (double *)calloc((size_t)spec.n_levels, sizeof(double));
    double *occ_n = (double *)calloc((size_t)spec.n_levels, sizeof(double));

    shell_fill(&spec, 82, occ_p);  /* protons */
    shell_fill(&spec, 126, occ_n);  /* neutrons */

    printf("Last occupied proton level: ");
    for (int i = spec.n_levels - 1; i >= 0; i--) {
        if (occ_p[i] > 0.0) {
            printf("%s (occupancy %.1f)\n",
                   spec.levels[i].label, occ_p[i]);
            break;
        }
    }
    printf("Valence proton j = %.1f\n", valence_j(&spec, occ_p));

    printf("Last occupied neutron level: ");
    for (int i = spec.n_levels - 1; i >= 0; i--) {
        if (occ_n[i] > 0.0) {
            printf("%s (occupancy %.1f)\n",
                   spec.levels[i].label, occ_n[i]);
            break;
        }
    }
    printf("Valence neutron j = %.1f\n", valence_j(&spec, occ_n));

    /* Verify doubly-magic ^208Pb */
    printf("\n^208Pb is doubly-magic: Z=%d (magic=%d), N=%d (magic=%d)\n",
           82, is_magic_number(82), 126, is_magic_number(126));

    free(occ_p);
    free(occ_n);
    shell_spectrum_free(&spec);
    return 0;
}
