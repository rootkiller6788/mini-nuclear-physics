#include <stdio.h>
#include <math.h>
#include "radioactivity.h"
#include "nuclear_medicine.h"

int main(void) {
    printf("=== Tc-99m Generator Simulation ===\n\n");

    printf("99Mo (t1/2=65.94h) -> 99mTc (t1/2=6.01h) -> 99Tc\n");
    printf("\nGenerator loaded with 10 GBq of 99Mo\n\n");

    double A_Mo0 = 10.0e9; /* 10 GBq */
    printf("Time since last elution | 99Mo act [GBq] | 99mTc act [GBq]\n");
    printf("------------------------|-----------------|------------------\n");

    double times_h[] = {0.0, 6.0, 12.0, 23.0, 24.0, 48.0, 72.0};
    for (int i = 0; i < 7; i++) {
        double Tc_Bq, Mo_Bq;
        tc99m_generator_yield(A_Mo0, times_h[i], &Tc_Bq, &Mo_Bq);
        printf("%22.0f h |%15.2f |%16.2f\n",
               times_h[i], Mo_Bq / 1e9, Tc_Bq / 1e9);
    }

    printf("\nPeak Tc-99m time: %.1f h\n", tc99m_generator_peak_time_h());
    printf("\nMedical isotopes in database:\n");
    for (int i = 0; i < 5; i++) {
        const MedicalIsotope *mi = medical_isotope_by_index(i);
        if (mi) printf("  %-10s Z=%-2d A=%-3d t1/2=%.1fh  use: %s\n",
                       mi->name, mi->Z, mi->A, mi->half_life_h, mi->use);
    }

    printf("\nDone.\n");
    return 0;
}
