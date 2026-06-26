#include <stdio.h>
#include <math.h>
#include "radioactivity.h"
#include "radioactive_dating.h"

int main(void) {
    printf("=== Radiocarbon Dating Examples ===\n\n");

    printf("C-14 half-life (Cambridge): %.1f yr\n", C14_HALF_LIFE_CAMBRIDGE_YR);
    printf("C-14 half-life (Libby):     %.1f yr\n\n", C14_HALF_LIFE_LIBBY_YR);

    printf("Sample Ages:\n");
    double fractions[] = {0.95, 0.50, 0.25, 0.10, 0.01};
    const char *labels[] = {"Modern organism", "1 half-life", "2 half-lives",
                            "~3.3 half-lives", "~6.6 half-lives"};

    for (int i = 0; i < 5; i++) {
        double age_c = radiocarbon_age_yr(fractions[i], 1);
        double age_l = radiocarbon_age_yr(fractions[i], 0);
        double cal = radiocarbon_calibrate_approx(age_l);
        printf("  %-16s F14C=%.2f  Age(Camb)=%.0f yr  Age(Libby)=%.0f yr"
               labels[i], fractions[i], age_c, age_l);
        if (age_l < 20000) printf("  Cal=%.0f yr", cal);
        printf("\n");
    }

    printf("\nDone.\n");
    return 0;
}
