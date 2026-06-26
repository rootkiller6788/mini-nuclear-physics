#include <stdio.h>
#include <math.h>
#include "radioactivity.h"
#include "gamma_decay.h"

int main(void) {
    printf("=== Gamma Attenuation Demo ===\n\n");

    double energies[] = {0.1, 0.2, 0.5, 1.0, 2.0, 5.0};

    printf("Gamma attenuation in lead:\n");
    printf("%8s %12s %8s %8s\n", "E(MeV)", "mu(cm^-1)", "HVL(cm)", "TVL(cm)");
    printf("-------- ------------ -------- --------\n");
    for (int i = 0; i < 6; i++) {
        double mu = mu_lead_approx_cm_inv(energies[i]);
        double hvl = gamma_half_value_layer_cm(mu);
        double tvl = gamma_tenth_value_layer_cm(mu);
        printf("%8.2f %12.4f %8.4f %8.4f\n", energies[i], mu, hvl, tvl);
    }

    printf("\nWeisskopf transition rates for A=100, E_gamma=0.5 MeV:\n");
    printf("%8s %15s %15s\n", "Multipole", "lambda(s^-1)", "t1/2(s)");
    printf("-------- --------------- ---------------\n");
    for (int L = 1; L <= 3; L++) {
        for (int type = 0; type <= 1; type++) {
            double lam = weisskopf_lambda(0.5, 100, L,
                                          type == 0 ? MULTIPOLE_ELECTRIC
                                                    : MULTIPOLE_MAGNETIC);
            double t12 = weisskopf_half_life(0.5, 100, L,
                                             type == 0 ? MULTIPOLE_ELECTRIC
                                                       : MULTIPOLE_MAGNETIC);
            printf("%c%-1d %15.4e %15.4e\n",
                   type == 0 ? (char)69 : (char)77, L, lam, t12);
        }
    }

    printf("\nDone.\n");
    return 0;
}
