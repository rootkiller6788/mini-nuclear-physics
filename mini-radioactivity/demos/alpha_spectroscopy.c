#include <stdio.h>
#include <math.h>
#include "radioactivity.h"
#include "alpha_decay.h"

int main(void) {
    printf("=== Alpha Decay Demo ===\n\n");

    /* Common alpha emitters */
    struct { char *name; int Z; int A; double Q_MeV; } emitters[] = {
        {"U-238", 92, 238, 4.270},
        {"U-235", 92, 235, 4.679},
        {"U-234", 92, 234, 4.859},
        {"Th-230", 90, 230, 4.770},
        {"Ra-226", 88, 226, 4.871},
        {"Rn-222", 86, 222, 5.590},
        {"Po-210", 84, 210, 5.407},
        {"Po-214", 84, 214, 7.833},
    };

    printf("%-10s %6s %10s %12s %12s %12s\n",
           "Nuclide", "Q(MeV)", "T_alpha", "Gamow G", "t1/2(s)", "Range(cm)");
    printf("---------- ------ ---------- ------------ ------------ ------------\n");

    for (int i = 0; i < 8; i++) {
        int Zd = emitters[i].Z - 2;
        double G = gamow_factor_approx(Zd, emitters[i].A, emitters[i].Q_MeV);
        double T_alpha = alpha_kinetic_energy_MeV(emitters[i].Q_MeV, emitters[i].A);
        double t12_est = alpha_half_life_estimate(Zd, emitters[i].A,
                                                   emitters[i].Q_MeV, 1.2);
        double range = alpha_range_air_cm(T_alpha);
        printf("%-10s %6.3f %10.3f %12.2f %12.4e %12.4f\n",
               emitters[i].name, emitters[i].Q_MeV, T_alpha,
               G, t12_est, range);
    }

    /* Geiger-Nuttall plot points */
    printf("\n=== Geiger-Nuttall Law ===\n");
    printf("Z_d/sqrt(Q) vs log10(t1/2):\n");
    for (int i = 0; i < 8; i++) {
        int Zd = emitters[i].Z - 2;
        double x = Zd / sqrt(emitters[i].Q_MeV);
        double y = geiger_nuttall_log10_t12(Zd, emitters[i].Q_MeV);
        printf("  %s: Z/sqrt(Q)=%.2f  log10(t1/2)=%.2f\n",
               emitters[i].name, x, y);
    }

    printf("\nDone.\n");
    return 0;
}
