#include <stdio.h>
#include <math.h>
#include "radioactivity.h"
#include "decay_chain.h"

int main(void) {
    printf("=== U-238 Decay Chain Simulation ===\n\n");

    DecayChain *u238 = uranium238_series();
    if (!u238) { printf("Failed to create chain\n"); return 1; }

    printf("Chain: %s\n", u238->name);
    printf("Members: %d\n\n", u238->length);

    /* Simulate Bateman solution at various times */
    double N0 = 1.0e20;
    double times[] = {0.0, 1.0e9 * 3.1536e7, 2.0e9 * 3.1536e7,
                       4.0e9 * 3.1536e7};

    for (int ti = 0; ti < 4; ti++) {
        double t = times[ti];
        double N[16];
        bateman_solve(u238, N0, t, N);

        printf("t = %.2f Ga:\n", t / (1e9 * 3.1536e7));
        for (int i = 0; i < u238->length && i < 5; i++) {
            printf("  %s (Z=%d A=%d): N = %.4e\n",
                   u238->nuclides[i].symbol,
                   u238->nuclides[i].Z,
                   u238->nuclides[i].A, N[i]);
        }
        printf("  ...\n\n");
    }

    decay_chain_free(u238);
    printf("Done.\n");
    return 0;
}
