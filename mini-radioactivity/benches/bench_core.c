#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "radioactivity.h"
#include "alpha_decay.h"
#include "beta_decay.h"
#include "decay_chain.h"

static double get_time_sec(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== mini-radioactivity Benchmarks ===\n\n");

    /* Bateman chain solve */
    DecayChain *c = uranium238_series();
    int n = c ? c->length : 10;

    double N0 = 1.0e20;
    double N[16];

    double t0 = get_time_sec();
    int reps = 10000;
    for (int i = 0; i < reps; i++) {
        bateman_solve(c, N0, 1.0e10 * (double)i / reps, N);
    }
    double t1 = get_time_sec();
    printf("Bateman chain (%d members, %d reps): %.3f s (%.1f us/call)\n",
           n, reps, t1 - t0, (t1 - t0) / reps * 1e6);

    /* Fermi integral benchmark */
    t0 = get_time_sec();
    for (int i = 0; i < 1000; i++) {
        fermi_integral_f(16, 1.71, 0, 201);
    }
    t1 = get_time_sec();
    printf("Fermi integral (201 pts, 1000 reps): %.3f s (%.1f us/call)\n",
           t1 - t0, (t1 - t0) / 1000 * 1e6);

    /* Poisson probability */
    t0 = get_time_sec();
    double sum = 0.0;
    for (int i = 0; i < 100000; i++) {
        sum += decay_poisson_prob(i % 50, 25.0);
    }
    t1 = get_time_sec();
    printf("Poisson prob (100k reps): %.3f s (%.1f ns/call), checksum=%.6f\n",
           t1 - t0, (t1 - t0) / 100000 * 1e9, sum);

    /* Decay law */
    t0 = get_time_sec();
    for (int i = 0; i < 1000000; i++) {
        decay_law_N(1000.0, 0.001, (double)i);
    }
    t1 = get_time_sec();
    printf("Decay law (1M reps): %.3f s (%.1f ns/call)\n",
           t1 - t0, (t1 - t0) / 1000000 * 1e9);

    if (c) decay_chain_free(c);
    printf("\nDone.\n");
    return 0;
}
