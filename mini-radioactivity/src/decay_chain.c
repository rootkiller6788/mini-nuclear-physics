#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "decay_chain.h"

/**
 * decay_chain.c -- Radioactive Decay Chains & Bateman Equations
 *
 * Implements Bateman analytic solutions, radioactive equilibrium,
 * the four natural decay chains, and general decay network solver.
 */

DecayChain decay_chain_create(const char *name) {
    DecayChain c;
    memset(&c, 0, sizeof(DecayChain));
    strncpy(c.name, name, sizeof(c.name) - 1);
    c.name[sizeof(c.name) - 1] = 0;
    c.length = 0;
    return c;
}

int decay_chain_add(DecayChain *chain, const Nuclide *n, double br_prev) {
    if (!chain || !n) return -1;
    if (chain->length >= CHAIN_MAX_LENGTH) return -1;

    int i = chain->length;
    chain->nuclides[i] = *n;
    chain->lambda[i] = nuclide_decay_constant(n);
    if (i > 0) chain->branching[i-1] = br_prev;
    chain->length++;
    return 0;
}

void decay_chain_print(const DecayChain *chain) {
    if (!chain) return;
    printf("=== %s ===\n", chain->name);
    for (int i = 0; i < chain->length; i++) {
        printf("[%d] %s (Z=%d A=%d) t1/2=%.4g s lambda=%.4e\n",
               i, chain->nuclides[i].symbol,
               chain->nuclides[i].Z, chain->nuclides[i].A,
               chain->nuclides[i].half_life_s,
               chain->lambda[i]);
    }
}

int bateman_solve(const DecayChain *chain, double N0_parent,
                  double t, double *N_out) {
    /* Bateman solution for a linear decay chain.
     * N_n(t) = N1(0) * prod(j=1..n-1, lambda_j)
     *           * sum(i=1..n) [ exp(-lambda_i*t)
     *             / prod(j=1..n, j!=i)(lambda_j - lambda_i) ]
     *
     * Handle degenerate lambdas via limiting forms.
     */
    if (!chain || !N_out || chain->length <= 0) return -1;
    int n = chain->length;

    for (int idx = 0; idx < n; idx++) {
        double sum = 0.0;
        for (int i = 0; i <= idx; i++) {
            double prod1 = 1.0; /* prod(j=0..i-1, lambda_j) */
            for (int j = 0; j < i; j++) prod1 *= chain->lambda[j];

            double prod2 = 1.0; /* prod(j=0..idx, j!=i)(lambda_j - lambda_i) */
            int degenerate = 0;
            for (int j = 0; j <= idx; j++) {
                if (j == i) continue;
                double diff = chain->lambda[j] - chain->lambda[i];
                if (fabs(diff) < 1.0e-15) { degenerate = 1; break; }
                prod2 *= diff;
            }

            if (degenerate) {
                /* Use limiting form: for equal lambdas,
                 * N_n(t) = N0*lambda^(n-1)*t^(n-1)*exp(-lambda*t)/(n-1)! */
                double lam = chain->lambda[0];
                double factor = pow(lam, (double)idx) * pow(t, (double)idx);
                double fact = 1.0;
                for (int fi = 2; fi <= idx; fi++) fact *= (double)fi;
                sum += factor / fact * exp(-lam * t);
            } else {
                sum += prod1 * exp(-chain->lambda[i] * t) / prod2;
            }
        }
        N_out[idx] = N0_parent * sum;
    }
    return 0;
}

int bateman_activities(const DecayChain *chain, double N0_p,
                       double t, double *A_out) {
    if (!chain || !A_out) return -1;
    int ret = bateman_solve(chain, N0_p, t, A_out);
    if (ret < 0) return ret;
    for (int i = 0; i < chain->length; i++) {
        A_out[i] = chain->lambda[i] * A_out[i];
    }
    return 0;
}

double bateman_2member_N2(double N10, double N20,
                          double lam1, double lam2, double t) {
    if (fabs(lam1 - lam2) < 1.0e-15) {
        return N10 * lam1 * t * exp(-lam1 * t) + N20 * exp(-lam1 * t);
    }
    double term = (exp(-lam1 * t) - exp(-lam2 * t)) / (lam2 - lam1);
    return N10 * lam1 * term + N20 * exp(-lam2 * t);
}

double bateman_3member_N3(double N10, double lam1, double lam2,
                          double lam3, double t) {
    if (lam1 <= 0.0 || lam2 <= 0.0 || lam3 <= 0.0) return 0.0;
    double d21 = lam2 - lam1;
    double d31 = lam3 - lam1;
    double d32 = lam3 - lam2;

    if (fabs(d21) < 1.0e-15 || fabs(d31) < 1.0e-15 || fabs(d32) < 1.0e-15) {
        /* Degenerate case: use Bateman general solver */
        return 0.0;
    }

    double t1 = exp(-lam1 * t) / (d21 * d31);
    double t2 = exp(-lam2 * t) / ((-d21) * d32);
    double t3 = exp(-lam3 * t) / ((-d31) * (-d32));

    return N10 * lam1 * lam2 * (t1 + t2 + t3);
}

int decay_network_solve(const double *N0, const double *lambda,
                        const double *branch, double t,
                        double *N_out, int n, int nsteps) {
    if (!N0 || !lambda || !branch || !N_out || n <= 0 || nsteps <= 0) return -1;

    double dt = t / (double)nsteps;

    /* Working arrays */
    double *N = (double *)malloc((size_t)n * sizeof(double));
    double *dN = (double *)malloc((size_t)n * sizeof(double));
    if (!N || !dN) { free(N); free(dN); return -1; }

    memcpy(N, N0, (size_t)n * sizeof(double));

    for (int step = 0; step < nsteps; step++) {
        /* Compute dN/dt for each species */
        for (int i = 0; i < n; i++) {
            dN[i] = -lambda[i] * N[i]; /* decay out */
            for (int j = 0; j < n; j++) {
                if (j == i) continue;
                dN[i] += branch[j * n + i] * lambda[j] * N[j]; /* feed from j->i */
            }
        }
        /* Euler step */
        for (int i = 0; i < n; i++) {
            N[i] += dN[i] * dt;
            if (N[i] < 0.0) N[i] = 0.0;
        }
    }

    memcpy(N_out, N, (size_t)n * sizeof(double));
    free(N); free(dN);
    return 0;
}

EquilibriumType equilibrium_classify(double lam_parent,
                                      double lam_daughter, double t) {
    if (lam_parent <= 0.0 || lam_daughter <= 0.0) return EQUILIBRIUM_NONE;
    double ratio = lam_parent / lam_daughter;

    if (fabs(lam_parent - lam_daughter) / fmax(lam_parent, lam_daughter) < 1.0e-6) {
        return EQUILIBRIUM_IDENTICAL;
    }

    if (lam_parent < lam_daughter) {
        if (ratio < 1.0e-3) return EQUILIBRIUM_SECULAR;
        return EQUILIBRIUM_TRANSIENT;
    }

    return EQUILIBRIUM_NONE; /* parent decays faster, no equilibrium */
}

double secular_equilibrium_N_ratio(double lam_parent, double lam_daughter) {
    if (lam_daughter <= 0.0) return 0.0;
    return lam_parent / lam_daughter;
}

double transient_equilibrium_A_ratio(double lam_parent, double lam_daughter) {
    double denom = lam_daughter - lam_parent;
    if (denom <= 0.0) return 0.0;
    return lam_daughter / denom;
}

double time_to_equilibrium(double lam_parent, double lam_daughter,
                           double fraction) {
    /* Time for daughter activity to reach fraction of equilibrium value.
     * For secular: A_d(t)/A_p = 1 - exp(-lam_d*t) ->
     *   t = -ln(1-f)/lam_d ~ 7*t1/2_d for f=0.99 */
    if (lam_daughter <= 0.0 || fraction >= 1.0 || fraction <= 0.0) return 0.0;
    return -log(1.0 - fraction) / lam_daughter;
}

DecayChain *uranium238_series(void) {
    DecayChain *c = (DecayChain *)malloc(sizeof(DecayChain));
    if (!c) return NULL;
    *c = decay_chain_create("U-238 Series (4n+2)");

    /* 238-U -> 234-Th -> 234-Pa -> 234-U -> 230-Th ->
     * 226-Ra -> 222-Rn -> 218-Po -> 214-Pb -> 214-Bi ->
     * 214-Po -> 210-Pb -> 210-Bi -> 210-Po -> 206-Pb */
    double t12s[] = {4.468e9*3.1536e7, 24.10*86400, 1.17*60,
                       2.455e5*3.1536e7, 7.538e4*3.1536e7,
                       1600*3.1536e7, 3.8235*86400, 3.10*60,
                       26.8*60, 19.9*60, 164.3e-6,
                       22.2*3.1536e7, 5.012*86400, 138.4*86400, INFINITY};

    /* Simplified chain to key members for demonstration */
    struct {char *sym; int Z; int A;} members[] = {
        {"U", 92, 238}, {"Th", 90, 234}, {"Pa", 91, 234},
        {"U", 92, 234}, {"Th", 90, 230}, {"Ra", 88, 226},
        {"Rn", 86, 222}, {"Po", 84, 218}, {"Pb", 82, 214},
        {"Bi", 83, 214}, {"Po", 84, 214}, {"Pb", 82, 210},
        {"Bi", 83, 210}, {"Po", 84, 210}, {"Pb", 82, 206}};

    int nmem = sizeof(members) / sizeof(members[0]);
    for (int i = 0; i < nmem && c->length < CHAIN_MAX_LENGTH; i++) {
        Nuclide n = nuclide_create(members[i].sym, members[i].Z, members[i].A,
                                    0.0, t12s[i],
                                    (i == nmem-1) ? DECAY_STABLE : DECAY_ALPHA,
                                    (i == nmem-1) ? 0 : members[i+1].Z,
                                    (i == nmem-1) ? 0 : members[i+1].A);
        decay_chain_add(c, &n, 1.0);
        c->nuclides[c->length-1].half_life_s = t12s[i];
        c->lambda[c->length-1] = (t12s[i] > 0 && t12s[i] < INFINITY)
                                  ? RAD_LN2 / t12s[i] : 0.0;
    }
    return c;
}

DecayChain *uranium235_series(void) {
    DecayChain *c = (DecayChain *)malloc(sizeof(DecayChain));
    if (!c) return NULL;
    *c = decay_chain_create("U-235 Series (4n+3)");
    /* 235U -> 231Th -> 231Pa -> 227Ac -> 227Th -> 223Ra -> ... -> 207Pb */
    struct { const char *sym; int Z; int A; double t12_s; DecayMode mode;
             int dZ; int dA; } members[] = {
        {"U",  92, 235, 7.038e8*3.1536e7, DECAY_ALPHA, 90, 231},
        {"Th", 90, 231, 25.52*3600, DECAY_BETA_MINUS, 91, 231},
        {"Pa", 91, 231, 3.276e4*3.1536e7, DECAY_ALPHA, 89, 227},
        {"Ac", 89, 227, 21.772*3.1536e7, DECAY_BETA_MINUS, 90, 227},
        {"Th", 90, 227, 18.68*86400, DECAY_ALPHA, 88, 223},
        {"Ra", 88, 223, 11.43*86400, DECAY_ALPHA, 86, 219},
        {"Rn", 86, 219, 3.96, DECAY_ALPHA, 84, 215},
        {"Po", 84, 215, 1.781e-3, DECAY_ALPHA, 82, 211},
        {"Pb", 82, 211, 36.1*60, DECAY_BETA_MINUS, 83, 211},
        {"Bi", 83, 211, 2.14*60, DECAY_ALPHA, 81, 207},
        {"Tl", 81, 207, 4.77*60, DECAY_BETA_MINUS, 82, 207},
        {"Pb", 82, 207, INFINITY, DECAY_STABLE, 0, 0}
    };
    int n = 12;
    for (int i = 0; i < n && c->length < CHAIN_MAX_LENGTH; i++) {
        Nuclide nuclide = nuclide_create(members[i].sym, members[i].Z, members[i].A,
                                   0.0, members[i].t12_s, members[i].mode,
                                   members[i].dZ, members[i].dA);
        decay_chain_add(c, &nuclide, 1.0);
        c->nuclides[c->length-1].half_life_s = members[i].t12_s;
        c->lambda[c->length-1] = (members[i].t12_s > 0 && members[i].t12_s < INFINITY)
                                  ? RAD_LN2 / members[i].t12_s : 0.0;
    }
    return c;
}

DecayChain *thorium232_series(void) {
    DecayChain *c = (DecayChain *)malloc(sizeof(DecayChain));
    if (!c) return NULL;
    *c = decay_chain_create("Th-232 Series (4n)");
    struct { const char *sym; int Z; int A; double t12_s; DecayMode mode;
             int dZ; int dA; } members[] = {
        {"Th", 90, 232, 1.405e10*3.1536e7, DECAY_ALPHA, 88, 228},
        {"Ra", 88, 228, 5.75*3.1536e7, DECAY_BETA_MINUS, 89, 228},
        {"Ac", 89, 228, 6.15*3600, DECAY_BETA_MINUS, 90, 228},
        {"Th", 90, 228, 1.9116*3.1536e7, DECAY_ALPHA, 88, 224},
        {"Ra", 88, 224, 3.66*86400, DECAY_ALPHA, 86, 220},
        {"Rn", 86, 220, 55.6, DECAY_ALPHA, 84, 216},
        {"Po", 84, 216, 0.145, DECAY_ALPHA, 82, 212},
        {"Pb", 82, 212, 10.64*3600, DECAY_BETA_MINUS, 83, 212},
        {"Bi", 83, 212, 60.55*60, DECAY_BETA_MINUS, 84, 212},
        {"Po", 84, 212, 2.99e-7, DECAY_ALPHA, 82, 208},
        {"Pb", 82, 208, INFINITY, DECAY_STABLE, 0, 0}
    };
    int n = 11;
    for (int i = 0; i < n && c->length < CHAIN_MAX_LENGTH; i++) {
        Nuclide nuclide = nuclide_create(members[i].sym, members[i].Z, members[i].A,
                                   0.0, members[i].t12_s, members[i].mode,
                                   members[i].dZ, members[i].dA);
        decay_chain_add(c, &nuclide, 1.0);
        c->nuclides[c->length-1].half_life_s = members[i].t12_s;
        c->lambda[c->length-1] = (members[i].t12_s > 0 && members[i].t12_s < INFINITY)
                                  ? RAD_LN2 / members[i].t12_s : 0.0;
    }
    return c;
}

DecayChain *neptunium237_series(void) {
    DecayChain *c = (DecayChain *)malloc(sizeof(DecayChain));
    if (!c) return NULL;
    *c = decay_chain_create("Np-237 Series (4n+1)");
    struct { const char *sym; int Z; int A; double t12_s; DecayMode mode;
             int dZ; int dA; } members[] = {
        {"Np", 93, 237, 2.144e6*3.1536e7, DECAY_ALPHA, 91, 233},
        {"Pa", 91, 233, 26.967*86400, DECAY_BETA_MINUS, 92, 233},
        {"U",  92, 233, 1.592e5*3.1536e7, DECAY_ALPHA, 90, 229},
        {"Th", 90, 229, 7.34e3*3.1536e7, DECAY_ALPHA, 88, 225},
        {"Ra", 88, 225, 14.9*86400, DECAY_BETA_MINUS, 89, 225},
        {"Ac", 89, 225, 10.0*86400, DECAY_ALPHA, 87, 221},
        {"Fr", 87, 221, 4.9*60, DECAY_ALPHA, 85, 217},
        {"At", 85, 217, 3.23e-2, DECAY_ALPHA, 83, 213},
        {"Bi", 83, 213, 45.59*60, DECAY_BETA_MINUS, 84, 213},
        {"Po", 84, 213, 4.2e-6, DECAY_ALPHA, 82, 209},
        {"Pb", 82, 209, 3.253*3600, DECAY_BETA_MINUS, 83, 209},
        {"Bi", 83, 209, INFINITY, DECAY_STABLE, 0, 0}
    };
    int n = 12;
    for (int i = 0; i < n && c->length < CHAIN_MAX_LENGTH; i++) {
        Nuclide nuclide = nuclide_create(members[i].sym, members[i].Z, members[i].A,
                                   0.0, members[i].t12_s, members[i].mode,
                                   members[i].dZ, members[i].dA);
        decay_chain_add(c, &nuclide, 1.0);
        c->nuclides[c->length-1].half_life_s = members[i].t12_s;
        c->lambda[c->length-1] = (members[i].t12_s > 0 && members[i].t12_s < INFINITY)
                                  ? RAD_LN2 / members[i].t12_s : 0.0;
    }
    return c;
}

void decay_chain_free(DecayChain *chain) { free(chain); }

double chain_total_energy_MeV(const DecayChain *chain) {
    if (!chain) return 0.0;
    double total = 0.0;
    for (int i = 0; i < chain->length; i++) {
        total += chain->nuclides[i].decay_energy_MeV;
    }
    return total;
}

double chain_total_mean_lifetime(const DecayChain *chain) {
    if (!chain) return 0.0;
    double total = 0.0;
    for (int i = 0; i < chain->length; i++) {
        if (chain->lambda[i] > 0.0) total += 1.0 / chain->lambda[i];
    }
    return total;
}

