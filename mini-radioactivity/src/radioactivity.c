#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "radioactivity.h"

/**
 * radioactivity.c -- Core Radioactive Decay Implementations
 */

const char *decay_mode_name(DecayMode mode) {
    switch (mode) {
        case DECAY_ALPHA: return "alpha";
        case DECAY_BETA_MINUS: return "beta-minus";
        case DECAY_BETA_PLUS: return "beta-plus";
        case DECAY_ELECTRON_CAPTURE: return "electron-capture";
        case DECAY_GAMMA_IT: return "gamma (IT)";
        case DECAY_INTERNAL_CONVERSION: return "internal-conversion";
        case DECAY_SPONTANEOUS_FISSION: return "spontaneous-fission";
        case DECAY_PROTON_EMISSION: return "proton-emission";
        case DECAY_NEUTRON_EMISSION: return "neutron-emission";
        case DECAY_CLUSTER_EMISSION: return "cluster-emission";
        case DECAY_DOUBLE_BETA_MINUS: return "double-beta-minus";
        case DECAY_DOUBLE_BETA_PLUS: return "double-beta-plus";
        case DECAY_STABLE: return "stable";
        default: return "unknown";
    }
}

const char *decay_mode_symbol(DecayMode mode) {
    switch (mode) {
        case DECAY_ALPHA: return "alpha";
        case DECAY_BETA_MINUS: return "beta-";
        case DECAY_BETA_PLUS: return "beta+";
        case DECAY_ELECTRON_CAPTURE: return "EC";
        case DECAY_GAMMA_IT: return "gamma";
        case DECAY_INTERNAL_CONVERSION: return "IC";
        case DECAY_SPONTANEOUS_FISSION: return "SF";
        case DECAY_PROTON_EMISSION: return "p";
        case DECAY_NEUTRON_EMISSION: return "n";
        case DECAY_CLUSTER_EMISSION: return "cluster";
        case DECAY_DOUBLE_BETA_MINUS: return "2nbb";
        case DECAY_DOUBLE_BETA_PLUS: return "2nb+";
        case DECAY_STABLE: return "stable";
        default: return "?";
    }
}

Nuclide nuclide_create(const char *sym, int Z, int A,
                       double me_k, double t12, DecayMode mode,
                       int dZ, int dA) {
    Nuclide n;
    memset(&n, 0, sizeof(Nuclide));
    strncpy(n.symbol, sym, sizeof(n.symbol) - 1);
    n.symbol[sizeof(n.symbol) - 1] = 0;
    n.Z = Z; n.A = A;
    n.mass_excess_keV = me_k;
    n.half_life_s = t12;
    n.primary_mode = mode;
    n.daughter_Z = dZ; n.daughter_A = dA;
    n.branching_ratio = 1.0;
    if (t12 <= 0.0) {
        n.half_life_s = INFINITY;
        n.is_stable = 1;
        n.specific_activity_Bq_per_g = 0.0;
    } else {
        n.is_stable = 0;
        double lam = RAD_LN2 / t12;
        n.specific_activity_Bq_per_g = (lam * RAD_NA) / (double)A;
    }
    n.decay_energy_MeV = 0.0;
    return n;
}

void nuclide_print(const Nuclide *n) {
    if (!n) return;
    printf("=== %s (Z=%d A=%d N=%d) ===\n", n->symbol, n->Z, n->A, n->A - n->Z);
    printf("Mass excess: %+.2f keV\n", n->mass_excess_keV);
    if (n->is_stable) {
        printf("STABLE\n");
    } else {
        double t12 = n->half_life_s;
        const char *tu = "s";
        if      (t12 >= 3.1536e16) { t12 /= 3.1536e16; tu = "Ga"; }
        else if (t12 >= 3.1536e13) { t12 /= 3.1536e13; tu = "Ma"; }
        else if (t12 >= 3.1536e10) { t12 /= 3.1536e10; tu = "ka"; }
        else if (t12 >= 86400.0)   { t12 /= 86400.0;   tu = "d";  }
        else if (t12 >= 3600.0)    { t12 /= 3600.0;    tu = "h";  }
        else if (t12 >= 60.0)      { t12 /= 60.0;      tu = "min";}
        printf("t1/2 = %.4g %s, lambda = %.4e s^-1\n", t12, tu, nuclide_decay_constant(n));
        printf("Mode: %s, Q = %.3f MeV\n", decay_mode_name(n->primary_mode), n->decay_energy_MeV);
        printf("Daughter: Z=%d A=%d\n", n->daughter_Z, n->daughter_A);
        printf("Specific activity: %.4e Bq/g\n", nuclide_specific_activity(n));
    }
}

double nuclide_decay_constant(const Nuclide *n) {
    if (!n || n->is_stable) return 0.0;
    return RAD_LN2 / n->half_life_s;
}

double nuclide_mean_lifetime(const Nuclide *n) {
    if (!n || n->is_stable) return INFINITY;
    return n->half_life_s / RAD_LN2;
}

double nuclide_specific_activity(const Nuclide *n) {
    if (!n || n->is_stable) return 0.0;
    double lam = RAD_LN2 / n->half_life_s;
    return lam * RAD_NA / (double)n->A;
}

double nuclide_atoms_per_gram(const Nuclide *n) {
    if (!n) return 0.0;
    return RAD_NA / (double)n->A;
}

/* Poisson statistics -- Knoll Ch.3 */
double decay_expected_count(double N0, double lam, double t) {
    if (N0 <= 0.0 || lam <= 0.0 || t <= 0.0) return 0.0;
    return N0 * (1.0 - exp(-lam * t));
}

double decay_poisson_prob(int k, double mu) {
    if (k < 0 || mu < 0.0) return 0.0;
    if (mu == 0.0) return (k == 0) ? 1.0 : 0.0;
    double logP = k * log(mu) - mu;
    if (k <= 10) {
        double lf = 0.0;
        for (int i = 2; i <= k; i++) lf += log((double)i);
        logP -= lf;
    } else {
        logP -= k * log((double)k) - k + 0.5 * log(2.0 * M_PI * k);
    }
    return exp(logP);
}

double decay_count_uncertainty(double k) {
    if (k < 0.0) return 0.0;
    return sqrt(k);
}

double decay_binomial_prob(int k, double N0, double p_decay) {
    if (k < 0 || N0 <= 0.0 || p_decay < 0.0 || p_decay > 1.0) return 0.0;
    if (k > (int)N0) return 0.0;
    double mu = N0 * p_decay;
    double sigma = sqrt(N0 * p_decay * (1.0 - p_decay));
    if (sigma < 1.0e-12) return (k == (int)(mu + 0.5)) ? 1.0 : 0.0;
    double z = ((double)k - mu) / sigma;
    return exp(-0.5 * z * z) / (sigma * sqrt(2.0 * M_PI));
}

double mixture_activity(const double *N0, const double *lam,
                        int n_species, double t) {
    if (!N0 || !lam || n_species <= 0 || t < 0.0) return 0.0;
    double A = 0.0;
    for (int i = 0; i < n_species; i++)
        if (lam[i] > 0.0 && N0[i] > 0.0)
            A += lam[i] * N0[i] * exp(-lam[i] * t);
    return A;
}

double mixture_effective_lambda(const double *N0, const double *lam,
                                 int n_species, double t) {
    if (!N0 || !lam || n_species <= 0) return 0.0;
    double At = 0.0, Nt = 0.0;
    for (int i = 0; i < n_species; i++) {
        if (N0[i] > 0.0) {
            double Ni = N0[i];
            if (lam[i] > 0.0) Ni *= exp(-lam[i] * t);
            At += lam[i] * Ni;
            Nt += Ni;
        }
    }
    return (Nt > 0.0) ? (At / Nt) : 0.0;
}

double qvalue_alpha_keV(double pm, double dm) {
    return pm - dm - 2424.915; /* 4He mass excess keV */
}

double qvalue_beta_minus_keV(double pm, double dm) {
    return pm - dm;
}

double qvalue_beta_plus_keV(double pm, double dm) {
    return pm - dm - 1022.0;
}

double qvalue_ec_keV(double pm, double dm, double Be) {
    return pm - dm - Be;
}

double partial_half_life(double t12_total, double br) {
    if (br <= 0.0 || br > 1.0) return INFINITY;
    return t12_total / br;
}

double partial_decay_constant(double lam_total, double br) {
    if (br < 0.0 || br > 1.0) return 0.0;
    return lam_total * br;
}

