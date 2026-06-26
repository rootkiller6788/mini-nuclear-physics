/**
 * abundances.c — Nuclear Abundances and Element Synthesis
 *
 * Implements abundance evolution, reaction networks, and
 * the heavy-element synthesis processes (r-process, s-process,
 * p-process) in astrophysical environments.
 *
 * References:
 *   Burbidge, Burbidge, Fowler & Hoyle, Rev. Mod. Phys. 29, 547 (1957) [B2FH]
 *   Cameron, PASP 69, 201 (1957)
 *   Käppeler, Beer & Wisshak, Rep. Prog. Phys. 52, 945 (1989) [s-process]
 *   Cowan, Thielemann & Truran, Phys. Rep. 208, 267 (1991) [r-process]
 *   Arnould & Goriely, Phys. Rep. 384, 1 (2003) [p-process]
 *
 * Knowledge Coverage:
 *   L1: Abundance distribution, solar system abundances
 *   L2: s-process, r-process, p-process mechanisms
 *   L4: Classical s-process σN_s = constant
 *   L5: Reaction network integration (RK4)
 *   L6: Solar system abundance curve
 *   L7: r-process in neutron star mergers (GW170817)
 */

#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "nuclear_astro.h"

/* ===========================================================
 * Solar System Abundances
 *
 * The solar photosphere provides the standard abundance
 * distribution. Values from Anders & Grevesse (1989),
 * Lodders (2003), Asplund et al. (2009).
 *
 * Key features:
 *   - H and He dominate (~98% by mass)
 *   - Fe peak at A~56
 *   - s-process peaks at N=50, 82, 126
 *   - r-process peaks at N=50 (A~80), N=82 (A~130), N=126 (A~195)
 * =========================================================== */

/* Solar mass fractions for key elements */
double solar_mass_fraction(int Z) {
    switch (Z) {
        case 1:  return 0.7381;  /* H */
        case 2:  return 0.2485;  /* He */
        case 6:  return 0.00237; /* C */
        case 7:  return 0.00069; /* N */
        case 8:  return 0.00573; /* O */
        case 10: return 0.00126; /* Ne */
        case 12: return 0.00066; /* Mg */
        case 14: return 0.00067; /* Si */
        case 16: return 0.00033; /* S */
        case 20: return 0.00006; /* Ca */
        case 26: return 0.00109; /* Fe */
        default: return 0.0;
    }
}

/* Get solar abundance by number (normalized to Si = 10^6) */
double solar_number_abundance(int Z) {
    /* Anders & Grevesse (1989) photospheric abundances */
    static const double log_eps[] = {
        /* Z=1..28, log_ε(X) where log_ε(H) = 12.00 */
        [1]  = 12.00, [2]  = 10.93, [6]  = 8.43, [7]  = 7.83,
        [8]  = 8.69,  [10] = 7.93, [11] = 6.24, [12] = 7.60,
        [13] = 6.45,  [14] = 7.51, [15] = 5.41, [16] = 7.12,
        [17] = 5.50,  [18] = 6.40, [19] = 5.03, [20] = 6.36,
        [21] = 3.10,  [22] = 4.99, [23] = 4.00, [24] = 5.67,
        [25] = 5.39,  [26] = 7.50, [27] = 4.92, [28] = 6.25
    };
    if (Z < 1 || Z > 28) return 0.0;
    if (log_eps[Z] == 0) return 0.0;
    return pow(10.0, log_eps[Z]);
}

/* ===========================================================
 * r-Process Path and Conditions
 *
 * The r-process (rapid neutron capture) occurs when neutron
 * density is high enough (n_n > 10^{20} cm^{-3}) that
 * (n,γ) reactions are much faster than β-decays.
 *
 * The r-process path is defined by neutron separation
 * energies S_n ≈ 2-3 MeV at a given temperature.
 * =========================================================== */

double r_process_neutron_separation_energy(double T9, double neutron_density) {
    if (T9 <= 0 || neutron_density <= 0) return 0.0;
    double kT_MeV = NA_K_BOLTZMANN_EV * T9 * 1.0e9 / 1.0e6;
    /* S_n ≈ kT ln( n_n/(G_n g_A/g_n) λ_β/λ_γ ) */
    /* Simplified: S_n ≈ 2-3 MeV for typical r-process */
    return 2.5 + kT_MeV * log(neutron_density / 1.0e20);
}

int is_r_process_waiting_point(int N) {
    /* Neutron magic numbers create bottlenecks in r-process */
    return (N == 50 || N == 82 || N == 126) ? 1 : 0;
}

/* r-process path Z for given N (approximate from beta stability + S_n ~ 2 MeV) */
double r_process_z_path(int N) {
    if (N <= 0) return 0.0;
    /* r-process shifts to more neutron-rich side compared to beta-stability */
    double A_approx = (double)N + beta_stability_z((int)(1.5 * N));
    return beta_stability_z((int)A_approx) * 0.85; /* neutron-rich offset */
}

/* ===========================================================
 * s-Process Analysis
 *
 * Classical s-process (B2FH, 1957): σ N_s ≈ constant
 * between magic neutron numbers.
 *
 * This produces the characteristic s-process abundance
 * distribution with steep drops at magic numbers.
 * =========================================================== */

double classical_s_process_abundance(int A, double sigma_n_capture_barn) {
    if (sigma_n_capture_barn <= 0 || A < 50 || A > 210) return 0.0;
    /* σ N_s = constant → N_s ∝ 1/σ */
    /* Real distribution: double-peaked at A~90, A~140, A~208 */
    double N_s;
    /* Main s-process component (A=90-208):
     * seed: ^56Fe, neutron source: ^13C(α,n)^16O and ^22Ne(α,n)^25Mg */
    if (A < 90) {
        /* Weak s-process component (massive stars) */
        N_s = 1.0e6 / sigma_n_capture_barn * exp(-(90.0 - A) / 30.0);
    } else if (A < 140) {
        N_s = 1.0e6 / sigma_n_capture_barn;
        /* Steep drop at N=82 (A~140) */
        if (A > 130) N_s *= exp(-pow((A - 130.0) / 8.0, 2.0));
    } else {
        N_s = 2.0e5 / sigma_n_capture_barn;
        /* Drop at N=126 (A~208) */
        if (A > 200) N_s *= exp(-pow((A - 200.0) / 6.0, 2.0));
    }
    return N_s;
}

double s_process_branching_ratio(double lambda_beta, double lambda_n_capture) {
    if (lambda_n_capture <= 0) return 0.0;
    /* Branching: f_β = λ_β / (λ_β + λ_n)
     * At unstable isotopes, competition between β-decay and n-capture */
    return lambda_beta / (lambda_beta + lambda_n_capture);
}

/* ===========================================================
 * Neutron Exposure for s-Process
 *
 * τ = ∫ n_n v_T dt  (time-integrated neutron flux)
 *
 * The s-process is parameterized by the neutron exposure τ.
 * Exposure distribution: ρ(τ) ∝ exp(-τ/τ_0) for exponential.
 * =========================================================== */
double neutron_exposure_integrated(double n_n_cm3, double v_T_cm_s, double time_s) {
    return n_n_cm3 * v_T_cm_s * time_s; /* cm^{-2} (or mbarn^{-1}) */
}

/* ===========================================================
 * Reaction Network: Initialize
 * =========================================================== */
void reaction_network_init(ReactionNetwork *rn, int n_nuclides) {
    if (!rn || n_nuclides <= 0 || n_nuclides > NA_MAX_NETWORK_SIZE) return;
    rn->n_nuclides = n_nuclides;
    rn->T9 = 0.0;
    rn->rho = 0.0;
    rn->time = 0.0;
    for (int i = 0; i < n_nuclides; i++) {
        rn->abundance[i] = 0.0;
        rn->dYdt[i] = 0.0;
    }
}

/* ===========================================================
 * Reaction Network: RK4 Step
 *
 * dY_i/dt = Σ_j λ_j→i Y_j - Σ_k λ_i→k Y_i
 *
 * where λ_{j→i} are reaction rates (possibly density-dependent).
 * =========================================================== */
void reaction_network_step_rk4(ReactionNetwork *rn, double dt,
                                double (*rate_func)(int i, int j, double T9, double rho)) {
    if (!rn || !rate_func || dt <= 0 || rn->n_nuclides <= 0) return;

    int N = rn->n_nuclides;
    double *Y0 = (double *)malloc((size_t)N * sizeof(double));
    double *k1 = (double *)malloc((size_t)N * sizeof(double));
    double *k2 = (double *)malloc((size_t)N * sizeof(double));
    double *k3 = (double *)malloc((size_t)N * sizeof(double));
    double *k4 = (double *)malloc((size_t)N * sizeof(double));
    double *Ytmp = (double *)malloc((size_t)N * sizeof(double));

    if (!Y0 || !k1 || !k2 || !k3 || !k4 || !Ytmp) {
        free(Y0); free(k1); free(k2); free(k3); free(k4); free(Ytmp);
        return;
    }

    /* Store initial state */
    for (int i = 0; i < N; i++) Y0[i] = rn->abundance[i];

    /* k1 = f(Y0) */
    for (int i = 0; i < N; i++) {
        k1[i] = 0.0;
        for (int j = 0; j < N; j++) {
            if (i != j) {
                double rate_ji = rate_func(j, i, rn->T9, rn->rho);
                double rate_ij = rate_func(i, j, rn->T9, rn->rho);
                k1[i] += rate_ji * Y0[j] - rate_ij * Y0[i];
            }
        }
    }

    /* k2 = f(Y0 + dt/2 * k1) */
    for (int i = 0; i < N; i++) Ytmp[i] = Y0[i] + 0.5 * dt * k1[i];
    for (int i = 0; i < N; i++) {
        k2[i] = 0.0;
        for (int j = 0; j < N; j++) {
            if (i != j) {
                double rate_ji = rate_func(j, i, rn->T9, rn->rho);
                double rate_ij = rate_func(i, j, rn->T9, rn->rho);
                k2[i] += rate_ji * Ytmp[j] - rate_ij * Ytmp[i];
            }
        }
    }

    /* k3 = f(Y0 + dt/2 * k2) */
    for (int i = 0; i < N; i++) Ytmp[i] = Y0[i] + 0.5 * dt * k2[i];
    for (int i = 0; i < N; i++) {
        k3[i] = 0.0;
        for (int j = 0; j < N; j++) {
            if (i != j) {
                double rate_ji = rate_func(j, i, rn->T9, rn->rho);
                double rate_ij = rate_func(i, j, rn->T9, rn->rho);
                k3[i] += rate_ji * Ytmp[j] - rate_ij * Ytmp[i];
            }
        }
    }

    /* k4 = f(Y0 + dt * k3) */
    for (int i = 0; i < N; i++) Ytmp[i] = Y0[i] + dt * k3[i];
    for (int i = 0; i < N; i++) {
        k4[i] = 0.0;
        for (int j = 0; j < N; j++) {
            if (i != j) {
                double rate_ji = rate_func(j, i, rn->T9, rn->rho);
                double rate_ij = rate_func(i, j, rn->T9, rn->rho);
                k4[i] += rate_ji * Ytmp[j] - rate_ij * Ytmp[i];
            }
        }
    }

    /* Update Y */
    for (int i = 0; i < N; i++) {
        rn->abundance[i] = Y0[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        if (rn->abundance[i] < 0) rn->abundance[i] = 0;
        rn->dYdt[i] = k1[i];
    }
    rn->time += dt;

    free(Y0); free(k1); free(k2); free(k3); free(k4); free(Ytmp);
}

/* ===========================================================
 * p-Process (Photodisintegration)
 *
 * The p-process produces proton-rich isotopes (p-nuclei)
 * via (γ,n), (γ,p), (γ,α) reactions on pre-existing
 * s- and r-process seed nuclei.
 *
 * Explosive environments: Type II supernovae (O/Ne layers),
 * Type Ia supernovae.
 * =========================================================== */

/* p-nucleus list: proton-rich stable isotopes bypassed by s- and r-process */
int is_p_nucleus(int Z, int A) {
    /* Key p-nuclei from solar system abundances */
    if (Z == 42 && A == 92) return 1;  /* ^92Mo */
    if (Z == 42 && A == 94) return 1;  /* ^94Mo */
    if (Z == 44 && A == 96) return 1;  /* ^96Ru */
    if (Z == 44 && A == 98) return 1;  /* ^98Ru */
    if (Z == 50 && A == 112) return 1; /* ^112Sn */
    if (Z == 50 && A == 114) return 1; /* ^114Sn */
    if (Z == 78 && A == 190) return 1; /* ^190Pt */
    if (Z == 80 && A == 196) return 1; /* ^196Hg */
    (void)Z; (void)A;
    return 0;
}

/* ===========================================================
 * Weak r-Process (or "Lighter Element Primary Process")
 *
 * In neutrino-driven winds of core-collapse supernovae,
 * modest neutron densities (n_n ~ 10^{20-25} cm^{-3})
 * produce light neutron-capture elements (Sr, Y, Zr).
 * =========================================================== */
void weak_r_process_products(double yields[5]) {
    /* Approximate mass fractions in SN ejecta */
    yields[0] = 0.60; /* Fe-peak */
    yields[1] = 0.15; /* Sr (A~88) */
    yields[2] = 0.10; /* Y  (A~89) */
    yields[3] = 0.10; /* Zr (A~90) */
    yields[4] = 0.05; /* other */
}

/* ===========================================================
 * νp-Process
 *
 * In proton-rich neutrino-driven winds, antineutrino
 * captures on protons produce neutrons:
 *   ν̄_e + p → n + e⁺
 *
 * These neutrons enable (n,p) reactions that bypass
 * slow β⁺ decays, producing p-nuclei up to A~110.
 * =========================================================== */
double nu_p_process_neutron_production_rate(double T9, double rho,
                                              double L_nu_e_erg_s) {
    (void)T9; (void)rho; (void)L_nu_e_erg_s;
    /* ν̄_e + p → n + e⁺ cross section ~ 10^{-41} cm^2 at E_ν ~ 15 MeV */
    return 0.0; /* L9: requires full neutrino transport */
}

/* ===========================================================
 * Chemical Evolution of Galaxies
 *
 * The metallicity Z tracks the cumulative nucleosynthesis
 * in stellar generations.
 * =========================================================== */

/* Simple closed-box model of galactic chemical evolution */
double closed_box_metallicity(double gas_fraction, double yield) {
    /* Z = y ln(1/f_gas) where y = yield per stellar generation */
    if (gas_fraction <= 0 || gas_fraction > 1.0) return 0.0;
    return yield * log(1.0 / gas_fraction);
}

/* Type II SN iron yield per event */
double type_ii_sn_iron_yield(void) {
    return 0.07; /* M_sun of Fe per SN II */
}

/* Type Ia SN iron yield per event */
double type_ia_sn_iron_yield(void) {
    return 0.60; /* M_sun of Fe per SN Ia */
}

/* ===========================================================
 * r-Process in Neutron Star Mergers (GW170817)
 *
 * The gravitational wave + kilonova event GW170817 confirmed
 * that neutron star mergers are a major r-process site.
 *
 * Ejecta: ~0.05 M_sun of r-process material
 * Lanthanide-rich (opacity ~10 cm^2/g) → red kilonova
 * =========================================================== */
double ns_merger_rprocess_ejecta_mass(void) {
    return 0.05; /* M_sun (GW170817 estimate) */
}

double kilonova_peak_luminosity(void) {
    /* AT2017gfo: peak ~1-2 × 10^{41} erg/s ~ 10^4 L_sun */
    return 1.5e41; /* erg/s */
}

double kilonova_peak_temperature(void) {
    /* ~3000-5000 K (red, due to high lanthanide opacity) */
    return 4000.0; /* K */
}