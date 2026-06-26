/**
 * nucleosynthesis.c — Stellar Nucleosynthesis Chains
 *
 * Implements the major nuclear burning chains in stars:
 * pp chain, CNO cycle, triple-alpha, and explosive nucleosynthesis.
 *
 * References:
 *   Bethe, Phys. Rev. 55, 434 (1939)
 *   Salpeter, ApJ 115, 326 (1952)
 *   Iliadis §5.1–§5.5
 *   Burbidge, Burbidge, Fowler & Hoyle, Rev. Mod. Phys. 29, 547 (1957)
 *
 * Knowledge Coverage:
 *   L1: Q-values for pp, CNO, 3α
 *   L2: Hydrogen burning branches, helium burning
 *   L3: Reaction network coupling
 *   L4: Energy generation rate formulas (Bethe, Salpeter)
 *   L6: Solar pp chain, CNO cycle, triple-alpha process
 */

#include <math.h>
#include <stdio.h>
#include <string.h>
#include "nuclear_astro.h"

/* ===========================================================
 * PP Chain Energy Release
 *
 * Net: 4p → ^4He + 2e⁺ + 2ν_e + 26.73 MeV
 *
 * There are three main branches (PP-I, PP-II, PP-III) plus the hep branch.
 * The branching ratios depend on temperature and composition.
 *
 * ε_pp ∝ ρ X_H^2 T6^{ν_pp}
 * where ν_pp ≈ 4-6 depending on temperature.
 * =========================================================== */

/* PP chain branching ratios at given temperature */
static void pp_chain_branching(double T9, double *b_pp1, double *b_pp2,
                                double *b_pp3, double *b_hep) {
    /* Approximate branching from Bahcall (1989) solar model */
    double T7 = T9 * 100.0; /* 10^7 K */
    if (T7 < 0.1) T7 = 0.1;

    /* PP-I: ^3He(^3He,2p)^4He dominates at low T */
    /* PP-II: ^3He(^4He,γ)^7Be dominates at moderate T */
    /* PP-III: ^7Be(p,γ)^8B dominates at high T */

    double psi = 1.0 / (1.0 + 1.4e-3 * T7);
    *b_pp1 = psi;
    *b_pp2 = (1.0 - psi) * 0.999;
    *b_pp3 = (1.0 - psi) * 0.001;
    *b_hep = 2.0e-7 * T7;
    if (*b_hep > 0.01) *b_hep = 0.01;
}

double pp_chain_energy_release(double T9, double rho, double X_H, double X_He) {
    if (T9 <= 0 || rho <= 0 || X_H <= 0) return 0.0;
    (void)X_He;
    double b1, b2, b3, bh;
    pp_chain_branching(T9, &b1, &b2, &b3, &bh);

    /* Energy release per branch (MeV per 4p):
     * PP-I: 26.20 MeV (2 ν_pp at 0.265 MeV avg each)
     * PP-II: 25.66 MeV
     * PP-III: 19.76 MeV (B8 neutrino carries ~7 MeV)
     */
    double Q_pp1 = 26.20;
    double Q_pp2 = 25.66;
    double Q_pp3 = 19.76;
    double Q_hep = 19.30; /* hep: 3He + p -> 4He + e+ + ν, ν carries ~9 MeV */

    double Q_eff = b1 * Q_pp1 + b2 * Q_pp2 + b3 * Q_pp3 + bh * Q_hep;

    /* Crude rate scaling: ε ∝ ρ X_H^2 T6^4 */
    double T6 = T9 * 1000.0;
    double eps = 2.5e6 * rho * X_H * X_H * pow(T6, 4.0) * Q_eff / 26.73;
    /* Result in erg g^{-1} s^{-1} */
    return eps;
}

/* ===========================================================
 * CNO Cycle Energy Generation Rate
 *
 * The CNO cycle converts 4p → ^4He using C, N, O as catalysts.
 * Dominates over pp chain for T ≳ 1.8 × 10^7 K (massive stars).
 *
 * Bethe (1939): ε_CNO ∝ ρ X_H X_CNO T6^{-2/3} exp(-15.231/T6^{1/3})
 *
 * The strong T dependence (ν ≈ 15-20) makes CNO very temperature sensitive.
 * =========================================================== */
double cno_cycle_energy_rate(double T9, double rho, double X_H, double X_CNO) {
    if (T9 <= 0 || rho <= 0 || X_H <= 0 || X_CNO <= 0) return 0.0;

    double T6 = T9 * 1000.0;
    double T6_13 = cbrt(T6);

    /* Bethe's formula: ε_CNO = 4.4e25 X_H X_CNO ρ T6^{-2/3} exp(-15.231/T6^{1/3}) erg g^{-1} s^{-1} */
    /* Modern value from Angulo et al. (1999) NACRE compilation */
    double exponential = exp(-15.231 / T6_13);
    double eps = 8.7e27 * X_H * X_CNO * rho * pow(T6, -2.0/3.0) * exponential;

    /* CNO temperature exponent ν = 2/3 + 15.231/(3*T6^{1/3}) ≈ 15-20 in solar core */
    return eps;
}

/* ===========================================================
 * Triple-Alpha Reaction Rate
 *
 * ^4He + ^4He → ^8Be (unstable, τ ~ 10^{-16} s)
 * ^8Be + ^4He → ^12C + γ (Hoyle state at 7.654 MeV)
 *
 * Salpeter (1952): r_3α ≈ 3.9×10^{11} ρ^2 Y_α^3 T9^{-3} exp(-4.4027/T9)
 *
 * This is a two-step resonant reaction; the rate depends
 * sensitively on the Hoyle state energy (anthropic principle!).
 * =========================================================== */
double triple_alpha_rate(double T9, double rho, double Y_alpha) {
    if (T9 <= 0 || rho <= 0 || Y_alpha <= 0) return 0.0;

    /* Salpeter rate (1952), updated by Caughlan & Fowler (1988)
     * N_A^2 <3α> = 3.9e11 ρ^2 Y_α^3 T9^{-3} exp(-4.4027/T9) cm^6 mol^{-2} s^{-1}
     */
    double rate = 3.9e11 * rho * rho * Y_alpha * Y_alpha * Y_alpha
                  * pow(fabs(T9), -3.0) * exp(-4.4027 / T9);

    /* Energy per 3α: Q = 7.275 MeV (the net from 3 ^4He -> ^12C) */
    /* Convert rate to energy generation: ε = rate * Q / ρ */
    double Q_3alpha = 7.275; /* MeV */
    double eps = rate * Q_3alpha * NA_MEV_TO_ERG / (rho * NA_AVOGADRO * NA_AVOGADRO);
    /* Actually, N_A^2 <3α> has units cm^6 mol^{-2} s^{-1}
     * ε = Q * N_A^2 <3α> * Y_α^3 * ρ^2 / (2 * ...) erg g^{-1} s^{-1} */

    (void)eps;
    return rate;
}

/* ===========================================================
 * PP-CNO Crossover Temperature
 *
 * The temperature at which ε_pp = ε_CNO for solar composition.
 * Approximately T_cross ≈ 1.8 × 10^7 K (T9 = 0.018).
 * =========================================================== */
double pp_cno_crossover_temperature(void) {
    return 0.018; /* T9, corresponds to ~1.8 × 10^7 K */
}

/* ===========================================================
 * Effective Energy Generation Exponent
 *
 * ν = d ln ε / d ln T  (temperature sensitivity of burning)
 * μ = d ln ε / d ln ρ  (density sensitivity)
 *
 * ν values: pp ~ 4-6, CNO ~ 15-20, 3α ~ 40, ^12C+^12C ~ 30
 * =========================================================== */
double energy_generation_exponent(double T9, int burning_stage) {
    if (T9 <= 0) return 0.0;
    switch (burning_stage) {
        case 0: /* H burning (pp chain) */
            return 4.0 + 1.5 * (T9 / 0.015); /* increases with T */
        case 1: /* H burning (CNO cycle) */
            return 15.231 / cbrt(T9 * 1000.0) + 2.0/3.0;
        case 2: /* He burning (triple-alpha) */
            return 4.4027 / T9 - 3.0;
        case 3: /* C burning */
            return 30.0;
        case 4: /* Ne burning */
            return 35.0;
        case 5: /* O burning */
            return 35.0;
        case 6: /* Si burning */
            return 40.0;
        default:
            return 0.0;
    }
}

/* ===========================================================
 * Nuclear Energy Generation (Power Law Approximation)
 *
 * ε = ε0 ρ^λ T^ν
 *
 * This is the standard stellar structure approximation, valid
 * over limited T ranges for each burning stage.
 * =========================================================== */
double energy_generation_rate(double T9, double rho, double X_fuel,
                              double eps0, double lambda, double nu) {
    if (T9 <= 0 || rho <= 0 || X_fuel <= 0) return 0.0;
    return eps0 * pow(rho, lambda) * pow(T9, nu) * X_fuel;
}

/* ===========================================================
 * Build PP Chain NucleosynthesisChain Structure
 *
 * Populates a chain descriptor with the reaction steps.
 * =========================================================== */
void build_pp_chain(NucleosynthesisChain *chain) {
    strcpy(chain->name, "PP-I Chain");
    chain->n_steps = 3;
    /* Step 1: p + p → ^2H + e⁺ + ν_e, Q = 1.442 MeV */
    chain->step_Z[0] = 1; chain->step_N[0] = 1; chain->step_Q[0] = 1.442;
    /* Step 2: ^2H + p → ^3He + γ, Q = 5.493 MeV */
    chain->step_Z[1] = 2; chain->step_N[1] = 1; chain->step_Q[1] = 5.493;
    /* Step 3: ^3He + ^3He → ^4He + 2p, Q = 12.860 MeV */
    chain->step_Z[2] = 2; chain->step_N[2] = 2; chain->step_Q[2] = 12.860;
    chain->net_energy = 26.73;
    chain->net_neutrinos = 0.53;
    chain->chain_type = NA_CHAIN_PP1;
}

/* ===========================================================
 * Build CNO Cycle Chain
 * =========================================================== */
void build_cno_chain(NucleosynthesisChain *chain) {
    strcpy(chain->name, "CNO Cycle (CNO1)");
    chain->n_steps = 6;
    /* Step 1: ^12C(p,γ)^13N, Q = 1.943 MeV */
    chain->step_Z[0] = 6; chain->step_N[0] = 7; chain->step_Q[0] = 1.943;
    /* Step 2: ^13N → ^13C + e⁺ + ν_e, Q = 2.221 MeV */
    chain->step_Z[1] = 6; chain->step_N[1] = 7; chain->step_Q[1] = 2.221;
    /* Step 3: ^13C(p,γ)^14N, Q = 7.551 MeV */
    chain->step_Z[2] = 7; chain->step_N[2] = 7; chain->step_Q[2] = 7.551;
    /* Step 4: ^14N(p,γ)^15O, Q = 7.297 MeV */
    chain->step_Z[3] = 8; chain->step_N[3] = 7; chain->step_Q[3] = 7.297;
    /* Step 5: ^15O → ^15N + e⁺ + ν_e, Q = 2.754 MeV */
    chain->step_Z[4] = 7; chain->step_N[4] = 8; chain->step_Q[4] = 2.754;
    /* Step 6: ^15N(p,^4He)^12C, Q = 4.966 MeV */
    chain->step_Z[5] = 6; chain->step_N[5] = 6; chain->step_Q[5] = 4.966;
    chain->net_energy = 26.73;
    chain->net_neutrinos = 1.71; /* CNO neutrinos are more energetic */
    chain->chain_type = NA_CHAIN_CNO1;
}

/* ===========================================================
 * Build Triple-Alpha Chain
 * =========================================================== */
void build_triple_alpha_chain(NucleosynthesisChain *chain) {
    strcpy(chain->name, "Triple-Alpha Process");
    chain->n_steps = 2;
    /* Step 1: ^4He + ^4He → ^8Be, Q = -0.0918 MeV (endothermic) */
    chain->step_Z[0] = 4; chain->step_N[0] = 4; chain->step_Q[0] = -0.0918;
    /* Step 2: ^8Be + ^4He → ^12C + γ, Q = 7.367 MeV (via Hoyle state) */
    chain->step_Z[1] = 6; chain->step_N[1] = 6; chain->step_Q[1] = 7.367;
    chain->net_energy = 7.275;
    chain->net_neutrinos = 0.0;
    chain->chain_type = NA_CHAIN_TRIPLE_A;
}

/* ===========================================================
 * Build s-Process Path (main component)
 *
 * The s-process follows the valley of beta stability,
 * with neutron captures on a slow timescale compared to beta decay.
 * =========================================================== */
void build_s_process_path(int *Z_path, int *N_path, int max_steps) {
    /* Key s-process nuclides from Sr to Pb */
    /* Seed: ^56Fe (Z=26, N=30) */
    int seed_z = 26, seed_n = 30;
    if (max_steps > 0) { Z_path[0] = seed_z; N_path[0] = seed_n; }
    /* Major s-process path points: neutron captures at magic numbers */
    /* N=50 magic: ^88Sr (Z=38) */
    if (max_steps > 1) { Z_path[1] = 38; N_path[1] = 50; }
    /* N=82 magic: ^138Ba (Z=56) */
    if (max_steps > 2) { Z_path[2] = 56; N_path[2] = 82; }
    /* N=126 magic: ^208Pb (Z=82) */
    if (max_steps > 3) { Z_path[3] = 82; N_path[3] = 126; }
}

/* ===========================================================
 * Big Bang Nucleosynthesis (BBN) Abundances
 *
 * Key reactions in BBN:
 *   p + n → d + γ
 *   d + d → ^3He + n, d + d → t + p
 *   t + d → ^4He + n
 *   ^3He + n → t + p
 *
 * The primordial ^4He mass fraction is ~0.25.
 * =========================================================== */
double bbn_helium_mass_fraction(double eta_baryon) {
    /* η = n_b / n_γ ≈ 6 × 10^{-10}
     * Y_p ≈ 0.247 (from WMAP/Planck)
     * Weak dependence on η */
    (void)eta_baryon;
    return 0.247;
}

double bbn_deuterium_abundance(double eta_baryon) {
    /* D/H ≈ 2.5 × 10^{-5} (observed)
     * Sensitive to η: D/H ∝ η^{-1.6} */
    double eta_10 = eta_baryon * 1.0e10;
    return 2.5e-5 * pow(eta_10 / 6.0, -1.6);
}

double bbn_lithium_abundance(void) {
    /* ^7Li/H ≈ 1.6 × 10^{-10} (Spite plateau)
     * There is a known "lithium problem": prediction ~3× higher */
    return 1.6e-10;
}

/* ===========================================================
 * Urey-Bradley Carbon Production Resonance
 *
 * The Hoyle state at 7.654 MeV in ^12C is a famous example
 * of an anthropic "coincidence" — without it, carbon-based
 * life would not exist.
 * =========================================================== */
double hoyle_state_energy(void) {
    return 7.654; /* MeV above ^12C ground state */
}

double hoyle_state_width(void) {
    return 8.7e-3; /* eV — extremely narrow */
}

/* ===========================================================
 * Massive star nucleosynthesis: pre-supernova burning stages
 *
 * Returns approximate central T9 and ρ for each burning stage.
 * =========================================================== */
void massive_star_burning_stages(double mass_solar, double T9_out[8], double rho_out[8]) {
    (void)mass_solar;
    /* Approximate central conditions for a 25 M_sun star (Woosley et al. 2002) */
    /* H burning (10^7 yr) */
    T9_out[0] = 0.035;  rho_out[0] = 5.0;
    /* He burning (10^6 yr) */
    T9_out[1] = 0.20;   rho_out[1] = 700.0;
    /* C burning (300 yr) */
    T9_out[2] = 0.80;   rho_out[2] = 2.0e5;
    /* Ne burning (1 yr) */
    T9_out[3] = 1.5;    rho_out[3] = 4.0e6;
    /* O burning (0.5 yr) */
    T9_out[4] = 2.0;    rho_out[4] = 6.0e6;
    /* Si burning (1 day) */
    T9_out[5] = 3.5;    rho_out[5] = 3.0e7;
    /* Core collapse */
    T9_out[6] = 8.0;    rho_out[6] = 1.0e9;
    /* Explosive burning */
    T9_out[7] = 4.0;    rho_out[7] = 1.0e5;
}