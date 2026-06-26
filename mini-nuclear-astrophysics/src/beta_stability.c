/**
 * beta_stability.c 鈥?Beta Stability, Decay Modes, and Nuclear Lifetimes
 *
 * Implements the physics of nuclear beta decay, electron capture,
 * and the valley of beta stability relevant for astrophysical
 * nucleosynthesis.
 *
 * References:
 *   Fermi, Z. Phys. 88, 161 (1934)
 *   Gamow & Teller, Phys. Rev. 49, 895 (1936)
 *   Fuller, Fowler & Newman, ApJS 42, 447 (1980) [FFN]
 *   Langanke & Mart铆nez-Pinedo, Rev. Mod. Phys. 75, 819 (2003)
 *
 * Knowledge Coverage:
 *   L1: Beta decay, electron capture, half-life
 *   L2: Weak interaction in stellar environments
 *   L3: Phase space integrals (Fermi integrals)
 *   L4: Fermi theory of beta decay
 *   L6: Beta stability valley, drip lines
 */

#include <stdio.h>
#include "nuclear_astro.h"
#include "nuclear_masses.h"

/* ===========================================================
 * Beta Decay Energetics
 *
 * 尾鈦?decay: n 鈫?p + e鈦?+ 谓虅_e   (Q = 0.782 MeV)
 * 尾鈦?decay: p 鈫?n + e鈦?+ 谓_e   (requires Q > 1.022 MeV for free p)
 * Electron capture: p + e鈦?鈫?n + 谓_e
 *
 * In nuclei, these Q-values are modified by nuclear binding.
 * =========================================================== */

/* Free neutron beta decay Q-value (CODATA 2018) */
double free_neutron_q_value(void) {
    /* m_n - m_p - m_e = 939.565420 - 938.272088 - 0.510999 = 0.782333 MeV */
    return 0.782333;
}

/* Free neutron lifetime (PDG 2022) */
double free_neutron_lifetime(void) {
    return 878.4; /* seconds */
}

/* ===========================================================
 * Beta Decay Rate (Fermi's Golden Rule)
 *
 * 位_尾 = (G_F^2 / (2蟺^3)) |M_fi|^2 f(Z', E_0)
 *
 * where f(Z',E_0) is the Fermi integral (phase space).
 * G_F = (1.1663787 卤 0.0000006) 脳 10^{-11} MeV^{-2}
 *
 * Reference: Fermi (1934), Z. Phys. 88, 161
 * =========================================================== */
double beta_decay_rate_fermi(double Q_MeV, int Z_daughter) {
    if (Q_MeV <= 0.511) return 0.0;

    double GF = 1.1663787e-11; /* MeV^{-2} */
    double GF2 = GF * GF;
    double m_e_MeV = 0.511;

    /* Fermi integral: f(Z',E0) */
    double E0 = Q_MeV;
    double f_val = 0.0;

    /* For Z'=0, f 鈮?E0^5 / 30 (in m_e c^2 units) */
    double w0 = E0 / m_e_MeV + 1.0;
    if (Z_daughter == 0) {
        f_val = pow(w0, 5.0) / 30.0;
    } else {
        /* Approximate Coulomb correction */
        double eta_Z = (double)Z_daughter * NA_FINE_STRUCTURE;
        double F_approx = 2.0 * M_PI * eta_Z / (1.0 - exp(-2.0 * M_PI * eta_Z));
        f_val = F_approx * pow(w0, 5.0) / 30.0;
    }

    /* Nuclear matrix element: |M_fi|^2 ~ 1 for superallowed transitions */
    double M2 = 1.0;

    /* 位 = G_F^2 |M|^2 f / (2蟺^3 鈩? */
    double hbar_MeV_s = NA_HBAR; /* = 6.582e-22 MeV路s */
    double lambda = GF2 * M2 * f_val / (2.0 * M_PI * M_PI * M_PI * hbar_MeV_s);

    return lambda; /* s^{-1} */
}

/* Half-life from decay rate */
double half_life_from_rate(double decay_rate) {
    if (decay_rate <= 0) return INFINITY;
    return log(2.0) / decay_rate;
}

/* ===========================================================
 * Electron Capture Rate in Stellar Interiors
 *
 * At high density (蟻 > 10^6 g/cm^3), continuum electrons
 * are captured by nuclei:
 *
 *   e鈦?+ (Z,N) 鈫?(Z-1, N+1) + 谓_e
 *
 * The capture rate depends on the electron chemical potential
 * 渭_e and the nuclear transition strength B(GT).
 *
 * Reference: Fuller, Fowler & Newman (1980, 1982, 1985)
 * =========================================================== */
double electron_capture_rate(double T9, double rho, double mu_e_MeV,
                              double Q_ec_MeV, double B_GT) {
    if (T9 <= 0 || rho <= 0 || B_GT <= 0) return 0.0;

    double kT_MeV = NA_K_BOLTZMANN_EV * T9 * 1.0e9 / 1.0e6;
    double GF = 1.1663787e-11;
    double GF2 = GF * GF;

    /* Phase space integral: 鈭玙{Q}^鈭?E_e p_e (E_e - Q)^2 f_e(E_e, 渭_e) dE_e */
    /* Simplified: 位_ec 鈭?B(GT) T^5 for 渭_e 鈮?0 */
    double lambda = GF2 * B_GT * pow(kT_MeV, 5.0) / (2.0 * M_PI * M_PI * M_PI * NA_HBAR);

    /* Enhancement from electron Fermi sea at high density */
    if (mu_e_MeV > 0) {
        double enhancement = pow((mu_e_MeV / kT_MeV), 3.0);
        if (enhancement < 1.0) enhancement = 1.0;
        lambda *= enhancement;
    }

    (void)Q_ec_MeV;
    return lambda;
}

/* ===========================================================
 * Gamow-Teller Transition Strength
 *
 * B(GT) = |鉄╢||蟽蟿||i鉄﹟^2 / (2J_i + 1)
 *
 * For typical fp-shell nuclei, B(GT) ~ 1-4.
 * The Ikeda sum rule: 危 B(GT鈦? - 危 B(GT鈦? = 3(N - Z).
 * =========================================================== */
double gamow_teller_sum_rule(int N, int Z) {
    return 3.0 * (double)(N - Z);
}

/* ===========================================================
 * Beta-Decay Q-value Landscapes
 *
 * Compute Q-values for all 尾鈦?尾鈦?EC transitions along
 * an isobaric chain (constant A).
 * =========================================================== */
void isobaric_chain_q_values(const MassFormulaCoeffs *coeffs, int A,
                              double *q_beta_minus, double *q_beta_plus,
                              double *q_ec, int z_min, int z_max) {
    if (!coeffs || A <= 0 || !q_beta_minus || !q_beta_plus || !q_ec) return;

    for (int Z = z_min; Z <= z_max && Z <= A; Z++) {
        int idx = Z - z_min;

        /* 尾鈦? (A,Z) 鈫?(A,Z+1) */
        if (Z + 1 <= A) {
            double B_Z   = bethe_weizsaecker_binding_energy(coeffs, A, Z);
            double B_Zp1 = bethe_weizsaecker_binding_energy(coeffs, A, Z + 1);
            q_beta_minus[idx] = B_Zp1 - B_Z + 0.782; /* add n-p mass diff */
        } else {
            q_beta_minus[idx] = -1.0;
        }

        /* 尾鈦? (A,Z) 鈫?(A,Z-1) */
        if (Z - 1 > 0) {
            double B_Z   = bethe_weizsaecker_binding_energy(coeffs, A, Z);
            double B_Zm1 = bethe_weizsaecker_binding_energy(coeffs, A, Z - 1);
            q_beta_plus[idx] = B_Zm1 - B_Z - 0.782 - 1.022; /* subtract 2m_e */
        } else {
            q_beta_plus[idx] = -1.0;
        }

        /* EC: (A,Z) + e鈦?鈫?(A,Z-1) */
        if (Z - 1 > 0) {
            double B_Z   = bethe_weizsaecker_binding_energy(coeffs, A, Z);
            double B_Zm1 = bethe_weizsaecker_binding_energy(coeffs, A, Z - 1);
            q_ec[idx] = B_Zm1 - B_Z - 0.782; /* no 2m_e penalty */
        } else {
            q_ec[idx] = -1.0;
        }
    }
}

/* ===========================================================
 * Most Stable Isobar
 *
 * For fixed A, find Z that minimizes mass.
 * This is the endpoint of beta-decay chains in the r-process.
 * =========================================================== */
int most_stable_z(const MassFormulaCoeffs *coeffs, int A) {
    if (!coeffs || A <= 0) return -1;
    double min_mass = INFINITY;
    int best_Z = -1;
    for (int Z = 1; Z <= A; Z++) {
        double mass = mass_excess_from_binding(coeffs, A, Z);
        if (mass < min_mass) {
            min_mass = mass;
            best_Z = Z;
        }
    }
    return best_Z;
}

/* ===========================================================
 * Beta-Delayed Neutron Emission
 *
 * When the 尾鈦?decay Q-value is large enough to populate
 * states above the neutron separation energy in the daughter,
 * neutron emission competes with 纬-decay.
 *
 * P_n = probability of 尾-delayed neutron emission.
 *
 * Important for r-process: 尾-delayed neutrons provide
 * late-time neutron source and shape abundance distribution.
 * =========================================================== */
double beta_delayed_neutron_probability(double Q_beta_MeV,
                                         double S_n_daughter_MeV) {
    if (Q_beta_MeV <= S_n_daughter_MeV || S_n_daughter_MeV <= 0) return 0.0;
    /* Empirical: P_n 鈭?(Q_尾 - S_n)^3 for Q_尾 > S_n */
    double excess = Q_beta_MeV - S_n_daughter_MeV;
    double P_n = pow(excess / 10.0, 3.0);
    if (P_n > 1.0) P_n = 1.0;
    return P_n;
}

/* ===========================================================
 * Beta-Decay Heating in Supernovae
 *
 * The beta decays of r-process products heat the ejecta
 * and power the kilonova/macronova emission.
 *
 * ^56Ni (蟿=6.1 d) 鈫?^56Co (蟿=77 d) 鈫?^56Fe powers SN Ia.
 * =========================================================== */
double radioactive_decay_heating_rate(double t_days, double M_nickel_Msun) {
    if (t_days <= 0 || M_nickel_Msun <= 0) return 0.0;

    double tau_Ni = 8.77;  /* ^56Ni lifetime in days */
    double tau_Co = 111.3; /* ^56Co lifetime in days */

    /* ^56Ni 鈫?^56Co: Q = 1.72 MeV (mostly 纬 from e鈦?annihilation) */
    /* ^56Co 鈫?^56Fe: Q = 3.71 MeV (纬-rays) */

    /* Energy generation rate:
     * 蔚 = [蔚_Ni exp(-t/蟿_Ni) + 蔚_Co (exp(-t/蟿_Co) - exp(-t/蟿_Ni))]
     *     脳 M_Ni / M_sun */
    double eps_Ni = 3.9e10; /* erg s^{-1} g^{-1} for pure ^56Ni */
    double eps_Co = 6.8e9;  /* erg s^{-1} g^{-1} for pure ^56Co */

    double M_Ni_g = M_nickel_Msun * 1.989e33; /* grams */
    double lambda_Ni = log(2.0) / tau_Ni;
    double lambda_Co = log(2.0) / tau_Co;

    double rate = M_Ni_g * (
        eps_Ni * exp(-lambda_Ni * t_days)
        + eps_Co * (exp(-lambda_Co * t_days) - exp(-lambda_Ni * t_days))
    );

    return rate; /* erg/s */
}

/* ===========================================================
 * Nuclear Isomers in Astrophysics
 *
 * ^26Al (蟿 = 7.17 脳 10^5 yr) 鈫?^26Mg: 1.809 MeV 纬-ray
 * observed by COMPTEL/INTEGRAL 鈫?map of ongoing nucleosynthesis.
 *
 * ^44Ti (蟿 = 60 yr) 鈫?^44Ca: observed in SN 1987A.
 *
 * ^60Fe (蟿 = 2.6 脳 10^6 yr) 鈫?^60Co 鈫?^60Ni: observed in
 * deep-sea ferromanganese crusts 鈫?nearby SN ~2-3 Myr ago.
 * =========================================================== */
double al26_mean_lifetime_seconds(void) {
    return 7.17e5 * 3.156e7; /* years 鈫?seconds */
}

double ti44_mean_lifetime_seconds(void) {
    return 60.0 * 3.156e7;
}

double fe60_mean_lifetime_seconds(void) {
    return 2.6e6 * 3.156e7;
}

/* ===========================================================
 * Nuclear Level Density in Astrophysics
 *
 * At excitation energies relevant for nuclear reactions in
 * stars (E* ~ Gamow window), the nuclear level density
 * determines resonance contributions to reaction rates.
 *
 * Back-shifted Fermi gas model:
 *   蟻(E*, A) 鈭?exp(2鈭?a U)) / (E*^2)
 *
 * where a 鈮?A/8 MeV^{-1} is the level density parameter.
 * =========================================================== */
double nuclear_level_density_parameter(int A) {
    return (double)A / 8.0; /* MeV^{-1} (Fermi gas estimate) */
}

double nuclear_level_density(double E_star_MeV, int A) {
    if (E_star_MeV <= 0 || A <= 0) return 0.0;
    double a = nuclear_level_density_parameter(A);
    double rho = exp(2.0 * sqrt(a * E_star_MeV)) / (E_star_MeV * E_star_MeV);
    return rho;
}

/* ===========================================================
 * Weak Interaction Rates under Stellar Conditions
 *
 * At high T and 蟻, beta decay rates are modified by:
 *   1. Thermal population of excited states in parent
 *   2. Pauli blocking of final electron states (at high 蟻)
 *   3. Continuum electron captures (at high 蟻 and 渭_e)
 *
 * FFN (Fuller, Fowler, Newman) tables provide these rates
 * for ~150 nuclei in the iron-peak region.
 * =========================================================== */
double stellar_beta_decay_rate(double lab_rate, double T9, double rho) {
    if (lab_rate <= 0 || T9 <= 0) return 0.0;
    /* Thermal enhancement from excited states */

    double thermal_factor = 1.0 + 0.1 * T9;
    /* Pauli blocking reduction at high 蟻 */
    double rho_block = (rho > 1.0e7) ? exp(-rho / 1.0e8) : 1.0;
    return lab_rate * thermal_factor * rho_block;
}

/* ===========================================================
 * Urca Process in Neutron Star Crusts
 *
 * The Urca process (named after a Rio casino) is a cycle of
 * alternating beta decay and electron capture:
 *
 *   (A,Z) 鈫?(A,Z+1) + e鈦?+ 谓虅_e   [beta decay]
 *   (A,Z+1) + e鈦?鈫?(A,Z) + 谓_e    [electron capture]
 *
 * Net effect: e鈦?+ e鈦?鈫?谓_e + 谓虅_e  (neutrino cooling)
 *
 * Direct Urca: n 鈫?p + e鈦?+ 谓虅_e (for n-rich matter)
 * Modified Urca: n + n 鈫?n + p + e鈦?+ 谓虅_e (one spectator nucleon)
 * =========================================================== */
double direct_urca_threshold_density(void) {
    /* Direct Urca requires Y_p > 1/9 鈮?0.11 for n-rich matter
     * Typical threshold: 蟻 ~ 5 脳 10^{14} g/cm^3 */
    return 5.0e14; /* g/cm^3 */
}

double modified_urca_emissivity(double T9) {
    /* 蔚_ModUrca 鈭?T^8 for non-superfluid neutron star matter */
    return 2.0e21 * pow(T9, 8.0); /* erg cm^{-3} s^{-1} */
}

/* ===========================================================
 * Beta Equilibrium in Neutron Star Matter
 *
 * 渭_n = 渭_p + 渭_e  (equilibrium for n 鈫?p + e鈦?+ 谓虅_e)
 *
 * This determines the proton fraction Y_p as a function of
 * baryon density n_B.
 * =========================================================== */
double beta_equilibrium_proton_fraction(double n_fm3, double symmetry_energy_MeV) {
    if (n_fm3 <= 0) return 0.0;
    /* 渭_e 鈮?鈩廲 (3蟺^2 n_e)^{1/3} where n_e = Y_p n_B */
    double hbar_c = 197.327; /* MeV路fm */
    double k_F_e = pow(3.0 * M_PI * M_PI * n_fm3, 1.0/3.0); /* all electrons */
    double mu_e_MeV = hbar_c * k_F_e;
    /* 渭虃_n - 渭虃_p = 2 S(n_B) (1 - 2Y_p) = 渭_e */
    double delta_mu = mu_e_MeV;
    double Y_p = 0.5 * (1.0 - delta_mu / (4.0 * symmetry_energy_MeV));
    if (Y_p < 0.01) Y_p = 0.01;
    if (Y_p > 0.5) Y_p = 0.5;
    return Y_p;
}

/* ===========================================================
 * Alpha Decay in Astrophysics
 *
 * Heavy nuclei beyond Pb can 伪-decay:
 *   (A,Z) 鈫?(A-4,Z-2) + ^4He
 *
 * Geiger-Nuttall law: log 位_伪 鈭?Z/鈭?Q_伪)
 *
 * Important for: ^238U (蟿=4.5 Gyr), ^232Th (蟿=14 Gyr),
 * ^244Pu (蟿=80 Myr) 鈥?used as cosmochronometers.
 * =========================================================== */
double geiger_nuttall_law(int Z, double Q_alpha_MeV) {
    if (Q_alpha_MeV <= 0) return 0.0;
    /* log10(位) = a - b * Z / 鈭?Q) */
    double a = -28.0; /* empirical */
    double b = 1.6;   /* empirical */
    double log_lambda = a - b * (double)Z / sqrt(Q_alpha_MeV);
    return pow(10.0, log_lambda);
}

/* ===========================================================
 * Spontaneous Fission
 *
 * For very heavy nuclei (Z 鈮?92, A 鈮?238), spontaneous
 * fission competes with 伪-decay.
 *
 * Fission half-lives define the endpoint of the r-process
 * (fission recycling in neutron star mergers).
 * =========================================================== */
double spontaneous_fission_barrier(double Z, double A) {
    /* Fissility parameter: x = (Z^2/A) / (Z^2/A)_crit
     * where (Z^2/A)_crit 鈮?50 */
    double z2_over_A = (double)(Z * Z) / (double)A;
    return 50.0 - z2_over_A; /* positive = stable against fission */
}
