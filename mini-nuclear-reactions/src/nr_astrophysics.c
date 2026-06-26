/**
 * @file nr_astrophysics.c
 * @brief Nuclear astrophysics: thermonuclear reaction rates, screening,
 *        stellar burning cycles, nucleosynthesis.
 *
 * L2: Thermonuclear reaction rate concept.
 * L4: Gamow peak and S-factor formalism.
 * L7: Applications — pp-chain, CNO cycle, solar neutrinos, r-process.
 * L9: Research frontiers — explosive nucleosynthesis.
 *
 * Reference: Iliadis "Nuclear Physics of Stars" (2007),
 *            Rolfs & Rodney "Cauldrons in the Cosmos" (1988),
 *            Burbidge, Burbidge, Fowler & Hoyle, Rev. Mod. Phys. 29, 547 (1957).
 */

#include "../include/nr_astrophysics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Boltzmann constant in MeV/K */
#define KB_MEV 8.617333262145e-11
/* Avogadro constant */
#define N_A 6.02214076e23

/* ============================================================================
 * L4: Gamow Peak
 * ============================================================================
 */

double gamow_peak_energy(int Z1, int Z2, double mu, double T9)
{
    /* E0 = [pi * Z1*Z2 * e^2 * (mu*c^2/2)^(1/2) * k_B*T / hbar]^(2/3)
     *
     * Numerical form (Iliadis Eq. 3.75):
     * E0 = 0.1220 * (Z1^2 * Z2^2 * mu)^(1/3) * T9^(2/3)   [MeV]
     */
    if (mu <= 0.0 || T9 <= 0.0) return 0.0;
    double z2 = (double)(Z1 * Z1 * Z2 * Z2);
    return 0.1220 * pow(z2 * mu, 1.0/3.0) * pow(T9, 2.0/3.0);
}

double gamow_window_width(int Z1, int Z2, double mu, double T9)
{
    /* Delta_E0 = 4 * sqrt(E0 * k_B * T / 3)
     *
     * Numerical (Iliadis Eq. 3.76):
     * Delta = 0.2368 * (Z1^2*Z2^2*mu)^(1/6) * T9^(5/6)   [MeV]
     */
    if (mu <= 0.0 || T9 <= 0.0) return 0.0;
    double z2 = (double)(Z1 * Z1 * Z2 * Z2);
    return 0.2368 * pow(z2 * mu, 1.0/6.0) * pow(T9, 5.0/6.0);
}

/* ============================================================================
 * L4: Thermonuclear Reaction Rates
 * ============================================================================
 */

/**
 * @brief Non-resonant reaction rate using saddle-point approximation.
 *
 * N_A <sigma*v> = N_A * S(E0) * (8/(pi*mu))^(1/2) * (k_B*T)^(-3/2)
 *               * integral_0^inf exp(-E/kT - b/sqrt(E)) dE
 *
 * where b = 31.28 * Z1*Z2 * sqrt(mu)  [MeV^(1/2)]
 *
 * The integral is evaluated analytically using the Gamow peak approximation:
 * integral ~ sqrt(2*pi) * E0 * exp(-3*E0/kT) * Delta/(2*kT)
 *
 * L4: Thermonuclear reaction rate — fundamental to stellar physics.
 */
double nonresonant_reaction_rate(double S0, int Z1, int Z2, double mu, double T9)
{
    if (mu <= 0.0 || T9 <= 0.0 || S0 <= 0.0) return 0.0;

    double E0 = gamow_peak_energy(Z1, Z2, mu, T9);
    (void)gamow_window_width(Z1, Z2, mu, T9);  /* Delta used in documentation */
    double kT = KB_MEV * T9 * 1e9;  /* MeV */
    if (kT <= 0.0) return 0.0;

    /* tau = 3*E0/kT */
    double tau = 3.0 * E0 / kT;
    if (tau > 700.0) return 0.0;

    /* Using Clayton (1968) Eq. 4-78 saddle-point approximation:
     * N_A<sigma*v> = 7.20e-19 * S0 / (Z1*Z2*mu) * tau^2 * exp(-tau) * N_A
     * [cm^3 mol^{-1} s^{-1}]
     */
    (void)(31.28 * (double)(Z1 * Z2) * sqrt(mu));  /* b parameter, MeV^{1/2} */
    double rate = 7.20e-19 * S0 / ((double)(Z1*Z2) * mu) * tau * tau * exp(-tau);
    return rate * N_A;
}

double narrow_resonance_rate(double E_R, double omega_gamma, double mu, double T9)
{
    if (mu <= 0.0 || T9 <= 0.0) return 0.0;

    /* N_A<sigma*v> = N_A * (2*pi/(mu*k_B*T))^(3/2) * hbar^2 * (omega*gamma)
     *              * exp(-E_R/k_B*T)
     *
     * Numerical form (Iliadis Eq. 3.113):
     * N_A<sigma*v> = 1.5399e11 * (omega*gamma / (mu*T9)^(3/2))
     *              * exp(-11.605 * E_R / T9)   [cm^3 mol^{-1} s^{-1}]
     *
     * where E_R in MeV, T9 in GK, mu in amu, omega*gamma in MeV.
     */
    if (mu <= 0.0) return 0.0;
    double pref = 1.5399e11 / pow(mu * T9, 1.5);
    double exponent = -11.605 * E_R / T9;

    if (exponent < -700.0) return 0.0;
    return pref * omega_gamma * exp(exponent);
}

double resonance_strength(const ResonanceParams *res)
{
    if (!res) return 0.0;
    /* omega*gamma = g * Gamma_a * Gamma_b / Gamma_total */
    if (res->Gamma_total <= 0.0) return 0.0;
    return res->g_factor * res->Gamma_a * res->Gamma_b / res->Gamma_total;
}

double integrate_reaction_rate(double (*S_func)(double), int Z1, int Z2,
                                double mu, double T9,
                                double E_min, double E_max, int N)
{
    if (!S_func || mu <= 0.0 || T9 <= 0.0 || N < 3) return 0.0;

    /* N_A<sigma*v> = N_A * sqrt(8/(pi*mu)) * (k_B*T)^(-3/2)
     *              * integral S(E) * exp(-E/kT - 2*pi*eta(E)) dE
     *
     * Integrate using Simpson's rule.
     */
    double kT = KB_MEV * T9 * 1e9;  /* MeV */
    if (kT <= 0.0) return 0.0;

    double dE = (E_max - E_min) / (double)(N - 1);
    double sum = 0.0;

    for (int i = 0; i < N; i++) {
        double E = E_min + (double)i * dE;
        double eta = 0.1575 * (double)(Z1 * Z2) * sqrt(mu / E);
        double integrand = S_func(E) * exp(-E/kT - 2.0*M_PI*eta);
        if (integrand < 1e-300) integrand = 0.0;

        double w;
        if (i == 0 || i == N-1) w = 1.0;
        else if (i % 2 == 0)    w = 2.0;
        else                    w = 4.0;
        sum += w * integrand;
    }
    double integral = (dE / 3.0) * sum;

    /* Prefactor */
    double pref = N_A * sqrt(8.0 / (M_PI * mu)) * pow(kT, -1.5);

    /* mu in amu -> MeV conversion: 1 amu = 931.494 MeV/c^2
     * The prefactor sqrt(8/(pi*mu)) has units 1/sqrt(MeV)
     * Need mu in proper energy units.
     */
    double mu_MeV = mu * 931.494;
    pref = N_A * sqrt(8.0 / (M_PI * mu_MeV)) * pow(kT, -1.5);

    return pref * integral;
}

/* ============================================================================
 * L7: Electron Screening in Stellar Plasmas
 * ============================================================================
 */

double weak_screening_factor(int Z1, int Z2, double rho, double T6,
                              double xi)
{
    /* Weak screening (Salpeter 1954):
     * f_scr = exp(0.188 * Z1*Z2 * sqrt(rho * xi / T6^3))
     *
     * where rho in g/cm^3, T6 in MK (10^6 K),
     * xi = sum_i (X_i * Z_i^2 / A_i + X_i * Z_i / A_i)
     */
    if (rho <= 0.0 || T6 <= 0.0) return 1.0;
    double arg = 0.188 * (double)(Z1 * Z2) * sqrt(rho * xi / (T6*T6*T6));
    if (arg > 50.0) return exp(50.0);
    return exp(arg);
}

double strong_screening_factor(int Z1, int Z2, int A1, int A2,
                                double rho, double T6)
{
    /* Strong screening (ion-sphere model):
     * For Gamma_Coulomb >> 1, the screening enhancement factor
     * approaches the Debye-Huckel limit.
     *
     * f_scr ~ exp(H_12/kT)
     * H_12 = Z1*Z2*e^2 / r_12
     * r_12 ~ a_ion = (3/(4*pi*n_ion))^(1/3)
     */
    if (rho <= 0.0 || T6 <= 0.0) return 1.0;
    (void)A1; (void)A2;

    /* Ion number density (assuming fully ionized, <A> ~ 2*<Z>) */
    double n_ion = rho * N_A / 2.0;  /* cm^{-3} */
    if (n_ion <= 0.0) return 1.0;

    /* Inter-ion spacing */
    double a_ion = pow(3.0 / (4.0 * M_PI * n_ion), 1.0/3.0);  /* cm */

    /* Screening energy in MeV:
     * H_12 = Z1*Z2*e^2 / a_ion
     * e^2 = 1.44 MeV*fm = 1.44e-13 MeV*cm
     */
    double H_12 = 1.44e-13 * (double)(Z1 * Z2) / a_ion;  /* MeV */

    double kT = KB_MEV * T6 * 1e6;  /* MeV */
    if (kT <= 0.0) return 1.0;

    double arg = H_12 / kT;
    if (arg > 50.0) return exp(50.0);
    return exp(arg);
}

/* ============================================================================
 * L7: Stellar Reaction Networks
 * ============================================================================
 */

double pp_chain_energy_rate(double rho, double X, double T9)
{
    /* epsilon_pp = 2.4e6 * rho * X^2 * T9^{-2/3}
     *            * exp(-3.38/T9^{1/3})  [erg g^{-1} s^{-1}]
     *
     * This is for the full pp-chain (4p -> He-4).
     * Dominant energy source for low-mass MS stars (M < 1.3 M_sun).
     */
    if (T9 <= 0.0) return 0.0;
    double T9_13 = pow(T9, 1.0/3.0);
    double exponent = -3.38 / T9_13;
    if (exponent < -700.0) return 0.0;
    return 2.4e6 * rho * X * X * pow(T9, -2.0/3.0) * exp(exponent);
}

double cno_cycle_energy_rate(double rho, double X, double X_CNO, double T9)
{
    /* epsilon_CNO = 8.7e27 * rho * X * X_CNO * T9^{-2/3}
     *             * exp(-15.23/T9^{1/3})  [erg g^{-1} s^{-1}]
     *
     * Dominant for M > 1.3 M_sun (core temperature higher).
     * Reference: Bethe (1939).
     */
    if (T9 <= 0.0) return 0.0;
    double T9_13 = pow(T9, 1.0/3.0);
    double exponent = -15.23 / T9_13;
    if (exponent < -700.0) return 0.0;
    return 8.7e27 * rho * X * X_CNO * pow(T9, -2.0/3.0) * exp(exponent);
}

double triple_alpha_rate(double T9)
{
    /* N_A^2 * <sigma*v>_{3alpha} = 3.9e-9 * T9^{-3} * exp(-4.26/T9)
     *                             [cm^6 mol^{-2} s^{-1}]
     *
     * 3*^4He -> ^12C via the Hoyle state at 7.65 MeV.
     * This bridges the A=5,8 mass gaps.
     *
     * L7: Triple-alpha process.
     * L9: Hoyle state — anthropic resonance.
     */
    if (T9 <= 0.0) return 0.0;
    double exponent = -4.26 / T9;
    if (exponent < -700.0) return 0.0;
    return 3.9e-9 * pow(T9, -3.0) * exp(exponent);
}

void solar_neutrino_fluxes(double S11, double S33, double S34, double S17,
                            double T9_core, double *flux_pp, double *flux_B8)
{
    /* Simplified solar neutrino flux calculation.
     *
     * The pp-chain branches:
     *   pp-I:   p+p -> d, d+p -> He-3, He-3+He-3 -> He-4+2p
     *   pp-II:  He-3+He-4 -> Be-7, Be-7+e- -> Li-7+nu, Li-7+p -> 2*He-4
     *   pp-III: He-3+He-4 -> Be-7, Be-7+p -> B-8, B-8 -> Be-8+e++nu
     *
     * The 8B neutrino flux is highly sensitive to the central temperature
     * (~T_c^{25}) due to the high Coulomb barrier for Be-7+p.
     */
    if (!flux_pp || !flux_B8) return;

    double T9c = T9_core;
    if (T9c <= 0.0) { *flux_pp = 0.0; *flux_B8 = 0.0; return; }

    /* pp neutrino flux:
     * phi_pp ~ (S11)^(-1) * ... [scaling relation]
     * Reference: Bahcall "Neutrino Astrophysics" (1989).
     *
     * In the standard solar model (SSM):
     * phi_pp ~ 6.0e10 cm^{-2} s^{-1}
     * phi_B8 ~ 5.0e6 cm^{-2} s^{-1}  (highly temperature-dependent)
     */

    /* Simple scaling from SSM: */
    (void)S33; (void)S34;

    /* pp flux scales inversely with S11 (competition between pp and other branches) */
    double S11_ref = 4.0e-22;  /* MeV*barn */
    *flux_pp = 6.0e10 * (S11_ref / S11);

    /* B8 flux scales with S17 and extremely sensitive to core temperature
     * phi_B8 ~ T_c^{25} * S17/S34
     */
    double T_ratio = T9c / 0.0155;  /* 0.0155 GK = 15.5 MK ~ SSM core temp */
    double S17_ref = 2.1e-5;  /* MeV*barn */
    *flux_B8 = 5.0e6 * pow(T_ratio, 25.0) * (S17 / S17_ref);
}

/* ============================================================================
 * L7: Advanced Stellar Burning Stages
 * ============================================================================
 */

/**
 * @brief Carbon burning energy generation rate.
 *
 * ^12C + ^12C fusion occurs at T9 ~ 0.5-1.0 in massive stars (M > 8 M_sun).
 *
 * L7: Carbon burning — advanced stellar evolution stage.
 */
double carbon_burning_rate(double rho, double X_C, double T9)
{
    if (T9 <= 0.0) return 0.0;
    /* epsilon_CC ~ rho * X_C^2 * f(T9) with very steep temperature dependence */
    double exponent = -84.165 / pow(T9, 1.0/3.0);
    if (exponent < -700.0) return 0.0;
    double T9a = pow(T9, 1.0/3.0);
    return 4.0e26 * rho * X_C * X_C * pow(T9a, 16.0) / T9 * exp(exponent);
}

/**
 * @brief Neon burning photodisintegration rate.
 *
 * ^20Ne + gamma -> ^16O + ^4He at T9 ~ 1.0-1.5.
 *
 * L7: Neon burning — photodisintegration dominates over fusion.
 */
double neon_photodisintegration_rate(double rho, double T9)
{
    if (T9 <= 0.0) return 0.0;
    /* Photodisintegration threshold: Q = -4.73 MeV for 20Ne -> 16O+alpha
     * Rate ~ T9^... * exp(-Q/kT)
     */
    double exponent = -54.89 / T9;
    if (exponent < -700.0) return 0.0;
    return 1.0e28 * rho * pow(T9, 3.0) * exp(exponent);
}

/**
 * @brief Oxygen burning reaction rate.
 *
 * ^16O + ^16O at T9 ~ 1.5-2.5 in pre-supernova evolution.
 *
 * L7: Oxygen burning — final quasi-equilibrium burning stage.
 */
double oxygen_burning_rate(double rho, double X_O, double T9)
{
    if (T9 <= 0.0) return 0.0;
    double T9a = pow(T9, 1.0/3.0);
    double exponent = -135.93 / T9a;
    if (exponent < -700.0) return 0.0;
    return 2.0e27 * rho * X_O * X_O * pow(T9a, 23.0) / T9 * exp(exponent);
}

/**
 * @brief Silicon burning (nuclear statistical equilibrium).
 *
 * At T9 > 3, nuclear reactions are so rapid that NSE is established.
 *
 * L7: Silicon burning — transition to nuclear statistical equilibrium.
 * L9: NSE — frontier in understanding supernova nucleosynthesis.
 */
double nse_iron_fraction(double T9, double rho, double Ye)
{
    /* In NSE, the mass fraction of iron-peak elements is determined
     * by the nuclear Saha equation.
     *
     * X(Fe) ~ 1 for Ye ~ 0.42-0.50 at freeze-out.
     *
     * Simplified: fraction of iron-peak nuclei ~ f(T9, Ye)
     */
    if (T9 <= 0.0) return 0.0;
    (void)rho;

    /* Most bound nucleus for given Ye at NSE:
     * For Ye ~ 0.5, ^56Fe dominates (Z=26, N=30).
     * For Ye ~ 0.42, ^58Ni or neutron-rich iron isotopes.
     */

    double frac;

    if (fabs(Ye - 0.464) < 0.02) {  /* ^56Fe has Z/A = 26/56 = 0.464 */
        frac = 1.0;  /* dominated by Fe-56 */
    } else if (Ye < 0.464) {
        frac = 0.5 + 0.5 * (Ye / 0.464);
    } else {
        frac = 0.5 + 0.5 * ((0.6 - Ye) / (0.6 - 0.464));
    }
    if (frac > 1.0) frac = 1.0;
    if (frac < 0.0) frac = 0.0;
    return frac;
}

/* ============================================================================
 * L9: Research Frontiers — r-Process
 * ============================================================================
 */

/**
 * @brief r-process path approximation.
 *
 * The rapid neutron capture process proceeds far from stability,
 * with neutron capture timescales much shorter than beta-decay.
 *
 * The path follows S_n ~ 2-3 MeV (neutron separation energy).
 *
 * L9: r-process — rapid neutron capture in explosive environments.
 */
void r_process_path(double neutron_density, double T9,
                     int *Z_path, int *A_path, int N_isotopes)
{
    /* For a given neutron density and temperature, compute
     * the (Z,A) path of the r-process using S_n = 2 MeV condition.
     *
     * S_n(Z,A) ~ S_n(Z,A_stable) - (A - A_stable) * dS_n/dA
     *
     * At equilibrium: S_n = kT * ln(2) * (n_n * Lambda^3)
     * where Lambda = h/sqrt(2*pi*m_n*kT) is the thermal wavelength.
     */
    if (!Z_path || !A_path || N_isotopes <= 0) return;

    double kT = KB_MEV * T9 * 1e9;  /* MeV */
    double m_n = 939.565;  /* MeV/c^2 */
    double h = 4.135667662e-21;  /* MeV*s */

    /* Thermal de Broglie wavelength */
    double Lambda = h / sqrt(2.0 * M_PI * m_n * kT);  /* ?? units */

    /* Equilibrium neutron separation energy:
     * S_n(eq) ~ kT * ln(2/(n_n * Lambda^3))
     *          ~ kT * ln(1e34 / n_n)  roughly
     */
    double S_n_eq;
    if (neutron_density <= 0.0) {
        S_n_eq = 3.0;  /* MeV */
    } else {
        double n_lambda3 = neutron_density * Lambda * Lambda * Lambda;
        if (n_lambda3 > 0.0) {
            S_n_eq = kT * log(2.0 / n_lambda3);
        } else {
            S_n_eq = 3.0;
        }
    }

    /* Approximate r-process path using simple mass model:
     * Start from seed (Fe, Z=26, A~(56-60)+...) and follow S_n = S_n_eq
     */
    int Z = 26;  /* start from iron seed */
    for (int i = 0; i < N_isotopes; i++) {
        /* Simple estimate: equilibrium condition determines A for given Z */
        int A_approx = Z * 2 + (int)(Z * Z * 0.008);  /* rough semi-empirical */
        /* Shift A to satisfy S_n condition */
        Z_path[i] = Z;
        A_path[i] = A_approx + (int)((2.0 - S_n_eq) / 0.5);  /* rough trend */
        Z++;
        if (Z >= 100) Z = 100;
    }
}

/* ============================================================================
 * L7: Big Bang Nucleosynthesis
 * ============================================================================
 */

/**
 * @brief Primordial helium abundance from BBN.
 *
 * Y_p ~ 0.245 based on Standard Model (Planck 2018).
 * Key depends on neutron-proton ratio at freeze-out.
 *
 * n/p = exp(-Q_np/kT_freeze)
 * Y_p = 2*(n/p) / (1 + n/p)
 *
 * L7: BBN — primordial nucleosynthesis in the early universe.
 */
double primordial_helium_mass_fraction(double T_freeze_MeV)
{
    /* Freeze-out temperature ~ 0.8 MeV (t ~ 1 s)
     * Q_np = m_n - m_p = 1.293 MeV
     */
    double Q_np = 1.293;
    if (T_freeze_MeV <= 0.0) T_freeze_MeV = 0.8;
    double n_over_p = exp(-Q_np / T_freeze_MeV);
    return 2.0 * n_over_p / (1.0 + n_over_p);
}

/**
 * @brief Deuterium bottleneck in BBN.
 *
 * ^2H production is delayed until T ~ 0.07 MeV due to photodissociation.
 * This "deuterium bottleneck" controls the onset of BBN.
 *
 * L7: Deuterium bottleneck — key to understanding primordial abundances.
 */
double deuterium_bottleneck_temperature(void)
{
    /* The deuterium bottleneck opens when:
     * n_D / (n_n * n_p) reaches maximum
     * This occurs at T ~ 0.07 MeV (T9 ~ 0.08)
     */
    return 0.07;  /* MeV, ~ 8e8 K */
}