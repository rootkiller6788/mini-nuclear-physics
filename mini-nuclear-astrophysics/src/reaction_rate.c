/**
 * reaction_rate.c — Thermonuclear Reaction Rate Calculations
 *
 * Implements the core formulas of stellar nuclear reaction rates:
 * Gamow peak, S-factor, and thermonuclear <σv>.
 *
 * References:
 *   Iliadis §3.2–§3.4
 *   Rolfs & Rodney, Ch. 4
 *   W.A. Fowler, Caughlan & Zimmerman, ARAA 1967, 1975
 *
 * Knowledge Coverage:
 *   L1: Gamow peak E0, window width Δ
 *   L2: Quantum tunneling in stellar plasma
 *   L3: Convolution of Maxwell-Boltzmann × Gamow factor
 *   L4: Gamow formula, thermonuclear reaction rate theorem
 *   L5: Numerical integration (Simpson), REACLIB fitting
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "nuclear_astro.h"

/* ===========================================================
 * (inlined: reduced mass computed directly where needed)
 * =========================================================== */

/* ===========================================================
 * Gamow peak energy
 *
 * E0 = 0.1220 * (Z1^2 * Z2^2 * A_red * T9^2)^{1/3}  [MeV]
 *
 * Derivation:
 *   Max of exp(-E/kT - 2πη) where η ∝ E^{-1/2}.
 *   d/dE [E/(kT) + b E^{-1/2}] = 0 → E0 = (b kT/2)^{2/3}
 *   where b = π Z1 Z2 e^2 √(2μ)/ℏ = 31.29 Z1 Z2 √(A_red) MeV^{1/2}
 * =========================================================== */
double gamow_peak_energy(double Z1, double Z2, double reduced_mass_amu, double T9) {
    if (Z1 <= 0 || Z2 <= 0 || reduced_mass_amu <= 0 || T9 <= 0) return 0.0;
    double T_K = T9 * 1.0e9;
    double kT = NA_K_BOLTZMANN_EV * T_K / 1.0e6; /* MeV */
    double b = 0.98948 * Z1 * Z2 * sqrt(reduced_mass_amu); /* MeV^{1/2} (CODATA) */
    double E0 = pow(0.5 * b * kT, 2.0/3.0);
    double T9_23 = pow(T9, 2.0/3.0);
    double E0_simple = 0.1220 * pow(Z1 * Z1 * Z2 * Z2 * reduced_mass_amu, 1.0/3.0) * T9_23;
    return E0 > 0 ? E0 : E0_simple;
}

/* ===========================================================
 * Gamow window width: Δ = 4/√3 √(E0 k_B T)
 *
 * The Gamow window is approximately Gaussian with width Δ.
 * Most reactions occur in [E0 - Δ/2, E0 + Δ/2].
 * =========================================================== */
double gamow_window_width(double Z1, double Z2, double reduced_mass_amu, double T9) {
    if (T9 <= 0) return 0.0;
    double T_K = T9 * 1.0e9;
    double kT_MeV = NA_K_BOLTZMANN_EV * T_K / 1.0e6;
    double E0 = gamow_peak_energy(Z1, Z2, reduced_mass_amu, T9);
    return (4.0 / sqrt(3.0)) * sqrt(E0 * kT_MeV);
}

/* ===========================================================
 * Sommerfeld parameter η(E)
 *
 * η = (Z1 Z2 e^2)/(ℏ v) = Z1 Z2 √(μ c^2/(2E)) (α)
 *   = 0.1575 Z1 Z2 √(A_red / E_CM_MeV)
 *
 * where A_red = A1 A2 / (A1 + A2) is the reduced mass number.
 * =========================================================== */
double sommerfeld_parameter(double Z1, double Z2, double A_red, double E_cm_MeV) {
    if (E_cm_MeV <= 0.0 || A_red <= 0.0) return INFINITY;
    return 0.1575 * Z1 * Z2 * sqrt(A_red / E_cm_MeV);
}

/* ===========================================================
 * S-factor: S(E) = σ(E) × E × exp(2π η)
 *
 * The S-factor extracts the slowly varying nuclear physics from
 * the rapidly varying Coulomb penetrability.
 * =========================================================== */
double s_factor_from_cross_section(double sigma_MeV_barn, double E_cm_MeV,
                                   double Z1, double Z2, double A_red) {
    if (sigma_MeV_barn <= 0 || E_cm_MeV <= 0) return 0.0;
    double eta = sommerfeld_parameter(Z1, Z2, A_red, E_cm_MeV);
    return sigma_MeV_barn * E_cm_MeV * exp(2.0 * M_PI * eta);
}

/* ===========================================================
 * Cross section from S-factor: inverse of above
 * =========================================================== */
double cross_section_from_s_factor(double S_MeV_barn, double E_cm_MeV,
                                   double Z1, double Z2, double A_red) {
    if (S_MeV_barn <= 0 || E_cm_MeV <= 0) return 0.0;
    double eta = sommerfeld_parameter(Z1, Z2, A_red, E_cm_MeV);
    return (S_MeV_barn / E_cm_MeV) * exp(-2.0 * M_PI * eta);
}

/* ===========================================================
 * Thermonuclear reaction rate — Gamow peak approximation
 *
 * <σv> ≈ (2/μ)^{1/2} (Δ/√3) (kT)^{-3/2} S(E0) exp(-3E0/kT)
 *
 * where Δ is the Gamow window width.
 * Result in cm^3 mol^{-1} s^{-1} for N_A<σv>.
 * =========================================================== */
double reaction_rate_gamow_approx(double Z1, double Z2, double reduced_mass_amu,
                                  double T9, double S_E0_MeV_barn) {
    if (T9 <= 0 || reduced_mass_amu <= 0 || S_E0_MeV_barn <= 0) return 0.0;

    double T_K = T9 * 1.0e9;
    double kT_MeV = NA_K_BOLTZMANN_EV * T_K / 1.0e6;
    double mu_MeV = reduced_mass_amu * NA_AMU_MEV;

    double E0 = gamow_peak_energy(Z1, Z2, reduced_mass_amu, T9);
    double Delta = gamow_window_width(Z1, Z2, reduced_mass_amu, T9);

    /* Prefactor: (8/(π μ))^{1/2} (k_B T)^{-3/2} */
    double prefactor = sqrt(8.0 / (M_PI * mu_MeV)) * pow(kT_MeV, -1.5);
    /* Integral approximated by Gaussian: S(E0) * (Δ/√3) * exp(-3E0/kT) */
    double integral_approx = S_E0_MeV_barn * (Delta / sqrt(3.0)) * exp(-3.0 * E0 / kT_MeV);
    /* 1 MeV·barn = 1e-6 MeV·cm^2 (1 barn = 1e-24 cm^2, 1 MeV·barn = 1e-6 erg·cm^2 wrong?) */
    double barn_to_cm2 = 1.0e-24;
    double rate = prefactor * integral_approx * barn_to_cm2 * NA_C_LIGHT;
    /* Return N_A <σv> in cm^3 mol^{-1} s^{-1} */
    return rate * NA_AVOGADRO;
}

/* ===========================================================
 * Thermonuclear reaction rate — Numerical integration (Simpson)
 *
 * Full integral:
 *   <σv> = (8/(πμ))^{1/2} (k_B T)^{-3/2} ∫_0^∞ S(E) exp(-E/kT - 2πη(E)) dE
 *
 * Using Simpson's 1/3 rule on supplied energy grid.
 * =========================================================== */
double reaction_rate_numerical(double Z1, double Z2, double reduced_mass_amu,
                               double T9, double S_MeV_barn,
                               const double *E_grid, const double *S_grid, int n_points) {
    if (n_points < 3 || !E_grid || T9 <= 0) return 0.0;

    double T_K = T9 * 1.0e9;
    double kT_MeV = NA_K_BOLTZMANN_EV * T_K / 1.0e6;

    /* Allocate integrand array */
    double *integrand = (double *)malloc((size_t)n_points * sizeof(double));
    if (!integrand) return 0.0;

    for (int i = 0; i < n_points; i++) {
        double E = E_grid[i];
        double S_val = S_grid ? S_grid[i] : S_MeV_barn;
        double eta = sommerfeld_parameter(Z1, Z2, reduced_mass_amu, E);
        integrand[i] = S_val * exp(-E / kT_MeV - 2.0 * M_PI * eta);
    }

    /* Simpson integration */
    double integral = 0.0;
    int n = n_points;
    if (n % 2 == 0) n--; /* ensure odd number of points */

    double h = (E_grid[n-1] - E_grid[0]) / (double)(n - 1);
    integral = integrand[0] + integrand[n-1];

    for (int i = 1; i < n - 1; i++) {
        if (i % 2 == 1)
            integral += 4.0 * integrand[i];
        else
            integral += 2.0 * integrand[i];
    }
    integral *= h / 3.0;

    free(integrand);

    /* Prefactor: (8/(π μ))^{1/2} (k_B T)^{-3/2} */
    double mu_MeV = reduced_mass_amu * NA_AMU_MEV;
    double prefactor = sqrt(8.0 / (M_PI * mu_MeV)) * pow(kT_MeV, -1.5);
    double barn_to_cm2 = 1.0e-24;
    double rate = prefactor * integral * barn_to_cm2 * NA_C_LIGHT;

    return rate * NA_AVOGADRO;
}

/* ===========================================================
 * Neutron reaction rate (no Coulomb barrier!)
 *
 * For neutron-induced reactions, σ is often ~ constant or 1/v.
 * <σv>_n ≈ (2/√π) * σ * v_th for constant σ
 * Maxwellian average: <σv> = (4/√π) v_th σ_0 for σ ∼ 1/v
 * =========================================================== */
double reaction_rate_neutron(double reduced_mass_amu, double T9,
                             double sigma_thermal_barn, double sigma_1keV_barn) {
    if (T9 <= 0 || reduced_mass_amu <= 0) return 0.0;

    double T_K = T9 * 1.0e9;
    double kT_eV = NA_K_BOLTZMANN_EV * T_K;

    /* Thermal velocity */
    double mu_kg = reduced_mass_amu * NA_AMU_KG;
    double v_th_ms = sqrt(2.0 * NA_K_BOLTZMANN * T_K / mu_kg);

    /* Cross section with 1/v scaling from thermal point */
    double sigma_m2;
    if (sigma_thermal_barn > 0 && kT_eV < 1000.0) {
        double sigma_v = sigma_thermal_barn * sqrt(0.0253 / kT_eV);
        sigma_m2 = sigma_v * 1.0e-28;
    } else {
        sigma_m2 = sigma_1keV_barn * 1.0e-28;
    }
    if (sigma_m2 < 0) sigma_m2 = 0;

    /* Maxwellian average for 1/v cross section: <σv> = σ_T v_T */
    double rate = sigma_m2 * v_th_ms;
    /* Convert m^3/s to cm^3/s */
    rate *= 1.0e6;

    return rate * NA_AVOGADRO;
}

/* ===========================================================
 * REACLIB 7-parameter fitting formula
 *
 * REACLIB format (Rauscher & Thielemann 2000):
 *   N_A <σv> = exp( a0 + a1/T9 + a2/T9^{1/3} + a3 T9^{1/3}
 *                   + a4 T9 + a5 T9^{5/3} + a6 ln(T9) )
 *
 * Returns N_A<σv> in cm^3 mol^{-1} s^{-1}.
 * =========================================================== */
double reaction_rate_reaclib(double T9, const double coef[7]) {
    if (T9 <= 0 || !coef) return 0.0;
    double T9_13 = cbrt(T9);
    double T9_53 = pow(T9, 5.0/3.0);
    double logT9 = log(T9);

    double ln_rate = coef[0]
                   + coef[1] / T9
                   + coef[2] / T9_13
                   + coef[3] * T9_13
                   + coef[4] * T9
                   + coef[5] * T9_53
                   + coef[6] * logT9;

    if (ln_rate > 700.0) ln_rate = 700.0;
    if (ln_rate < -700.0) ln_rate = -700.0;
    return exp(ln_rate);
}

/* ===========================================================
 * Coulomb coupling parameter for plasma screening
 * Γ = Z_i^2 e^2 / (a_i k_B T) where a_i = ion sphere radius
 * =========================================================== */
double coulomb_coupling_parameter(double Z_eff, double n_i_cm3, double T_K) {
    if (n_i_cm3 <= 0 || T_K <= 0) return 0.0;
    /* Ion sphere radius: a_i = (3/(4π n_i))^{1/3} */
    double a_i_cm = pow(3.0 / (4.0 * M_PI * n_i_cm3), 1.0/3.0);
    /* Γ = Z^2 e^2 / (a_i k_B T) in cgs */
    double e2_cgs = NA_E_CHARGE_ESU * NA_E_CHARGE_ESU;
    double kT_erg = NA_K_BOLTZMANN * T_K * 1.0e7; /* erg */
    return (Z_eff * Z_eff * e2_cgs) / (a_i_cm * kT_erg);
}

/* ===========================================================
 * Weak screening enhancement factor (Salpeter 1954)
 *
 * f_weak = exp(0.188 Z1 Z2 ζ ρ^{1/2} T6^{-3/2})
 * where ζ = [Σ (Z_i^2 + Z_i) Y_i]^{1/2}
 * and T6 = T / 10^6 K, ρ in g/cm^3.
 * =========================================================== */
double weak_screening_factor(double Z1, double Z2, double T9, double rho,
                             double zeta_sq) {
    if (T9 <= 0 || rho <= 0) return 1.0;
    double T6 = T9 * 1000.0;
    double zeta = sqrt(zeta_sq);
    double exponent = 0.188 * Z1 * Z2 * zeta * sqrt(rho) * pow(T6, -1.5);
    if (exponent > 50.0) exponent = 50.0;
    if (exponent < -50.0) exponent = -50.0;
    return exp(exponent);
}

/* ===========================================================
 * Strong screening enhancement factor
 *
 * For Γ >> 1, enhancement factor uses Itoh et al. (1979) fit.
 * Simplified form: f ≈ exp[ ΔH12 ] with ion-sphere model.
 * =========================================================== */
double strong_screening_factor(double Z1, double Z2, double Gamma_coulomb) {
    if (Gamma_coulomb <= 0) return 1.0;
    /* Approximate H12(0) ~ 1.25 Z1 Z2 for comparable-Z nuclei */
    double H12_0 = 1.25 * Z1 * Z2;
    double H12_Gamma = H12_0 / (1.0 + 0.5 * Gamma_coulomb);
    double exponent = H12_0 - H12_Gamma;
    if (exponent > 50.0) exponent = 50.0;
    return exp(exponent);
}

/* ===========================================================
 * Photodissociation rate for (γ,n) equilibrium in r-process
 *
 * λ_γ(γ,n) ∝ T9^3 exp(-S_n / kT)
 * with neutron separation energy S_n and statistical factor G.
 * =========================================================== */
double photodissociation_rate(double T9, double S_n_MeV, double G_factor) {
    if (T9 <= 0 || S_n_MeV <= 0) return 0.0;
    double kT_MeV = NA_K_BOLTZMANN_EV * 1.0e9 * T9 / 1.0e6;
    double lambda = G_factor * pow(T9, 3.0) * exp(-S_n_MeV / kT_MeV);
    return lambda;
}
