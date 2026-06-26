/**
 * neutrino_physics.c — Solar Neutrinos and Neutrino Processes
 *
 * Implements solar neutrino fluxes, neutrino cross sections,
 * MSW effect, and neutrino energy loss rates in stellar plasmas.
 *
 * References:
 *   Bahcall, "Neutrino Astrophysics" (1989)
 *   Bahcall, Serenelli & Basu, ApJ 621, L85 (2005) [BS05]
 *   Mikheyev & Smirnov, Sov. J. Nucl. Phys. 42, 913 (1985)
 *   Wolfenstein, Phys. Rev. D 17, 2369 (1978)
 *
 * Knowledge Coverage:
 *   L1: Neutrino flux, cross section, MSW resonance
 *   L2: Solar neutrino problem, neutrino oscillations
 *   L4: Weak interaction cross sections
 *   L6: Solar neutrino spectrum
 *   L7: Solar neutrino detection
 */

#include <math.h>
#include <stdio.h>
#include <string.h>
#include "nuclear_astro.h"

/* ===========================================================
 * Solar Neutrino Fluxes (BS05/GS98 Standard Solar Model)
 *
 * Fluxes at Earth's orbit (1 AU) in cm^{-2} s^{-1}.
 * The SSM predicts the neutrino output from the solar core
 * with ~1% precision after helioseismological calibration.
 * =========================================================== */
void solar_neutrino_fluxes(NeutrinoFlux fluxes[NA_NEUTRINO_N_SOURCES]) {
    /* pp neutrino: p + p → ^2H + e⁺ + ν_e  (continuous, E_max = 0.423 MeV) */
    fluxes[0] = (NeutrinoFlux){
        .source = "pp",
        .flux_cm2_s = 5.99e10,
        .flux_err = 0.04e10,
        .E_max = 0.423,
        .E_avg = 0.267,
        .is_continuous = 1,
        .line_energy = 0.0,
        .reaction = "p + p → ^2H + e⁺ + ν_e"
    };

    /* pep neutrino: p + e⁻ + p → ^2H + ν_e  (line, E = 1.442 MeV) */
    fluxes[1] = (NeutrinoFlux){
        .source = "pep",
        .flux_cm2_s = 1.42e8,
        .flux_err = 0.02e8,
        .E_max = 1.442,
        .E_avg = 1.442,
        .is_continuous = 0,
        .line_energy = 1.442,
        .reaction = "p + e⁻ + p → ^2H + ν_e"
    };

    /* hep neutrino: ^3He + p → ^4He + e⁺ + ν_e  (continuous, E_max = 18.8 MeV) */
    fluxes[2] = (NeutrinoFlux){
        .source = "hep",
        .flux_cm2_s = 7.93e3,
        .flux_err = 1.55e3,
        .E_max = 18.789,
        .E_avg = 9.628,
        .is_continuous = 1,
        .line_energy = 0.0,
        .reaction = "^3He + p → ^4He + e⁺ + ν_e"
    };

    /* ^7Be neutrino (384 keV): ^7Be + e⁻ → ^7Li + ν_e  (line, 10.4%) */
    fluxes[3] = (NeutrinoFlux){
        .source = "^7Be(384)",
        .flux_cm2_s = 4.86e9 * 0.104,
        .flux_err = 0.04e9 * 0.104,
        .E_max = 0.384,
        .E_avg = 0.384,
        .is_continuous = 0,
        .line_energy = 0.384,
        .reaction = "^7Be + e⁻ → ^7Li + ν_e + γ"
    };

    /* ^7Be neutrino (861 keV): ^7Be + e⁻ → ^7Li + ν_e  (line, 89.6%) */
    fluxes[4] = (NeutrinoFlux){
        .source = "^7Be(861)",
        .flux_cm2_s = 4.86e9 * 0.896,
        .flux_err = 0.04e9 * 0.896,
        .E_max = 0.861,
        .E_avg = 0.861,
        .is_continuous = 0,
        .line_energy = 0.861,
        .reaction = "^7Be + e⁻ → ^7Li + ν_e"
    };

    /* ^8B neutrino: ^8B → ^8Be + e⁺ + ν_e  (continuous, E_max = 14.6 MeV) */
    fluxes[5] = (NeutrinoFlux){
        .source = "^8B",
        .flux_cm2_s = 5.79e6,
        .flux_err = 1.33e6,
        .E_max = 14.6,
        .E_avg = 6.71,
        .is_continuous = 1,
        .line_energy = 0.0,
        .reaction = "^8B → ^8Be + e⁺ + ν_e"
    };

    /* ^13N neutrino: ^13N → ^13C + e⁺ + ν_e  (continuous, E_max = 1.19 MeV) */
    fluxes[6] = (NeutrinoFlux){
        .source = "^13N",
        .flux_cm2_s = 2.78e8,
        .flux_err = 1.36e8,
        .E_max = 1.199,
        .E_avg = 0.707,
        .is_continuous = 1,
        .line_energy = 0.0,
        .reaction = "^13N → ^13C + e⁺ + ν_e"
    };

    /* ^15O neutrino: ^15O → ^15N + e⁺ + ν_e  (continuous, E_max = 1.73 MeV) */
    fluxes[7] = (NeutrinoFlux){
        .source = "^15O",
        .flux_cm2_s = 2.05e8,
        .flux_err = 1.33e8,
        .E_max = 1.732,
        .E_avg = 0.996,
        .is_continuous = 1,
        .line_energy = 0.0,
        .reaction = "^15O → ^15N + e⁺ + ν_e"
    };

    /* ^17F neutrino: ^17F → ^17O + e⁺ + ν_e  (continuous, E_max = 1.74 MeV) */
    fluxes[8] = (NeutrinoFlux){
        .source = "^17F",
        .flux_cm2_s = 5.29e6,
        .flux_err = 4.18e6,
        .E_max = 1.736,
        .E_avg = 0.998,
        .is_continuous = 1,
        .line_energy = 0.0,
        .reaction = "^17F → ^17O + e⁺ + ν_e"
    };
}

/* ===========================================================
 * Neutrino Cross Section on ^37Cl (Homestake experiment)
 *
 * ν_e + ^37Cl → ^37Ar + e⁻  (threshold = 0.814 MeV)
 *
 * The Homestake experiment (Davis, 1968-2002) used 615 tons of
 * perchloroethylene (C_2Cl_4) to detect solar neutrinos.
 * Measured: 2.56 ± 0.23 SNU (vs. predicted 7.6 SNU).
 * This was the "solar neutrino problem."
 * =========================================================== */
double neutrino_cross_section_cl37(double E_nu_MeV) {
    if (E_nu_MeV < 0.814) return 0.0;
    /* Cross section ~ 1.14 × 10^{-43} cm^2 for ^8B neutrinos */
    /* Energy dependence: σ ∝ (E - Q)^2 * phase space */
    double Q = 0.814; /* threshold MeV */
    double sigma_0 = 1.14e-43; /* cm^2 */
    return sigma_0 * pow((E_nu_MeV - Q) / 7.0, 2.0);
}

/* ===========================================================
 * Neutrino Cross Section on ^71Ga (GALLEX/SAGE)
 *
 * ν_e + ^71Ga → ^71Ge + e⁻  (threshold = 0.233 MeV)
 *
 * Low threshold allows detection of pp neutrinos.
 * GALLEX measured: 77.5 ± 7.7 SNU (GALLEX) and 65.4 SNU (SAGE).
 * =========================================================== */
double neutrino_cross_section_ga71(double E_nu_MeV) {
    if (E_nu_MeV < 0.233) return 0.0;
    double Q = 0.233;
    double sigma_0 = 1.18e-45; /* cm^2 for pp neutrinos */
    return sigma_0 * pow((E_nu_MeV - Q) / 0.25, 2.0);
}

/* ===========================================================
 * MSW Resonance Density
 *
 * The Mikheyev-Smirnov-Wolfenstein effect: neutrino flavor
 * transitions are enhanced when passing through matter at
 * a resonance density:
 *
 *   ρ_res = (Δm^2 cos 2θ) / (2√2 G_F E_ν)
 *
 * This explains the solar neutrino deficit through ν_e → ν_μ,τ
 * conversion in the Sun.
 *
 * Parameters from global fit (Esteban et al. 2019):
 *   Δm^2_21 ≈ 7.5 × 10^{-5} eV^2
 *   sin^2 θ_12 ≈ 0.31 → cos 2θ_12 ≈ 0.38
 *
 * Reference: Wolfenstein, PRD 17, 2369 (1978);
 *            Mikheyev & Smirnov, SJNP 42, 913 (1985)
 * =========================================================== */
double msw_resonance_density(double delta_m2_eV2, double mixing_angle, double E_nu_MeV) {
    if (E_nu_MeV <= 0 || delta_m2_eV2 <= 0) return 0.0;
    double cos2theta = cos(2.0 * mixing_angle);
    double G_F = 1.1663787e-11; /* Fermi constant MeV^{-2} */
    /* ρ_res in g/cm^3 */
    double numerator = fabs(delta_m2_eV2 * cos2theta);
    /* Convert eV^2 to MeV^2: 1 eV^2 = 1e-12 MeV^2 */
    numerator *= 1.0e-12;
    double denominator = 2.0 * sqrt(2.0) * G_F * E_nu_MeV;
    if (denominator <= 0) return 0.0;
    /* Convert from MeV^3 to g/cm^3: need factor of N_A */
    double n_e_per_rho = 0.5 * NA_AVOGADRO; /* electrons per gram for Z/A ≈ 0.5 */
    /* Actually: ρ_res = Δm^2 cos2θ * m_N / (2√2 G_F E_ν * Y_e * N_A) */
    double Y_e = 0.5; /* electron fraction in solar plasma */
    double rho = numerator * NA_AMU_KG * 1.0e3 / (denominator * Y_e * NA_AVOGADRO);
    (void)n_e_per_rho;
    return rho;
}

/* ===========================================================
 * SNU Calculation (Solar Neutrino Units)
 *
 * 1 SNU = 10^{-36} captures per target atom per second
 *
 * Conversion: flux (cm^{-2} s^{-1}) × σ (cm^2) × 10^{36} = SNU
 * =========================================================== */
double flux_to_snu(double flux_cm2_s, double cross_section_cm2) {
    return flux_cm2_s * cross_section_cm2 * 1.0e36;
}

/* ===========================================================
 * Total Solar Neutrino Luminosity
 *
 * The Sun produces ~2 × 10^{38} neutrinos per second.
 * Each neutrino carries ~0.3-15 MeV.
 * =========================================================== */
double solar_neutrino_luminosity(void) {
    /* Solar photon luminosity: L_sun = 3.828 × 10^{33} erg/s
     * Neutrino luminosity is ~2% of this: L_ν ≈ 0.02 × L_sun */
    return 0.02 * 3.828e33; /* erg/s */
}

/* ===========================================================
 * Neutrino Energy Loss Rate in Stellar Plasma
 *
 * At high T and ρ, neutrino pair production becomes the
 * dominant energy loss mechanism in late stellar evolution.
 *
 * Processes (Beaudet, Petrosian & Salpeter 1967):
 *   1. Pair annihilation: e⁺ + e⁻ → ν + ν̄
 *   2. Photoneutrino: γ + e⁻ → e⁻ + ν + ν̄
 *   3. Plasma neutrino: plasmon → ν + ν̄
 *   4. Bremsstrahlung: e⁻ + (A,Z) → e⁻ + (A,Z) + ν + ν̄
 *
 * Total emissivity in erg g^{-1} s^{-1}.
 * =========================================================== */
double neutrino_energy_loss_rate(double T9, double rho) {
    if (T9 <= 0 || rho <= 0) return 0.0;

    double T8 = T9 * 10.0; /* 10^8 K */
    double rho_cgs = rho;

    /* Pair annihilation (dominant for T > 10^9 K):
     * ε_pair ≈ 4.9 × 10^{18} T9^9 exp(-11.86/T9) erg g^{-1} s^{-1} */
    double eps_pair = 4.9e18 * pow(T9, 9.0) * exp(-11.86 / T9);

    /* Photoneutrino (important at moderate T, low ρ):
     * ε_photo ≈ 0.98 × 10^8 T8^8 erg g^{-1} s^{-1} */
    double eps_photo = 0.98e8 * pow(T8, 8.0);

    /* Plasma neutrino (important at high ρ, moderate T):
     * ε_plasma ≈ 1.4 × 10^5 T8^3 ρ exp(-T8) erg g^{-1} s^{-1} */
    double eps_plasma = 1.4e5 * pow(T8, 3.0) * rho_cgs * exp(-T8);

    /* Bremsstrahlung (important at very high ρ):
     * ε_brem ≈ 4.7 × 10^3 T8^6 ρ erg g^{-1} s^{-1} (approximate) */
    double eps_brem = 4.7e3 * pow(T8, 6.0) * rho_cgs;

    return eps_pair + eps_photo + eps_plasma + eps_brem;
}

/* ===========================================================
 * Neutrino Mean Free Path in Dense Matter
 *
 * In core-collapse supernovae, neutrinos are trapped when
 * density exceeds ~10^{11} g/cm^3.
 *
 * λ_ν = 1 / (n_B σ_ν)
 * where σ_ν ≈ σ_0 (E_ν / m_e c^2)^2 for neutral current.
 * =========================================================== */
double neutrino_mean_free_path(double rho, double E_nu_MeV) {
    if (rho <= 0 || E_nu_MeV <= 0) return INFINITY;
    double n_B = rho / NA_AMU_KG / 1.0e3; /* baryons per cm^3 */
    /* Weak interaction cross section: σ_ν ≈ 10^{-44} (E_ν/MeV)^2 cm^2 */
    double sigma_nu = 1.0e-44 * E_nu_MeV * E_nu_MeV;
    return 1.0 / (n_B * sigma_nu); /* cm */
}

/* ===========================================================
 * Supernova Neutrino Emission
 *
 * SN 1987A: ~10^{53} erg released in neutrinos over ~10 seconds.
 * Average neutrino energy: ~12-15 MeV.
 * =========================================================== */
double supernova_neutrino_total_energy(void) {
    return 3.0e53; /* erg, total gravitational binding energy of NS */
}

double supernova_neutrino_count(double avg_energy_MeV) {
    double total_erg = supernova_neutrino_total_energy();
    double total_MeV = total_erg * NA_ERG_TO_MEV;
    return total_MeV / avg_energy_MeV;
}

/* ===========================================================
 * Neutrino Oscillation Probability in Vacuum
 *
 * P(ν_e → ν_μ) = sin^2(2θ) sin^2(Δm^2 L / (4E))
 *
 * For solar neutrinos with L = 1 AU ≈ 1.5 × 10^{13} cm,
 * the vacuum oscillation length is much longer than the
 * Sun-Earth distance, so the MSW effect in the Sun dominates.
 * =========================================================== */
double neutrino_oscillation_probability(double delta_m2_eV2, double theta,
                                        double L_km, double E_nu_MeV) {
    if (E_nu_MeV <= 0) return 0.0;
    /* Oscillation phase: Δm^2 L / (4E) */
    double delta_m2_MeV2 = delta_m2_eV2 * 1.0e-12; /* convert eV^2 → MeV^2 */
    double L_cm = L_km * 1.0e5; /* km → cm */
    double hbar_c_MeV_cm = 1.97327e-11; /* ℏc in MeV·cm */
    double phase = delta_m2_MeV2 * L_cm / (4.0 * hbar_c_MeV_cm * E_nu_MeV);
    double sin2_2theta = pow(sin(2.0 * theta), 2.0);
    return sin2_2theta * pow(sin(phase), 2.0);
}

/* ===========================================================
 * Beta Decay Q-values for Neutrino Spectrum Calculation
 *
 * β⁻: (A,Z) → (A,Z+1) + e⁻ + ν̄_e
 * Q_β⁻ = M(A,Z) - M(A,Z+1)
 *
 * β⁺: (A,Z) → (A,Z-1) + e⁺ + ν_e
 * Q_β⁺ = M(A,Z) - M(A,Z-1) - 2m_e
 * =========================================================== */
double beta_minus_q_value(const MassFormulaCoeffs *coeffs, int A, int Z) {
    if (!coeffs || A <= 0 || Z <= 0 || Z >= A) return 0.0;
    double M_Z   = mass_excess_from_binding(coeffs, A, Z);
    double M_Zp1 = mass_excess_from_binding(coeffs, A, Z + 1);
    return (M_Z - M_Zp1) / NA_AMU_MEV; /* rough conversion from mass excess */
}

double electron_capture_q_value(const MassFormulaCoeffs *coeffs, int A, int Z) {
    if (!coeffs || A <= 0 || Z <= 1 || Z > A) return 0.0;
    double M_Z   = mass_excess_from_binding(coeffs, A, Z);
    double M_Zm1 = mass_excess_from_binding(coeffs, A, Z - 1);
    return (M_Z - M_Zm1) / NA_AMU_MEV;
}

/* ===========================================================
 * Fermi Integral for Allowed Beta Decay
 *
 * f(Z', E_0) = ∫_1^{E_0} p E (E_0 - E)^2 F(Z', E) dE
 *
 * where F is the Fermi function (Coulomb correction).
 * Simplified: f ≈ E_0^5 / 30 for Z' ≈ 0.
 * =========================================================== */
double fermi_integral(int Z_daughter, double E0_MeV) {
    if (E0_MeV <= 0.511) return 0.0;
    (void)Z_daughter;
    /* For small Z, f(Z,E0) ≈ E0^5/30 */
    double w0 = E0_MeV / 0.511 + 1.0; /* total energy in m_e c^2 units */
    return pow(w0 * w0 - 1.0, 2.5) / 30.0; /* rough approximation */
}

/* ===========================================================
 * Comparative Half-Life (ft value)
 *
 * The ft value measures the beta decay transition strength:
 *   ft = f(Z',E_0) × t_{1/2}
 *
 * log ft classification:
 *   Superallowed: log ft ~ 3.5
 *   Allowed: log ft ~ 5-6
 *   First forbidden: log ft ~ 7-9
 *
 * ft is related to the nuclear matrix element |M_fi|^2.
 * =========================================================== */
double comparative_half_life(double f, double t_half_s) {
    if (f <= 0 || t_half_s <= 0) return 0.0;
    return f * t_half_s;
}

double log_ft_value(double ft) {
    if (ft <= 0) return 0.0;
    return log10(ft);
}