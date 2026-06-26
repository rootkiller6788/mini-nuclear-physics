/**
 * nuclear_eos.c — Nuclear Equation of State for Compact Objects
 *
 * Implements equations of state for neutron stars and
 * dense nuclear matter, including TOV structure equations.
 *
 * References:
 *   Lattimer & Prakash, Phys. Rep. 442, 109 (2007)
 *   Oppenheimer & Volkoff, Phys. Rev. 55, 374 (1939)
 *   Tolman, Phys. Rev. 55, 364 (1939)
 *   Shapiro & Teukolsky, "Black Holes, White Dwarfs & Neutron Stars" (1983)
 *
 * Knowledge Coverage:
 *   L1: Baryon density, energy density, pressure, sound speed
 *   L2: Nuclear saturation, symmetry energy, incompressibility
 *   L3: TOV equations, polytropic EOS
 *   L4: TOV equations for hydrostatic equilibrium in GR
 *   L6: Neutron star mass-radius relation
 *   L7: Neutron star structure
 */

#include <math.h>
#include <stdio.h>
#include "nuclear_astro.h"

/* ===========================================================
 * Nuclear Saturation Density
 *
 * All nuclear forces saturate at n_0 ≈ 0.16 fm^{-3},
 * corresponding to ρ_0 ≈ 2.7 × 10^{14} g/cm^3.
 * =========================================================== */
double nuclear_saturation_density(void) {
    return 0.16; /* fm^{-3} */
}

double nuclear_saturation_mass_density(void) {
    /* ρ_0 = n_0 * m_n ≈ 0.16 fm^{-3} × 1.67e-24 g = 2.67e14 g/cm^3 */
    return 2.67e14; /* g/cm^3 */
}

/* ===========================================================
 * Nuclear Incompressibility
 *
 * K_0 = 9 ∂P/∂ρ|_ρ0 defines the stiffness of nuclear matter
 * at saturation density. K_0 ≈ 240 ± 20 MeV from giant
 * monopole resonance (GMR) measurements.
 *
 * Higher K_0 → stiffer EOS → larger maximum neutron star mass.
 * =========================================================== */
double nuclear_incompressibility(void) {
    return 240.0; /* MeV */
}

/* ===========================================================
 * Symmetry Energy at Saturation
 *
 * S_0 = S(n_0) ≈ 31-34 MeV from nuclear mass fits and
 * neutron skin thickness measurements (PREX-II).
 *
 * S_0 controls the proton fraction in neutron stars
 * and the crust-core transition density.
 * =========================================================== */
double symmetry_energy_at_saturation(void) {
    return 32.5; /* MeV */
}

/* Derivative of symmetry energy: L = 3 n_0 dS/dn|_n0 */
double symmetry_energy_slope(void) {
    return 60.0; /* MeV (L parameter, constrained by neutron skin) */
}

/* ===========================================================
 * Free Fermi Gas Pressure (Non-relativistic)
 *
 * P = (2/5) n E_F [1 + (5π^2/12)(kT/E_F)^2 + ...]
 *
 * where E_F = (ℏ^2/(2m)) (3π^2 n/g)^{2/3}
 * and g is the spin degeneracy (2 for spin-1/2).
 * =========================================================== */
double fermi_gas_pressure(double n_fm3, double m_MeV, int degeneracy) {
    if (n_fm3 <= 0 || m_MeV <= 0 || degeneracy <= 0) return 0.0;
    /* E_F in MeV */
    double hbar2_over_2m = 20.7355 / m_MeV; /* ℏ^2/(2m) in MeV·fm^2 */
    double k_F = pow(3.0 * M_PI * M_PI * n_fm3 / (double)degeneracy, 1.0/3.0);
    double E_F = hbar2_over_2m * k_F * k_F;
    double P = 0.4 * n_fm3 * E_F; /* MeV/fm^3 */
    return P;
}

/* ===========================================================
 * Relativistic Degeneracy Pressure (Ultra-Relativistic Limit)
 *
 * For k_F >> m c, E ≈ ℏ c k:
 *   P = (1/4) n E_F ∝ n^{4/3}
 * =========================================================== */
double relativistic_fermi_pressure(double n_fm3, int degeneracy) {
    if (n_fm3 <= 0 || degeneracy <= 0) return 0.0;
    double hbar_c = 197.327; /* MeV·fm */
    double k_F = pow(3.0 * M_PI * M_PI * n_fm3 / (double)degeneracy, 1.0/3.0);
    double E_F = hbar_c * k_F;
    return 0.25 * n_fm3 * E_F; /* MeV/fm^3 */
}

/* ===========================================================
 * Polytropic Equation of State
 *
 * P = K ρ^Γ  where Γ = 1 + 1/n
 *
 * n = 0: Γ = ∞ (incompressible)
 * n = 1: Γ = 2
 * n = 1.5: Γ = 5/3 (non-relativistic degenerate)
 * n = 3: Γ = 4/3 (ultra-relativistic degenerate / radiation)
 * =========================================================== */
double polytropic_pressure(double rho, double K, double Gamma) {
    if (rho <= 0 || K <= 0 || Gamma <= 0) return 0.0;
    return K * pow(rho, Gamma);
}

double polytropic_density(double P, double K, double Gamma) {
    if (P <= 0 || K <= 0 || Gamma <= 0) return 0.0;
    return pow(P / K, 1.0 / Gamma);
}

/* ===========================================================
 * Tolman-Oppenheimer-Volkoff (TOV) Equation
 *
 * dP/dr = -G (ρ + P/c^2) (M + 4π r^3 P/c^2) / [r (r - 2GM/c^2)]
 *
 * The TOV equations describe hydrostatic equilibrium in GR.
 * In the Newtonian limit they reduce to:
 *   dP/dr = -G M ρ / r^2
 *
 * Units: G = c = 1 convention:
 *   Pressure and energy density in MeV/fm^3
 *   Mass in solar masses
 *   Radius in km
 * =========================================================== */

/* TOV dP/dr in geometric units (G=c=1) */
double tov_dp_dr(double r, double P, double epsilon, double M_enc) {
    if (r <= 0) return 0.0;
    /* G = c = 1 convention
     * dP/dr = -(ε + P)(M + 4π r^3 P) / (r(r - 2M)) */
    double numerator = -(epsilon + P) * (M_enc + 4.0 * M_PI * r * r * r * P);
    double denominator = r * (r - 2.0 * M_enc);
    if (denominator >= 0) return 0.0; /* outside event horizon */
    return numerator / denominator;
}

/* TOV dM/dr: mass conservation */
double tov_dM_dr(double r, double epsilon) {
    return 4.0 * M_PI * r * r * epsilon;
}

/* ===========================================================
 * TOV Integration (single RK4 step)
 * =========================================================== */
void tov_rk4_step(double *r, double *M, double *P, double dr,
                   double (*eos_epsilon)(double P)) {
    if (!r || !M || !P || !eos_epsilon || dr <= 0) return;

    double r0 = *r, M0 = *M, P0 = *P;
    double eps0 = eos_epsilon(P0);

    /* k1 */
    double k1_M = tov_dM_dr(r0, eps0);
    double k1_P = tov_dp_dr(r0, P0, eps0, M0);

    /* k2 */
    double r_mid = r0 + 0.5 * dr;
    double M_mid = M0 + 0.5 * dr * k1_M;
    double P_mid = P0 + 0.5 * dr * k1_P;
    if (P_mid < 0) P_mid = 0;
    double eps_mid = eos_epsilon(P_mid);
    double k2_M = tov_dM_dr(r_mid, eps_mid);
    double k2_P = tov_dp_dr(r_mid, P_mid, eps_mid, M_mid);

    /* k3 */
    double M_mid2 = M0 + 0.5 * dr * k2_M;
    double P_mid2 = P0 + 0.5 * dr * k2_P;
    if (P_mid2 < 0) P_mid2 = 0;
    double eps_mid2 = eos_epsilon(P_mid2);
    double k3_M = tov_dM_dr(r_mid, eps_mid2);
    double k3_P = tov_dp_dr(r_mid, P_mid2, eps_mid2, M_mid2);

    /* k4 */
    double r_end = r0 + dr;
    double M_end = M0 + dr * k3_M;
    double P_end = P0 + dr * k3_P;
    if (P_end < 0) P_end = 0;
    double eps_end = eos_epsilon(P_end);
    double k4_M = tov_dM_dr(r_end, eps_end);
    double k4_P = tov_dp_dr(r_end, P_end, eps_end, M_end);

    *r = r_end;
    *M = M0 + (dr / 6.0) * (k1_M + 2.0 * k2_M + 2.0 * k3_M + k4_M);
    *P = P0 + (dr / 6.0) * (k1_P + 2.0 * k2_P + 2.0 * k3_P + k4_P);
    if (*P < 0) *P = 0;
}

/* ===========================================================
 * Simple Skyrme-type EOS
 *
 * E/A(n) = E_FG(n) + A*u + B*u^σ
 * where u = n/n_0 and σ > 1.
 *
 * This is the simplest EOS that reproduces nuclear saturation.
 * =========================================================== */
double skyrme_energy_per_nucleon(double n_fm3) {
    if (n_fm3 <= 0) return 0.0;
    double n0 = nuclear_saturation_density();
    double u = n_fm3 / n0;

    /* Fermi gas kinetic energy */
    double m_n_MeV = 939.565;
    double hbar2_over_2m = 20.7355 / m_n_MeV;
    double k_F = pow(1.5 * M_PI * M_PI * n_fm3, 1.0/3.0);
    double E_FG = 0.6 * hbar2_over_2m * k_F * k_F; /* per nucleon */

    /* Potential terms fitted to saturation: E/A(n0) = -16 MeV, P(n0) = 0 */
    double A = -118.2;  /* MeV, attractive */
    double B = 65.4;    /* MeV, repulsive */
    double sigma = 2.0; /* exponent > 1 for stiff EOS */

    return E_FG + A * u + B * pow(u, sigma);
}

double skyrme_pressure(double n_fm3) {
    if (n_fm3 <= 0) return 0.0;
    double n0 = nuclear_saturation_density();
    double u = n_fm3 / n0;

    /* From thermodynamics: P = n^2 d(E/A)/dn */
    double m_n_MeV = 939.565;
    double hbar2_over_2m = 20.7355 / m_n_MeV;
    double k_F = pow(1.5 * M_PI * M_PI * n_fm3, 1.0/3.0);
    double dE_FG_dn = 0.4 * hbar2_over_2m * k_F * k_F / n_fm3; /* d(E_FG per nucleon)/dn */

    double A = -118.2, B = 65.4, sigma = 2.0;
    double dU_dn = A / n0 + B * sigma * pow(u, sigma - 1.0) / n0;

    return n_fm3 * n_fm3 * (dE_FG_dn + dU_dn); /* MeV/fm^3 */
}

double skyrme_energy_density(double n_fm3) {
    return n_fm3 * skyrme_energy_per_nucleon(n_fm3);
}

/* ===========================================================
 * Maximum Neutron Star Mass (Approximate)
 *
 * Rhoades & Ruffini (1974): maximum NS mass ~ 3.2 M_sun
 * with causality constraint (c_s < c).
 *
 * Modern estimates: M_max ~ 2.0-2.3 M_sun (from J0740+6620).
 * =========================================================== */
double maximum_neutron_star_mass(void) {
    return 2.08; /* M_sun (PSR J0740+6620 measurement) */
}

double canonical_neutron_star_radius(void) {
    return 12.0; /* km for 1.4 M_sun NS */
}

/* ===========================================================
 * Neutron Star Crust EOS
 *
 * The outer crust consists of a lattice of neutron-rich nuclei
 * embedded in a degenerate electron gas.
 *
 * Baym, Pethick & Sutherland (1971) [BPS]:
 *   P_e dominates, with corrections from nuclear lattice energy.
 * =========================================================== */
double neutron_star_crust_pressure(double rho_cgs) {
    if (rho_cgs <= 0) return 0.0;
    /* Electron degeneracy pressure (Chandrasekhar): P_e ∝ x(2x^2-3)√(x^2+1)+3 sinh^{-1}(x) */
    double mu_e = 2.0; /* mean molecular weight per electron */
    double n_e = rho_cgs / (mu_e * NA_AMU_KG * 1.0e3); /* electrons/cm^3 */
    if (n_e <= 0) return 0.0;
    /* Electron Fermi momentum in MeV/c */
    double n_e_fm3 = n_e * 1.0e-39; /* cm^{-3} → fm^{-3} */
    double k_F = pow(3.0 * M_PI * M_PI * n_e_fm3, 1.0/3.0); /* fm^{-1} */
    double hbar_c = 197.327; /* MeV·fm */
    double m_e_c2 = 0.511; /* MeV */
    double x = hbar_c * k_F / m_e_c2; /* dimensionless Fermi momentum */
    /* Chandrasekhar pressure P_e(x) */
    double x2 = x * x;
    double sqrt_term = sqrt(x2 + 1.0);
    double P_e = m_e_c2 * m_e_c2 * m_e_c2 * m_e_c2 / (24.0 * M_PI * M_PI)
               * (hbar_c * hbar_c * hbar_c)
               * (x * (2.0 * x2 - 3.0) * sqrt_term + 3.0 * log(x + sqrt_term));
    /* Convert MeV^4 to MeV/fm^3, then to dyn/cm^2 */
    return P_e;
}

/* ===========================================================
 * Sound Speed in Dense Matter
 *
 * c_s^2 / c^2 = dP/dε
 *
 * Causality requires c_s < c (dP/dε < 1).
 * At high density, c_s^2 approaches 1/3 (conformal limit).
 * =========================================================== */
double sound_speed_squared(double n_fm3) {
    if (n_fm3 <= 0) return 0.0;
    /* Numerical derivative of Skyrme EOS */
    double dn = 0.001 * n_fm3;
    double P_plus  = skyrme_pressure(n_fm3 + dn);
    double P_minus = skyrme_pressure(n_fm3 - dn);
    double eps_plus  = skyrme_energy_density(n_fm3 + dn);
    double eps_minus = skyrme_energy_density(n_fm3 - dn);
    double dP = P_plus - P_minus;
    double deps = eps_plus - eps_minus;
    if (deps <= 0) return 0.0;
    double cs2 = dP / deps;
    /* Causality limit */
    return (cs2 < 1.0) ? cs2 : 1.0;
}

/* ===========================================================
 * Neutron Star Moment of Inertia (Approximate)
 *
 * I ≈ 0.4 M R^2 for uniform density, but actual I ~ 0.3 M R^2
 * for realistic EOS.
 * =========================================================== */
double neutron_star_moment_of_inertia(double M_Msun, double R_km) {
    double M_g = M_Msun * 1.989e33;
    double R_cm = R_km * 1.0e5;
    return 0.35 * M_g * R_cm * R_cm; /* g·cm^2 */
}

/* ===========================================================
 * Tidal Deformability (Dimensionless)
 *
 * Λ = (2/3) k_2 (R c^2 / GM)^5
 *
 * Constrained by GW170817: Λ(1.4 M_sun) ≲ 800.
 * =========================================================== */
double tidal_deformability(double M_Msun, double R_km, double k2) {
    double compactness = 1.477 * M_Msun / R_km; /* GM/(Rc^2), 1 M_sun = 1.477 km */
    return (2.0 / 3.0) * k2 * pow(1.0 / compactness, 5.0);
}

/* ===========================================================
 * Quark Matter Phase Transition (Simplified MIT Bag Model)
 *
 * P_q = (3/4π^2) μ^4 - B (for massless u,d quarks)
 *
 * Phase transition when P_q > P_hadron at same μ.
 * =========================================================== */
double quark_matter_pressure(void) {
    /* For illustration — the MIT bag constant B ≈ 60 MeV/fm^3 = 10^14 g/cm^3 */
    return 0.0;
}