/**
 * stellar_burning.c — Advanced Stellar Burning Stages
 *
 * Implements the physics of advanced nuclear burning stages
 * in massive stars, from hydrogen burning through silicon
 * burning to core collapse.
 *
 * References:
 *   Woosley, Heger & Weaver, Rev. Mod. Phys. 74, 1015 (2002)
 *   Arnett, "Supernovae and Nucleosynthesis" (1996)
 *   Iliadis §5.6–§5.8
 *
 * Knowledge Coverage:
 *   L1: Burning stage thresholds, ignition conditions
 *   L2: Onion shell structure, nuclear statistical equilibrium
 *   L4: Energy generation rates per burning stage
 *   L6: 25 M_sun pre-supernova structure
 *   L7: Core-collapse supernova nucleosynthesis
 */

#include <math.h>
#include <stdio.h>
#include <string.h>
#include "nuclear_astro.h"

/* ===========================================================
 * Burning Stage Identification
 * =========================================================== */

typedef enum {
    BURNING_H  = 0,
    BURNING_HE = 1,
    BURNING_C  = 2,
    BURNING_NE = 3,
    BURNING_O  = 4,
    BURNING_SI = 5,
    BURNING_NSE = 6,  /* Nuclear Statistical Equilibrium */
    BURNING_NONE = -1
} BurningStage;


/* Ignition temperatures for each burning stage */
static double ignition_t9(int stage) {
    switch (stage) {
        case BURNING_H:  return 0.010;  /* ~10 MK */
        case BURNING_HE: return 0.100;  /* ~100 MK */
        case BURNING_C:  return 0.500;  /* ~500 MK */
        case BURNING_NE: return 1.000;  /* ~1 GK */
        case BURNING_O:  return 1.500;  /* ~1.5 GK */
        case BURNING_SI: return 2.500;  /* ~2.5 GK */
        default: return 1.0e10;
    }
}

BurningStage current_burning_stage(double T9) {
    if (T9 >= 5.0) return BURNING_NSE;
    if (T9 >= ignition_t9(BURNING_SI)) return BURNING_SI;
    if (T9 >= ignition_t9(BURNING_O))  return BURNING_O;
    if (T9 >= ignition_t9(BURNING_NE)) return BURNING_NE;
    if (T9 >= ignition_t9(BURNING_C))  return BURNING_C;
    if (T9 >= ignition_t9(BURNING_HE)) return BURNING_HE;
    if (T9 >= ignition_t9(BURNING_H))  return BURNING_H;
    return BURNING_NONE;
}

/* ===========================================================
 * Burning Stage Duration (timescale)
 *
 * Each successive burning stage is exponentially shorter
 * due to the steep temperature dependence of nuclear rates
 * and neutrino cooling.
 *
 * For 25 M_sun star (Woosley et al. 2002):
 * =========================================================== */
double burning_stage_duration(double mass_solar, int stage) {
    (void)mass_solar;
    switch (stage) {
        case BURNING_H:  return 7.0e6 * 3.156e7;  /* ~7 Myr → seconds */
        case BURNING_HE: return 5.0e5 * 3.156e7;  /* ~0.5 Myr */
        case BURNING_C:  return 300.0 * 3.156e7;  /* ~300 yr */
        case BURNING_NE: return 1.0 * 3.156e7;    /* ~1 yr */
        case BURNING_O:  return 0.5 * 3.156e7;    /* ~6 months */
        case BURNING_SI: return 1.0 * 86400.0;    /* ~1 day */
        default: return 0.0;
    }
}

/* ===========================================================
 * Carbon Burning
 *
 * ^12C + ^12C → ^20Ne + ^4He  (Q = 4.62 MeV)
 *             → ^23Na + p    (Q = 2.24 MeV)
 *             → ^23Mg + n    (Q = -2.62 MeV, endothermic)
 *             → ^24Mg + γ    (Q = 13.93 MeV)
 *
 * Energy generation: ε_CC ∝ ρ X_C^2 T9^ν where ν ≈ 30
 * =========================================================== */
double carbon_burning_energy_rate(double T9, double rho, double X_C) {
    if (T9 <= 0.3 || T9 > 1.5 || rho <= 0 || X_C <= 0) return 0.0;
    /* Fowler, Caughlan & Zimmerman (1975) fit */
    double T9a = T9 / (1.0 + 0.067 * T9);
    double exponent = -59.41 / pow(T9a, 1.0/3.0);
    double rate = 1.0e36 * rho * X_C * X_C * pow(T9a, -2.0/3.0) * exp(exponent);
    return rate;
}

/* ===========================================================
 * Neon Burning (Photodisintegration)
 *
 * ^20Ne + γ → ^16O + ^4He  (Q = -4.73 MeV, photodisintegration)
 * Then ^4He + ^20Ne → ^24Mg + γ (α-capture)
 *
 * Neon burning occurs via photodissociation of ^20Ne
 * followed by α-capture on ^20Ne, ^24Mg, etc.
 * =========================================================== */
double neon_burning_energy_rate(double T9, double rho, double X_Ne) {
    if (T9 <= 0.8 || T9 > 2.0 || rho <= 0 || X_Ne <= 0) return 0.0;
    /* Approximate — dominated by ^20Ne(γ,α)^16O equilibrium */
    double kT_MeV = NA_K_BOLTZMANN_EV * T9 * 1.0e9 / 1.0e6;
    double lambda_photo = exp(-4.73 / kT_MeV); /* Boltzmann factor */
    double rate = 1.0e40 * rho * X_Ne * lambda_photo * pow(T9, 3.0);
    return rate;
}

/* ===========================================================
 * Oxygen Burning
 *
 * ^16O + ^16O → ^28Si + ^4He   (Q = 9.59 MeV)
 *             → ^31P + p      (Q = 7.68 MeV)
 *             → ^31S + n      (Q = 1.50 MeV)
 *             → ^32S + γ      (Q = 16.54 MeV)
 *
 * Very T-sensitive, ν ≈ 35-40.
 * =========================================================== */
double oxygen_burning_energy_rate(double T9, double rho, double X_O) {
    if (T9 <= 1.2 || T9 > 2.5 || rho <= 0 || X_O <= 0) return 0.0;
    double T9a = T9 / (1.0 + 0.055 * T9);
    double exponent = -84.27 / pow(T9a, 1.0/3.0);
    double rate = 2.0e39 * rho * X_O * X_O * pow(T9a, -2.0/3.0) * exp(exponent);
    return rate;
}

/* ===========================================================
 * Silicon Burning
 *
 * At T > 3 GK, photodisintegration is so rapid that nuclei
 * come into Nuclear Statistical Equilibrium (NSE).
 *
 * Si burning produces Fe-peak elements via two mechanisms:
 *   1. Incomplete Si burning: T ~ 4 GK → ^54Fe, ^56Ni dominant
 *   2. Complete Si burning: T ~ 5 GK → NSE → ^56Ni (→ ^56Fe via decay)
 *
 * The ^56Ni → ^56Co → ^56Fe decay powers supernova light curves.
 * =========================================================== */
double silicon_burning_energy_rate(double T9, double rho, double X_Si) {
    if (T9 <= 2.0 || T9 > 5.0 || rho <= 0 || X_Si <= 0) return 0.0;
    /* NSE establishes quickly; energy generation from
     * rearrangement to iron peak */
    double rate = 5.0e42 * rho * X_Si * pow(T9, 10.0) * exp(-8.0 / T9);
    return rate;
}

/* ===========================================================
 * Nuclear Statistical Equilibrium (NSE)
 *
 * In NSE, all strong and electromagnetic reactions are in
 * equilibrium. Abundances are determined by:
 *
 *   Y(Z,N) ∝ G(Z,N,T) A^{3/2} exp[(Z μ_p + N μ_n + B(Z,N))/kT]
 *
 * where μ_p and μ_n are chemical potentials.
 *
 * NSE is the endpoint of stellar nucleosynthesis.
 * =========================================================== */
double nse_abundance(int Z, int N, double B_MeV, double T9, double mu_p, double mu_n) {
    if (T9 <= 0 || Z < 0 || N < 0) return 0.0;
    int A = Z + N;
    if (A == 0) return 0.0;
    double kT_MeV = NA_K_BOLTZMANN_EV * T9 * 1.0e9 / 1.0e6;

    /* Nuclear partition function G(Z,N,T) ~ 1 for even-even,
     * ~2 for odd-A, ~4 for odd-odd (thermal population of low states) */
    double G = 1.0;
    if (Z % 2 == 1 || N % 2 == 1) G = 2.0;
    if (Z % 2 == 1 && N % 2 == 1) G = 4.0;

    double exponent = (Z * mu_p + N * mu_n + B_MeV) / kT_MeV;
    return G * pow((double)A, 1.5) * exp(exponent);
}

/* ===========================================================
 * NSE Conditions: Chemical Potentials
 *
 * μ_n and μ_p are determined by mass and charge conservation:
 *   Σ Z_i Y_i = Y_e (electron fraction)
 *   Σ N_i Y_i = 1 - Y_e
 *   Σ Y_i A_i = 1
 * =========================================================== */
void nse_chemical_potentials(double Ye, double T9, double rho,
                              double *mu_p, double *mu_n) {
    (void)rho;
    /* Approximate from mass formula:
     * μ_n ≈ B/A - (Z/A) ∂B/∂Z
     * μ_p ≈ B/A + (N/A) ∂B/∂Z
     */
    double kT_MeV = NA_K_BOLTZMANN_EV * T9 * 1.0e9 / 1.0e6;
    /* For Fe-peak: B/A ~ 8.8 MeV */
    *mu_p = -8.0 + kT_MeV * log(Ye);
    *mu_n = -8.0 + kT_MeV * log(1.0 - Ye);
}

/* ===========================================================
 * Explosive Nucleosynthesis Yields
 *
 * In core-collapse supernovae, the shock heats material to
 * T9 ~ 4-7, producing explosive Si burning and α-rich freezeout.
 *
 * Key products: ^56Ni, ^44Ti, ^48Cr, α-elements (O, Ne, Mg, Si, S, Ca).
 * =========================================================== */
void explosive_si_burning_yields(double T9_peak, double Ye,
                                  double yields[6]) {
    /* Approximate mass fractions for major products */
    if (T9_peak > 5.0) {
        /* Complete Si burning → ^56Ni dominant */
        yields[0] = 0.65; /* ^56Ni */
        yields[1] = 0.10; /* ^54Fe */
        yields[2] = 0.08; /* ^52Cr/^52Fe */
        yields[3] = 0.07; /* alpha particles */
        yields[4] = 0.05; /* ^44Ti */
        yields[5] = 0.05; /* other iron-peak */
    } else if (T9_peak > 4.0) {
        /* Incomplete Si burning */
        yields[0] = 0.35; /* ^56Ni */
        yields[1] = 0.25; /* ^54Fe */
        yields[2] = 0.15; /* ^48Cr */
        yields[3] = 0.10; /* ^44Ti */
        yields[4] = 0.10; /* Si-group */
        yields[5] = 0.05; /* other */
    } else {
        /* α-rich freezeout */
        yields[0] = 0.05; /* iron-peak */
        yields[1] = 0.40; /* ^28Si */
        yields[2] = 0.20; /* ^32S */
        yields[3] = 0.15; /* ^36Ar */
        yields[4] = 0.10; /* ^40Ca */
        yields[5] = 0.10; /* ^44Ti */
    }
    (void)Ye; /* Ye affects n/p ratio and thus ^56Ni/^54Fe ratio */
}

/* ===========================================================
 * Pre-Supernova Onion Structure (25 M_sun)
 *
 * Returns radial mass coordinate of each burning shell
 * in solar masses.
 * =========================================================== */
void presupernova_onion_structure(double mass_coord[8]) {
    /* From center outward (Woosley et al. 2002, Fig. 1) */
    mass_coord[0] = 1.4;   /* Fe core */
    mass_coord[1] = 1.7;   /* Si shell */
    mass_coord[2] = 2.0;   /* O shell */
    mass_coord[3] = 2.3;   /* Ne shell */
    mass_coord[4] = 2.8;   /* C shell */
    mass_coord[5] = 4.0;   /* He shell */
    mass_coord[6] = 9.0;   /* H envelope */
    mass_coord[7] = 25.0;  /* surface */
}

/* ===========================================================
 * Chandrasekhar Mass for Electron-Degenerate Cores
 *
 * M_Ch ≈ 1.44 M_sun for μ_e = 2 (carbon/oxygen core).
 * The Chandrasekhar mass is the maximum mass supported
 * by electron degeneracy pressure.
 * =========================================================== */
double chandrasekhar_mass(double mu_e) {
    return 1.44 * pow(2.0 / mu_e, 2.0); /* M_sun */
}

/* ===========================================================
 * Type Ia Supernova Nucleosynthesis
 *
 * Chandrasekhar-mass C/O white dwarf undergoing
 * thermonuclear runaway → complete disruption.
 *
 * Produces ~0.6 M_sun of ^56Ni → SN Ia light curve.
 * =========================================================== */
double type_ia_nickel_mass(void) {
    return 0.60; /* M_sun of ^56Ni produced */
}

double type_ia_peak_luminosity(void) {
    /* ^56Ni decay chain powers the light curve:
     * ^56Ni (τ=6.1d) → ^56Co (τ=77d) → ^56Fe
     * Total energy: ~1.5 × 10^{43} erg s^{-1} at peak */
    return 1.5e43; /* erg/s */
}

/* ===========================================================
 * Pair Instability Supernova
 *
 * For very massive stars (M ~ 140-260 M_sun), the core
 * reaches T ~ 10^9 K where e⁺e⁻ pair production reduces
 * radiation pressure, triggering collapse and explosive
 * oxygen burning.
 *
 * These events completely disrupt the star with no remnant.
 * =========================================================== */
double pair_instability_threshold_temperature(void) {
    return 2.0 * 0.511 / NA_K_BOLTZMANN_EV; /* ~1.2e10 K = T9 ~ 12 */
    /* Actually: kT ~ 2m_e c^2 for copious pair production */
}

int is_pair_instability_regime(double mass_solar, double Z_solar) {
    (void)Z_solar;
    return (mass_solar >= 140.0 && mass_solar <= 260.0) ? 1 : 0;
}

/* ===========================================================
 * Photodisintegration in Core Collapse
 *
 * At T ~ 10 GK, photons have enough energy (~few MeV) to
 * disintegrate iron-peak nuclei:
 *   ^56Fe + γ → 13α + 4n  (Q = -124.4 MeV)
 *
 * This endothermic process accelerates core collapse.
 * =========================================================== */
double iron_photodisintegration_q_value(void) {
    return -124.4; /* MeV (endothermic!) */
}

double iron_photodisintegration_rate(double T9) {
    if (T9 <= 0) return 0.0;
    double kT_MeV = NA_K_BOLTZMANN_EV * T9 * 1.0e9 / 1.0e6;
    if (kT_MeV <= 0) return 0.0;
    /* Boltzmann factor for endothermic reaction: exp(Q/kT) with Q < 0 */
    return exp(-124.4 / kT_MeV); /* relative rate (arbitrary normalization) */
}

/* ===========================================================
 * Gravitational Binding Energy of Neutron Star
 *
 * E_bind ≈ (3/5) G M^2 / R
 *
 * For M = 1.4 M_sun, R = 12 km:
 *   E_bind ≈ 3 × 10^{53} erg
 *
 * This energy is released primarily as neutrinos.
 * =========================================================== */
double neutron_star_binding_energy(double M_Msun, double R_km) {
    double G = 6.67430e-8; /* cm^3 g^{-1} s^{-2} */
    double M_g = M_Msun * 1.989e33; /* M_sun → g */
    double R_cm = R_km * 1.0e5; /* km → cm */
    return 0.6 * G * M_g * M_g / R_cm; /* erg */
}

/* ===========================================================
 * Electron Capture in Core Collapse
 *
 * At high density, electrons are captured by protons and nuclei:
 *   e⁻ + p → n + ν_e
 *   e⁻ + (A,Z) → (A,Z-1) + ν_e
 *
 * This reduces electron degeneracy pressure and neutronizes
 * the core, accelerating collapse.
 * =========================================================== */
double electron_capture_timescale(double rho_cgs) {
    if (rho_cgs <= 0) return INFINITY;
    /* Approximate: τ_ec ∝ 1/ρ at high density */
    return 1.0e-3 / (rho_cgs / 1.0e12); /* seconds at ρ ~ 10^12 g/cm^3 */
}
