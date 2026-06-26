/**
 * neutrino_physics.h — Solar Neutrino and Weak Interaction Structures
 *
 * Specialized types for neutrino astrophysics and
 * weak interaction processes in stellar environments.
 *
 * Reference: Bahcall (1989), FFN (1980-1985)
 */

#ifndef NEUTRINO_PHYSICS_H
#define NEUTRINO_PHYSICS_H

#include "nuclear_astro.h"

/* ===========================================================
 * Neutrino Mixing Parameters (PMNS Matrix)
 *
 * Three-flavor neutrino oscillation parameters from
 * global fit (NuFIT 5.2, Esteban et al. 2020).
 * =========================================================== */
typedef struct {
    double theta_12;      /* solar mixing angle [rad] */
    double theta_13;      /* reactor mixing angle [rad] */
    double theta_23;      /* atmospheric mixing angle [rad] */
    double delta_cp;      /* CP-violating phase [rad] */
    double dm2_21;        /* solar mass splitting Δm^2_21 [eV^2] */
    double dm2_31;        /* atmospheric mass splitting |Δm^2_31| [eV^2] */
    int    mass_ordering; /* +1 = normal, -1 = inverted */
} NeutrinoMixingParams;

/* Default PMNS parameters (NuFIT 5.2, normal ordering) */
void pmns_default_parameters(NeutrinoMixingParams *p);

/* ===========================================================
 * Neutrino Detection Experiment Data
 *
 * Historical and current solar neutrino experiments.
 * =========================================================== */
typedef struct {
    char   name[32];      /* experiment name */
    char   target[16];    /* target nucleus */
    double threshold_MeV; /* energy threshold */
    double exposure;      /* exposure (atoms·yr or kton·yr) */
    double snu_measured;  /* measured rate [SNU] */
    double snu_predicted; /* SSM predicted rate [SNU] */
    int    years_active_start;
    int    years_active_end;
} NeutrinoExperiment;

/* Key solar neutrino experiments */
#define NE_HOMESTAKE   0  /* Davis, 1968-2002, ^37Cl */
#define NE_KAMIOKANDE  1  /* Kamiokande-II/III, 1987-1995 */
#define NE_GALLEX      2  /* GALLEX, 1991-1997, ^71Ga */
#define NE_SAGE        3  /* SAGE, 1990-present, ^71Ga */
#define NE_SUPERK      4  /* Super-Kamiokande, 1996-present */
#define NE_SNO         5  /* SNO, 1999-2006, D_2O + NaCl */
#define NE_BOREXINO    6  /* Borexino, 2007-present, liquid scintillator */
#define NE_KAMLAND     7  /* KamLAND, 2002-present, reactor ν̄_e */

/* Initialize experiment data */
void neutrino_experiment_data(NeutrinoExperiment exps[8]);

/* ===========================================================
 * Neutrino Energy Spectrum
 *
 * Solar neutrino energy spectra for each source.
 * For continuous spectra: dΦ/dE_ν.
 * =========================================================== */

/* Number of energy bins for neutrino spectra */
#define NA_NEUTRINO_NBINS 100

typedef struct {
    char   source[16];
    double E_bins[NA_NEUTRINO_NBINS];
    double flux_per_bin[NA_NEUTRINO_NBINS];
    int    n_bins;
    int    is_continuous;
    double line_energy;
} NeutrinoSpectrum;

/* Initialize solar neutrino spectra */
void solar_neutrino_spectrum_pp(NeutrinoSpectrum *spec);
void solar_neutrino_spectrum_b8(NeutrinoSpectrum *spec);
void solar_neutrino_spectrum_hep(NeutrinoSpectrum *spec);

/* ===========================================================
 * Neutrino Luminosity Integration
 * =========================================================== */

/* Integrate neutrino flux over energy */
double neutrino_flux_integrated(const NeutrinoSpectrum *spec);

/* Average neutrino energy from spectrum */
double neutrino_average_energy(const NeutrinoSpectrum *spec);

/* ===========================================================
 * Inline: Neutrino survival probability (2-flavor MSW)
 *
 * For solar neutrinos with Δm^2_21 ≈ 7.5e-5 eV^2:
 *   Low energy (pp): P_ee ≈ 1 - 0.5 sin^2(2θ_12) ≈ 0.55 (vacuum)
 *   High energy (^8B): P_ee ≈ sin^2 θ_12 ≈ 0.31 (MSW resonance)
 * =========================================================== */
static inline double survival_prob_2nu(double E_nu_MeV) {
    /* Simplified two-flavor MSW survival probability */
    if (E_nu_MeV < 1.0) {
        /* Vacuum-dominated (pp, ^7Be) */
        return 0.55;
    } else if (E_nu_MeV < 5.0) {
        /* Transition region */
        return 0.55 - 0.24 * (E_nu_MeV - 1.0) / 4.0;
    } else {
        /* MSW-dominated (^8B) */
        return 0.31;
    }
}

/* ===========================================================
 * Inline: Electron neutrino fraction from flavor conversion
 *
 * After MSW conversion: the solar ν_e flux at Earth
 * is a mixture of all three flavors, with P_ee ≈ 0.3-0.6.
 * =========================================================== */
static inline double electron_neutrino_fraction_earth(double E_nu_MeV) {
    return survival_prob_2nu(E_nu_MeV);
}

#endif /* NEUTRINO_PHYSICS_H */