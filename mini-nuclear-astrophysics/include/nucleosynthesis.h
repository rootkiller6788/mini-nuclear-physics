/**
 * nucleosynthesis.h — Nucleosynthesis Chain Definitions & Abundance Data
 *
 * Specialized structures for nucleosynthesis chains and
 * abundance pattern analysis.
 *
 * Reference: B2FH (1957), Iliadis §5
 */

#ifndef NUCLEOSYNTHESIS_H
#define NUCLEOSYNTHESIS_H

#include "nuclear_astro.h"

/* ===========================================================
 * Nucleosynthesis Site Descriptor
 *
 * Each astrophysical site produces a characteristic
 * abundance pattern.
 * =========================================================== */
typedef struct {
    char   name[64];         /* site name */
    double T9_peak;          /* peak temperature [GK] */
    double rho_peak;         /* peak density [g/cm^3] */
    double timescale_s;      /* event duration [s] */
    double Ye_initial;       /* initial electron fraction */
    int    neutron_rich;     /* 1 if neutron-rich ejecta */
    char   products[128];    /* characteristic products */
} NucleosynthesisSite;

/* Predefined nucleosynthesis sites */
#define NS_SITE_BBN          0  /* Big Bang */
#define NS_SITE_H_BURNING    1  /* Hydrostatic H burning */
#define NS_SITE_HE_BURNING   2  /* Hydrostatic He burning */
#define NS_SITE_C_BURNING    3  /* Hydrostatic C burning */
#define NS_SITE_EXPLOSIVE_SI 4  /* Explosive Si burning (SN II) */
#define NS_SITE_S_PROCESS    5  /* s-Process (AGB stars) */
#define NS_SITE_R_PROCESS    6  /* r-Process (NS merger / SN) */
#define NS_SITE_P_PROCESS    7  /* p-Process (SN II) */
#define NS_SITE_ALPHA_RICH   8  /* α-rich freezeout */
#define NS_SITE_IA           9  /* Type Ia supernova */
#define NS_SITE_KILONOVA    10  /* NS-NS merger */
#define NS_SITE_HYPERNOVA   11  /* Collapsar / GRB */

/* ===========================================================
 * Elemental Abundance Pattern
 *
 * Stores mass fractions for key elements to compare
 * nucleosynthesis predictions with observations.
 * =========================================================== */
#define NA_MAX_ELEMENTS 92

typedef struct {
    char   source[64];          /* data source name */
    double mass_fraction[NA_MAX_ELEMENTS + 1]; /* indexed by Z */
    double metallicity_Z;       /* total metal mass fraction */
    double alpha_enhancement;   /* [α/Fe] */
    double s_process_index;     /* [s/Fe] */
    double r_process_index;     /* [r/Fe] */
} AbundancePattern;

/* ===========================================================
 * Solar Abundance Standard References
 * =========================================================== */

/* Initialize solar photospheric abundances (Asplund et al. 2009) */
void init_solar_abundance_pattern(AbundancePattern *ap);

/* Initialize meteoritic (CI chondrite) abundances */
void init_meteoritic_abundance_pattern(AbundancePattern *ap);

/* ===========================================================
 * Nucleosynthesis Yield Prediction
 * =========================================================== */

/* Predict SN II yields for a given progenitor mass */
void snii_yield_prediction(double M_Msun, double Z_initial,
                           AbundancePattern *yields);

/* ===========================================================
 * Inline: Mass fraction to number fraction conversion
 *
 * X_i = n_i A_i / (Σ n_j A_j)   (mass fraction)
 * Y_i = n_i / (Σ n_j A_j)       (number fraction = X_i/A_i)
 * =========================================================== */
static inline double mass_to_number_fraction(double X, double A) {
    if (A <= 0) return 0.0;
    return X / A;
}

static inline double number_to_mass_fraction(double Y, double A) {
    return Y * A;
}

/* ===========================================================
 * Inline: Metallicity conversion [Fe/H] → Z
 *
 * [Fe/H] = log10(N_Fe/N_H) - log10(N_Fe/N_H)_sun
 * Z ≈ Z_sun × 10^{[Fe/H]}  (valid for scaled solar)
 * Z_sun ≈ 0.014 (Asplund 2009) or 0.02 (older value)
 * =========================================================== */
static inline double fe_h_to_metallicity(double fe_h, double Z_sun) {
    return Z_sun * pow(10.0, fe_h);
}

static inline double metallicity_to_fe_h(double Z, double Z_sun) {
    if (Z <= 0 || Z_sun <= 0) return -99.0;
    return log10(Z / Z_sun);
}

/* ===========================================================
 * Inline: Alpha enhancement indicator
 *
 * [α/Fe] = log10(N_α/N_Fe) - log10(N_α/N_Fe)_sun
 *
 * Positive [α/Fe] indicates enrichment by SN II (α-rich).
 * Solar neighborhood: [α/Fe] ≈ 0 (mix of SN II + SN Ia).
 * Galactic halo: [α/Fe] ≈ +0.3 (SN II dominated).
 * =========================================================== */
static inline int is_alpha_enhanced(double alpha_fe) {
    return (alpha_fe > 0.1) ? 1 : 0;
}

#endif /* NUCLEOSYNTHESIS_H */