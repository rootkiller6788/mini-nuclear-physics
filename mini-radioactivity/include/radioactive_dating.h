#ifndef RADIOACTIVE_DATING_H
#define RADIOACTIVE_DATING_H

/**
 * Radioactive Dating Methods
 * ===========================
 *
 * Based on the principle that radioactive decay proceeds at a constant,
 * known rate. By measuring the ratio of parent to daughter isotopes,
 * the time since the system became closed can be determined.
 *
 * General dating equation:
 *
 *   t = (1/λ) · ln( 1 + D-rad / P )
 *
 * where D* = radiogenic daughter = D_measured - D_initial
 *       P  = remaining parent
 *
 * Key methods:
 *   - ¹⁴C dating (Libby 1949): t½ = 5730 yr, range 300-50,000 yr BP
 *   - U-Th-Pb dating: ²³⁸U→²⁰⁶Pb, ²³⁵U→²⁰⁷Pb, ²³²Th→²⁰⁸Pb
 *   - K-Ar dating: ⁴⁰K→⁴⁰Ar (EC), t½ = 1.248×10⁹ yr
 *   - Rb-Sr dating: ⁸⁷Rb→⁸⁷Sr, t½ = 4.97×10¹⁰ yr
 *   - Fission track dating: spontaneous fission of ²³⁸U
 *
 * Reference: Faure & Mensing, "Isotopes: Principles and Applications" (2005)
 *            Dickin, "Radiogenic Isotope Geology" (2018)
 *            Libby, "Radiocarbon Dating" (1955)
 */

#include "radioactivity.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Radiocarbon (¹⁴C) Dating ────────────────────────────────────── */

/** ¹⁴C half-life (Libby): 5568 yr; modern (Cambridge): 5730 ± 40 yr */
#define C14_HALF_LIFE_LIBBY_YR 5568.0
#define C14_HALF_LIFE_CAMBRIDGE_YR 5730.0

/** Modern ¹⁴C/¹²C ratio: 1.176×10⁻¹² (pre-industrial, AD 1950 reference) */
#define C14_C12_MODERN_RATIO 1.176e-12

/**
 * Radiocarbon age (conventional):
 *
 * t = -τ · ln( Fᴹ / F⁰ )
 *
 * where τ = t½/ln(2) = 8033 yr (Libby mean life)
 *       Fᴹ = measured ¹⁴C fraction
 *       F⁰ = modern reference fraction
 *
 * @param fraction_modern_C14   measured ¹⁴C/¹²C relative to modern
 * @param use_cambridge_half_life  1=5730 yr, 0=5568 yr (Libby)
 * @return                     age in years BP (Before Present = 1950 AD)
 */
double radiocarbon_age_yr(double fraction_modern_C14,
                          int use_cambridge_half_life);

/**
 * Fraction modern from age:
 * Fᴹ = exp(-t/τ)
 */
double radiocarbon_fraction_from_age(double age_yr,
                                      int use_cambridge_half_life);

/**
 * Calibrated radiocarbon age using IntCal-style correction.
 * Simplified calibration curve fit.
 *
 * @param conventional_age_yr  Libby age
 * @return                     calibrated calendar age [yr BP]
 */
double radiocarbon_calibrate_approx(double conventional_age_yr);

/**
 * ¹⁴C dating uncertainty propagation:
 * σ_t = τ · σ_F / Fᴹ
 *
 * @param F_modern           measured fraction modern
 * @param sigma_F_modern     uncertainty in F
 * @param use_cambridge      1=5730 yr
 * @param sigma_t_out        age uncertainty [yr] (output)
 * @return                   age [yr BP]
 */
double radiocarbon_age_with_uncertainty(double F_modern,
                                         double sigma_F_modern,
                                         int use_cambridge,
                                         double *sigma_t_out);

/* ─── U-Th-Pb Dating ──────────────────────────────────────────────── */

/**
 * Concordia diagram: ²³⁸U/²⁰⁶Pb vs ²³⁵U/²⁰⁷Pb ages must agree
 * for a concordant (undisturbed) sample.
 *
 * ²³⁸U → ²⁰⁶Pb:  t½ = 4.468×10⁹ yr
 * ²³⁵U → ²⁰⁷Pb:  t½ = 7.038×10⁸ yr
 */

#define U238_HALF_LIFE_YR 4.468e9
#define U235_HALF_LIFE_YR 7.038e8

/**
 * Pb-Pb isochron age:
 *
 * (²⁰⁷Pb/²⁰⁴Pb) = (²⁰⁷Pb/²⁰⁴Pb)₀ + (²³⁵U/²⁰⁴Pb)·(e^{λ₂₃₅t} - 1)
 * (²⁰⁶Pb/²⁰⁴Pb) = (²⁰⁶Pb/²⁰⁴Pb)₀ + (²³⁸U/²⁰⁴Pb)·(e^{λ₂₃₈t} - 1)
 *
 * Dividing and eliminating U/Pb:
 *   age t from slope m = (e^{λ₂₃₅t} - 1) / (e^{λ₂₃₈t} - 1)
 *   by iterative solution.
 *
 * @param pb207_204_ratio  measured ²⁰⁷Pb/²⁰⁴Pb array
 * @param pb206_204_ratio  measured ²⁰⁶Pb/²⁰⁴Pb array
 * @param n                number of samples in isochron set
 * @param initial_207_204  initial ²⁰⁷Pb/²⁰⁴Pb (output)
 * @param initial_206_204  initial ²⁰⁶Pb/²⁰⁴Pb (output)
 * @return                 Pb-Pb isochron age [yr] (negative = error)
 */
double pb_pb_isochron_age(const double *pb207_204_ratio,
                          const double *pb206_204_ratio, int n,
                          double *initial_207_204,
                          double *initial_206_204);

/**
 * Simple U-Pb age from measured daughter/parent ratio:
 *
 * t = (1/λ) · ln(1 + D/P)
 */
double upb_age_yr(double daughter_parent_ratio, double half_life_yr);

/**
 * Concordia age calculation:
 * Compute ²⁰⁶Pb-rad /²³⁸U and ²⁰⁷Pb-rad /²³⁵U ages.
 * Concordance if both ages agree within error.
 */
void concordia_ages(double pb206_U238_ratio, double pb207_U235_ratio,
                    double *age238_yr, double *age235_yr, int *is_concordant);

/* ─── K-Ar Dating ─────────────────────────────────────────────────── */

/** ⁴⁰K half-life: 1.248×10⁹ yr (total, both β⁻ and EC branches) */
#define K40_HALF_LIFE_YR 1.248e9
/** ⁴⁰K branching to ⁴⁰Ar (EC): 10.72% */
#define K40_BRANCH_EC 0.1072
/** ⁴⁰K branching to ⁴⁰Ca (β⁻): 89.28% */
#define K40_BRANCH_BETA 0.8928

/**
 * K-Ar age:
 *
 * t = (1/λ_total) · ln( 1 + (λ_total/λ_EC) · (⁴⁰Ar-rad /⁴⁰K) )
 *
 * where λ_EC = 0.1072 · λ_total
 *
 * @param Ar40_radiogenic_mol  radiogenic ⁴⁰Ar [mol]
 * @param K40_present_mol      present ⁴⁰K [mol]
 * @return                     K-Ar age [yr]
 */
double k_ar_age_yr(double Ar40_radiogenic_mol, double K40_present_mol);

/* ─── Rb-Sr Dating ────────────────────────────────────────────────── */

/** ⁸⁷Rb half-life: 4.97×10¹⁰ yr */
#define RB87_HALF_LIFE_YR 4.97e10

/**
 * Rb-Sr isochron:
 *
 * (⁸⁷Sr/⁸⁶Sr) = (⁸⁷Sr/⁸⁶Sr)₀ + (⁸⁷Rb/⁸⁶Sr)·(e^{λt} - 1)
 *
 * Given an array of samples with varying Rb/Sr ratios:
 *
 * @param sr87_sr86   measured ⁸⁷Sr/⁸⁶Sr ratios [length n]
 * @param rb87_sr86   measured ⁸⁷Rb/⁸⁶Sr ratios [length n]
 * @param n           number of samples
 * @param initial_ratio  initial ⁸⁷Sr/⁸⁶Sr (output)
 * @param age_out     isochron age [yr] (output)
 * @return            R² of isochron fit
 */
double rb_sr_isochron(const double *sr87_sr86, const double *rb87_sr86,
                      int n, double *initial_ratio, double *age_out);

/* ─── Fission Track Dating ────────────────────────────────────────── */

/**
 * Fission track age:
 *
 * t = (1/λ_α) · ln( 1 + (λ_α/λ_f) · (ρ_s/ρ_i) · G · I )
 *
 * where λ_f = spontaneous fission decay constant of ²³⁸U
 *       ρ_s = spontaneous track density
 *       ρ_i = induced track density (from reactor irradiation)
 *       G = geometry factor
 *       I = isotopic ratio factor
 *
 * Simplified version:
 *
 * @param spontaneous_track_density  ρ_s [tracks/cm²]
 * @param induced_track_density      ρ_i [tracks/cm²]
 * @param neutron_fluence            reactor fluence [n/cm²]
 * @return                           age [yr]
 */
double fission_track_age_yr(double spontaneous_track_density,
                             double induced_track_density,
                             double neutron_fluence);

/* ─── General Dating Equation ─────────────────────────────────────── */

/**
 * General age from parent-daughter ratio:
 *
 * t = (t½ / ln(2)) · ln(1 + D_radiogenic / P_present)
 *
 * @param daughter_parent_ratio  D-rad / P
 * @param half_life_yr           total half-life [yr]
 * @return                       age [yr]
 */
static inline double general_dating_age_yr(double daughter_parent_ratio,
                                            double half_life_yr) {
    return (half_life_yr / RAD_LN2) * log(1.0 + daughter_parent_ratio);
}

/**
 * Uncertainty in general dating age:
 *
 * σ_t = (τ / (1 + D-rad / P)) · √[ (σ_D/P)² + (D*·σ_P/P²)² ]
 *
 * @param D_P       D-rad / P ratio
 * @param sigma_D_P uncertainty in D-rad / P
 * @param t12_yr    half-life [yr]
 * @return          σ_t [yr]
 */
double general_dating_age_uncertainty(double D_P, double sigma_D_P,
                                       double t12_yr);

/**
 * Minimum detectable age (age resolution):
 *
 * t_min ≈ τ · (σ_D-rad / P)   for small D-rad / P
 *
 * @param detection_limit_D_P  minimum measurable D-rad / P
 * @param half_life_yr         half-life [yr]
 * @return                     minimum detectable age [yr]
 */
double minimum_detectable_age(double detection_limit_D_P,
                               double half_life_yr);

#ifdef __cplusplus
}
#endif

#endif /* RADIOACTIVE_DATING_H */
