#ifndef NUCLEAR_MEDICINE_H
#define NUCLEAR_MEDICINE_H

/**
 * Nuclear Medicine & Medical Isotope Physics
 * ===========================================
 *
 * Application of radioactive isotopes for diagnosis and therapy.
 *
 * Diagnostic (imaging):
 *   - SPECT: Single Photon Emission Computed Tomography
 *            ⁹⁹ᵐTc (t½=6.01h, Eγ=140.5 keV) — 80% of all nuclear medicine
 *            ¹²³I, ²⁰¹Tl, ⁶⁷Ga, ¹³³Xe, ¹¹¹In
 *   - PET:   Positron Emission Tomography
 *            ¹⁸F-FDG (t½=109.8 min, β⁺), ¹¹C, ¹³N, ¹⁵O, ⁶⁸Ga
 *
 * Therapeutic:
 *   - ¹³¹I (t½=8.02 d, β⁻, Eγ=364 keV) — thyroid cancer/hyperthyroidism
 *   - ⁹⁰Y (t½=64.1 h, β⁻) — liver cancer (SIRT)
 *   - ¹⁷⁷Lu (t½=6.65 d, β⁻) — neuroendocrine tumors (PRRT)
 *   - ²²³Ra (t½=11.43 d, α) — bone metastases (Alpharadin)
 *   - ²²⁵Ac (t½=10.0 d, α) — targeted alpha therapy
 *
 * Dosimetry:  MIRD formalism (Medical Internal Radiation Dose)
 *
 * Reference: Cherry, Sorenson, Phelps "Physics in Nuclear Medicine" (2012)
 *            MIRD Pamphlets (Society of Nuclear Medicine)
 *            IAEA Technical Reports Series No. 468
 */

#include "radioactivity.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Medical Isotope Database ────────────────────────────────────── */

/** Number of predefined medical isotopes in the database. */
#define NMED_ISOTOPE_COUNT 20

/**
 * Medical isotope entry with clinically relevant parameters.
 */
typedef struct {
    char    name[16];         /** isotope name, e.g. "Tc-99m"           */
    int     Z;                /** atomic number                          */
    int     A;                /** mass number                            */
    double  half_life_h;      /** half-life [hours]                      */
    DecayMode mode;           /** primary decay mode                     */
    double  E_gamma_keV;      /** principal gamma energy [keV] (0=none)  */
    double  E_beta_max_keV;   /** max beta energy [keV] (0=none)         */
    double  E_alpha_keV;      /** alpha energy [keV] (0=none)            */
    double  gamma_yield_pct;  /** gamma emission probability [%]         */
    char    use[64];          /** clinical application                   */
    double  typical_dose_MBq; /** typical administered activity [MBq]    */
} MedicalIsotope;

/**
 * Access the built-in medical isotope database.
 * @param index  0 to NMED_ISOTOPE_COUNT-1
 * @return       pointer to MedicalIsotope, or NULL if out of range
 */
const MedicalIsotope *medical_isotope_by_index(int index);

/**
 * Find a medical isotope by name.
 */
const MedicalIsotope *medical_isotope_find(const char *name);

/* ─── ⁹⁹ᵐTc Generator (⁹⁹Mo → ⁹⁹ᵐTc) ─────────────────────────────── */

/**
 * ⁹⁹Mo (t½=65.94 h) → ⁹⁹ᵐTc (t½=6.01 h) → ⁹⁹Tc (t½=2.11×10⁵ yr)
 *
 * The technetium generator ("cow") produces ⁹⁹ᵐTc by milking
 * the parent ⁹⁹Mo. This is a case of transient equilibrium.
 *
 * @param Mo99_activity_Bq  activity of ⁹⁹Mo loaded on column [Bq]
 * @param t_since_load_h    time since last elution [hours]
 * @param Tc99m_Bq_out      activity of ⁹⁹ᵐTc available [Bq] (output)
 * @param Mo99_Bq_out       remaining ⁹⁹Mo activity [Bq] (output)
 */
void tc99m_generator_yield(double Mo99_activity_Bq, double t_since_load_h,
                            double *Tc99m_Bq_out, double *Mo99_Bq_out);

/**
 * Maximum ⁹⁹ᵐTc activity in the generator:
 * occurs at t_max where dN_Tc/dt = 0.
 *
 * t_max = ln(λ_Mo/λ_Tc) / (λ_Mo - λ_Tc)
 */
double tc99m_generator_peak_time_h(void);

/* ─── Effective Half-Life ─────────────────────────────────────────── */

/**
 * Effective half-life considering both physical decay λ_p
 * and biological clearance λ_b:
 *
 * 1/t½_eff = 1/t½_phys + 1/t½_biol
 * λ_eff = λ_phys + λ_biol
 *
 * @param t12_phys_h   physical half-life [hours]
 * @param t12_biol_h   biological half-life [hours]
 * @return             effective half-life [hours]
 */
double effective_half_life_h(double t12_phys_h, double t12_biol_h);

/**
 * Activity remaining after considering both decay and clearance:
 *
 * A(t) = A₀ · exp(-λ_eff · t)
 */
double activity_with_clearance(double A0_Bq, double t12_phys_h,
                                double t12_biol_h, double t_h);

/* ─── Dosimetry (MIRD) ────────────────────────────────────────────── */

/**
 * Absorbed dose from a radioactive source in an organ:
 *
 * D = Ã · S
 *
 * Ã = cumulated activity = ∫ A(t) dt
 * S = mean absorbed dose per unit cumulated activity [Gy/Bq·s]
 *
 * For complete decay in situ:  Ã = A₀ / λ_eff = A₀ · τ_eff
 *
 * @param A0_Bq             initial activity [Bq]
 * @param t12_phys_h        physical half-life [h]
 * @param t12_biol_h        biological half-life [h] (∞ if permanently retained)
 * @param S_factor_Gy_per_Bq_s  S-value (MIRD) [Gy/(Bq·s)]
 * @return                  absorbed dose [Gy]
 */
double mird_absorbed_dose_Gy(double A0_Bq, double t12_phys_h,
                              double t12_biol_h,
                              double S_factor_Gy_per_Bq_s);

/**
 * Equivalent dose H = D · w_R
 *
 * w_R (radiation weighting factor):
 *   photons, electrons: 1
 *   protons:             2
 *   alpha, fission:      20
 *   neutrons:            5-20 (energy-dependent)
 */
double equivalent_dose_Sv(double absorbed_dose_Gy, double w_R);

/**
 * Effective dose E = Σ_T w_T · H_T
 *
 * For whole-body approximated as single compartment:
 *
 * @param A0_MBq            administered activity [MBq]
 * @param t12_eff_h         effective half-life [h]
 * @param dose_coeff_mSv_per_MBq  dose coefficient [mSv/MBq]
 * @return                  effective dose [mSv]
 */
double effective_dose_mSv(double A0_MBq, double t12_eff_h,
                           double dose_coeff_mSv_per_MBq);

/* ─── PET Physics ─────────────────────────────────────────────────── */

/**
 * Positron range in tissue (simplified):
 *
 * R [cm] ≈ 0.002 · E_max^{1.75} / ρ    (E in MeV, ρ in g/cm³)
 *
 * @param E_max_MeV   positron endpoint energy [MeV]
 * @param rho_g_cm3   tissue density [g/cm³]
 * @return            mean positron range [cm]
 */
double positron_range_tissue_cm(double E_max_MeV, double rho_g_cm3);

/**
 * PET coincidence detection: 511 keV annihilation photons
 * emitted back-to-back (180°).
 *
 * Non-collinearity due to residual positron momentum:
 * angular spread Δθ ≈ 0.25° (FWHM).
 *
 * Coincidence time window: ~4-12 ns.
 *
 * Random coincidence rate:
 * R_random = 2τ · S₁ · S₂
 *
 * @param time_window_ns   coincidence time window [ns]
 * @param singles_rate1_Hz  singles rate detector 1 [Hz]
 * @param singles_rate2_Hz  singles rate detector 2 [Hz]
 * @return                 random coincidence rate [Hz]
 */
double pet_random_coincidence_rate(double time_window_ns,
                                    double singles_rate1_Hz,
                                    double singles_rate2_Hz);

/**
 * NECR (Noise Equivalent Count Rate):
 *
 * NECR = T² / (T + S + 2R)
 *
 * where T=true, S=scattered, R=random coincidences.
 *
 * @param true_rate_Hz        true coincidence rate [Hz]
 * @param scatter_rate_Hz     scatter coincidence rate [Hz]
 * @param random_rate_Hz      random coincidence rate [Hz]
 * @return                    NECR [Hz]
 */
double pet_necr(double true_rate_Hz, double scatter_rate_Hz,
                double random_rate_Hz);

/* ─── Brachytherapy ───────────────────────────────────────────────── */

/**
 * Dose rate from a brachytherapy seed (point source approximation):
 *
 * Ḋ(r) = S_K · Λ · (r₀/r)² · g(r) · φ_an(r)
 *
 * Simplified:  Ḋ(r) = (Γ·A) / r²
 *
 * where Γ = dose rate constant [cGy·cm²/(h·mCi)] or [μGy·m²/(h·MBq)]
 *
 * @param activity_MBq       source activity [MBq]
 * @param dose_rate_const    dose rate constant [μGy·m²/(h·MBq)]
 * @param distance_cm        distance from source [cm]
 * @return                   dose rate [μGy/h]
 */
double brachytherapy_dose_rate(double activity_MBq,
                                double dose_rate_const,
                                double distance_cm);

/* ─── Radiation Protection Quantities ─────────────────────────────── */

/**
 * Annual Limit on Intake (ALI):
 * ALI = (20 mSv) / e(50)    where e(50) = committed effective dose coefficient.
 *
 * @param dose_coefficient_Sv_per_Bq  committed effective dose per Bq intake
 * @return                            ALI [Bq]
 */
double annual_limit_intake_Bq(double dose_coefficient_Sv_per_Bq);

/**
 * Shielding thickness for given transmission factor:
 *
 * x = -ln(transmission) / μ
 *
 * @param transmission       I/I₀ after shielding
 * @param attenuation_cm_inv  linear attenuation coefficient [cm⁻¹]
 * @return                   required thickness [cm]
 */
static inline double shielding_thickness_cm(double transmission,
                                              double attenuation_cm_inv) {
    return -log(transmission) / attenuation_cm_inv;
}

/**
 * Inverse square law correction for extended source:
 *
 * Dose at distance r from a line source of length L:
 * D(r) ∝ (1/r)·arctan(L/(2r))
 */
double line_source_geometric_factor(double distance_cm, double length_cm);

#ifdef __cplusplus
}
#endif

#endif /* NUCLEAR_MEDICINE_H */
