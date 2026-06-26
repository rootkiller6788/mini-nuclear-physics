#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "nuclear_medicine.h"

/**
 * nuclear_medicine.c -- Nuclear Medicine & Medical Isotope Physics
 *
 * Implements medical isotope database, Tc-99m generator,
 * dosimetry (MIRD formalism), PET physics, and brachytherapy.
 */

static const MedicalIsotope med_isotopes[NMED_ISOTOPE_COUNT] = {
    {"Tc-99m", 43, 99, 6.01, DECAY_GAMMA_IT, 140.5, 0.0, 0.0, 89.0,
     "SPECT imaging (80% of all NM)", 740.0},
    {"F-18", 9, 18, 1.83, DECAY_BETA_PLUS, 0.0, 633.5, 0.0, 0.0,
     "FDG PET oncology/cardiology/neurology", 370.0},
    {"I-131", 53, 131, 192.5, DECAY_BETA_MINUS, 364.5, 606.3, 0.0, 81.5,
     "Thyroid therapy & imaging", 185.0},
    {"Y-90", 39, 90, 64.1, DECAY_BETA_MINUS, 0.0, 2280.0, 0.0, 0.0,
     "Liver cancer SIRT", 2000.0},
    {"Lu-177", 71, 177, 159.6, DECAY_BETA_MINUS, 208.4, 498.3, 0.0, 10.4,
     "PRRT neuroendocrine tumors", 7400.0},
    {"Ra-223", 88, 223, 274.3, DECAY_ALPHA, 269.5, 0.0, 5870.0, 1.7,
     "Bone metastases (Alpharadin)", 3.5},
    {"Ac-225", 89, 225, 240.0, DECAY_ALPHA, 218.0, 0.0, 5830.0, 1.3,
     "Targeted alpha therapy", 0.1},
    {"Ga-68", 31, 68, 1.13, DECAY_BETA_PLUS, 0.0, 1899.0, 0.0, 0.0,
     "PET neuroendocrine/PSMA", 185.0},
    {"I-123", 53, 123, 13.22, DECAY_ELECTRON_CAPTURE, 159.0, 0.0, 0.0, 83.3,
     "SPECT thyroid/renal imaging", 370.0},
    {"C-11", 6, 11, 0.34, DECAY_BETA_PLUS, 0.0, 960.0, 0.0, 0.0,
     "PET brain/metabolism", 740.0},
    {"N-13", 7, 13, 0.166, DECAY_BETA_PLUS, 0.0, 1190.0, 0.0, 0.0,
     "PET cardiac perfusion", 370.0},
    {"O-15", 8, 15, 0.034, DECAY_BETA_PLUS, 0.0, 1732.0, 0.0, 0.0,
     "PET cerebral blood flow", 1850.0},
    {"Tl-201", 81, 201, 73.0, DECAY_ELECTRON_CAPTURE, 167.4, 0.0, 0.0, 10.0,
     "SPECT myocardial perfusion", 111.0},
    {"In-111", 49, 111, 67.3, DECAY_ELECTRON_CAPTURE, 245.4, 0.0, 0.0, 94.1,
     "SPECT WBC/infection imaging", 18.5},
    {"Ga-67", 31, 67, 78.3, DECAY_ELECTRON_CAPTURE, 300.2, 0.0, 0.0, 16.8,
     "SPECT infection/tumor imaging", 185.0},
    {"Sr-89", 38, 89, 1214.0, DECAY_BETA_MINUS, 0.0, 1495.0, 0.0, 0.0,
     "Bone pain palliation", 150.0},
    {"Sm-153", 62, 153, 46.3, DECAY_BETA_MINUS, 103.2, 810.0, 0.0, 29.8,
     "Bone pain palliation", 2590.0},
    {"I-125", 53, 125, 1440.0, DECAY_ELECTRON_CAPTURE, 35.5, 0.0, 0.0, 6.7,
     "Brachytherapy seeds", 0.5},
    {"Pd-103", 46, 103, 408.0, DECAY_ELECTRON_CAPTURE, 20.9, 0.0, 0.0, 0.8,
     "Brachytherapy seeds", 3.0},
    {"Ir-192", 77, 192, 1770.0, DECAY_BETA_MINUS, 468.1, 672.0, 0.0, 47.8,
     "HDR brachytherapy", 370000.0},
};

const MedicalIsotope *medical_isotope_by_index(int index) {
    if (index < 0 || index >= NMED_ISOTOPE_COUNT) return NULL;
    return &med_isotopes[index];
}

const MedicalIsotope *medical_isotope_find(const char *name) {
    if (!name) return NULL;
    for (int i = 0; i < NMED_ISOTOPE_COUNT; i++) {
        if (strstr(med_isotopes[i].name, name) != NULL) return &med_isotopes[i];
    }
    return NULL;
}

void tc99m_generator_yield(double Mo99_activity_Bq, double t_since_load_h,
                            double *Tc99m_Bq_out, double *Mo99_Bq_out) {
    /* 99Mo (t1/2=65.94h) -> 99mTc (t1/2=6.01h) transient equilibrium */
    double lam_Mo = RAD_LN2 / 65.94;  /* h^-1 */
    double lam_Tc = RAD_LN2 / 6.01;  /* h^-1 */

    double t = t_since_load_h;

    /* Number of Mo atoms initially */
    double N_Mo0 = Mo99_activity_Bq / lam_Mo;

    /* Mo remaining */
    double N_Mo = N_Mo0 * exp(-lam_Mo * t);
    double A_Mo = lam_Mo * N_Mo;

    /* Tc-99m: Bateman 2-member */
    double dlam = lam_Tc - lam_Mo;
    double N_Tc;
    if (fabs(dlam) < 1.0e-6) {
        N_Tc = N_Mo0 * lam_Mo * t * exp(-lam_Mo * t);
    } else {
        N_Tc = N_Mo0 * lam_Mo * (exp(-lam_Mo * t) - exp(-lam_Tc * t)) / dlam;
    }
    double A_Tc = lam_Tc * N_Tc;

    if (Tc99m_Bq_out) *Tc99m_Bq_out = A_Tc;
    if (Mo99_Bq_out)  *Mo99_Bq_out  = A_Mo;
}

double tc99m_generator_peak_time_h(void) {
    double lam_Mo = RAD_LN2 / 65.94;
    double lam_Tc = RAD_LN2 / 6.01;
    return log(lam_Tc / lam_Mo) / (lam_Tc - lam_Mo);
}

double effective_half_life_h(double t12_phys_h, double t12_biol_h) {
    if (t12_phys_h <= 0.0 || t12_biol_h <= 0.0) return 0.0;
    return (t12_phys_h * t12_biol_h) / (t12_phys_h + t12_biol_h);
}

double activity_with_clearance(double A0_Bq, double t12_phys_h,
                                double t12_biol_h, double t_h) {
    double t12_eff = effective_half_life_h(t12_phys_h, t12_biol_h);
    double lam_eff = RAD_LN2 / t12_eff;
    return A0_Bq * exp(-lam_eff * t_h);
}

double mird_absorbed_dose_Gy(double A0_Bq, double t12_phys_h,
                              double t12_biol_h,
                              double S_factor_Gy_per_Bq_s) {
    /* Cumulated activity: A0 / lambda_eff = A0 * tau_eff */
    double t12_eff = effective_half_life_h(t12_phys_h, t12_biol_h);
    if (t12_eff <= 0.0) return 0.0;
    double tau_eff = t12_eff / RAD_LN2 * 3600.0; /* hours -> seconds */
    double Atilde = A0_Bq * tau_eff; /* Bq*s */
    return Atilde * S_factor_Gy_per_Bq_s;
}

double equivalent_dose_Sv(double absorbed_dose_Gy, double w_R) {
    return absorbed_dose_Gy * w_R;
}

double effective_dose_mSv(double A0_MBq, double t12_eff_h,
                           double dose_coeff_mSv_per_MBq) {
    return A0_MBq * dose_coeff_mSv_per_MBq;
}

double positron_range_tissue_cm(double E_max_MeV, double rho_g_cm3) {
    if (E_max_MeV <= 0.0 || rho_g_cm3 <= 0.0) return 0.0;
    return 0.002 * pow(E_max_MeV, 1.75) / rho_g_cm3;
}

double pet_random_coincidence_rate(double time_window_ns,
                                    double singles_rate1_Hz,
                                    double singles_rate2_Hz) {
    return 2.0 * time_window_ns * 1.0e-9 * singles_rate1_Hz * singles_rate2_Hz;
}

double pet_necr(double true_rate_Hz, double scatter_rate_Hz,
                double random_rate_Hz) {
    double denom = true_rate_Hz + scatter_rate_Hz + 2.0 * random_rate_Hz;
    if (denom <= 0.0) return 0.0;
    return (true_rate_Hz * true_rate_Hz) / denom;
}

double brachytherapy_dose_rate(double activity_MBq,
                                double dose_rate_const,
                                double distance_cm) {
    if (distance_cm <= 0.0) return 0.0;
    return activity_MBq * dose_rate_const / (distance_cm * distance_cm);
}

double annual_limit_intake_Bq(double dose_coefficient_Sv_per_Bq) {
    if (dose_coefficient_Sv_per_Bq <= 0.0) return INFINITY;
    return 0.020 / dose_coefficient_Sv_per_Bq; /* 20 mSv / e(50) */
}

double line_source_geometric_factor(double distance_cm, double length_cm) {
    if (distance_cm <= 0.0 || length_cm <= 0.0) return 0.0;
    return atan(length_cm / (2.0 * distance_cm)) / distance_cm;
}

