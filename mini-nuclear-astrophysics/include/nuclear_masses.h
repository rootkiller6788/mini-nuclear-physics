/**
 * nuclear_masses.h — Nuclear Mass Models and Separation Energies
 *
 * Specialized structures for nuclear mass predictions
 * and Q-value calculations.
 *
 * Reference: Bethe & Bacher (1936), Myers & Swiatecki (1969)
 */

#ifndef NUCLEAR_MASSES_H
#define NUCLEAR_MASSES_H

#include "nuclear_astro.h"

/* ===========================================================
 * Finite-Range Droplet Model (FRDM) Parameters
 *
 * FRDM (Möller et al. 1995, 2016) is the most accurate
 * global nuclear mass model: σ_rms ≈ 0.6 MeV.
 * =========================================================== */
typedef struct {
    double bulk_a_vol;        /* volume energy coefficient */
    double bulk_a_surf;       /* surface energy coefficient */
    double bulk_symmetry_J;   /* volume symmetry energy */
    double bulk_symmetry_L;   /* density derivative of J */
    double bulk_K_0;          /* incompressibility */
    double surf_symmetry_Qs;  /* surface symmetry stiffness */
    double coulomb_radius_r0; /* Coulomb radius constant [fm] */
    double diffuseness_a;     /* surface diffuseness [fm] */
    double pairing_delta_n;   /* pairing gap neutrons [MeV] */
    double pairing_delta_p;   /* pairing gap protons [MeV] */
    double wigner_term;       /* Wigner energy coefficient */
} FRDMParameters;

/* Default FRDM parameters (Möller et al. 2016) */
void frdm_default_parameters(FRDMParameters *p);

/* ===========================================================
 * Nuclear Chart Grid
 *
 * A grid of (Z,N) values for systematic mass calculations.
 * =========================================================== */
typedef struct {
    int    Z_min, Z_max;
    int    N_min, N_max;
    double *binding;          /* B(Z,N) values, flattened: [Z][N] */
    double *mass_excess;      /* ΔM(Z,N) in MeV */
    double *S_n;              /* neutron separation energy */
    double *S_p;              /* proton separation energy */
    double *S_2n;             /* two-neutron separation energy */
} NuclearChart;

/* Allocate and initialize a nuclear chart */
NuclearChart *nuclear_chart_alloc(int Z_min, int Z_max, int N_min, int N_max);

/* Fill chart using SEMF */
void nuclear_chart_fill_semf(NuclearChart *chart, const MassFormulaCoeffs *coeffs);

/* Free nuclear chart */
void nuclear_chart_free(NuclearChart *chart);

/* ===========================================================
 * Separation Energy Analysis
 * =========================================================== */

/* Two-neutron separation energy (sensitive to shell closures):
 * S_2n = B(A,Z) - B(A-2,Z) */
static inline double two_neutron_separation(const MassFormulaCoeffs *c, int A, int Z) {
    if (!c || A <= 2) return 0.0;
    return bethe_weizsaecker_binding_energy(c, A, Z)
         - bethe_weizsaecker_binding_energy(c, A - 2, Z);
}

/* Two-proton separation energy */
static inline double two_proton_separation(const MassFormulaCoeffs *c, int A, int Z) {
    if (!c || A <= 2 || Z <= 2) return 0.0;
    return bethe_weizsaecker_binding_energy(c, A, Z)
         - bethe_weizsaecker_binding_energy(c, A - 2, Z - 2);
}

/* ===========================================================
 * Isotopic Chain Analysis
 *
 * For fixed Z, compute binding energies across isotopes.
 * =========================================================== */
typedef struct {
    int Z;
    int N_min, N_max;
    double *B;           /* binding energy per isotopic chain */
    double *S_n;         /* neutron separation energies */
    double *abundance;   /* solar system abundance */
} IsotopicChain;

void isotopic_chain_analyze(const MassFormulaCoeffs *coeffs, int Z,
                             IsotopicChain *chain);

/* ===========================================================
 * Shell Correction Energy (Strutinsky Method)
 *
 * Microscopic shell corrections added to the macroscopic
 * liquid drop energy. Shell effects produce magic numbers.
 *
 * Simplified form:
 *   E_shell = C * [F(N) + F(Z)]
 * where F(n) = (n_j - n_{j-1})^2 / (n_j + n_{j-1})
 * measures shell gaps at magic numbers.
 * =========================================================== */
double strutinsky_shell_correction(int A, int Z);

/* Magic number gap size (in MeV) at shell closure N or Z = n */
double shell_gap_energy(int magic_number);

#endif /* NUCLEAR_MASSES_H */