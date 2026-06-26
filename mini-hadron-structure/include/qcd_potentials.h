#ifndef MINI_HADRON_STRUCTURE_QCD_POTENTIALS_H
#define MINI_HADRON_STRUCTURE_QCD_POTENTIALS_H

/**
 * qcd_potentials.h — QCD Interquark Potentials and Confinement
 *
 * Reference: Eichten et al. (1975) PRL 34, 369 "Spectrum of Charmed Quark-Antiquark Bound States",
 *            Eichten et al. (1980) PRD 21, 203 (Cornell potential),
 *            Richardson (1979) PLB 82, 272,
 *            Bali et al. (1997) PRD 55, 1139 (Lattice QCD potentials)
 *
 * Knowledge coverage:
 *   L1: Potential model definitions
 *   L2: Confinement concept, asymptotic freedom
 *   L3: Running coupling from QCD beta function
 *   L4: Schrodinger equation for quarkonium
 *   L5: Numerical solution of bound state problems
 *   L6: Charmonium and bottomonium spectroscopy
 */

#include <stddef.h>

/* ─── L1: QCD Scale Parameters ───────────────────────────────────────── */

/* QCD scale parameter Λ_QCD in GeV (N_f=3, MS-bar scheme) */
#define QCD_LAMBDA_3_GEV    0.332

/* QCD scale parameter Λ_QCD in GeV (N_f=4) */
#define QCD_LAMBDA_4_GEV    0.292

/* QCD scale parameter Λ_QCD in GeV (N_f=5) */
#define QCD_LAMBDA_5_GEV    0.210

/* String tension from lattice QCD (GeV/fm) */
#define QCD_STRING_TENSION_GEV_PER_FM  0.90

/* String tension in GeV^2 */
#define QCD_STRING_TENSION_GEV2  0.18

/* Conversion factor for r*sigma */
#define QCD_HBAR_C_GEV_FM  0.1973269804

/* ─── L1: Potential Model Types ──────────────────────────────────────── */

typedef enum {
    POTENTIAL_YUKAWA     = 0, /* V(r) = -g^2 exp(-μr) / (4πr) */
    POTENTIAL_CORNELL    = 1, /* V(r) = -4α_s/(3r) + σ r + V_0 */
    POTENTIAL_RICHARDSON = 2, /* V(r) = -4π/(9r) * 1/ln(1/(Λ^2 r^2)) */
    POTENTIAL_LOGARITHMIC = 3,/* V(r) = C ln(r/r_0) */
    POTENTIAL_POWER_LAW  = 4, /* V(r) = A r^ν + B */
    POTENTIAL_IJG        = 5, /* Igi-Johnson-Ganguli: V(r) = A r^(2/3) + B */
    POTENTIAL_SCREENED   = 6, /* V(r) = -4α_s/(3r) exp(-μr) + σ(1-exp(-μr))/μ */
    POTENTIAL_QUARKONIUM = 7  /* Generic QCD-motivated one */
} PotentialType;

/* ─── L1: Potential Parameters ───────────────────────────────────────── */

/**
 * Parameters for the Cornell potential:
 *   V(r) = -κ/r + σ r + V_0
 *
 * where κ = 4 α_s / 3 (Coulomb strength),
 *       σ = string tension (linear confinement term),
 *       V_0 = constant offset.
 */
typedef struct {
    double kappa;         /* Coulomb strength κ = 4α_s/3 */
    double sigma_GeV2;   /* String tension in GeV^2 */
    double V0_GeV;        /* Constant offset in GeV */
} CornellParams;

/**
 * Parameters for the Yukawa potential:
 *   V(r) = -(g^2/4π) exp(-m r) / r
 */
typedef struct {
    double coupling_sq;   /* g^2 (dimensionless) */
    double mass_GeV;      /* Exchange particle mass in GeV */
} YukawaParams;

/**
 * Parameters for the Richardson potential:
 *   V(r) = -(4π/9r) * 1/ln(1/(Λ^2 r^2))
 *
 * This potential interpolates between asymptotic freedom
 * at small r (V ~ -1/(r ln r)) and linear confinement at
 * large r (V ~ σ r with σ = 8πΛ^2/9).
 */
typedef struct {
    double lambda_GeV;    /* Λ_QCD scale in GeV */
} RichardsonParams;

/**
 * Parameters for the screened potential:
 *   V(r) = -κ e^{-μr}/r + σ (1-e^{-μr})/μ + V_0
 *
 * The screening mass μ accounts for string breaking
 * (pair creation from the vacuum at large separations).
 */
typedef struct {
    double kappa;
    double sigma_GeV2;
    double mu_GeV;        /* Screening mass in GeV */
    double V0_GeV;
} ScreenedPotentialParams;

/* ─── L2: QCD Running Coupling ───────────────────────────────────────── */

/**
 * Compute the QCD running coupling α_s at scale Q (GeV) at 1-loop order.
 *
 *   1-loop: α_s(Q^2) = 4π / (β_0 ln(Q^2/Λ^2))
 *
 * where β_0 = 11 - 2 N_f / 3, N_f = number of active flavors.
 *
 * The number of active flavors n_f depends on the scale Q:
 *   Q < m_c   → n_f = 3
 *   m_c < Q < m_b → n_f = 4
 *   Q > m_b   → n_f = 5
 *
 * Returns α_s(Q). If Q < Λ_QCD, returns a capped large value.
 */
double alpha_s_1loop(double Q_GeV, int n_flavors);

/**
 * Compute α_s at 2-loop order (MS-bar scheme):
 *
 *   2-loop: α_s(Q^2) = (4π/(β_0 L)) * (1 - (β_1/β_0^2) ln(L)/L)
 *
 * where L = ln(Q^2/Λ^2),
 *       β_0 = 11 - 2 N_f / 3,
 *       β_1 = 102 - 38 N_f / 3.
 */
double alpha_s_2loop(double Q_GeV, int n_flavors);

/**
 * Determine the effective number of active quark flavors at scale Q.
 *
 * Uses thresholds: m_c ≈ 1.27 GeV, m_b ≈ 4.18 GeV, m_t ≈ 172.7 GeV.
 */
int active_flavors_at_scale(double Q_GeV);

/**
 * Compute the 1-loop QCD beta function:
 *   β(α_s) = -β_0 α_s^2 / (2π)
 *
 * where β_0 = 11 - 2 N_f / 3.
 * Returns β(α_s).
 */
double qcd_beta_function_1loop(double alpha_s, int n_flavors);

/* ─── L3: Potential Functions ────────────────────────────────────────── */

/**
 * Evaluate the Cornell potential at separation r (in GeV^-1).
 *
 *   V_Cornell(r) = -κ/r + σ r + V_0
 *
 * r_GeVinv: distance in GeV^-1 (divide fm by ħc to get this)
 *
 * Returns V(r) in GeV.
 */
double cornell_potential_GeV(double r_GeVinv, const CornellParams *params);

/**
 * Evaluate the Yukawa potential:
 *
 *   V(r) = -(g^2 / (4π)) * exp(-m r) / r
 */
double yukawa_potential_GeV(double r_GeVinv, const YukawaParams *params);

/**
 * Evaluate the Richardson potential:
 *
 *   V(r) = -(4π/(9r)) * 1 / ln(1/(Λ^2 r^2))
 *
 * This has the correct asymptotic behavior:
 *   r → 0: V(r) ~ -4π/(9r ln(1/(Λr)))  (asymptotic freedom)
 *   r → ∞: V(r) ~ (8πΛ^2/9) r          (linear confinement)
 */
double richardson_potential_GeV(double r_GeVinv, const RichardsonParams *params);

/**
 * Evaluate the screened QCD potential (string breaking model):
 *
 *   V(r) = -κ e^{-μ r} / r + (σ/μ)(1 - e^{-μ r}) + V_0
 */
double screened_potential_GeV(double r_GeVinv,
                               const ScreenedPotentialParams *params);

/**
 * Evaluate the one-gluon-exchange (OGE) potential with running coupling:
 *
 *   V_OGE(r, Q^2) = -(4/3) α_s(Q^2) / r
 *
 * where Q^2 is the scale at which α_s is evaluated (often Q = 1/r).
 */
double oge_potential_GeV(double r_GeVinv, double alpha_s);

/**
 * Generic potential evaluator that dispatches to the correct
 * potential model based on the type enum.
 *
 * params: pointer to the appropriate parameter struct
 *         (cast to void* for generic dispatch)
 */
double potential_eval(double r_GeVinv, PotentialType type,
                      const void *params);

/**
 * Compute the force from the potential: F(r) = -dV/dr.
 * Uses central finite difference with step size h.
 *
 * Returns force in GeV^2.
 */
double potential_force_GeV2(double r_GeVinv, PotentialType type,
                             const void *params, double h_GeVinv);

/* ─── L4: Schrodinger Equation for Quarkonium ────────────────────────── */

/**
 * Reduced mass for a two-body system.
 *
 *   μ = m_1 m_2 / (m_1 + m_2)
 *
 * m1_GeV, m2_GeV: constituent quark masses in GeV.
 * Returns reduced mass in GeV.
 */
double reduced_mass_GeV(double m1_GeV, double m2_GeV);

/**
 * Bohr radius for a Coulomb-like potential:
 *
 *   a_0 = 1 / (μ * κ)
 *
 * where κ = 4α_s/3 for QCD.
 */
double quarkonium_bohr_radius_GeVinv(double mu_GeV, double kappa);

/**
 * Estimate the ground state energy of a quarkonium system
 * using the Bohr formula for a Coulomb potential:
 *
 *   E_n = -μ κ^2 / (2 n^2)
 *
 * This is a rough estimate; the linear term increases the mass.
 */
double coulomb_binding_energy_GeV(int n_principal, double mu_GeV, double kappa);

/**
 * Solve the radial Schrodinger equation for a given potential
 * using the Numerov method on a uniform grid.
 *
 *   -ħ^2/(2μ) d²u/dr² + V(r) u(r) = E u(r)
 *
 * where u(r) = r R(r), ħ=1 in natural units.
 *
 * r_grid: array of radial points in GeV^-1
 * V_grid: potential evaluated at each r_grid point
 * n_points: number of grid points
 * mu: reduced mass in GeV
 * E_guess: initial energy guess in GeV
 * l: orbital angular momentum
 * u_out: output radial wavefunction u(r)
 * E_out: output energy eigenvalue
 *
 * Returns 0 on success, -1 if solution didn't converge.
 */
int numerov_solve(const double *r_grid, const double *V_grid,
                  int n_points, double mu_GeV, double E_guess,
                  int l, double *u_out, double *E_out);

/**
 * Compute the number of radial nodes in the wavefunction u(r).
 * This determines the radial quantum number n_r.
 */
int count_radial_nodes(const double *u, int n_points);

/**
 * Normalize the radial wavefunction:
 *   ∫_0^∞ |u(r)|^2 dr = 1
 */
void normalize_wavefunction(double *u, const double *r_grid, int n_points);

/**
 * Compute the expectation value <r^k> for a radial wavefunction:
 *   <r^k> = ∫_0^∞ |ψ(r)|^2 r^{k+2} dr = ∫_0^∞ |u(r)|^2 r^k dr
 */
double expectation_r_power_k(const double *u, const double *r_grid,
                              int n_points, double k);

/**
 * Compute the root-mean-square radius:
 *   r_rms = sqrt(<r^2>)
 */
double rms_radius_GeVinv(const double *u, const double *r_grid, int n_points);

/* ─── L6: Charmonium and Bottomonium Spectrum ────────────────────────── */

/**
 * Compute the mass spectrum of a heavy quarkonium system
 * (charmonium: cc_bar, bottomonium: bb_bar) using the Cornell potential
 * and a spin-spin interaction term.
 *
 * The mass formula is:
 *   M(n, L, S) = 2 m_Q + E_nL + ΔE_SS * <S_1·S_2>
 *
 * where ΔE_SS accounts for hyperfine splitting (short-range),
 * and <S_1·S_2> = [S(S+1) - 3/2] / 2 for two spin-1/2 quarks.
 *
 * n: principal quantum number
 * L: orbital angular momentum (0=S, 1=P, 2=D)
 * S: total spin (0 or 1)
 * m_Q_GeV: heavy quark constituent mass
 * cp: Cornell potential parameters
 * delta_SS_GeV: spin-spin coupling strength
 *
 * Returns the predicted mass in GeV.
 */
double quarkonium_mass_GeV(int n, int L, int S, double m_Q_GeV,
                            const CornellParams *cp, double delta_SS_GeV);

/**
 * Compute the hyperfine splitting parameter <S_1·S_2>.
 * For two spin-1/2 particles:
 *   <S_1·S_2> = [S(S+1) - 3/2] / 2
 *
 * S=0: <S_1·S_2> = -3/4
 * S=1: <S_1·S_2> = +1/4
 */
double spin_spin_expectation(int total_spin);

#endif /* MINI_HADRON_STRUCTURE_QCD_POTENTIALS_H */
