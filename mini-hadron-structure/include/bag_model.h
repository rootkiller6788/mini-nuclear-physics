#ifndef MINI_HADRON_STRUCTURE_BAG_MODEL_H
#define MINI_HADRON_STRUCTURE_BAG_MODEL_H

/**
 * bag_model.h — MIT Bag Model and Chiral Bag Model
 *
 * Reference: Chodos et al. (1974) PRD 9, 3471 "New extended model of hadrons" (MIT bag),
 *            Chodos et al. (1974) PRD 10, 2599 "Baryon structure in the bag theory",
 *            DeGrand et al. (1975) PRD 12, 2060 "Masses and other parameters of the light hadrons",
 *            Thomas (1984) Adv. Nucl. Phys. 13, 1 "Chiral symmetry and the bag model",
 *            Hosaka & Toki (1996) Phys. Rept. 277, 65 "Chiral bag model"
 *
 * Knowledge coverage:
 *   L1: Bag model parameters (B, Z_0, α_s)
 *   L2: Confinement mechanism via bag pressure
 *   L3: Bag boundary conditions (linear + nonlinear)
 *   L4: Bag energy functional and pressure balance
 *   L5: Numerical solution of bag equations
 *   L6: Hadron mass spectrum in the bag model
 */

#include <stddef.h>

/* ─── L1: MIT Bag Model Parameters ───────────────────────────────────── */

/* Bag constant B (MeV/fm^3), typical values 50-150 MeV/fm^3 */
#define MIT_BAG_CONSTANT_MEV_FM3  57.5  /* ≈ (145 MeV)^4 */

/* Bag constant in GeV^4 */
#define MIT_BAG_CONSTANT_GEV4     (1.54e-3)  /* B ≈ 0.00154 GeV^4 */

/* Zero-point energy parameter Z_0 (dimensionless), ~ 0.5 - 2.0 */
#define MIT_BAG_Z0_DEFAULT  1.84

/* Strong coupling inside the bag α_s, ~ 0.5 - 2.2 */
#define MIT_BAG_ALPHA_S_DEFAULT  0.55

/* ─── L1: Bag Model Parameter Set ────────────────────────────────────── */

/**
 * MITBagParams — Complete set of bag model parameters.
 *
 * The MIT bag model describes hadrons as a region (the "bag")
 * where quarks move freely, confined by a constant energy density B
 * (the bag pressure) on the surface.
 *
 * The bag pressure B arises from the non-perturbative QCD vacuum:
 * inside the bag, the vacuum is perturbative; outside, the
 * non-perturbative vacuum exerts a pressure B on the bag surface.
 *
 * Parameters:
 *   B_GeV4: bag constant in GeV^4 (energy density of the QCD vacuum)
 *   Z0: zero-point energy parameter (phenomenological constant)
 *   alpha_s: effective strong coupling for OGE inside the bag
 *   sigma_s: strange quark mass parameter for chiral bag extensions
 */
typedef struct {
    double B_GeV4;       /* Bag constant */
    double Z0;           /* Zero-point energy parameter */
    double alpha_s;      /* Strong coupling */
    double sigma_s;      /* Sigma commutator for strange quark (GeV) */
} MITBagParams;

/* ─── L2: Bag Energy Components ──────────────────────────────────────── */

/**
 * Bag volume energy:
 *
 *   E_V = (4π/3) B R^3
 *
 * where B is the bag constant and R is the bag radius.
 *
 * R_GeVinv: bag radius in GeV^-1
 * B_GeV4: bag constant in GeV^4
 */
double bag_volume_energy_GeV(double R_GeVinv, double B_GeV4);

/**
 * Kinetic energy of a single massless quark in a spherical cavity.
 *
 * For massless quarks satisfying the Dirac equation with
 * bag boundary conditions (-iγ·n̂ ψ = ψ on the surface):
 *
 *   E_kin = x_0 / R
 *
 * where x_0 ≈ 2.0428 for the lowest (1S_{1/2}) mode (ground state).
 *
 * For a massive quark with mass m:
 *   E_kin = sqrt(x_nl^2 + m^2 R^2) / R
 *
 * where x_nl is the eigenvalue for the massive case.
 * Returns energy in GeV.
 */
double bag_quark_kinetic_energy_GeV(double R_GeVinv, double m_GeV,
                                     double x_eigenvalue);

/**
 * Lowest eigenvalue x_0 for massless quarks in a spherical bag.
 * x_0 ≈ 2.0428 (numerically solved from the bag boundary condition).
 */
double bag_x0_massless(void);

/**
 * Compute the quark mode eigenvalue for a massive quark in the
 * spherical cavity approximation.
 *
 * For small masses: x(mR) ≈ x_0 + mR * (correction)
 * The boundary condition equation is:
 *   j_0(x) = j_1(x) * (E+mR)/(E-mR)
 *
 * using the approximation x ≈ x_0 + mR.
 */
double bag_x_massive(double mR);

/**
 * Zero-point energy (Casimir energy):
 *
 *   E_Z0 = -Z_0 / R
 *
 * This phenomenological term accounts for:
 *   - Center-of-mass corrections
 *   - Zero-point fluctuations of the bag surface
 *   - Casimir effect
 *
 * Returns energy in GeV.
 */
double bag_zero_point_energy_GeV(double R_GeVinv, double Z0);

/**
 * One-gluon-exchange energy inside the bag:
 *
 *   ΔE_OGE = (α_s / R) * Σ_{i<j} (λ_i · λ_j) <σ_i · σ_j>
 *
 * where λ_i·λ_j is the color factor:
 *   -2/3 for qq in a baryon
 *   -4/3 for qq̄ in a meson
 *
 * and <σ_i·σ_j> is the spin-spin expectation:
 *   +1 for spin-1 (parallel), -3 for spin-0 (antiparallel)
 *
 * Returns the OGE correction in GeV.
 */
double bag_oge_energy_GeV(double R_GeVinv, double alpha_s,
                           double color_factor, double spin_factor);

/* ─── L4: Bag Pressure Balance ───────────────────────────────────────── */

/**
 * Total bag energy for a hadron with n quarks:
 *
 *   E_total(R) = n * E_kin(R) + E_V(R) + E_Z0(R) + ΔE_OGE(R)
 *
 * n_quarks: number of valence quarks
 * m_quarks: array of quark masses (length n_quarks)
 * R_GeVinv: bag radius in GeV^-1
 * params: bag model parameters
 *
 * Returns total energy in GeV.
 */
double bag_total_energy_GeV(int n_quarks, const double *m_quarks_GeV,
                             double R_GeVinv, const MITBagParams *params,
                             double color_sum, double spin_sum);

/**
 * Compute the derivative dE_total/dR at radius R.
 * Uses central finite difference.
 *
 * At equilibrium, dE/dR = 0 (pressure balance):
 *   Internal quark pressure = External bag pressure B
 */
double bag_energy_derivative_GeV2(int n_quarks, const double *m_quarks_GeV,
                                   double R_GeVinv, const MITBagParams *params,
                                   double color_sum, double spin_sum,
                                   double h_GeVinv);

/**
 * Solve for the equilibrium bag radius R* where dE/dR = 0.
 *
 * Uses simple bisection search in [R_min, R_max].
 * R_min_GeVinv, R_max_GeVinv: search range
 * tol: tolerance for |dE/dR|
 * max_iter: maximum iterations
 *
 * Returns 0 on success, sets R_star to the equilibrium radius.
 */
int bag_equilibrium_radius(int n_quarks, const double *m_quarks_GeV,
                            const MITBagParams *params,
                            double color_sum, double spin_sum,
                            double R_min_GeVinv, double R_max_GeVinv,
                            double tol, int max_iter,
                            double *R_star_GeVinv);

/**
 * Compute the bag model hadron mass.
 *
 * 1. Find equilibrium radius R*
 * 2. Evaluate total energy at R*
 * 3. M_hadron = E_total(R*)
 *
 * Returns the hadron mass in GeV.
 */
double bag_model_hadron_mass_GeV(int n_quarks, const double *m_quarks_GeV,
                                  const MITBagParams *params,
                                  double color_sum, double spin_sum,
                                  double R_range[2]);

/* ─── L6: Bag Model Mass Spectrum ────────────────────────────────────── */

/**
 * Compute hadron masses for the ground-state baryon octet and
 * decuplet using the MIT bag model.
 *
 * masses_out: array of 16 masses in GeV
 *   [0]=p, [1]=n, [2]=Λ, [3]=Σ+, [4]=Σ0, [5]=Σ-, [6]=Ξ0, [7]=Ξ-
 *   [8]=Δ++, [9]=Δ+, [10]=Δ0, [11]=Δ-, [12]=Σ*+, [13]=Σ*0, [14]=Σ*-, [15]=Ξ*0
 *
 * Returns 0 on success.
 */
int bag_model_baryon_spectrum(const MITBagParams *params,
                               double *masses_octet_out,
                               double *masses_decuplet_out);

/**
 * Compute meson masses for ground-state pseudoscalar and vector
 * mesons using the MIT bag model.
 *
 * masses_ps: π, K, η, η' (4 pseudoscalar masses)
 * masses_vec: ρ, K*, ω, φ (4 vector masses)
 *
 * Returns 0 on success.
 */
int bag_model_meson_spectrum(const MITBagParams *params,
                              double *masses_ps_out,
                              double *masses_vec_out);

/**
 * Compute the proton charge radius in the bag model:
 *
 *   <r^2>_E = (3/5) R^2  (for a uniform charge distribution in a sphere)
 *
 * More precisely, for the bag model wavefunction:
 *   <r^2>_E ≈ 0.53 R^2  (bag model specific)
 *
 * Returns charge radius in fm.
 */
double bag_model_charge_radius_fm(double R_star_GeVinv);

/**
 * Compute the axial-vector coupling constant g_A in the bag model.
 *
 * For a nucleon at rest:
 *   g_A = (5/3) ∫_0^R r^2 dr [g^2(r) - f^2(r)/3]
 *
 * where g(r) and f(r) are the upper and lower components
 * of the quark wavefunction inside the bag.
 *
 * In the simple bag model: g_A ≈ 1.09 (to be compared to 1.27 exp.)
 * The missing strength comes from the pion cloud (chiral bag model).
 *
 * R_GeVinv: bag radius
 * Returns g_A.
 */
double bag_model_gA(double R_GeVinv);

#endif /* MINI_HADRON_STRUCTURE_BAG_MODEL_H */
