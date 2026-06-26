#ifndef HEAVY_ION_POTENTIAL_H
#define HEAVY_ION_POTENTIAL_H

/* ================================================================
 * heavy_ion_potential.h — internuclear potentials for heavy ions
 *
 * Covers L1 Definitions (potential types), L2 Core Concepts
 * (proximity, folding, Bass models), L3 Mathematical Structures
 * (integral transforms for folding), L4 Fundamental Laws
 * (nuclear interaction parametrizations).
 *
 * Reference: R. Bass, "Nuclear Reactions with Heavy Ions" (1980)
 *            G.R. Satchler & W.G. Love, Phys. Rep. 55, 183 (1979)
 *            J. Blocki et al., Ann. Phys. (NY) 105, 427 (1977)
 * ================================================================ */

#include "heavy_ion_core.h"

/* ------------------------------------------------------------------
 * L1: Nuclear potential types
 * ------------------------------------------------------------------ */
typedef enum {
    HI_POT_WOODS_SAXON        = 0,
    HI_POT_PROXIMITY_77       = 1,
    HI_POT_BASS_77            = 2,
    HI_POT_BASS_80            = 3,
    HI_POT_DOUBLE_FOLDING     = 4,
    HI_POT_CHRISTENSEN_WINTHER = 5,
    HI_POT_AAGE_WINTHER       = 6,
    HI_POT_BROGLIA_WINTHER    = 7,
    HI_POT_KNS                = 8  /* Krappe-Nix-Sierk, Phys. Rev. C20, 992 (1979) */
} HI_PotentialType;

/**
 * HI_Potential — tabulated or parametric internuclear potential
 */
typedef struct {
    HI_PotentialType type;
    double V0_MeV;            /* depth parameter */
    double r0_fm;             /* radius parameter */
    double a0_fm;             /* diffuseness */
    double R1_fm;             /* projectile sharp radius */
    double R2_fm;             /* target sharp radius */
    double R_C_fm;            /* Coulomb radius */
    double gamma_fm;          /* surface tension / range for proximity */
    double V_B_MeV;           /* s-wave barrier height */
    double R_B_fm;            /* barrier radius */
    double hbar_omega_MeV;    /* barrier curvature ħω */
    int    n_grid;            /* number of radial grid points (if tabulated) */
    double *r_grid;           /* radial grid [fm] */
    double *V_grid;           /* potential values [MeV] */
} HI_Potential;

/* ------------------------------------------------------------------
 * L2: Woods-Saxon and phenomenological potentials
 * ------------------------------------------------------------------ */

/**
 * woods_saxon_form_factor — f(r; R, a) = 1 / (1 + exp((r-R)/a))
 *
 * The Woods-Saxon shape is the standard parametrization for nuclear
 * densities and potentials. R is the half-density radius, a is the
 * diffuseness (~0.55 fm for potentials, ~0.52 fm for densities).
 *
 * Source: R.D. Woods & D.S. Saxon, Phys. Rev. 95, 577 (1954)
 * Complexity: O(1)
 */
double woods_saxon_form_factor(double r_fm, double R_fm, double a_fm);

/**
 * woods_saxon_potential — V_WS(r) = -V0/(1+exp((r-R_V)/a_V))
 *
 * Real part of the nuclear optical potential. V0 ~ 50 MeV for
 * heavy systems, with R_V = r_V·(A1^{1/3}+A2^{1/3}), a_V ~ 0.6 fm.
 *
 * Source: P.E. Hodgson, "Nuclear Reactions and Nuclear Structure" (1971)
 * Complexity: O(1)
 */
double woods_saxon_potential_MeV(double r_fm, double V0_MeV,
                                  double R_fm, double a_fm);

/**
 * woods_saxon_surface — surface-peaked Woods-Saxon derivative
 *
 * g(r) = -4·a·d f(r;R,a)/dr = 4·exp((r-R)/a) / (1+exp((r-R)/a))²
 *
 * Commonly used for the imaginary surface term in optical potentials.
 *
 * Source: N.K. Glendenning, "Direct Nuclear Reactions" (1983)
 * Complexity: O(1)
 */
double woods_saxon_surface_form_factor(double r_fm, double R_fm, double a_fm);

/**
 * coulomb_potential_point — V_C(r) = Z1·Z2·e²/(4πε₀·r) [MeV]
 *
 * Point-charge Coulomb potential. Valid at large separations where
 * nuclear structure is negligible.
 *
 * Complexity: O(1)
 */
double coulomb_potential_point_MeV(int Z1, int Z2, double r_fm);

/**
 * coulomb_potential_uniform_sphere — V_C inside and outside a uniform
 * charge distribution of radius R_C.
 *
 * For r ≥ R_C: V = Z1·Z2·e²/(4πε₀·r)
 * For r < R_C: V = (Z1·Z2·e²/(2·R_C))·(3 - r²/R_C²)
 *
 * Source: J.M. Eisenberg & W. Greiner, "Nuclear Theory I" (1987)
 * Complexity: O(1)
 */
double coulomb_potential_sphere_MeV(int Z1, int Z2, double r_fm, double R_C_fm);

/**
 * total_effective_potential — total potential including centrifugal term
 *
 * V_eff(r) = V_N(r) + V_C(r) + ħ²·L(L+1)/(2μr²)
 *
 * Essential for determining barrier penetration and classical
 * deflection functions.
 *
 * Complexity: O(1)
 */
double total_effective_potential_MeV(double r_fm,
    double (*V_N)(double), int Z1, int Z2, double R_C_fm,
    double L, double mu_amu);

/* ------------------------------------------------------------------
 * L2/L3: Proximity potentials (Blocki et al. 1977)
 * ------------------------------------------------------------------ */

/**
 * proximity_function_phi — universal proximity function Φ(ζ)
 *
 * Φ(ζ) = -4.41·exp(-ζ/0.7176) for ζ ≥ 1.2511 (exponential tail)
 * Φ(ζ) = polynomial in ζ for 0 ≤ ζ < 1.2511 (neck region)
 *
 * ζ = s/b is the dimensionless separation, where s = r - C1 - C2
 * and b ≈ 1 fm is the surface width.
 *
 * Source: J. Blocki et al., Ann. Phys. (NY) 105, 427 (1977)
 * Complexity: O(1)
 */
double proximity_function_phi(double zeta);

/**
 * proximity_potential_77 — V_P(s) = 4πγ·b·R̄·Φ(s/b)
 *
 * Blocki's 1977 proximity potential. γ = 0.9517[1-1.7826·I²] MeV/fm²
 * is the surface energy coefficient, b is the surface diffuseness,
 * R̄ = C1·C2/(C1+C2) is the reduced curvature radius.
 *
 * Source: J. Blocki et al., Ann. Phys. (NY) 105, 427 (1977)
 * Complexity: O(1)
 */
double proximity_potential_77_MeV(double r_fm, double C1_fm, double C2_fm,
                                   double b_fm, double gamma_MeV_per_fm2);

/**
 * surface_energy_coefficient — γ = γ₀[1 - k_s·I²]
 *
 * I = (N-Z)/A is the isospin asymmetry.
 * γ₀ = 0.9517 MeV/fm², k_s ≈ 1.7826.
 *
 * Source: W.D. Myers & W.J. Swiatecki, Ann. Phys. 55, 395 (1969)
 * Complexity: O(1)
 */
double surface_energy_coefficient_MeV_per_fm2(int Z, int N);

/* ------------------------------------------------------------------
 * L2/L3: Bass potential models
 * ------------------------------------------------------------------ */

/**
 * bass_potential_77 — Bass 1977 model
 *
 * V_B77(s) = R12·[γ₁·exp(-s/a₁) - γ₂·exp(-s/a₂)]
 * R12 = R1·R2/(R1+R2), s = r - R1 - R2
 *
 * This semi-empirical potential reproduces fusion barriers within
 * ~2% for systems across the nuclear chart.
 *
 * Source: R. Bass, Nucl. Phys. A231, 45 (1974)
 * Source: R. Bass, Phys. Rev. Lett. 39, 265 (1977)
 * Complexity: O(1)
 */
double bass_potential_77_MeV(double r_fm, double R1_fm, double R2_fm,
                              double gamma1, double gamma2,
                              double a1_fm, double a2_fm);

/**
 * bass_potential_80 — Bass 1980 refined parametrization
 *
 * V_N(r) = -R12·[g1·exp(-s/d1) - g2·exp(-s/d2)]
 * with R12 = R1·R2/(R1+R2), s = r - R1 - R2.
 * Universal parameters: g1 = 0.033 MeV/fm, g2 = 0.0068 MeV/fm,
 * d1 = 3.5 fm, d2 = 0.65 fm.
 *
 * Source: R. Bass, "Nuclear Reactions with Heavy Ions" (1980)
 * Complexity: O(1)
 */
double bass_potential_80_MeV(double r_fm, double R1_fm, double R2_fm);

/* ------------------------------------------------------------------
 * L2/L3: Christensen-Winther and related potentials
 * ------------------------------------------------------------------ */

/**
 * christensen_winther_potential — phenomenological potential
 *
 * V_CW(r) = -50·R̄·exp(-(r-R₁-R₂)/a) [MeV]
 *
 * with R̄ = R₁·R₂/(R₁+R₂) and a ≈ 0.63 fm.
 *
 * Source: P.R. Christensen & A. Winther, Phys. Lett. 65B, 19 (1976)
 * Complexity: O(1)
 */
double christensen_winther_potential_MeV(double r_fm,
    double R1_fm, double R2_fm, double a_fm);

/**
 * aage_winther_potential — AW potential for heavy-ion elastic scattering
 *
 * V_AW(r) = -V₀ / (1 + exp((r-R)/a))
 *
 * with empirically fitted V₀, R, a for each system.
 * Extensively used for coupled-channels calculations.
 *
 * Source: A. Winther, Nucl. Phys. A572, 191 (1994)
 * Complexity: O(1)
 */
double aage_winther_potential_MeV(double r_fm, double V0_MeV,
                                   double R_fm, double a_fm);

/* ------------------------------------------------------------------
 * L3: Double folding potential
 * ------------------------------------------------------------------ */

/**
 * double_folding_m3y — calculate folded potential at one point
 *
 * V_F(r) = ∫∫ ρ₁(r₁)·ρ₂(r₂)·v_NN(r₁₂) d³r₁ d³r₂
 *
 * using the M3Y effective nucleon-nucleon interaction:
 * v_NN(s) = 7999·exp(-4s)/(4s) - 2134·exp(-2.5s)/(2.5s) + J00·δ(s)
 *
 * where J00 ≈ -276 MeV·fm³ is the zero-range pseudo-potential.
 *
 * Source: G. Bertsch et al., Nucl. Phys. A284, 399 (1977)
 * Source: G.R. Satchler & W.G. Love, Phys. Rep. 55, 183 (1979)
 *
 * Complexity: O(N_r1·N_r2) for full 6D integration
 */
double double_folding_m3y_MeV(double r_fm,
    double (*rho1)(double), double (*rho2)(double),
    double Rmax_fm, int N_r);

/**
 * fermi_density — ρ(r) = ρ₀/(1 + exp((r - R)/a))
 *
 * Standard Fermi (Woods-Saxon) density parametrization for nuclei.
 * ρ₀ ≈ 0.16 fm⁻³ (saturation density), R ≈ 1.1·A^{1/3} fm,
 * a ≈ 0.52 fm.
 *
 * Complexity: O(1)
 */
double fermi_density_fm3(double r_fm, double rho0_fm3, double R_fm, double a_fm);

/**
 * m3y_nn_interaction — M3Y effective NN interaction v_NN(s)
 *
 * Returns the M3Y-Reid interaction value in MeV for a given
 * nucleon-nucleon separation s in fm. Used in folding model
 * calculations of the heavy-ion potential.
 *
 * Source: G.R. Satchler & W.G. Love, Phys. Rep. 55, 183 (1979)
 * Complexity: O(1)
 */
double m3y_nn_interaction_MeV(double s_fm);

/* ------------------------------------------------------------------
 * L4: Barrier finding and characterization
 * ------------------------------------------------------------------ */

/**
 * find_coulomb_barrier — locate barrier radius and height
 *
 * Finds the point where dV_eff/dr = 0 (barrier) using golden-section
 * search or Newton's method on the total effective potential for L=0.
 *
 * Returns the barrier radius R_B. Barrier height is stored in V_B_MeV.
 *
 * Complexity: O(log(1/ε)) iterations
 */
double find_coulomb_barrier(double r_min_fm, double r_max_fm,
    double (*V_total)(double, double), double L,
    double *V_B_MeV, double *R_B_fm, double *hbar_omega_MeV);

/**
 * barrier_penetrability_hill_wheeler — Hill-Wheeler transmission
 *
 * T_L(E) = 1 / (1 + exp(2π(V_B(L) - E)/ħω(L)))
 *
 * The Hill-Wheeler formula gives the barrier transmission probability
 * for a parabolic barrier. This is the standard approximation for
 * heavy-ion fusion at near-barrier energies.
 *
 * Source: D.L. Hill & J.A. Wheeler, Phys. Rev. 89, 1102 (1953)
 * Complexity: O(1)
 */
double hill_wheeler_transmission(double E_MeV, double V_B_MeV,
                                  double hbar_omega_MeV);

/**
 * wong_barrier_distribution — Gaussian barrier distribution
 *
 * If the barrier height has a distribution (due to coupled channels),
 * the average transmission is:
 * ⟨T(E)⟩ = ∫ T(E, V) · D(V) dV
 * where D(V) ~ exp(-(V-V₀)²/(2σ²))
 *
 * Source: C.H. Dasso et al., Nucl. Phys. A405, 381 (1983)
 * Complexity: O(1) for single-point evaluation
 */
double barrier_distribution_gaussian(double V_MeV, double V0_MeV, double sigma_MeV);

#endif /* HEAVY_ION_POTENTIAL_H */
