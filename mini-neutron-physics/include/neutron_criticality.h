#ifndef NEUTRON_CRITICALITY_H
#define NEUTRON_CRITICALITY_H

/* ================================================================
 * Nuclear Criticality & Multiplication Factor
 *
 * References:
 *   Duderstadt & Hamilton §5 (1976)
 *   Lamarsh §6 (2018)
 *   Glasstone & Sesonske, "Nuclear Reactor Engineering" (1994)
 *
 * Knowledge:
 *   L1: k_eff, k_inf, buckling, critical mass
 *   L2: Criticality condition, geometric/material buckling
 *   L3: Eigenvalue formulation of neutron balance
 *   L4: One/two-group critical equation
 *   L5: Criticality search algorithms
 *   L6: Critical dimensions for canonical geometries
 * ================================================================ */

#include "neutron_physics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- Multiplication Factor ---------- */

/**
 * Effective multiplication factor from one-group diffusion:
 * k_eff = k_inf / (1 + L^2 * Bg^2)
 *
 * L4: One-group critical equation
 */
double np_keff_1g(double k_inf, double L2, double Bg2);

/**
 * Effective multiplication factor from two-group diffusion:
 * k_eff = k_inf / ((1 + L^2*Bg^2) * (1 + tau*Bg^2))
 *
 * L4: Two-group critical equation
 */
double np_keff_2g(double k_inf, double L2, double tau, double Bg2);

/**
 * Effective multiplication factor from modified one-group:
 * k_eff = k_inf / (1 + M^2 * Bg^2)   where M^2 = L^2 + tau
 *
 * L4: Modified one-group (age-diffusion) approximation
 */
double np_keff_modified_1g(double k_inf, double M2, double Bg2);

/**
 * Six-factor formula (includes fast and thermal non-leakage):
 * k_eff = k_inf * P_fnl * P_tnl
 *       = eta * epsilon * p * f * P_fnl * P_tnl
 *
 * L2: Six-factor formula for finite reactors
 * L4: Full multiplication factor decomposition
 */
double np_six_factor_formula(const np_four_factor_t* ff,
                             double P_fnl, double P_tnl);

/* ---------- Geometric Buckling ---------- */

/**
 * Geometric buckling Bg^2 for canonical geometries.
 *
 * Infinite slab (extrapolated thickness a_tilde = a + 2*d):
 *   Bg^2 = (pi / a_tilde)^2
 *
 * Rectangular parallelepiped (a_tilde, b_tilde, c_tilde):
 *   Bg^2 = (pi/a_tilde)^2 + (pi/b_tilde)^2 + (pi/c_tilde)^2
 *
 * Sphere (extrapolated radius R_tilde):
 *   Bg^2 = (pi / R_tilde)^2
 *
 * Finite cylinder (R_tilde, H_tilde):
 *   Bg^2 = (2.405/R_tilde)^2 + (pi/H_tilde)^2
 *
 * L6: Geometric buckling for all canonical shapes
 *
 * @param geom    Geometry specification
 * @param d_ext   Extrapolation distance [cm] (0.7104 * lambda_tr)
 * @return Geometric buckling Bg^2 [cm^-2]
 */
double np_geometric_buckling(const np_geometry_dims_t* geom,
                             double d_ext);

/**
 * Bare slab critical half-thickness:
 * a_crit = pi / sqrt(Bm^2)   where Bm^2 = (k_inf-1)/L^2
 *
 * Actual thickness: a = a_crit - 2*d_ext
 *
 * L6: Critical size — slab reactor
 */
double np_critical_slab_half(double k_inf, double L2, double d_ext);

/**
 * Bare sphere critical radius:
 * R_crit = pi / sqrt(Bm^2)
 *
 * Actual radius: R = R_crit - d_ext
 *
 * L6: Critical size — spherical reactor
 */
double np_critical_sphere_radius(double k_inf, double L2, double d_ext);

/**
 * Critical bare cylinder dimensions given H/R ratio:
 * R_crit = sqrt((2.405^2 + pi^2/(H_R_ratio)^2) / Bm^2)
 *
 * L6: Critical size — cylindrical reactor
 */
double np_critical_cylinder_radius(double k_inf, double L2, double d_ext,
                                   double H_R_ratio);

/**
 * Critical mass estimate for a bare homogeneous sphere:
 * M_crit = rho * (4/3)*pi*R^3
 *
 * Uses one-group diffusion theory — gives rough estimate.
 * L6: Critical mass
 *
 * @param fuel_density Fuel mass density [g/cm^3]
 * @param R_crit       Critical radius [cm] (from np_critical_sphere_radius)
 * @return Critical mass [g]
 */
double np_critical_mass_sphere(double fuel_density, double R_crit);

/* ---------- Reflector Effects ---------- */

/**
 * Reflector savings for a slab reactor with infinite reflector:
 * delta = D_c/D_r * L_r * coth(a_r/L_r)
 *
 * Effective: a_eff = a_core + delta
 *
 * L8: Reflector savings (advanced criticality)
 *
 * @param D_core    Core diffusion coefficient [cm]
 * @param D_refl    Reflector diffusion coefficient [cm]
 * @param L_refl    Reflector diffusion length [cm]
 * @param a_refl    Reflector thickness [cm] (INFINITY for infinite) 
 * @return Reflector savings delta [cm]
 */
double np_reflector_savings_slab(double D_core, double D_refl,
                                 double L_refl, double a_refl);

/**
 * Reflector savings for a spherical reactor:
 * delta = D_c/D_r * (R_r*coth(R_r/L_r) - L_r)
 *
 * For infinite reflector: delta ≈ D_c/D_r * L_r
 *
 * L8: Spherical reflector savings
 */
double np_reflector_savings_sphere(double D_core, double D_refl,
                                   double L_refl, double R_refl);

/* ---------- Criticality Search ---------- */

/**
 * Find critical enrichment by bisection search.
 * Given a target k_eff, vary the U-235 enrichment until k_eff matches.
 *
 * L5: Criticality search (enrichment)
 *
 * @param k_target      Target k_eff (typically 1.0)
 * @param material_base Base material composition (UO2 + H2O etc.)
 * @param geom          Reactor geometry
 * @param enrich_out    Output critical enrichment
 * @param k_eff_out     Output k_eff at critical
 * @return 0 if converged, -1 if unbounded
 */
int np_find_critical_enrichment(double k_target,
                                const np_material_t* material_base,
                                const np_geometry_dims_t* geom,
                                double* enrich_out, double* k_eff_out);

/**
 * k_eff sensitivity to cross section perturbation:
 * S_x = (delta_k/k) / (delta_Sigma_x/Sigma_x)
 *
 * Using first-order perturbation theory:
 * S_x ≈ <phi, delta_M phi> / <phi, F phi>
 *
 * L8: Sensitivity analysis (adjoint-based)
 *
 * @param phi         Forward flux (size N)
 * @param phi_adj     Adjoint flux (size N)
 * @param delta_M     Perturbation in loss operator (size N)
 * @param F           Production operator (size N)
 * @param N           Number of mesh points
 * @return Relative sensitivity coefficient
 */
double np_keff_sensitivity(const double* phi, const double* phi_adj,
                           const double* delta_M, const double* F, int N);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_CRITICALITY_H */
