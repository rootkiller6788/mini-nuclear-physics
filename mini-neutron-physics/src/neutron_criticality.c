/* ================================================================
 * neutron_criticality.c — Criticality & multiplication factor
 *
 * Knowledge:
 *   L1: k_eff, k_inf, buckling definitions
 *   L2: Criticality condition, six-factor formula
 *   L3: Eigenvalue problem for neutron balance
 *   L4: One-group and two-group critical equations
 *   L5: Numerical criticality search
 *   L6: Critical dimensions for canonical geometries
 *   L8: Reflector savings, sensitivity analysis
 *
 * References:
 *   Duderstadt & Hamilton §5 (1976)
 *   Lamarsh §6 (2018)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_criticality.h"
#include "neutron_diffusion.h"
#include <stdio.h>
#include <math.h>
#include <string.h>

/* ---------- Multiplication Factor ---------- */

double np_keff_1g(double k_inf, double L2, double Bg2)
{
    /* One-group: k_eff = k_inf / (1 + L^2*Bg^2) */
    if (L2 < 0 || Bg2 < 0) return 0;
    return k_inf / (1.0 + L2 * Bg2);
}

double np_keff_2g(double k_inf, double L2, double tau, double Bg2)
{
    /* Two-group: k_eff = k_inf / ((1+L^2*Bg^2)*(1+tau*Bg^2)) */
    if (L2 < 0 || tau < 0 || Bg2 < 0) return 0;
    return k_inf / ((1.0 + L2 * Bg2) * (1.0 + tau * Bg2));
}

double np_keff_modified_1g(double k_inf, double M2, double Bg2)
{
    /* Modified one-group (age-diffusion):
     * k_eff = k_inf / (1 + M^2 * Bg^2)
     * where M^2 = L^2 + tau (migration area) */
    if (M2 < 0 || Bg2 < 0) return 0;
    return k_inf / (1.0 + M2 * Bg2);
}

double np_six_factor_formula(const np_four_factor_t* ff,
                             double P_fnl, double P_tnl)
{
    /* Six-factor formula for a finite multiplying medium:
     * k_eff = eta * epsilon * p * f * P_fnl * P_tnl
     *
     *   eta      = reproduction factor
     *   epsilon  = fast fission factor
     *   p        = resonance escape probability
     *   f        = thermal utilization
     *   P_fnl    = fast non-leakage probability
     *   P_tnl    = thermal non-leakage probability
     *
     * Ref: Lamarsh §6.6, Eq 6.50 */
    if (!ff) return 0.0;
    return ff->eta_reproduction * ff->epsilon_fast_fission
           * ff->p_resonance_escape * ff->f_thermal_utilization
           * P_fnl * P_tnl;
}

/* ---------- Geometric Buckling ---------- */

double np_geometric_buckling(const np_geometry_dims_t* geom,
                             double d_ext)
{
    /* Geometric buckling Bg^2 for extrapolated boundaries.
     *
     *   Infinite slab:       Bg^2 = (pi / a_tilde)^2
     *   Rectangular:         Bg^2 = sum_i (pi/dim_i)^2
     *   Sphere:              Bg^2 = (pi / R_tilde)^2
     *   Finite cylinder:     Bg^2 = (2.405/R_tilde)^2 + (pi/H_tilde)^2
     *
     * Extrapolated dimensions:
     *   a_tilde = a + 2*d_ext
     *   R_tilde = R + d_ext
     *   H_tilde = H + 2*d_ext
     *
     * Ref: Lamarsh §6.4, Table 6.2 */
    if (!geom) return 0.0;

    double B2 = 0.0;
    switch (geom->geom) {
    case NP_GEOM_INFINITE_SLAB: {
        double a_tilde = geom->a + 2.0 * d_ext;
        if (a_tilde <= 0.0) return 0.0;
        B2 = M_PI / a_tilde;
        return B2 * B2;
    }
    case NP_GEOM_RECTANGULAR: {
        double a_tilde = geom->a + 2.0 * d_ext;
        double b_tilde = geom->b + 2.0 * d_ext;
        double c_tilde = geom->c + 2.0 * d_ext;
        if (a_tilde <= 0.0 || b_tilde <= 0.0) return 0.0;
        if (c_tilde <= 0.0) c_tilde = 1e10; /* effectively infinite */
        B2 = (M_PI/a_tilde)*(M_PI/a_tilde) +
             (M_PI/b_tilde)*(M_PI/b_tilde) +
             (M_PI/c_tilde)*(M_PI/c_tilde);
        return B2;
    }
    case NP_GEOM_SPHERE: {
        double R_tilde = geom->R + d_ext;
        if (R_tilde <= 0.0) return 0.0;
        B2 = M_PI / R_tilde;
        return B2 * B2;
    }
    case NP_GEOM_FINITE_CYLINDER: {
        double R_tilde = geom->R + d_ext;
        double H_tilde = geom->c + 2.0 * d_ext;
        if (R_tilde <= 0.0 || H_tilde <= 0.0) return 0.0;
        double B2_r = 2.4048255577 / R_tilde; /* J0 root */
        double B2_z = M_PI / H_tilde;
        return B2_r * B2_r + B2_z * B2_z;
    }
    default:
        return 0.0;
    }
}

/* ---------- Critical Dimensions ---------- */

double np_critical_slab_half(double k_inf, double L2, double d_ext)
{
    /* Critical half-thickness for bare infinite slab:
     * a_crit = pi / sqrt(Bm^2) = pi * L / sqrt(k_inf-1)
     * Physical half-thickness: a = a_crit - 2*d_ext
     *
     * Ref: Lamarsh §6.5 */
    if (k_inf <= 1.0 || L2 <= 0.0) return 1e10; /* infinitely thick */
    double Bm2 = (k_inf - 1.0) / L2;
    double a_crit_extrap = M_PI / sqrt(Bm2);
    double a_phys = a_crit_extrap - 2.0 * d_ext;
    return (a_phys > 0) ? a_phys : 0.0;
}

double np_critical_sphere_radius(double k_inf, double L2, double d_ext)
{
    /* Critical radius for bare homogeneous sphere:
     * R_crit = pi / sqrt(Bm^2) = pi * L / sqrt(k_inf-1)
     * Physical radius: R = R_crit_extrap - d_ext
     *
     * Ref: Lamarsh §6.5, Eq 6.45 */
    if (k_inf <= 1.0 || L2 <= 0.0) return 1e10;
    double Bm2 = (k_inf - 1.0) / L2;
    double R_extrap = M_PI / sqrt(Bm2);
    double R_phys = R_extrap - d_ext;
    return (R_phys > 0) ? R_phys : 0.0;
}

double np_critical_cylinder_radius(double k_inf, double L2, double d_ext,
                                   double H_R_ratio)
{
    /* Critical radius for bare finite cylinder:
     * R_crit = sqrt((2.405^2 + pi^2/H_R^2) / Bm^2)
     *
     * where Bm^2 = (k_inf-1)/L^2
     *
     * Ref: Lamarsh §6.5 */
    if (k_inf <= 1.0 || L2 <= 0.0 || H_R_ratio <= 0.0) return 1e10;
    double Bm2 = (k_inf - 1.0) / L2;
    double B2_radial = 2.4048255577 * 2.4048255577;
    double B2_axial = (M_PI / H_R_ratio) * (M_PI / H_R_ratio);
    double R_crit_extrap = sqrt((B2_radial + B2_axial) / Bm2);
    double R_phys = R_crit_extrap - d_ext;
    return (R_phys > 0) ? R_phys : 0.0;
}

double np_critical_mass_sphere(double fuel_density, double R_crit)
{
    /* Critical mass: M = rho * V = rho * (4/3)*pi*R^3
     * for a bare homogeneous spherical reactor.
     *
     * Note: This is a rough estimate — ignores reflector savings,
     * heterogeneous effects, and burnup.
     *
     * Ref: Lamarsh §6.5 */
    if (fuel_density <= 0.0 || R_crit <= 0.0) return 1e10;
    return fuel_density * (4.0/3.0) * M_PI * R_crit * R_crit * R_crit;
}

/* ---------- Reflector Effects ---------- */

double np_reflector_savings_slab(double D_core, double D_refl,
                                 double L_refl, double a_refl)
{
    /* Reflector savings for slab geometry.
     *
     * For infinite reflector: delta = D_c/D_r * L_r
     * For finite: delta = D_c/D_r * L_r * coth(a_r/L_r)
     *
     * The effective core dimension is: a_eff = a_core + delta
     *
     * Ref: Duderstadt §5-V, Eq 5-156 */
    if (D_refl <= 0.0 || L_refl <= 0.0) return 0.0;
    double ratio = D_core / D_refl;

    if (a_refl > 1e6) {
        /* Infinite reflector limit */
        return ratio * L_refl;
    } else {
        double arg = a_refl / L_refl;
        if (arg > 700.0) return ratio * L_refl; /* coth ~ 1 */
        return ratio * L_refl / tanh(arg);
    }
}

double np_reflector_savings_sphere(double D_core, double D_refl,
                                   double L_refl, double R_refl)
{
    /* Spherical reflector savings.
     *
     * delta = D_c/D_r * (R_r * coth(R_r/L_r) - L_r)
     *
     * For thin reflector: delta ~ D_c/D_r * R_r^2/(3*L_r)
     * For infinite: delta = D_c/D_r * L_r
     *
     * Ref: Duderstadt §5-V */
    if (D_refl <= 0.0 || L_refl <= 0.0) return 0.0;
    double ratio = D_core / D_refl;

    if (R_refl > 1e6) {
        return ratio * L_refl;
    } else {
        double arg = R_refl / L_refl;
        double coth_val;
        if (arg > 700.0) coth_val = 1.0;
        else coth_val = 1.0 / tanh(arg);
        return ratio * (R_refl * coth_val - L_refl);
    }
}

/* ---------- Criticality Search ---------- */

int np_find_critical_enrichment(double k_target,
                                const np_material_t* material_base,
                                const np_geometry_dims_t* geom,
                                double* enrich_out, double* k_eff_out)
{
    /* Find critical enrichment by bisection search.
     *
     * Vary U-235 enrichment between 0.1% and 100%
     * Compute k_eff at each step using one-group diffusion.
     * Converge to k_target within 0.0001.
     *
     * L5: Criticality search algorithm
     * Ref: Duderstadt §5-VI */
    if (!enrich_out || !k_eff_out || k_target <= 0) return -1;

    double enrich_lo = 0.001; /* 0.1% — natural uranium */
    double enrich_hi = 1.000; /* 100% — weapons-grade */
    double k_lo = 0.0, k_hi = 0.0;

    /* Bracket the root */
    np_material_t mat = *material_base;
    double Bg2 = np_geometric_buckling(geom, 2.0);

    /* Fission cross section scales with enrichment */
    double N_U_total = 0.0;
    for (int i = 0; i < mat.n_nuclides; i++)
        if (mat.nuclides[i].Z == 92) N_U_total += mat.nuclides[i].atom_density;

    /* Compute k_eff for low enrichment */
    double N_U235_lo = N_U_total * enrich_lo;
    double Sigma_f_lo = N_U235_lo * 582.6 * NP_BARN_TO_CM2;
    double Sigma_a_lo = N_U_total * 2.5 * NP_BARN_TO_CM2;
    double D = 0.2;
    double L2_lo = D / (Sigma_a_lo > 0 ? Sigma_a_lo : 1e-20);
    double k_inf_lo = (Sigma_a_lo > 0) ? (2.44 * Sigma_f_lo) / Sigma_a_lo : 0;
    k_lo = np_keff_1g(k_inf_lo, L2_lo, Bg2);

    /* Compute k_eff for high enrichment */
    double N_U235_hi = N_U_total * enrich_hi;
    double Sigma_f_hi = N_U235_hi * 582.6 * NP_BARN_TO_CM2;
    double Sigma_a_hi = N_U_total * 2.5 * NP_BARN_TO_CM2 + N_U235_hi * 98.8 * NP_BARN_TO_CM2;
    double L2_hi = D / (Sigma_a_hi > 0 ? Sigma_a_hi : 1e-20);
    double k_inf_hi = (Sigma_a_hi > 0) ? (2.44 * Sigma_f_hi) / Sigma_a_hi : 0;
    k_hi = np_keff_1g(k_inf_hi, L2_hi, Bg2);

    if (k_target < k_lo || k_target > k_hi) return -1;

    /* Bisection */
    for (int iter = 0; iter < 100; iter++) {
        double enrich_mid = (enrich_lo + enrich_hi) / 2.0;
        double N_U235_mid = N_U_total * enrich_mid;
        double Sigma_f_mid = N_U235_mid * 582.6 * NP_BARN_TO_CM2;
        double Sigma_a_mid = N_U_total * 2.5 * NP_BARN_TO_CM2
                           + N_U235_mid * 98.8 * NP_BARN_TO_CM2;
        double L2_mid = D / (Sigma_a_mid > 0 ? Sigma_a_mid : 1e-20);
        double k_inf_mid = (Sigma_a_mid > 0) ? (2.44 * Sigma_f_mid) / Sigma_a_mid : 0;
        double k_mid = np_keff_1g(k_inf_mid, L2_mid, Bg2);

        if (fabs(k_mid - k_target) < 1e-5) {
            *enrich_out = enrich_mid;
            *k_eff_out = k_mid;
            return 0;
        }

        if (k_mid < k_target) {
            enrich_lo = enrich_mid;
            k_lo = k_mid;
        } else {
            enrich_hi = enrich_mid;
            k_hi = k_mid;
        }

        if (enrich_hi - enrich_lo < 1e-6) {
            *enrich_out = enrich_mid;
            *k_eff_out = k_mid;
            return 0;
        }
    }

    *enrich_out = (enrich_lo + enrich_hi) / 2.0;
    *k_eff_out = (k_lo + k_hi) / 2.0;
    return 0;
}

/* ---------- Sensitivity Analysis ---------- */

double np_keff_sensitivity(const double* phi, const double* phi_adj,
                           const double* delta_M, const double* F, int N)
{
    /* First-order perturbation estimate of k_eff sensitivity:
     *
     * (Delta k/k) = - <phi*, Delta M phi> / <phi*, F phi>
     *
     * For a uniform perturbation Delta M_i = const:
     * S_x = Delta k / (k * Delta Sigma_x / Sigma_x)
     *
     * Ref: Duderstadt §5-VII (Perturbation Theory) */
    if (N <= 0 || !phi || !phi_adj || !delta_M || !F) return 0.0;

    double numerator = 0.0, denominator = 0.0;
    for (int i = 0; i < N; i++) {
        numerator += phi_adj[i] * delta_M[i] * phi[i];
        denominator += phi_adj[i] * F[i] * phi[i];
    }

    if (fabs(denominator) < 1e-30) return 0.0;
    return -numerator / denominator;
}
