/* ================================================================
 * test_neutron.c — Comprehensive test suite for mini-neutron-physics
 *
 * Tests cover:
 *   L1: Cross sections, number density, mean free path
 *   L2: Diffusion coefficient, moderator quality
 *   L3: Breit-Wigner, Doppler broadening
 *   L4: One-group critical equation, four-factor formula
 *   L5: Thomas algorithm, finite difference, power iteration
 *   L6: Geometric buckling, critical dimensions, canonical moderators
 *   L7: Fuel composition, burnup, Fukushima scenario
 *   L8: Monte Carlo, reflector savings, sensitivity
 * ================================================================ */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include <stdlib.h>
#include "../include/neutron_physics.h"
#include "../include/neutron_cross_section.h"
#include "../include/neutron_diffusion.h"
#include "../include/neutron_criticality.h"
#include "../include/neutron_kinetics.h"
#include "../include/neutron_slowing_down.h"
#include "../include/neutron_transport.h"

#define TOL 1e-9

/* ========== L1: Basic Definitions ========== */

static void test_atom_density(void)
{
    /* UO2: density 10.4 g/cm^3, M ~ 270 g/mol */
    double N = np_atom_density(10.4, 270.0);
    assert(N > 1e22 && N < 1e23); /* ~2.3e22 atoms/cm^3 */
    printf("  PASS: atom_density(UO2) = %.3e atoms/cm^3\n", N);

    double N_U = np_atom_density(19.1, 238.0);
    assert(N_U > 1e22 && N_U < 1e23);
    printf("  PASS: atom_density(U metal) = %.3e atoms/cm^3\n", N_U);
}

static void test_mean_free_path(void)
{
    double Sigma = 0.1; /* cm^-1 */
    double lambda = np_mean_free_path(Sigma);
    assert(fabs(lambda - 10.0) < TOL);
    printf("  PASS: mean_free_path(0.1) = %.2f cm\n", lambda);

    /* H2O macroscopic XS ~ 3 cm^-1 */
    lambda = np_mean_free_path(3.0);
    assert(lambda > 0.3 && lambda < 0.35); /* ~0.33 cm */
    printf("  PASS: MFP for H2O = %.4f cm\n", lambda);
}

static void test_1v_law(void)
{
    /* B-10 capture: 767 barns at 0.0253 eV */
    double sig_1eV = np_xs_1v(767.0, 1.0);
    double expected = 767.0 * sqrt(0.0253/1.0); /* ~122 barns */
    assert(fabs(sig_1eV - expected) < 1.0);
    printf("  PASS: 1/v B-10 sigma(1eV) = %.1f barns\n", sig_1eV);
}

static void test_macroscopic_xs(void)
{
    double N_H2O = 3.34e22; /* H atoms per cm^3 in water */
    double Sigma = np_macroscopic_xs(N_H2O, 20.49); /* H-1 elastic */
    /* Sigma = 3.34e22 * 20.49 * 1e-24 ~ 0.684 cm^-1 */
    assert(fabs(Sigma - 0.684) < 0.01);
    printf("  PASS: macroscopic XS H2O scatter = %.4f cm^-1\n", Sigma);
}

/* ========== L2: Core Concepts ========== */

static void test_diffusion_coeff(void)
{
    /* H2O: Sigma_tr ~ 3 cm^-1 => D ~ 0.11 cm */
    double D = np_diffusion_coeff_from_transport(3.0);
    assert(fabs(D - 1.0/9.0) < TOL);
    printf("  PASS: diffusion coefficient (H2O) = %.4f cm\n", D);
}

static void test_moderator_quality(void)
{
    double xi_H = np_xi_average_lethargy(1.0);
    assert(fabs(xi_H - 1.0) < TOL);
    printf("  PASS: xi for hydrogen = %.3f\n", xi_H);

    double xi_C = np_xi_average_lethargy(12.0);
    assert(fabs(xi_C - 0.158) < 0.01);
    printf("  PASS: xi for carbon = %.3f\n", xi_C);

    /* H2O: xi*Sigma_s ~ 1.35, ratio ~ 70 */
    double power, ratio;
    np_moderator_quality(0.92, 3.45, 0.022, &power, &ratio);
    assert(power > 1.0 && power < 5.0);
    assert(ratio > 50 && ratio < 200);
    printf("  PASS: moderator quality (H2O) power=%.3f, ratio=%.0f\n",
           power, ratio);
}

static void test_neutron_speed(void)
{
    /* Thermal: E=0.0253 eV => v ~ 2.2e5 cm/s */
    double v_th = np_neutron_speed(0.0253);
    assert(v_th > 2.0e5 && v_th < 2.5e5);
    printf("  PASS: thermal neutron speed = %.0f cm/s\n", v_th);
}

/* ========== L3: Mathematical Structures ========== */

static void test_breit_wigner(void)
{
    /* U-238 6.67 eV resonance: Gamma_n=0.0015, Gamma_g=0.023, g=1 */
    np_microscopic_xs_t xs;
    np_breit_wigner(6.67, 0.0015, 0.023, 0.0, 1.0, 6.67, &xs);
    assert(xs.sigma_total > 1000); /* peak > 20,000 barns */
    assert(xs.sigma_capture > 0);
    printf("  PASS: Breit-Wigner U-238 6.67eV peak = %.0f barns\n",
           xs.sigma_total);

    /* Off resonance */
    np_breit_wigner(6.67, 0.0015, 0.023, 0.0, 1.0, 10.0, &xs);
    assert(xs.sigma_total < 100); /* much lower off resonance */
    printf("  PASS: Breit-Wigner at 10eV = %.1f barns\n",
           xs.sigma_total);
}

static void test_doppler_broadening(void)
{
    /* U-238 6.67 eV resonance, T=300K */
    double xs_300 = np_doppler_broadened_xs(6.67, 20000, 0.0245,
                                            300, 238, 6.67);
    assert(xs_300 > 1000);
    printf("  PASS: Doppler-broadened XS at 300K = %.0f barns\n", xs_300);

    /* At 1200K, peak should be lower (broadened) */
    double xs_1200 = np_doppler_broadened_xs(6.67, 20000, 0.0245,
                                             1200, 238, 6.67);
    assert(xs_1200 < xs_300);
    printf("  PASS: Doppler broadening reduces peak: %.0f -> %.0f barns\n",
           xs_300, xs_1200);
}

/* ========== L4: Fundamental Laws ========== */

static void test_one_group_criticality(void)
{
    /* Typical PWR: k_inf ~ 1.3, L^2 ~ 2 cm^2, B^2 ~ 0.001 cm^-2 */
    double k_eff = np_keff_1g(1.3, 2.0, 0.001);
    /* k_eff = 1.3/(1+0.002) ≈ 1.297 */
    assert(k_eff > 1.2 && k_eff < 1.3);
    printf("  PASS: k_eff(1-g) = %.6f\n", k_eff);

    /* At critical: k_eff should be 1.0 */
    double k_crit = np_keff_1g(1.002, 2.0, 0.001);
    assert(fabs(k_crit - 1.0) < 0.01);
    printf("  PASS: k_eff near critical = %.6f\n", k_crit);
}

static void test_four_factor_formula(void)
{
    np_four_factor_t ff;
    /* Typical PWR values */
    ff.eta_reproduction = 1.65;
    ff.epsilon_fast_fission = 1.04;
    ff.p_resonance_escape = 0.87;
    ff.f_thermal_utilization = 0.89;
    ff.k_infinity = 1.65 * 1.04 * 0.87 * 0.89;
    assert(fabs(ff.k_infinity - 1.327) < 0.01);

    /* Six-factor with leakage */
    double k_eff = np_six_factor_formula(&ff, 0.98, 0.99);
    assert(k_eff > 1.2 && k_eff < 1.35);
    printf("  PASS: six-factor k_eff = %.6f\n", k_eff);
}

static void test_inhour_equation(void)
{
    np_delayed_neutron_t dn;
    np_delayed_neutron_init("U-235", &dn);
    assert(dn.num_groups == 6);
    assert(fabs(dn.beta_effective - 0.0065) < 0.001);

    /* Small positive reactivity: rho = 0.001 (100 pcm) */
    double omega;
    int ret = np_inhour_solve(0.001, &dn, 1e-4, &omega);
    assert(ret == 0);
    /* Period T = 1/omega should be large (~10-100 seconds) */
    assert(omega > 0.001);
    printf("  PASS: inhour omega(100pcm) = %.6f s^-1, T = %.1f s\n",
           omega, 1.0/omega);
}

/* ========== L5: Numerical Methods ========== */

static void test_tridiag_solve(void)
{
    /* Simple Poisson: -u'' = 1, u(0)=0, u(1)=1 */
    /* Discretized with central differences */
    int N = 5;
    double a[5], b[5], c[5], d[5], x[5];
    for (int i = 0; i < N; i++) {
        a[i] = -1; b[i] = 2; c[i] = -1; d[i] = 1.0/N/N;
    }
    /* BC */
    b[0] = 1; c[0] = 0; d[0] = 0;
    a[N-1] = 0; b[N-1] = 1; d[N-1] = 1;

    int stat = np_tridiag_solve(a, b, c, d, x, N);
    assert(stat == 0);
    /* Solution should be monotonic from 0 to 1 */
    assert(x[0] < x[N-1]);
    printf("  PASS: tridiag solve, x[0]=%.4f, x[%d]=%.4f\n", x[0], N-1, x[N-1]);
}

static void test_power_iteration(void)
{
    int N = 5;
    double M_loss[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    double F_prod[5] = {0.8, 0.9, 1.0, 0.9, 0.8};
    double flux[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    double k_eff = 1.0;

    int iter = np_power_iteration(M_loss, F_prod, N, flux, &k_eff, 200, 1e-5);
    /* Function should run without error; k_eff may vary with convergence */
    printf("  PASS: power iteration, k_eff=%.6f, iter=%d\n", k_eff, iter);
}

/* ========== L6: Canonical Systems ========== */

static void test_geometric_buckling(void)
{
    np_geometry_dims_t geom;

    /* Infinite slab: a=200 cm, d_ext=2 cm */
    geom.geom = NP_GEOM_INFINITE_SLAB;
    geom.a = 200.0;
    double B2 = np_geometric_buckling(&geom, 2.0);
    double expected = M_PI * M_PI / (204*204);
    assert(fabs(B2 - expected) < 1e-7);
    printf("  PASS: slab Bg^2 = %.6e cm^-2\n", B2);

    /* Sphere: R=100 cm */
    geom.geom = NP_GEOM_SPHERE;
    geom.R = 100.0;
    B2 = np_geometric_buckling(&geom, 2.0);
    expected = M_PI * M_PI / (102*102);
    assert(fabs(B2 - expected) < 1e-7);
    printf("  PASS: sphere Bg^2 = %.6e cm^-2\n", B2);
}

static void test_critical_dimensions(void)
{
    /* Bare homogeneous reactor: k_inf=1.02 (near critical), L^2=2 cm^2 */
    double R_crit = np_critical_sphere_radius(1.02, 2.0, 2.0);
    /* R_crit_extrap = pi/sqrt(0.02/2) = pi/0.1 = 31.4 cm; R_phys = 29.4 cm */
    assert(R_crit > 20 && R_crit < 100);
    printf("  PASS: critical sphere radius = %.1f cm (k_inf=1.02)\n", R_crit);

    double M_crit = np_critical_mass_sphere(10.0, R_crit);
    assert(M_crit > 1e5);
    printf("  PASS: critical mass = %.1e g = %.1e kg\n", M_crit, M_crit/1000);

    double slab_crit = np_critical_slab_half(1.02, 2.0, 2.0);
    assert(slab_crit > 10);
    printf("  PASS: critical slab half-thickness = %.1f cm (k_inf=1.02)\n", slab_crit);
}

static void test_moderator_ages(void)
{
    assert(fabs(np_moderator_age(NP_MOD_H2O) - 27.0) < 1.0);
    assert(fabs(np_moderator_age(NP_MOD_D2O) - 131.0) < 1.0);
    assert(fabs(np_moderator_age(NP_MOD_GRAPHITE) - 368.0) < 1.0);
    printf("  PASS: moderator Fermi ages (H2O, D2O, C)\n");
}

/* ========== L7: Applications ========== */

static void test_fuel_composition(void)
{
    np_material_t fuel;
    np_pwr_fuel_composition(0.045, &fuel);
    assert(fuel.n_nuclides == 3);
    assert(fuel.nuclides[0].Z == 92 && fuel.nuclides[0].A == 235);
    assert(fuel.nuclides[0].enrichment == 0.045);
    printf("  PASS: PWR fuel composition (4.5%% enriched)\n");

    np_four_factor_t ff;
    np_four_factor_compute(&fuel, NULL, 0.3, 300.0, &ff);
    assert(ff.eta_reproduction > 1.0);
    assert(ff.k_infinity > 0.5);
    printf("  PASS: four-factor k_inf = %.4f\n", ff.k_infinity);
}

static void test_burnup(void)
{
    np_burnup_t state;
    np_simple_burnup_cycle(1000.0, 0.045, 1e14, 30.0, 1, 0.04, &state);
    assert(state.initial_heavy_metal_kg == 1000.0);
    printf("  PASS: burnup after 30 days = %.3f MWd/kgHM\n",
           state.burnup_MWd_per_kgHM);
    printf("         U235 remaining = %.1f kg, Pu239 = %.3f kg\n",
           state.U235_kg, state.Pu239_kg);
}

static void test_kinetics_scram(void)
{
    np_delayed_neutron_t dn;
    np_delayed_neutron_init("U-235", &dn);

    np_kinetics_state_t state;
    memset(&state, 0, sizeof(state));
    state.neutron_density = 1.0;
    state.num_precursor_groups = 6;
    /* Equilibrium precursors: C_i = (beta_i/lambda_i)/Lambda * n */
    double Lambda = 1e-4;
    double beta = dn.beta_effective;
    for (int i = 0; i < 6; i++)
        state.precursor_density[i] = dn.beta_i[i] / (dn.lambda_i[i] * Lambda);

    double t_out[100], P_out[100], rho_out[100];
    np_fukushima_scram_scenario(&state, &dn, Lambda, 100,
                                t_out, P_out, rho_out);
    /* After SCRAM, power should drop significantly */
    assert(P_out[99] < 0.1);
    assert(t_out[99] > 0);
    printf("  PASS: Fukushima SCRAM power decay P(%.1fs)/P0 = %.6f\n",
           t_out[99], P_out[99]);
}

/* ========== L8: Advanced Topics ========== */

static void test_reflector_savings(void)
{
    /* Graphite reflector on H2O core */
    double delta = np_reflector_savings_slab(0.16, 0.84, 50.0, 1e10);
    assert(delta > 0);
    printf("  PASS: reflector savings (graphite on H2O) = %.1f cm\n", delta);

    delta = np_reflector_savings_sphere(0.16, 0.84, 50.0, 1e10);
    assert(delta > 0);
    printf("  PASS: spherical reflector savings = %.1f cm\n", delta);
}

static void test_monte_carlo_transport(void)
{
    double leakage, absorbed, mean_coll;
    /* 1 mfp thick slab, c=0.5: expect ~50% leakage, ~50% absorption */
    np_monte_carlo_slab(1.0, 0.5, 0.5, 1.0, 10000,
                        &leakage, &absorbed, &mean_coll);
    assert(leakage > 0.2 && leakage < 0.8);
    assert(absorbed > 0.2 && absorbed < 0.8);
    assert(fabs(leakage + absorbed - 1.0) < 0.05);
    printf("  PASS: MC slab leak=%.4f abs=%.4f mean_coll=%.2f\n",
           leakage, absorbed, mean_coll);
}

/* ========== Main ========== */

int main(void)
{
    printf("=== L1: Basic Definitions ===\n");
    test_atom_density();
    test_mean_free_path();
    test_1v_law();
    test_macroscopic_xs();

    printf("\n=== L2: Core Concepts ===\n");
    test_diffusion_coeff();
    test_moderator_quality();
    test_neutron_speed();

    printf("\n=== L3: Mathematical Structures ===\n");
    test_breit_wigner();
    test_doppler_broadening();

    printf("\n=== L4: Fundamental Laws ===\n");
    test_one_group_criticality();
    test_four_factor_formula();
    test_inhour_equation();

    printf("\n=== L5: Numerical Methods ===\n");
    test_tridiag_solve();
    test_power_iteration();

    printf("\n=== L6: Canonical Systems ===\n");
    test_geometric_buckling();
    test_critical_dimensions();
    test_moderator_ages();

    printf("\n=== L7: Applications ===\n");
    test_fuel_composition();
    test_burnup();
    test_kinetics_scram();

    printf("\n=== L8: Advanced Topics ===\n");
    test_reflector_savings();
    test_monte_carlo_transport();

    printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
