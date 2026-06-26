/**
 * test_all.c -- Comprehensive test suite for mini-nuclear-energy
 *
 * Tests cover all core API functions with mathematical assertions.
 * Uses standard assert() for validation.
 *
 * Knowledge coverage: L1-L6 verified via physical correctness tests.
 */

#include "nuclear_energy.h"
#include "fission.h"
#include "neutron_diffusion.h"
#include "reactor_kinetics.h"
#include "fuel_cycle.h"
#include "thermal_feedback.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define TOL 1e-9

/* Forward declarations of decay heat functions */
extern double decay_heat_ans_51_simple(double t_s, double t_op);
extern double decay_heat_ans_51_multigroup(double t_s, double t_op);
extern double decay_heat_power(double P0, double t_s, double t_op);
extern double decay_energy_integrated(double P0, double t_s, double t_op);
extern double cooling_flow_required(double P_d, double cp, double dT);
extern double time_to_coolant_boil(double m, double P, double Ti, double Ts, double cp, double hfg);
extern double fukushima_core_uncover_time(double P_MW, double m, double T, double Ts, double cp, double hfg);

/* Forward declarations of xenon functions */
extern double iodine_equilibrium_conc(double sf, double flux);
extern double xenon_equilibrium_conc(double sf, double flux);
extern double xenon_reactivity_worth(double N_Xe, double sa);
extern void xenon_post_shutdown(double NI0, double NXe0, double t, double *N, double *r, double sa);
extern void xenon_peak_find(double NI0, double NXe0, double *tp, double *Np);
extern void ixenon_step(double *NI, double *NXe, double sf, double flux, double dt);
extern double promethium_equilibrium_conc(double sf, double flux);
extern double samarium_equilibrium_conc(double sf);
extern double samarium_reactivity_worth(double N_Sm, double sa);

/* Forward declarations of reactor core functions */
extern double axial_power_shape(double z, double H, double d);
extern double axial_peaking_factor(double H, double d);
extern double radial_power_shape(double r, double R, double d);
extern double radial_peaking_factor(double R, double d);
extern double average_linear_heat_rate(double P, int N, double H);
extern double peak_linear_heat_rate(double q, double FQ);
extern double heat_flux_clad_surface(double qp, double D);
extern double w3_chf_correlation(double P, double G, double x, double D);
extern double dnbr_calculate(double chf, double qpp);
extern double core_temperature_rise(double P, double m, double cp);
extern double core_pressure_drop(double G, double rho, double K);
extern double core_reynolds_number(double G, double Dh, double mu);
extern double loading_pattern_evaluate(int n, const double *e, const double *f, double bu, double *cl);
extern double core_average_burnup(double bu0, double E, double m);
extern void plant_state_init_pwr(PlantState *p);
extern double plant_efficiency(double Pe, double Pt);
extern double core_lifetime_efpd(double bu, double m, double P, double cf);

/* ================================================================
 * L1: Constants & Database
 * ================================================================ */

static void test_constants(void) {
    printf("  L1: Constants... ");
    assert(fabs(NE_NAVOGADRO - 6.02214076e23) < 1e18);
    double expected_J = 200.0 * 1.602176634e-13;
    assert(fabs(NE_FISSION_ENERGY_J - expected_J) < 1e-20);
    assert(NE_DELAYED_GROUPS == 6);
    double beta_sum = NE_BETA_1 + NE_BETA_2 + NE_BETA_3
                    + NE_BETA_4 + NE_BETA_5 + NE_BETA_6;
    assert(fabs(beta_sum - NE_BETA_TOTAL) < 1e-9);
    printf("OK\n");
}

static void test_nuclide_database(void) {
    printf("  L1: Nuclide database... ");
    assert(nuclide_database_count() == 13);
    const NuclideMicroscopicCS *u235 = lookup_nuclide("U-235");
    assert(u235 != NULL);
    assert(fabs(u235->sigma_f - 585.1) < 0.1);
    assert(u235->atomic_mass == 235);
    const NuclideMicroscopicCS *xe135 = lookup_nuclide("Xe-135");
    assert(xe135 != NULL);
    assert(xe135->sigma_a > 1e6);
    assert(lookup_nuclide("NoSuch") == NULL);
    assert(lookup_nuclide(NULL) == NULL);
    const NuclideMicroscopicCS *first = nuclide_database_get(0);
    assert(first != NULL);
    assert(strcmp(first->isotope, "U-235") == 0);
    assert(nuclide_database_get(-1) == NULL);
    assert(nuclide_database_get(13) == NULL);
    printf("OK\n");
}

/* ================================================================
 * L2: Fission Energy
 * ================================================================ */

static void test_fission_energy(void) {
    printf("  L2: Fission energy... ");
    double e_U235 = fission_energy_per_fission_mev("U-235");
    assert(fabs(e_U235 - 200.0) < 0.1);
    double e_Pu239 = fission_energy_per_fission_mev("Pu-239");
    assert(fabs(e_Pu239 - 210.0) < 0.1);
    double e_J = fission_energy_per_fission_joules("U-235");
    assert(fabs(e_J - 200.0 * NE_MEV_TO_J) < 1e-18);
    double fissions = fissions_per_second_from_power(3.0e9, "U-235");
    assert(fabs(fissions - 9.363e19) / 9.363e19 < 0.01);
    double rate = fissile_consumption_rate(3.0e9, "U-235");
    assert(rate > 0.0);
    double N_f = total_fissions_from_burnup(50.0, 100000.0);
    assert(N_f > 1e27);
    assert(N_f < 1e29);
    printf("OK\n");
}

static void test_neutron_yield(void) {
    printf("  L2: Neutron yield... ");
    assert(fabs(nu_bar("U-235") - 2.4367) < 0.001);
    assert(fabs(nu_bar("Pu-239") - 2.8736) < 0.001);
    assert(fabs(nu_bar("U-233") - 2.4968) < 0.001);
    printf("OK\n");
}

static void test_fission_yield(void) {
    printf("  L2: Fission product yield... ");
    double y95 = fission_product_yield(95);
    assert(y95 > 1.0);
    double y138 = fission_product_yield(138);
    assert(y138 > 1.0);
    double y118 = fission_product_yield(118);
    assert(y118 < y95);
    assert(fabs(fission_product_yield(50)) < TOL);
    assert(fabs(fission_product_yield(200)) < TOL);
    printf("OK\n");
}

/* ================================================================
 * L3: Watt Spectrum
 * ================================================================ */

static void test_watt_spectrum(void) {
    printf("  L3: Watt spectrum... ");
    double chi_peak = watt_fission_spectrum(0.75);
    assert(chi_peak > 0.05);
    assert(chi_peak < 0.5);
    double chi_low = watt_fission_spectrum(0.001);
    assert(chi_low > 0.0);
    assert(chi_low < 0.05);
    double chi_high = watt_fission_spectrum(10.0);
    assert(chi_high > 0.0);
    assert(chi_high < 0.01);
    assert(fabs(watt_fission_spectrum(-1.0)) < TOL);
    assert(fabs(watt_fission_spectrum(0.0)) < TOL);
    double avg = average_prompt_neutron_energy("U-235");
    assert(fabs(avg - 1.98) < 0.1);
    printf("OK\n");
}

/* ================================================================
 * L4: Energy Partitioning + Macroscopic XS
 * ================================================================ */

static void test_energy_partition(void) {
    printf("  L4: Energy partitioning... ");
    double ep[6];
    fission_energy_partition("U-235", ep);
    double total = ep[0] + ep[1] + ep[2] + ep[3] + ep[4] + ep[5];
    assert(fabs(total - 203.6) < 1.0);
    double rec = fission_energy_recoverable("U-235");
    assert(fabs(rec - 194.0) < 2.0);
    assert(ep[5] > 8.0);
    printf("OK\n");
}

static void test_macroscopic_xs(void) {
    printf("  L4: Macroscopic XS... ");
    double N_U = atom_density_from_mass(10.97, 270.03);
    assert(fabs(N_U - 2.447e22) / 2.447e22 < 0.05);
    double sigma_a = macroscopic_xs(N_U * 0.03, 680.9);
    assert(sigma_a > 0.4 && sigma_a < 0.6);
    assert(fabs(atom_density_from_mass(10.97, 0.0)) < TOL);
    printf("OK\n");
}

static void test_reactivity_units(void) {
    printf("  L4: Reactivity units... ");
    double rho = 0.006502;
    double dollars = reactivity_to_dollars(rho, NE_BETA_TOTAL);
    assert(fabs(dollars - 1.0) < 0.01);
    double rho_back = reactivity_from_dollars(1.0, NE_BETA_TOTAL);
    assert(fabs(rho_back - 0.006502) < 1e-8);
    double pcm = reactivity_to_pcm(0.006502);
    assert(fabs(pcm - 650.2) < 0.1);
    printf("OK\n");
}

static void test_delayed_neutron_data(void) {
    printf("  L4: Delayed neutron data... ");
    double beta[6], lambda[6];
    double total = delayed_neutron_data("U-235", beta, lambda);
    assert(fabs(total - 0.006502) < 1e-8);
    double sum_beta = 0.0;
    int i;
    for (i = 0; i < 6; i++) sum_beta += beta[i];
    assert(fabs(sum_beta - total) < 1e-8);
    double total_pu = delayed_neutron_data("Pu-239", beta, lambda);
    assert(total_pu < 0.003);
    printf("OK\n");
}

static void test_four_factor(void) {
    printf("  L4: Four-factor formula... ");
    MaterialCrossSection mat = {0.3, 0.25, 0.0, 0.0, 0.0, 0.0, 0.5};
    double eta = four_factor_eta(&mat, 2.43);
    assert(eta > 1.5 && eta < 2.5);
    double p = resonance_escape_probability(1e22, 280.0, 20.0, 3e22, 1.0);
    assert(p > 0.0 && p < 1.0);
    double f = thermal_utilization_factor(0.3, 0.02, 0.01);
    assert(f > 0.8 && f < 1.0);
    double P_fnl = fast_nonleakage(1.0, 0.01, 0.0001);
    assert(P_fnl > 0.9 && P_fnl < 1.0);
    double P_tnl = thermal_nonleakage(0.5, 0.02, 0.0001);
    assert(P_tnl > 0.9 && P_tnl < 1.0);
    FourFactorFormula ff = {eta, 1.03, p, f, P_fnl, P_tnl, 0.0};
    double k_eff = four_factor_k_eff(&ff);
    assert(k_eff > 0.0 && k_eff < 20.0);
    printf("OK\n");
}

/* ================================================================
 * L5: Diffusion + Kinetics + Depletion
 * ================================================================ */

static void test_diffusion_1d(void) {
    printf("  L5: 1D Diffusion... ");
    int n = 50;
    double *A = (double *)calloc(n * n, sizeof(double));
    double *F = (double *)calloc(n * n, sizeof(double));
    assert(A && F);
    diffusion_1d_setup_matrices(n, 200.0, 0.5, 0.02, 0.025, A, F);
    double *phi = (double *)calloc(n, sizeof(double));
    assert(phi);
    int i;
    for (i = 0; i < n; i++) phi[i] = 1.0;
    double k_eff;
    int iters = diffusion_power_iteration(n, A, F, phi, &k_eff, 1000, 1e-8);
    assert(iters > 0);
    assert(k_eff > 0.0 && k_eff < 20.0);
    free(A); free(F); free(phi);
    printf("OK (k_eff=%.4f, %d iters)\n", k_eff, iters);
}

static void test_buckling(void) {
    printf("  L5: Buckling... ");
    double B_slab = buckling_slab(200.0);
    assert(fabs(B_slab - (M_PI/200.0)*(M_PI/200.0)) < 1e-8);
    double B_sphere = buckling_sphere(100.0);
    assert(fabs(B_sphere - (M_PI/100.0)*(M_PI/100.0)) < 1e-8);
    double B_cyl = buckling_cylinder(100.0, 200.0);
    assert(B_cyl > 0.0);
    double B_m = material_buckling(0.025, 0.02, 0.5);
    assert(fabs(B_m - 0.01) < 1e-8);
    printf("OK\n");
}

static void test_point_kinetics(void) {
    printf("  L5: Point kinetics... ");
    ReactorState state = reactor_state_init(3.0e9, "U-235", "thermal");
    assert(state.power == 3.0e9);
    assert(state.power_normalized == 1.0);
    assert(fabs(state.reactivity) < TOL);
    assert(state.precursors.total > 0.0);
    double dP_dt, dC_dt[6];
    point_kinetics_derivatives(&state, &dP_dt, dC_dt);
    assert(fabs(dP_dt) < 1.0);
    printf("OK\n");
}

static void test_fuel_depletion(void) {
    printf("  L5: Fuel depletion... ");
    FuelComposition fuel = fuel_init(0.03, 10.97);
    assert(fuel.enrichment == 0.03);
    assert(fuel.N_U235 > 0.0);
    double burnup = 0.0;
    fuel_depletion_step(&fuel, 3e13, 86400.0, &burnup);
    assert(burnup > 0.0);
    assert(fuel.N_Pu239 > 0.0);
    printf("OK\n");
}

/* ================================================================
 * L6: Prompt Jump + Inhour + Safety
 * ================================================================ */

static void test_prompt_jump(void) {
    printf("  L6: Prompt jump... ");
    double rho = 0.5 * NE_BETA_TOTAL;
    double ratio = prompt_jump_ratio(rho, NE_BETA_TOTAL);
    assert(fabs(ratio - 2.0) < 0.01);
    double beta[6], lambda[6];
    delayed_neutron_data("U-235", beta, lambda);
    double jr, ap;
    prompt_jump_analysis(rho, NE_PROMPT_LIFETIME_THERMAL,
                          beta, lambda, &jr, &ap);
    assert(jr > 1.0);
    assert(ap > 0.0);
    printf("OK\n");
}

static void test_inhour(void) {
    printf("  L6: Inhour... ");
    double beta[6], lambda[6];
    delayed_neutron_data("U-235", beta, lambda);
    double rho_small = 0.001;
    double period = inhour_solve_period(rho_small,
                        NE_PROMPT_LIFETIME_THERMAL, beta, lambda);
    assert(period > 0.0);
    assert(period < 1e9);
    double rho_back = inhour_equation_rho(period,
                        NE_PROMPT_LIFETIME_THERMAL, beta, lambda);
    assert(fabs(rho_back - rho_small) < 0.001);
    printf("OK\n");
}

static void test_safety_limits(void) {
    printf("  L6: Safety limits... ");
    assert(is_prompt_critical(0.007, 0.006502) == 1);
    assert(is_prompt_critical(0.001, 0.006502) == 0);
    double limit = reactivity_insertion_limit(NE_BETA_TOTAL, 100.0);
    assert(limit < 650.0 && limit > 500.0);
    printf("OK\n");
}

static void test_burnup_calc(void) {
    printf("  L6: Burnup... ");
    double bu = burnup_calculate(3000.0, 500.0, 90000.0);
    assert(bu > 15.0 && bu < 20.0);
    double mass = fuel_mass_from_burnup(3000.0, 500.0, 16.67);
    assert(fabs(mass - 90000.0) / 90000.0 < 0.01);
    printf("OK\n");
}

static void test_thermal_feedback(void) {
    printf("  L6: Thermal feedback... ");
    double alpha_D = doppler_coefficient(900.0, 300.0, -2.5e-5, 0.5);
    assert(alpha_D < 0.0);
    assert(fabs(alpha_D) < 1e-4);
    double rho_w = water_density_pwr(580.0);
    assert(rho_w > 600.0 && rho_w < 800.0);
    double rho_c = water_density_pwr(300.0);
    assert(rho_c > rho_w);
    double alpha_V = void_coefficient(0.4, -0.15, 0.006502, 700.0, 1000.0);
    assert(alpha_V < 0.0);
    double k_uo2 = uo2_thermal_conductivity(1000.0);
    assert(k_uo2 > 0.02 && k_uo2 < 0.05);
    double T_c = fuel_centerline_temperature(700.0, 180.0, k_uo2);
    assert(T_c > 1000.0);
    FeedbackCoefficients fb = {-2.5e-5, -1e-5, -0.1 * 0.006502, 0.0, 0.0, 0.0};
    double rho_fb = total_feedback_reactivity(&fb, 900.0, 600.0, 580.0, 560.0, 0.4, 0.0, 0.0);
    assert(rho_fb < 0.0);
    printf("OK\n");
}

static void test_decay_heat(void) {
    printf("  L6: Decay heat... ");
    double frac_1s = decay_heat_ans_51_simple(1.0, 3.1536e7);
    assert(frac_1s > 0.04 && frac_1s < 0.1);
    double frac_1h = decay_heat_ans_51_simple(3600.0, 3.1536e7);
    assert(frac_1h < frac_1s);
    double frac_mg = decay_heat_ans_51_multigroup(3600.0, 3.1536e7);
    assert(frac_mg > 0.0 && frac_mg < 0.20);
    double P_decay = decay_heat_power(3.0e9, 3600.0, 3.1536e7);
    assert(P_decay > 0.0 && P_decay < 5e8);
    printf("OK\n");
}

static void test_xenon(void) {
    printf("  L6: Xenon... ");
    double N_I_eq = iodine_equilibrium_conc(0.1, 3e13);
    assert(N_I_eq > 0.0);
    double N_Xe_eq = xenon_equilibrium_conc(0.1, 3e13);
    assert(N_Xe_eq > 0.0);
    double rho_xe = xenon_reactivity_worth(N_Xe_eq, 0.3);
    assert(rho_xe < 0.0);
    double N_Xe_10h, rho_10h;
    xenon_post_shutdown(N_I_eq, N_Xe_eq, 10.0, &N_Xe_10h, &rho_10h, 0.3);
    assert(rho_10h < rho_xe);
    double t_peak, N_peak;
    xenon_peak_find(N_I_eq, N_Xe_eq, &t_peak, &N_peak);
    assert(t_peak > 5.0 && t_peak < 15.0);
    double N_I = N_I_eq, N_Xe = N_Xe_eq;
    ixenon_step(&N_I, &N_Xe, 0.1, 0.0, 3600.0);
    assert(N_Xe > N_Xe_eq);
    printf("OK\n");
}

static void test_samarium(void) {
    printf("  L6: Samarium... ");
    double N_Sm = samarium_equilibrium_conc(0.1);
    assert(N_Sm > 0.0);
    double N_Pm = promethium_equilibrium_conc(0.1, 3e13);
    assert(N_Pm > 0.0);
    double rho_Sm = samarium_reactivity_worth(N_Sm, 0.3);
    assert(rho_Sm < 0.0);
    printf("OK\n");
}

static void test_reactor_core(void) {
    printf("  L6: Reactor core... ");
    double phi_c = axial_power_shape(0.0, 366.0, 10.0);
    assert(phi_c > 0.9 && phi_c < 1.1);
    double phi_e = axial_power_shape(180.0, 366.0, 10.0);
    assert(phi_e < phi_c);
    double q_avg = average_linear_heat_rate(3.4e9, 50952, 366.0);
    assert(q_avg > 150.0 && q_avg < 200.0);
    double qpp = heat_flux_clad_surface(q_avg, 0.95);
    assert(qpp > 50.0 && qpp < 100.0);
    double chf = w3_chf_correlation(15.5, 2700.0, -0.1, 1.0);
    assert(chf > 100.0);
    double dnbr = dnbr_calculate(chf, qpp);
    assert(dnbr > 2.0);
    double dT = core_temperature_rise(3.4e9, 18600.0, 5500.0);
    assert(dT > 30.0 && dT < 40.0);
    double bu_avg = core_average_burnup(0.0, 4.5e6, 90000.0);
    assert(bu_avg > 40.0 && bu_avg < 60.0);
    PlantState plant;
    plant_state_init_pwr(&plant);
    assert(plant.thermal_power == 3.411e9);
    assert(plant.efficiency > 0.3);
    printf("OK\n");
}

/* ================================================================
 * Main
 * ================================================================ */

int main(void) {
    printf("=== mini-nuclear-energy Test Suite ===\n\n");

    printf("L1: Definitions & Data\n");
    test_constants();
    test_nuclide_database();

    printf("\nL2: Core Concepts\n");
    test_fission_energy();
    test_neutron_yield();
    test_fission_yield();

    printf("\nL3: Mathematical Structures\n");
    test_watt_spectrum();

    printf("\nL4: Fundamental Laws\n");
    test_energy_partition();
    test_macroscopic_xs();
    test_reactivity_units();
    test_delayed_neutron_data();
    test_four_factor();

    printf("\nL5: Computational Methods\n");
    test_diffusion_1d();
    test_buckling();
    test_point_kinetics();
    test_fuel_depletion();

    printf("\nL6: Canonical Systems\n");
    test_prompt_jump();
    test_inhour();
    test_safety_limits();
    test_burnup_calc();
    test_thermal_feedback();
    test_decay_heat();
    test_xenon();
    test_samarium();
    test_reactor_core();

    printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
