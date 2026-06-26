/* ================================================================
 * reactor_core.c — Nuclear reactor core analysis
 *
 * Knowledge:
 *   L1: Four-factor formula components
 *   L2: Neutron life cycle in thermal reactors
 *   L3: Fuel depletion equations (Bateman)
 *   L4: Burnup chain equations
 *   L5: Fuel cycle analysis
 *   L6: PWR core parameters, isotopic evolution
 *   L7: Fukushima accident scenario simulation
 *
 * References:
 *   Lamarsh §4, §8 (2018)
 *   Duderstadt & Hamilton §7 (1976)
 *   OECD/NEA Burnup Credit Criticality Benchmark (2005)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_cross_section.h"
#include "neutron_diffusion.h"
#include "neutron_criticality.h"
#include "neutron_kinetics.h"
#include "neutron_slowing_down.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdlib.h>

/* ================================================================
 * Fuel Composition
 * ================================================================ */

void np_pwr_fuel_composition(double enrichment, np_material_t* mat)
{
    /* Set up a typical PWR UO2 fuel composition.
     *
     * UO2 density: ~10.4 g/cm^3 (95% theoretical density)
     * Enrichment: 3-5% U-235
     *
     * This creates a simplified material with:
     *   U-235, U-238, O-16
     *
     * Ref: Lamarsh §4, Typical PWR parameters */
    if (!mat) return;
    memset(mat, 0, sizeof(*mat));

    double rho_UO2 = 10.4; /* g/cm^3 */
    double M_UO2 = 270.03; /* g/mol (for natural U) */
    double N_UO2 = np_atom_density(rho_UO2, M_UO2);

    /* U-235 */
    mat->nuclides[0].Z = 92;
    mat->nuclides[0].A = 235;
    mat->nuclides[0].atom_density = N_UO2 * enrichment;
    mat->nuclides[0].enrichment = enrichment;
    strcpy(mat->nuclides[0].symbol, "U235");

    /* U-238 */
    mat->nuclides[1].Z = 92;
    mat->nuclides[1].A = 238;
    mat->nuclides[1].atom_density = N_UO2 * (1.0 - enrichment);
    strcpy(mat->nuclides[1].symbol, "U238");

    /* O-16 */
    mat->nuclides[2].Z = 8;
    mat->nuclides[2].A = 16;
    mat->nuclides[2].atom_density = N_UO2 * 2.0;
    strcpy(mat->nuclides[2].symbol, "O16");

    mat->n_nuclides = 3;
    mat->total_density = rho_UO2;
    mat->total_atom_density = N_UO2 * 3.0;
}

/* ================================================================
 * Four-Factor Formula
 * ================================================================ */

void np_four_factor_compute(const np_material_t* fuel,
                            const np_material_t* moderator,
                            double S_over_M, double temperature_K,
                            np_four_factor_t* ff_out)
{
    /* Compute the four factors for a homogeneous reactor model.
     *
     * eta = nu * Sigma_f(fuel) / Sigma_a(fuel)
     * epsilon = 1 + (1-p)*nu_Sigma_f_fast/Sigma_a_fast  (simplified)
     * p = exp(-N_U238*I_eff/(xi*Sigma_s_mod))
     * f = Sigma_a_F / (Sigma_a_F + Sigma_a_M)
     *
     * This is a simplified model for illustration —
     * real PWR analysis uses lattice physics codes (CASMO, WIMS).
     *
     * Ref: Lamarsh §6, §8 */
    if (!fuel || !ff_out) return;

    /* Extract fuel macroscopic XS */
    np_macroscopic_xs_t xs_fuel;
    np_macro_xs_from_material(fuel, NP_THERMAL_ENERGY, &xs_fuel);

    /* === eta: Reproduction factor === */
    /* nu ~ 2.44 for U-235 thermal fission */
    double nu = 2.44;
    double Sigma_a_fuel = xs_fuel.Sigma_absorption;
    double Sigma_f_fuel = xs_fuel.Sigma_fission;

    if (Sigma_a_fuel > 0)
        ff_out->eta_reproduction = nu * Sigma_f_fuel / Sigma_a_fuel;
    else
        ff_out->eta_reproduction = 0.0;

    /* === epsilon: Fast fission factor === */
    /* Simplified: epsilon ~ 1 + (fast fission in U-238) */
    ff_out->epsilon_fast_fission = 1.04; /* typical PWR value */

    /* === p: Resonance escape probability === */
    /* Get U-238 atom density */
    double N_U238 = 0.0;
    for (int i = 0; i < fuel->n_nuclides; i++) {
        if (fuel->nuclides[i].Z == 92 && fuel->nuclides[i].A == 238) {
            N_U238 = fuel->nuclides[i].atom_density;
        }
    }

    double I_eff = np_resonance_integral_U238(S_over_M, temperature_K);

    /* Moderator scattering properties */
    double xi_H = 0.92;  /* hydrogen-dominated (H2O) */
    double Sigma_s_mod = 3.0; /* ~3 cm^-1 for H2O at thermal */

    if (moderator && moderator->n_nuclides > 0) {
        xi_H = np_xi_average_lethargy(1.0); /* H-1 */
        np_macroscopic_xs_t xs_mod;
        np_macro_xs_from_material(moderator, NP_THERMAL_ENERGY, &xs_mod);
        Sigma_s_mod = xs_mod.Sigma_scattering;
    }

    ff_out->p_resonance_escape = np_resonance_escape_prob(
        N_U238, I_eff, xi_H, Sigma_s_mod);

    /* === f: Thermal utilization === */
    /* f = Sigma_a_F / (Sigma_a_F + Sigma_a_M) */
    if (moderator) {
        np_macroscopic_xs_t xs_mod;
        np_macro_xs_from_material(moderator, NP_THERMAL_ENERGY, &xs_mod);
        double Sigma_a_mod = xs_mod.Sigma_absorption;
        double denom = Sigma_a_fuel + Sigma_a_mod;
        if (denom > 0)
            ff_out->f_thermal_utilization = Sigma_a_fuel / denom;
        else
            ff_out->f_thermal_utilization = 1.0;
    } else {
        ff_out->f_thermal_utilization = 1.0; /* no moderator absorption */
    }

    /* === k_inf = eta * epsilon * p * f === */
    ff_out->k_infinity = ff_out->eta_reproduction
                         * ff_out->epsilon_fast_fission
                         * ff_out->p_resonance_escape
                         * ff_out->f_thermal_utilization;
}

/* ================================================================
 * Burnup (Bateman Equations)
 * ================================================================ */

void np_burnup_step(np_burnup_t* state, double dt_days,
                    double flux, double Sigma_f, double Sigma_c_U238)
{
    /* One step of fuel depletion (simplified Bateman).
     *
     * Tracks:
     * - U-235 depletion: dN25/dt = -sigma_a25 * phi * N25
     * - U-238 depletion: dN28/dt = -sigma_a28 * phi * N28
     * - Pu-239 production: dN49/dt = sigma_c28 * phi * N28 - sigma_a49 * phi * N49
     * - Fission product buildup
     *
     * Flux phi in [n/(cm^2*s)], sigma in cm^2.
     *
     * L5: Burnup calculations
     * L7: Nuclear fuel management
     * Ref: Lamarsh §4.7 */
    if (!state || dt_days <= 0.0 || flux <= 0.0) return;

    double dt_s = dt_days * 86400.0;
    double fluence_step = flux * dt_s;

    /* Microscopic cross sections */
    double sigma_a25 = (98.8 + 582.6) * NP_BARN_TO_CM2;  /* capture+fission */
    double sigma_a28 = (2.683 + 0.0000118) * NP_BARN_TO_CM2;
    double sigma_a49 = (269.3 + 748.1) * NP_BARN_TO_CM2;

    /* U-235 burnup */
    double N_U235 = state->U235_kg / 235.0 * NP_AVOGADRO / 1000.0 * 0.001;
    double dN_U235 = -sigma_a25 * flux * N_U235 * dt_s;
    double dU235_kg = dN_U235 * 235.0 / NP_AVOGADRO * 1000.0;
    state->U235_kg += dU235_kg;
    if (state->U235_kg < 0.0) state->U235_kg = 0.0;

    /* U-238 depletion (very slow) */
    double N_U238 = state->U238_kg / 238.0 * NP_AVOGADRO / 1000.0 * 0.001;
    double dN_U238 = -sigma_a28 * flux * N_U238 * dt_s;
    double dU238_kg = dN_U238 * 238.0 / NP_AVOGADRO * 1000.0;
    state->U238_kg += dU238_kg;
    if (state->U238_kg < 0.0) state->U238_kg = 0.0;

    /* Pu-239 production from U-238 capture */
    double sigma_c28 = 2.683 * NP_BARN_TO_CM2; /* U-238 capture */
    double N_Pu239_new = sigma_c28 * flux * N_U238 * dt_s;
    double dPu239_kg = N_Pu239_new * 239.0 / NP_AVOGADRO * 1000.0;
    state->Pu239_kg += dPu239_kg;

    /* Burnup increment: E_fission ~ 200 MeV = 3.2e-11 J */
    double fissions = Sigma_f * flux * dt_s * 0.001; /* per cm^3 */
    double energy_J = fissions * 200.0 * 1e6 * NP_EV_TO_J;
    double energy_MWd = energy_J / (86400.0 * 1e6);
    state->burnup_MWd_per_kgHM += energy_MWd / state->initial_heavy_metal_kg;

    state->fluence += fluence_step;
}

void np_simple_burnup_cycle(double initial_U_kg, double enrichment,
                            double flux, double cycle_days,
                            double n_cycles, double power_MW_per_kg,
                            np_burnup_t* final_state)
{
    /* Simulate a multi-cycle burnup history.
     *
     * Typical PWR cycle:
     * - 18-24 month cycle length
     * - 3 cycles to reach discharge burnup ~50 GWd/tHM
     * - Refueling: 1/3 of core replaced each cycle
     *
     * L7: Multi-cycle fuel management
     * Ref: Lamarsh §4.7 */
    if (!final_state) return;

    memset(final_state, 0, sizeof(*final_state));
    final_state->initial_heavy_metal_kg = initial_U_kg;
    final_state->U235_kg = initial_U_kg * enrichment;
    final_state->U238_kg = initial_U_kg * (1.0 - enrichment);
    final_state->specific_power_MW_per_kg = power_MW_per_kg;

    /* Estimate macroscopic fission XS */
    double N_U = np_atom_density(10.4, 270.0);
    double Sigma_f = N_U * enrichment * 582.6 * NP_BARN_TO_CM2;

    double dt_per_step = 1.0; /* 1-day steps */
    int total_steps = (int)(cycle_days / dt_per_step);

    for (int cycle = 0; cycle < n_cycles; cycle++) {
        for (int step = 0; step < total_steps; step++) {
            np_burnup_step(final_state, dt_per_step, flux, Sigma_f, 0);
        }
    }
}

/* ================================================================
 * PWR Typical Parameters
 * ================================================================ */

void np_pwr_typical_params(double* core_power_MW,
                           double* enrichment_pct,
                           double* burnup_MWd_per_kg,
                           double* k_eff_cold,
                           double* k_eff_hot)
{
    /* Return typical PWR parameters.
     *
     * Based on Westinghouse 4-loop PWR (AP1000-like):
     * - Core thermal power: 3400 MW
     * - Fuel enrichment: 4.5% (avg), 4.95% (max, first core)
     * - Discharge burnup: ~50 GWd/tHM
     * - k_eff cold (20°C, all rods out): ~1.20
     * - k_eff hot full power: ~1.00
     *
     * Ref: Lamarsh §4.6, §8.6 */
    if (core_power_MW)       *core_power_MW = 3400.0;
    if (enrichment_pct)       *enrichment_pct = 4.5;
    if (burnup_MWd_per_kg)    *burnup_MWd_per_kg = 50.0;
    if (k_eff_cold)           *k_eff_cold = 1.20;
    if (k_eff_hot)            *k_eff_hot = 1.00;
}

/* ================================================================
 * Fukushima Scenario Model
 * ================================================================ */

void np_fukushima_scram_scenario(np_kinetics_state_t* state,
                                 const np_delayed_neutron_t* dn,
                                 double Lambda,
                                 int n_steps, double* t_out,
                                 double* P_out, double* rho_out)
{
    /* Simplified Fukushima Unit 1 SCRAM scenario.
     *
     * Sequence:
     * 1. Earthquake at t=0: reactor operating at 100% power
     * 2. Automatic SCRAM at t~1s: control rods insert,
     *    reactivity drops to -5000 pcm over ~3 seconds
     * 3. Power drops to decay heat (~7% initially, ~1% after 1 hour)
     *
     * The accident demonstrated that SCRAM worked correctly —
     * the core became subcritical as designed. The subsequent
     * failure was loss of decay heat removal (station blackout).
     *
     * This is NOT a criticality accident — it''s a cooling failure.
     *
     * L7: Fukushima accident physics
     * Ref: INPO 11-005, "Special Report on Fukushima Daiichi" (2011)
     *
     * @param state Initial state (critical, 100% power)
     * @param dn    Delayed neutron data (U-235)
     * @param Lambda Generation time
     * @param n_steps Number of output steps
     * @param t_out  Output time [s]
     * @param P_out  Output relative power P/P0
     * @param rho_out Output reactivity history [dk/k]
     */
    if (!state || !t_out || !P_out || !rho_out || n_steps <= 0) return;

    double n0 = (state->neutron_density > 0) ? state->neutron_density : 1.0;
    double t_end = 60.0; /* simulate 60 seconds */
    double dt = t_end / n_steps;

    /* SCRAM parameters */
    double rho_scram = -0.05; /* -5000 pcm = 5% dk/k shutdown */
    double tau_scram = 2.0;   /* control rod drop time ~2s */

    for (int i = 0; i < n_steps; i++) {
        double t = i * dt;

        /* Reactivity insertion: SCRAM */
        double rho_t;
        if (t < 5.0) {
            rho_t = rho_scram * (1.0 - exp(-t / tau_scram));
        } else {
            rho_t = rho_scram; /* fully inserted */
        }

        np_point_kinetics_step(state, rho_t, Lambda, dn, dt);

        t_out[i] = t + dt;
        P_out[i] = state->neutron_density / n0;
        rho_out[i] = rho_t;
    }
}
