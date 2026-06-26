/**
 * decay_heat.c -- Decay Heat Calculation (ANS Standard)
 *
 * Implements the ANSI/ANS-5.1 decay heat standard for
 * light water reactors. Decay heat from fission products
 * is the dominant heat source after reactor shutdown and
 * is critical for safety analysis (LOCA, station blackout).
 *
 * Knowledge Levels:
 *   L4: Decay heat physics, fission product decay chains
 *   L5: ANS-5.1 multi-group decay heat model
 *   L6: PWR/BWR post-shutdown cooling requirements
 *   L7: Fukushima accident analysis (station blackout scenario)
 *
 * Reference:
 *   ANSI/ANS-5.1-2014, "Decay Heat Power in Light Water Reactors"
 *   Todreas & Kazimi, Nuclear Systems I, Ch. 2
 */

#include "nuclear_energy.h"
#include "fission.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * L4-L5: ANS-5.1 Decay Heat Model
 *
 * Theorem (Decay Heat After Shutdown):
 *   After reactor shutdown, the decay of fission products
 *   continues to produce heat. The ANS-5.1 standard provides
 *   a semi-empirical model:
 *
 *     P(t) / P_0 = sum_i (alpha_i * t^{-beta_i})
 *
 *   or the more common form for LWRs:
 *
 *     P(t)/P_0 = 0.066 * [t^{-0.2} - (t_0 + t)^{-0.2}]
 *
 *   where t = time after shutdown [s],
 *         t_0 = effective operating time [s]
 *                (accounts for fuel burnup history).
 *
 *   At 1 second after shutdown: P/P_0 ~ 6.6%
 *   At 1 minute:                P/P_0 ~ 2.5%
 *   At 1 hour:                  P/P_0 ~ 1.4%
 *   At 1 day:                   P/P_0 ~ 0.6%
 *   At 1 month:                 P/P_0 ~ 0.15%
 *
 *   This residual heat generates ~200 MWth in a 3000 MWth
 *   reactor immediately after shutdown, requiring continued
 *   cooling. The Fukushima Daiichi accident demonstrated the
 *   critical importance of reliable decay heat removal --
 *   station blackout led to core melt in Units 1-3 within
 *   hours of shutdown due to loss of cooling.
 *
 *   The decay heat consists of contributions from:
 *     - Fission product beta decay (~55%)
 *     - Fission product gamma decay (~45%)
 *     - Actinide decay (minor contribution, <1%)
 *
 * Reference: ANSI/ANS-5.1-2014
 * ================================================================ */

/**
 * ANS-5.1 decay heat fraction using the simple power law form.
 *
 * P(t)/P0 = 0.066 * (t^{-0.2} - (T + t)^{-0.2})
 *
 * where t = cooling time [s], T = operating time [s].
 *
 * @param t_shutdown_s   time since shutdown [s]
 * @param t_operating_s  total operating time before shutdown [s]
 * @return               P(t)/P0 [unitless fraction]
 */
double decay_heat_ans_51_simple(double t_shutdown_s, double t_operating_s) {
    if (t_shutdown_s <= 0.0) return 1.0;
    if (t_operating_s <= 0.0) t_operating_s = 3.1536e7; /* ~1 year default */
    double p = 0.066 * (pow(t_shutdown_s, -0.2)
                        - pow(t_operating_s + t_shutdown_s, -0.2));
    if (p < 0.0) p = 0.0;
    return p;
}

/* ================================================================
 * L5: ANS-5.1 Multi-Group Model
 *
 * The ANS-5.1 standard uses a superposition of 23 exponential
 * decay groups representing different fission product nuclides
 * with half-lives from sub-second to geological time scales.
 *
 * For practical engineering analysis, a reduced model with
 * 11 groups is commonly used:
 *
 *   P(t)/P0 = sum_{i=1}^{11} alpha_i * exp(-lambda_i * t)
 *
 * where alpha_i are group energy fractions and lambda_i
 * are effective decay constants.
 *
 * This multi-group approach captures the transition from
 * short-lived to long-lived fission product decay heat
 * more accurately than the simple power law.
 * ================================================================ */

/* ANS-5.1 11-group decay heat model coefficients for U-235 */
/* alpha_i [MeV/fission], lambda_i [s^-1] */
static const double ans51_alpha[11] = {
    0.0270, 0.0819, 0.0618, 0.1906, 0.1596,
    0.0581, 0.0224, 0.0312, 0.0817, 0.0137, 0.0018
};
static const double ans51_lambda[11] = {
    1.7720, 0.5774, 0.06743, 0.06258, 0.01191,
    0.003445, 0.001169, 3.926e-4, 1.311e-4, 1.484e-5, 5.255e-7
};

/**
 * ANS-5.1 multi-group decay heat evaluation.
 *
 * @param t_shutdown_s  cooling time [s]
 * @param t_operating_s total irradiation time before shutdown [s]
 * @return              P(t)/P0
 */
double decay_heat_ans_51_multigroup(double t_shutdown_s, double t_operating_s) {
    if (t_shutdown_s <= 0.0) return 1.0;
    if (t_operating_s <= 0.0) t_operating_s = 3.1536e7;

    double total = 0.0;
    int i;
    for (i = 0; i < 11; i++) {
        /* Build-up factor for finite irradiation time */
        double buildup = 1.0 - exp(-ans51_lambda[i] * t_operating_s);
        double decay = exp(-ans51_lambda[i] * t_shutdown_s);
        total += ans51_alpha[i] * buildup * decay;
    }

    /* Normalize to recoverable energy per fission (~193 MeV for U-235) */
    double recoverable_energy_mev = fission_energy_recoverable("U-235");
    if (recoverable_energy_mev <= 0.0) return 0.0;
    return total / recoverable_energy_mev;
}

/**
 * Decay heat power in watts.
 *
 * @param nominal_power_W  reactor thermal power before shutdown [W]
 * @param t_shutdown_s     cooling time [s]
 * @param t_operating_s    operating time [s]
 * @return                 decay heat power [W]
 */
double decay_heat_power(double nominal_power_W,
                         double t_shutdown_s, double t_operating_s) {
    double fraction = decay_heat_ans_51_multigroup(t_shutdown_s, t_operating_s);
    return nominal_power_W * fraction;
}

/**
 * Integrated decay energy removed after shutdown [J].
 *
 * This is critical for assessing the required coolant inventory
 * and heat sink capacity during accident scenarios.
 *
 * @param nominal_power_W  reactor power [W]
 * @param t_shutdown_s     cooling time [s]
 * @param t_operating_s    operating time [s]
 * @return                 total decay energy released [J]
 */
double decay_energy_integrated(double nominal_power_W,
                                double t_shutdown_s, double t_operating_s) {
    /* Numerical integration using Simpson's rule */
    int intervals = 1000;
    double dt = t_shutdown_s / intervals;
    double energy = 0.0;
    int i;
    for (i = 0; i < intervals; i++) {
        double t_mid = (i + 0.5) * dt;
        double p_frac = decay_heat_ans_51_multigroup(t_mid, t_operating_s);
        energy += nominal_power_W * p_frac * dt;
    }
    return energy;
}

/**
 * Cooling water requirement for decay heat removal.
 *
 * Q = m_dot * cp * delta_T = P_decay
 * m_dot = P_decay / (cp * delta_T)
 *
 * For a 3000 MWth reactor at 1 hour after shutdown:
 *   P_decay ~ 0.014 * 3000 MW = 42 MW
 *   m_dot = 42e6 W / (4200 J/(kg*K) * 30 K) = 333 kg/s
 *
 * @param decay_power_W    decay heat power [W]
 * @param cp_water         water specific heat [J/(kg*K)]
 * @param delta_T_K        allowed temperature rise [K]
 * @return                 required mass flow rate [kg/s]
 */
double cooling_flow_required(double decay_power_W,
                              double cp_water, double delta_T_K) {
    if (cp_water <= 0.0 || delta_T_K <= 0.0) return 0.0;
    return decay_power_W / (cp_water * delta_T_K);
}

/**
 * Time to boil: estimates the time before coolant reaches saturation
 * in a station blackout scenario (adiabatic heatup).
 *
 * t_boil = (m_coolant * cp * (T_sat - T_initial) +
 *           m_coolant * h_fg * (quality_limit)) / P_decay_avg
 *
 * @param coolant_mass_kg   coolant inventory [kg]
 * @param P_decay_W         decay heat power [W]
 * @param T_initial_K       initial coolant temperature [K]
 * @param T_sat_K           saturation temperature [K]
 * @param cp_water          specific heat [J/(kg*K)]
 * @param h_fg              latent heat of vaporization [J/kg]
 * @return                  time to boil [s]
 */
double time_to_coolant_boil(double coolant_mass_kg, double P_decay_W,
                             double T_initial_K, double T_sat_K,
                             double cp_water, double h_fg) {
    if (P_decay_W <= 0.0 || coolant_mass_kg <= 0.0) return 1e9;
    double sensible_heat = coolant_mass_kg * cp_water * (T_sat_K - T_initial_K);
    double latent_heat = coolant_mass_kg * h_fg * 0.5; /* 50% boil-off */
    return (sensible_heat + latent_heat) / P_decay_W;
}

/* ================================================================
 * L7: Fukushima Scenario Analysis
 *
 * The Fukushima Daiichi accident (March 11, 2011) demonstrated
 * the critical importance of decay heat removal.
 *
 * Unit 1 (460 MWe BWR):
 *   - Scrammed at 14:46 JST
 *   - Station blackout: all AC power lost (tsunami)
 *   - Decay heat at shutdown: ~6% of 1380 MWth = ~83 MWth
 *   - After 1 hour: ~1.5% = ~21 MWth
 *   - Core uncover began: ~3-4 hours after shutdown
 *   - Core damage: ~5-6 hours after shutdown
 *
 * This analysis function estimates core uncover time based
 * on reactor parameters and decay heat.
 *
 * @param thermal_power_MW     reactor thermal power [MW]
 * @param core_coolant_kg      core coolant inventory [kg]
 * @param T_coolant_K          initial coolant temperature [K]
 * @param T_sat_K              saturation temperature [K]
 * @param cp                   coolant specific heat [J/(kg*K)]
 * @param h_fg                 latent heat [J/kg]
 * @return                     estimated time to core uncover [s]
 */
double fukushima_core_uncover_time(
    double thermal_power_MW, double core_coolant_kg,
    double T_coolant_K, double T_sat_K, double cp, double h_fg) {
    /* Average decay heat over first few hours */
    /* Integrate from 0 to t and solve for t where energy = heat capacity */
    double P0_W = thermal_power_MW * 1e6;
    double t_guess = 14400.0;  /* 4 hours initial guess */
    int iter;
    for (iter = 0; iter < 20; iter++) {
        double E_integrated = decay_energy_integrated(P0_W, t_guess, 3.1536e7);
        double heat_capacity = core_coolant_kg
            * (cp * (T_sat_K - T_coolant_K) + h_fg * 0.3);

        if (E_integrated <= 0.0) break;
        double t_new = heat_capacity / (E_integrated / t_guess);
        if (fabs(t_new - t_guess) / (t_guess + 1.0) < 0.01) {
            t_guess = t_new; break;
        }
        t_guess = t_new;
    }
    return t_guess;
}
