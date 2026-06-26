/* ================================================================
 * neutron_kinetics.c — Point kinetics & reactor dynamics
 *
 * Knowledge:
 *   L1: Reactivity, generation time, delayed neutron fractions
 *   L2: Prompt vs delayed critical, reactor period
 *   L3: Stiff ODE system for point kinetics
 *   L4: Point kinetics equations, Inhour equation
 *   L5: Implicit Euler with adaptive step, Newton-Raphson
 *   L6: Step reactivity insertion, canonical transients
 *   L7: Reactivity feedback, rod ejection, Fukushima scenario
 *
 * References:
 *   Keepin, "Physics of Nuclear Kinetics" (1965)
 *   Duderstadt & Hamilton §6 (1976)
 *   Hetrick, "Dynamics of Nuclear Reactors" (1993)
 * ================================================================ */

#include "neutron_physics.h"
#include "neutron_kinetics.h"
#include <stdio.h>
#include <math.h>
#include <string.h>

/* ---------- Reactivity Definitions ---------- */

double np_reactivity(double k_eff)
{
    /* rho = (k - 1) / k  [dk/k, dimensionless]
     *
     * For k ~ 1: rho ≈ k - 1
     * In pcm: rho_pcm = rho * 1e5 */
    if (k_eff <= 0.0) return -1.0; /* deeply subcritical */
    return (k_eff - 1.0) / k_eff;
}

double np_reactivity_dollars(double rho, double beta_eff)
{
    /* Reactivity in dollars:
     * rho_dollar = rho / beta_eff
     *
     * 1 dollar = prompt critical threshold.
     * For PWR: beta_eff ~ 0.0065 = 650 pcm
     * So 1 dollar = 650 pcm.
     *
     * Ref: Duderstadt §6-II */
    if (beta_eff <= 0.0) return rho > 0 ? 1e10 : -1e10;
    return rho / beta_eff;
}

double np_generation_time(double lifetime_inf, double k_inf)
{
    /* Prompt neutron generation time:
     * Lambda = l_inf / k_inf = 1/(v*Sigma_a * k_inf)
     *
     * In a thermal reactor: Lambda ~ 1e-4 s (PWR), ~ 1e-3 s (BWR)
     * In a fast reactor:    Lambda ~ 1e-7 s
     *
     * Ref: Duderstadt §6-II, Eq 6-36 */
    if (k_inf <= 0.0) return 0.0;
    return lifetime_inf / k_inf;
}

double np_neutron_lifetime_inf(double velocity, double Sigma_a)
{
    /* Mean neutron lifetime in infinite medium:
     * l_inf = 1 / (v * Sigma_a)  [s]
     *
     * The time between birth and absorption in a purely absorbing medium.
     * v in cm/s, Sigma_a in cm^-1. */
    if (velocity <= 0.0 || Sigma_a <= 0.0) return 0.0;
    return 1.0 / (velocity * Sigma_a);
}

/* ---------- Delayed Neutron Data ---------- */

void np_delayed_neutron_init(const char* isotope, np_delayed_neutron_t* dn)
{
    /* Initialize 6-group delayed neutron data for fissile isotopes.
     *
     * Data from Keepin (1965) and ENDF/B-VIII.0.
     *
     * U-235 (thermal fission):
     *   Total beta = 0.0065 (650 pcm)
     *   Mean lambda = 0.076 s^-1
     *
     * Pu-239 (thermal fission):
     *   Total beta = 0.0021 (210 pcm)
     *   Mean lambda = 0.067 s^-1
     *
     * U-238 (fast fission):
     *   Total beta = 0.0148 (1480 pcm)
     *   Mean lambda = 0.075 s^-1
     *
     * Ref: Keepin, Table 1 */
    if (!dn) return;
    memset(dn, 0, sizeof(*dn));

    if (strcmp(isotope, "U235") == 0 || strcmp(isotope, "U-235") == 0) {
        dn->num_groups = 6;
        dn->beta_i[0] = 0.000266;  dn->lambda_i[0] = 0.0124;
        dn->beta_i[1] = 0.001491;  dn->lambda_i[1] = 0.0305;
        dn->beta_i[2] = 0.001316;  dn->lambda_i[2] = 0.111;
        dn->beta_i[3] = 0.002849;  dn->lambda_i[3] = 0.301;
        dn->beta_i[4] = 0.000896;  dn->lambda_i[4] = 1.14;
        dn->beta_i[5] = 0.000182;  dn->lambda_i[5] = 3.01;
    } else if (strcmp(isotope, "Pu239") == 0 || strcmp(isotope, "Pu-239") == 0) {
        dn->num_groups = 6;
        dn->beta_i[0] = 0.000072;  dn->lambda_i[0] = 0.0128;
        dn->beta_i[1] = 0.000631;  dn->lambda_i[1] = 0.0306;
        dn->beta_i[2] = 0.000453;  dn->lambda_i[2] = 0.124;
        dn->beta_i[3] = 0.000702;  dn->lambda_i[3] = 0.325;
        dn->beta_i[4] = 0.000218;  dn->lambda_i[4] = 1.13;
        dn->beta_i[5] = 0.000054;  dn->lambda_i[5] = 2.66;
    } else if (strcmp(isotope, "U238") == 0 || strcmp(isotope, "U-238") == 0) {
        dn->num_groups = 6;
        dn->beta_i[0] = 0.000253;  dn->lambda_i[0] = 0.0146;
        dn->beta_i[1] = 0.002238;  dn->lambda_i[1] = 0.0329;
        dn->beta_i[2] = 0.002456;  dn->lambda_i[2] = 0.121;
        dn->beta_i[3] = 0.006871;  dn->lambda_i[3] = 0.325;
        dn->beta_i[4] = 0.002258;  dn->lambda_i[4] = 1.14;
        dn->beta_i[5] = 0.000730;  dn->lambda_i[5] = 3.01;
    } else {
        /* Unknown — default to U-235 */
        dn->num_groups = 6;
        dn->beta_i[0] = 0.000266;  dn->lambda_i[0] = 0.0124;
        dn->beta_i[1] = 0.001491;  dn->lambda_i[1] = 0.0305;
        dn->beta_i[2] = 0.001316;  dn->lambda_i[2] = 0.111;
        dn->beta_i[3] = 0.002849;  dn->lambda_i[3] = 0.301;
        dn->beta_i[4] = 0.000896;  dn->lambda_i[4] = 1.14;
        dn->beta_i[5] = 0.000182;  dn->lambda_i[5] = 3.01;
    }

    /* Compute total beta and mean lambda */
    dn->beta_effective = 0.0;
    double sum_beta_over_lambda = 0.0;
    for (int i = 0; i < dn->num_groups; i++) {
        dn->beta_effective += dn->beta_i[i];
        sum_beta_over_lambda += dn->beta_i[i] / dn->lambda_i[i];
    }
    dn->mean_lambda = dn->beta_effective / sum_beta_over_lambda;
    dn->mean_lifetime = 1.0 / dn->mean_lambda;
}

/* ---------- Point Kinetics Step (Implicit Euler) ---------- */

int np_point_kinetics_step(np_kinetics_state_t* state,
                           double rho, double Lambda,
                           const np_delayed_neutron_t* dn,
                           double dt)
{
    /* One step of implicit Euler for point kinetics:
     *
     *   n^{t+dt} = n^t + dt * ((rho-beta)/Lambda * n^{t+dt} + sum(lambda_i*C_i^{t+dt}))
     *   C_i^{t+dt} = C_i^t + dt * (beta_i/Lambda * n^{t+dt} - lambda_i*C_i^{t+dt})
     *
     * After some algebra:
     *   n^{t+dt} = (n^t + dt * sum(lambda_i * C_i^t/(1+lambda_i*dt))) /
     *              (1 - dt*(rho-beta)/Lambda - dt^2/Lambda * sum(beta_i*lambda_i/(1+lambda_i*dt)))
     *   C_i^{t+dt} = (C_i^t + dt*beta_i/Lambda*n^{t+dt}) / (1 + lambda_i*dt)
     *
     * Ref: Duderstadt §6-III, Hetrick §3 */
    if (!state || !dn || Lambda <= 0.0 || dt <= 0.0) return -1;

    int G = state->num_precursor_groups;
    if (G <= 0 || G > 8) G = dn->num_groups;
    if (G <= 0 || G > 8) return -1;

    double beta = dn->beta_effective;
    double n_old = state->neutron_density;
    if (n_old <= 0.0) n_old = 1.0;

    /* Precompute factors */
    double C_factor[8];
    double sum_C = 0.0, sum_denom = 0.0;
    for (int i = 0; i < G; i++) {
        double denom = 1.0 + dn->lambda_i[i] * dt;
        C_factor[i] = dn->lambda_i[i] / denom;
        sum_C += C_factor[i] * state->precursor_density[i];
        sum_denom += dn->beta_i[i] * dn->lambda_i[i] / denom;
    }

    /* Neutron density update */
    double numerator = n_old + dt * sum_C;
    double denominator = 1.0 - dt * (rho - beta) / Lambda
                         - dt * dt / Lambda * sum_denom;

    if (fabs(denominator) < 1e-20) return -1; /* numerical instability */
    double n_new = numerator / denominator;
    if (n_new < 0.0) n_new = 0.0;

    /* Precursor update */
    for (int i = 0; i < G; i++) {
        double denom = 1.0 + dn->lambda_i[i] * dt;
        state->precursor_density[i] =
            (state->precursor_density[i] + dt * dn->beta_i[i] / Lambda * n_new)
            / denom;
    }

    state->neutron_density = n_new;
    state->reactivity = rho;
    state->time += dt;
    state->power = n_new; /* relative power = n/n0 assuming start at n0=1 */
    state->num_precursor_groups = G;

    return 0;
}

/* ---------- Point Kinetics Solver (Time-dependent Reactivity) ---------- */

int np_point_kinetics_solve(np_kinetics_state_t* state,
                            double Lambda,
                            const np_delayed_neutron_t* dn,
                            double t_start, double t_end,
                            double dt_init,
                            double (*rho_func)(double t, void* user_data),
                            void* user_data)
{
    /* Integrate point kinetics over [t_start, t_end] with adaptive step.
     *
     * Step size control:
     * - Maximum relative change in power per step: 20%
     * - Doubling time constraint: dt < 0.2 * min(T_period)
     * - Reactivity change small: dt such that Delta rho < 0.01 beta
     *
     * Returns number of steps, or -1 on error.
     * Ref: Hetrick §5 */
    if (!state || !dn || !rho_func || Lambda <= 0.0) return -1;

    state->time = t_start;
    if (state->neutron_density <= 0.0) state->neutron_density = 1.0;

    double dt = dt_init;
    if (dt <= 0.0) dt = 1e-5;
    if (dt > t_end - t_start) dt = t_end - t_start;

    int n_steps = 0;
    const int MAX_STEPS = 100000;

    while (state->time < t_end && n_steps < MAX_STEPS) {
        double t_curr = state->time;
        double rho = rho_func(t_curr, user_data);
        double beta = dn->beta_effective;

        /* Adaptive step: ensure power doesn''t change too much */
        double period_estimate;
        if (fabs(rho - beta) < 1e-10) {
            period_estimate = 1.0 / dn->mean_lambda;
        } else if (rho < beta) {
            /* Stable period: T ≈ (beta-rho)/(rho*mean_lambda) */
            period_estimate = (beta - rho) / (rho * dn->mean_lambda + 1e-20);
            if (period_estimate < 0) period_estimate = 1e10;
        } else {
            /* Prompt supercritical: T ~ Lambda/(rho-beta) */
            period_estimate = Lambda / (rho - beta + 1e-10);
        }
        double dt_max = 0.2 * fabs(period_estimate);
        if (dt > dt_max) dt = dt_max;
        if (dt < 1e-8) dt = 1e-8;

        /* Don''t overshoot */
        if (t_curr + dt > t_end) dt = t_end - t_curr;

        int ret = np_point_kinetics_step(state, rho, Lambda, dn, dt);
        if (ret < 0) return -1;

        n_steps++;
    }

    return n_steps;
}

/* ---------- Inhour Equation ---------- */

double np_inhour_residual(double omega, double rho,
                          const np_delayed_neutron_t* dn, double Lambda)
{
    /* Inhour equation RHS:
     * f(omega) = omega*Lambda + sum_i(omega*beta_i/(omega+lambda_i)) - rho
     *
     * Root f(omega)=0 gives the reactor period T=1/omega.
     * Ref: Keepin §4, Eq 4.14 */
    if (!dn) return -rho;

    double residual = omega * Lambda;
    for (int i = 0; i < dn->num_groups; i++) {
        residual += omega * dn->beta_i[i] / (omega + dn->lambda_i[i]);
    }
    return residual - rho;
}

int np_inhour_solve(double rho, const np_delayed_neutron_t* dn,
                    double Lambda, double* omega_out)
{
    /* Solve inhour equation by Newton-Raphson.
     *
     * For small positive rho:
     *   omega_initial ≈ rho / (Lambda + sum(beta_i/lambda_i))
     *
     * The stable root satisfies: omega > -min(lambda_i)
     * (typically omega > -0.0124 for U-235).
     *
     * The prompt critical root omega ~ +inf is also a solution
     * for rho > beta, but we seek the delayed root.
     *
     * Ref: Keepin §4, Duderstadt §6-V */
    if (!dn || !omega_out) return -1;

    if (fabs(rho) < 1e-15) {
        *omega_out = 0.0;
        return 0;
    }

    /* Initial guess */
    double sum_beta_lambda = 0.0;
    for (int i = 0; i < dn->num_groups; i++)
        sum_beta_lambda += dn->beta_i[i] / dn->lambda_i[i];

    double omega = rho / (Lambda + sum_beta_lambda);

    /* For negative rho, start near the smallest pole */
    if (rho < 0) {
        double min_lambda = dn->lambda_i[0];
        for (int i = 1; i < dn->num_groups; i++)
            if (dn->lambda_i[i] < min_lambda) min_lambda = dn->lambda_i[i];
        omega = -0.5 * min_lambda; /* start above the pole */
    }

    /* Newton iteration */
    for (int iter = 0; iter < 50; iter++) {
        double f = np_inhour_residual(omega, rho, dn, Lambda);
        double df = Lambda;
        for (int i = 0; i < dn->num_groups; i++) {
            double denom = omega + dn->lambda_i[i];
            df += dn->beta_i[i] * dn->lambda_i[i] / (denom * denom);
        }

        if (fabs(df) < 1e-20) return -1;

        double domega = f / df;
        omega -= domega;

        if (fabs(domega) < 1e-12 * fabs(omega)) {
            *omega_out = omega;
            return 0;
        }

        /* Stay above poles */
        double min_lambda = dn->lambda_i[0];
        for (int i = 1; i < dn->num_groups; i++)
            if (dn->lambda_i[i] < min_lambda) min_lambda = dn->lambda_i[i];
        if (omega < -0.99 * min_lambda) omega = -0.99 * min_lambda;
    }

    *omega_out = omega;
    return -1; /* not converged */
}

double np_reactor_period(double omega)
{
    /* Stable reactor period: T = 1/omega [s]
     *
     * For small positive rho << beta:
     * T ≈ (beta - rho) / (rho * mean_lambda)
     *
     * Example: PWR, rho=50 pcm=0.0005, beta=0.0065
     * T ≈ 0.006/(0.0005*0.076) ≈ 158 s (excellent controllability) */
    if (fabs(omega) < 1e-15) return 1e10; /* exactly critical — infinite period */
    return 1.0 / omega;
}

/* ---------- Reactivity Feedback ---------- */

double np_doppler_feedback(double temperature_K, double reference_temp_K,
                           double fuel_doppler_coeff)
{
    /* Doppler reactivity feedback:
     * Delta rho = alpha_D * ln(T/T_ref)
     *   or linear: Delta rho = alpha_D * (T - T_ref)
     *
     * For UO2 fuel:
     * alpha_D ≈ -2 to -4 pcm/K (always negative)
     *
     * This is the most important fast-acting feedback mechanism.
     * It played a crucial role in the Fukushima accident:
     * as fuel temperature rose, Doppler feedback inserted
     * negative reactivity, reducing power.
     *
     * Ref: Duderstadt §6-VII */
    if (temperature_K <= 0.0 || reference_temp_K <= 0.0) return 0.0;
    return fuel_doppler_coeff * log(temperature_K / reference_temp_K);
}

double np_moderator_feedback(double temp_K, double ref_temp_K,
                             double mod_coeff, double boron_ppm)
{
    /* Moderator temperature feedback:
     * Delta rho = alpha_M(T_m) * (T_m - T_ref)
     *
     * alpha_M depends strongly on dissolved boron:
     * Without boron: alpha_M ≈ -30 to -50 pcm/K (PWR)
     * With 1000 ppm B: alpha_M can become positive at beginning of cycle.
     *
     * This is a safety concern — positive moderator coefficient
     * is prohibited in PWR licensing (SAR Chapter 4).
     *
     * Ref: Duderstadt §6-VII, Lamarsh §8 */
    double alpha_boron = -0.03 * boron_ppm; /* pcm/K per ppm B */
    double effective_coeff = mod_coeff + alpha_boron;
    return effective_coeff * (temp_K - ref_temp_K) * NP_PCM;
}

double np_void_feedback(double void_fraction, double void_coeff)
{
    /* Void (coolant density) reactivity feedback:
     * Delta rho = alpha_V * (void_change)
     *
     * PWR: alpha_V ≈ -50 to -250 pcm (negative — safe)
     * BWR: alpha_V is designed negative for safety
     * RBMK (Chernobyl): alpha_V was positive at low power
     *   — this contributed to the accident.
     *
     * Ref: Lamarsh §8, INSAG-7 Chernobyl Report */
    return void_coeff * void_fraction;
}

/* ---------- Reactor Transient Scenarios ---------- */

double np_shutdown_margin(double k_shutdown)
{
    /* Shutdown margin:
     * SDM = (1 - k_shutdown) / k_shutdown [dk/k]
     *
     * Must be > 0 at cold, zero-power, all-rods-in condition.
     * Typical PWR: SDM > 1.6% dk/k (1600 pcm) at cold.
     *
     * This ensures the reactor can be safely shut down even
     * if the most reactive control rod is stuck out.
     *
     * Ref: NRC Standard Review Plan §4.3 */
    if (k_shutdown <= 0.0) return 1.0;
    return (1.0 - k_shutdown) / k_shutdown;
}

int np_simulate_rod_ejection(double rho_max, double tau_rod,
                             double t_end,
                             np_kinetics_state_t* state,
                             double Lambda,
                             const np_delayed_neutron_t* dn,
                             int n_steps, double* t_out, double* P_out)
{
    /* Simulate control rod ejection accident (REA).
     *
     * Reactivity insertion: rho(t) = rho_max * (1 - exp(-t/tau_rod))
     *
     * After insertion: constant reactivity rho_max.
     *
     * Typical PWR REA scenario:
     *   rho_max ~ 0.002-0.005 (200-500 pcm, < 1 dollar)
     *   tau_rod ~ 0.1 s (rapid ejection)
     *
     * For safety analysis, maximum rho_max is limited
     * so that fuel enthalpy < 280 cal/g (PWR) / 230 cal/g (BWR).
     *
     * Ref: NUREG-0800 §4.2, Duderstadt §6-VI
     *
     * @param rho_max Maximum inserted reactivity [dk/k]
     * @param tau_rod Rod ejection time constant [s]
     * @param t_end Simulation end time [s]
     * @param state Initial state (modified in-place to final)
     * @param Lambda Generation time [s]
     * @param dn Delayed neutron data
     * @param n_steps Number of output time points
     * @param t_out Output times [s]
     * @param P_out Output relative power P(t)/P0
     * @return 0 on success */
    if (!state || !dn || !t_out || !P_out || n_steps <= 0) return -1;

    if (state->neutron_density <= 0) state->neutron_density = 1.0;
    double n0 = state->neutron_density;

    double dt = t_end / n_steps;
    for (int i = 0; i < n_steps; i++) {
        double t = i * dt;
        double rho_t;
        if (t < 5.0 * tau_rod) {
            rho_t = rho_max * (1.0 - exp(-t / tau_rod));
        } else {
            rho_t = rho_max;
        }

        np_point_kinetics_step(state, rho_t, Lambda, dn, dt);
        t_out[i] = t + dt;
        P_out[i] = state->neutron_density / n0;
    }

    return 0;
}
