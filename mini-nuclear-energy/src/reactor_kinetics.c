/**
 * reactor_kinetics.c -- Point Reactor Kinetics Implementation
 *
 * Implements the point reactor kinetics equations with six delayed
 * neutron precursor groups, the Inhour equation, prompt jump
 * analysis, and numerical integration using Runge-Kutta 4.
 *
 * Knowledge Levels:
 *   L4: Point kinetics ODE system (Nordheim-Fuchs model)
 *   L5: RK4 numerical integration for stiff ODE systems
 *   L6: Step reactivity transients, reactor scram, startup
 *
 * Reference:
 *   Henry (1975), Nuclear Reactor Analysis, Ch. 5
 *   Hetrick (1993), Dynamics of Nuclear Reactors
 *   Keepin (1965), Physics of Nuclear Kinetics
 */

#include "nuclear_energy.h"
#include "reactor_kinetics.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>

/* ================================================================
 * L4: Reactivity Unit Conversions
 *
 * Theorem (Reactivity Units):
 *   Reactivity rho = (k - 1)/k is measured in three common units:
 *
 *   1. Absolute: rho [dk/k], dimensionless
 *   2. Dollar ($): rho_dollar = rho / beta
 *      Named after the reactivity unit introduced by Fermi.
 *      1$ = beta, the prompt-critical threshold.
 *   3. pcm (per cent mille): rho_pcm = rho * 1e5
 *      1 pcm = 1e-5 dk/k, commonly used for small reactivity
 *      changes (e.g., control rod movement).
 *
 *   Prompt criticality occurs at rho >= beta (i.e., >= 1$ or
 *   >= 650 pcm for U-235 fueled thermal reactors).
 * ================================================================ */

double reactivity_to_dollars(double rho_abs, double beta_total) {
    if (beta_total <= 0.0) return 0.0;
    return rho_abs / beta_total;
}

double reactivity_from_dollars(double rho_dollars, double beta_total) {
    return rho_dollars * beta_total;
}

double reactivity_to_pcm(double rho_abs) {
    return rho_abs * 1e5;
}

double reactivity_from_pcm(double rho_pcm) {
    return rho_pcm * 1e-5;
}

/* ================================================================
 * L4: Delayed Neutron Data
 *
 * Theorem (Delayed Neutron Precursors):
 *   Delayed neutrons arise from the beta decay of neutron-rich
 *   fission product nuclides (precursors) with half-lives ranging
 *   from 0.23 s to 55.7 s. These are grouped into six effective
 *   groups for U-235:
 *
 *   Group   beta_i     lambda_i [s^-1]   T_1/2 [s]   Precursor
 *   ------  --------   ---------------   ----------   ---------
 *   1       0.000215   0.0124            55.7         Br-87
 *   2       0.001424   0.0305            22.7         I-137
 *   3       0.001274   0.111              6.22        Br-88
 *   4       0.002568   0.301              2.30        Rb-93
 *   5       0.000748   1.14               0.610       I-138
 *   6       0.000273   3.01               0.230       Br-89
 *   ------  --------   ---------------   ----------   ---------
 *   Total   0.006502
 *
 *   Without delayed neutrons, reactor control would be impossible
 *   because the prompt neutron lifetime (~1e-4 s in thermal
 *   reactors) would lead to uncontrollably fast power excursions.
 *   Delayed neutrons extend the effective neutron lifetime to
 *   ~0.1 s, making mechanical control feasible.
 *
 * Reference: Keepin (1965), Phys. Rev. 107, 1044-1049
 * ================================================================ */

double delayed_neutron_data(const char *isotope,
                             double beta[6], double lambda[6]) {
    if (!beta || !lambda) return 0.0;
    if (!isotope || strcmp(isotope, "U-235") == 0) {
        beta[0] = NE_BETA_1; beta[1] = NE_BETA_2;
        beta[2] = NE_BETA_3; beta[3] = NE_BETA_4;
        beta[4] = NE_BETA_5; beta[5] = NE_BETA_6;
        lambda[0] = NE_LAMBDA_1; lambda[1] = NE_LAMBDA_2;
        lambda[2] = NE_LAMBDA_3; lambda[3] = NE_LAMBDA_4;
        lambda[4] = NE_LAMBDA_5; lambda[5] = NE_LAMBDA_6;
        return NE_BETA_TOTAL;
    } else if (strcmp(isotope, "Pu-239") == 0) {
        /* Pu-239 delayed neutron data */
        double b[6] = {0.000080, 0.000560, 0.000440,
                       0.000690, 0.000210, 0.000080};
        double l[6] = {0.0129, 0.0311, 0.134, 0.331, 1.26, 3.21};
        double total = 0.00206;
        int i;
        for (i = 0; i < 6; i++) { beta[i] = b[i]; lambda[i] = l[i]; }
        return total;
    } else if (strcmp(isotope, "U-233") == 0) {
        double b[6] = {0.000224, 0.000776, 0.000656,
                       0.001474, 0.000742, 0.000220};
        double l[6] = {0.0126, 0.0334, 0.131, 0.302, 1.27, 3.13};
        double total = 0.004092;
        int i;
        for (i = 0; i < 6; i++) { beta[i] = b[i]; lambda[i] = l[i]; }
        return total;
    } else {
        /* Default: U-235 */
        beta[0] = NE_BETA_1; beta[1] = NE_BETA_2;
        beta[2] = NE_BETA_3; beta[3] = NE_BETA_4;
        beta[4] = NE_BETA_5; beta[5] = NE_BETA_6;
        lambda[0] = NE_LAMBDA_1; lambda[1] = NE_LAMBDA_2;
        lambda[2] = NE_LAMBDA_3; lambda[3] = NE_LAMBDA_4;
        lambda[4] = NE_LAMBDA_5; lambda[5] = NE_LAMBDA_6;
        return NE_BETA_TOTAL;
    }
}

double prompt_generation_time(const char *reactor_type) {
    if (!reactor_type) return NE_PROMPT_LIFETIME_THERMAL;
    if (strcmp(reactor_type, "fast") == 0 ||
        strcmp(reactor_type, "SFR") == 0)
        return NE_PROMPT_LIFETIME_FAST;
    return NE_PROMPT_LIFETIME_THERMAL;
}

/* ================================================================
 * L4: Point Kinetics ODE System
 *
 * Theorem (Point Reactor Kinetics Equations):
 *   The neutron balance and precursor balance in a point reactor
 *   (spatially homogeneous) are governed by:
 *
 *     dP/dt = ((rho - beta)/Lambda) * P + sum_i(lambda_i * C_i) + S
 *
 *     dC_i/dt = (beta_i / Lambda) * P - lambda_i * C_i    (i = 1..6)
 *
 *   where:
 *     P      = reactor power [W] (proportional to neutron density)
 *     rho    = reactivity = (k-1)/k
 *     beta_i = delayed neutron fraction for group i
 *     beta   = sum_i(beta_i) = total delayed fraction
 *     Lambda = prompt neutron generation time [s]
 *     lambda_i = precursor decay constant [s^-1]
 *     C_i    = precursor concentration (in power-equivalent units)
 *     S      = external neutron source [W/s]
 *
 *   Equilibrium condition (d/dt = 0, S = 0):
 *     rho = 0 (critical reactor), P = constant
 *     C_i = (beta_i/lambda_i) * P / Lambda   (steady-state precursors)
 *
 *   This system exhibits stiffness due to the wide range of
 *   time scales: Lambda ~ 1e-4 s vs 1/lambda_i ~ 0.3-56 s.
 * ================================================================ */

void point_kinetics_derivatives(const ReactorState *state,
                                 double *dP_dt, double dC_dt[6]) {
    if (!state || !dP_dt || !dC_dt) return;
    double rho = state->reactivity;
    double beta = state->beta_total;
    double Lambda = state->prompt_lifetime;
    double P = state->power;
    int i;

    /* Source term from delayed precursors */
    double source_prec = 0.0;
    for (i = 0; i < 6; i++) {
        source_prec += state->precursors.lambda[i] * state->precursors.C[i];
    }

    /* Neutron balance: dP/dt = ((rho-beta)/Lambda)*P + sum(lambda_i*C_i) + S */
    *dP_dt = ((rho - beta) / Lambda) * P + source_prec + state->source;

    /* Precursor balance */
    for (i = 0; i < 6; i++) {
        dC_dt[i] = (state->precursors.beta[i] / Lambda) * P
                   - state->precursors.lambda[i] * state->precursors.C[i];
    }
}

/* ================================================================
 * L5: RK4 Step for Point Kinetics
 *
 * Theorem (Classical Runge-Kutta 4th Order):
 *   For the ODE system dy/dt = f(t, y), the RK4 method advances
 *   from t_n to t_{n+1} = t_n + h via:
 *
 *     k1 = h * f(t_n, y_n)
 *     k2 = h * f(t_n + h/2, y_n + k1/2)
 *     k3 = h * f(t_n + h/2, y_n + k2/2)
 *     k4 = h * f(t_n + h, y_n + k3)
 *     y_{n+1} = y_n + (k1 + 2*k2 + 2*k3 + k4)/6
 *
 *   Local truncation error: O(h^5)
 *   Global error: O(h^4)
 *
 *   For reactor transients, adaptive time stepping is often
 *   required due to stiffness. This implementation uses fixed
 *   step size suitable for transients slower than prompt jump.
 * ================================================================ */

/**
 * Compute the full state derivative vector for RK4.
 * State vector layout: [0]=P, [1..6]=C_i
 */
static void pk_state_derivative(const ReactorState *state,
                                 double *dydt) {
    double dP_dt, dC_dt[6];
    int i;
    point_kinetics_derivatives(state, &dP_dt, dC_dt);
    dydt[0] = dP_dt;
    for (i = 0; i < 6; i++) dydt[1 + i] = dC_dt[i];
}

static void pk_state_from_vec(ReactorState *state, const double *y) {
    state->power = y[0];
    int i;
    for (i = 0; i < 6; i++) state->precursors.C[i] = y[1 + i];
    state->precursors.total = 0.0;
    for (i = 0; i < 6; i++)
        state->precursors.total += state->precursors.C[i];
}

static void pk_state_to_vec(const ReactorState *state, double *y) {
    y[0] = state->power;
    int i;
    for (i = 0; i < 6; i++) y[1 + i] = state->precursors.C[i];
}

void point_kinetics_rk4_step(ReactorState *state, double dt) {
    if (!state || dt <= 0.0) return;
    double y[7], y_temp[7], k1[7], k2[7], k3[7], k4[7];
    ReactorState stemp;
    int i;

    pk_state_to_vec(state, y);

    /* k1 */
    pk_state_derivative(state, k1);

    /* k2 */
    stemp = *state;
    pk_state_from_vec(&stemp, y);
    for (i = 0; i < 7; i++)
        y_temp[i] = y[i] + 0.5 * dt * k1[i];
    pk_state_from_vec(&stemp, y_temp);
    /* Need to compute derivative with stemp having updated power+precursors */
    pk_state_derivative(&stemp, k2);

    /* k3 */
    for (i = 0; i < 7; i++)
        y_temp[i] = y[i] + 0.5 * dt * k2[i];
    pk_state_from_vec(&stemp, y_temp);
    pk_state_derivative(&stemp, k3);

    /* k4 */
    for (i = 0; i < 7; i++)
        y_temp[i] = y[i] + dt * k3[i];
    pk_state_from_vec(&stemp, y_temp);
    pk_state_derivative(&stemp, k4);

    /* Update */
    for (i = 0; i < 7; i++)
        y[i] += (dt / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);

    pk_state_from_vec(state, y);
    state->time += dt;
}

/* ================================================================
 * L5-L6: Reactor Transient Simulation
 *
 * Simulates reactor power evolution under time-varying reactivity.
 * The user provides a function reactivity(t, user_data) that
 * returns rho at each time.
 *
 * Typical transients include:
 *   - Step insertion: rho goes from 0 to rho_0 at t=0
 *   - Ramp insertion: rho(t) = rho_dot * t
 *   - Control rod withdrawal: rho(t) = rho_max * (1 - exp(-t/tau))
 *   - Reactor scram: rho suddenly goes strongly negative
 *
 * The RK4 solver manages numerical integration while adapting
 * to the stiffness of the ODE system.
 * ================================================================ */

void point_kinetics_simulate(
    ReactorState *state, double total_time, double dt,
    double (*reactivity_func)(double t, void *user_data),
    void *user_data) {
    if (!state || !reactivity_func || total_time <= 0.0 || dt <= 0.0)
        return;

    double t = state->time;
    double t_end = t + total_time;
    while (t < t_end) {
        double step = dt;
        if (t + step > t_end) step = t_end - t;
        state->reactivity = reactivity_func(t, user_data);
        point_kinetics_rk4_step(state, step);
        t = state->time;
    }
}

int point_kinetics_record_trajectory(
    ReactorState *state, double total_time, double dt,
    double (*reactivity_func)(double t, void *user_data),
    void *user_data,
    double *time_out, double *power_out, int max_steps) {
    if (!state || !reactivity_func || !time_out || !power_out)
        return 0;

    double t = state->time;
    double t_end = t + total_time;
    int step_count = 0;

    while (t < t_end && step_count < max_steps) {
        double step = dt;
        if (t + step > t_end) step = t_end - t;

        state->reactivity = reactivity_func(t, user_data);
        point_kinetics_rk4_step(state, step);

        time_out[step_count] = state->time;
        power_out[step_count] = state->power;
        step_count++;
        t = state->time;
    }
    return step_count;
}

/* ================================================================
 * L4: Inhour Equation
 *
 * Theorem (Inhour Equation):
 *   Relates the reactivity rho to the stable reactor period T
 *   (e-folding time of the asymptotic power increase/decrease):
 *
 *     rho = (l/T)/(1 + l/T) + (1/(1 + l/T)) * sum_i(beta_i/(1 + lambda_i*T))
 *
 *   where l = prompt neutron lifetime, T = stable period [s],
 *   beta_i = delayed neutron fraction of group i,
 *   lambda_i = precursor decay constant [s^-1].
 *
 *   For large positive periods (T >> l): rho ~ sum_i(beta_i/(1 + lambda_i*T))
 *   For prompt-critical (T -> 0): rho -> beta (the prompt-critical limit)
 *
 *   Historical note: The name "inhour" comes from "inverse hour",
 *   a unit of reactivity equal to that required to make the reactor
 *   period equal to 1 hour (3600 s). 1 inhour ~ 2.4 pcm for a
 *   typical U-235 fueled thermal reactor.
 * ================================================================ */

double inhour_equation_rho(double period_T, double prompt_life,
                            const double beta[6], const double lambda[6]) {
    if (period_T <= 0.0 || prompt_life <= 0.0 || !beta || !lambda)
        return 0.0;
    double l = prompt_life;
    double T = period_T;
    double denom = 1.0 + l / T;
    double sum_prec = 0.0;
    int i;
    for (i = 0; i < 6; i++) {
        sum_prec += beta[i] / (1.0 + lambda[i] * T);
    }
    return (l / T) / denom + (1.0 / denom) * sum_prec;
}

/* ================================================================
 * L5: Inhour Equation Solver (Newton-Raphson)
 *
 * Theorem (Newton-Raphson Method):
 *   For an equation f(x) = 0, the Newton-Raphson iteration is:
 *     x_{n+1} = x_n - f(x_n) / f'(x_n)
 *
 *   Applied to the inhour equation:
 *     f(T) = inhour_equation_rho(T) - rho_target = 0
 *
 *   The derivative f'(T) is computed numerically using central
 *   finite differences:
 *     f'(T) ~ (f(T + h) - f(T - h)) / (2*h)
 *   with h = 1e-4 * T.
 *
 *   Initial guess: For small positive rho, T ~ l / (rho * beta)
 *                   For rho < beta, T > 0 (sub-prompt-critical)
 * ================================================================ */

double inhour_solve_period(double rho, double prompt_life,
                            const double beta[6], const double lambda[6]) {
    if (!beta || !lambda || prompt_life <= 0.0) return 1.0;

    /* Sum of delayed groups */
    double beta_sum = 0.0;
    int i;
    for (i = 0; i < 6; i++) beta_sum += beta[i];

    if (fabs(rho) < 1e-12) return 1e9;  /* critical: infinite period */

    /* Initial guess based on prompt jump approximation */
    double T;
    if (rho > 0.0) {
        /* Positive reactivity */
        if (rho >= beta_sum) return 1e-6;  /* prompt critical: near-zero period */
        /* Approximate: T ~ (beta - rho) / (rho * lambda_avg) */
        double lambda_avg = 0.0;
        double wsum = 0.0;
        for (i = 0; i < 6; i++) {
            lambda_avg += beta[i] / lambda[i];
            wsum += beta[i];
        }
        lambda_avg = wsum / lambda_avg;  /* harmonic mean weighted by beta */
        T = (beta_sum - rho) / (rho * lambda_avg);
        if (T < 1e-4) T = 1e-4;
    } else {
        /* Negative reactivity */
        T = -1.0 / rho * prompt_life;
        if (T < 1e-4) T = 1e-4;
    }

    /* Newton-Raphson iteration */
    int iter;
    for (iter = 0; iter < 50; iter++) {
        double f_T = inhour_equation_rho(T, prompt_life, beta, lambda) - rho;
        double h = 1e-4 * T;
        if (h < 1e-8) h = 1e-8;
        double f_plus = inhour_equation_rho(T + h, prompt_life, beta, lambda) - rho;
        double f_minus = inhour_equation_rho(T - h, prompt_life, beta, lambda) - rho;
        double df_dT = (f_plus - f_minus) / (2.0 * h);

        if (fabs(df_dT) < 1e-15) break;

        double dT = f_T / df_dT;
        T -= dT;
        if (T < 1e-8) { T = 1e-8; break; }
        if (fabs(dT / T) < 1e-8) break;
    }
    return T;
}

/* ================================================================
 * L6: Prompt Jump Analysis
 *
 * Theorem (Prompt Jump Approximation):
 *   When a step reactivity rho < beta is inserted into a
 *   critical reactor, the power undergoes an instantaneous
 *   "prompt jump" followed by a slow asymptotic change:
 *
 *     P_after / P_before = beta / (beta - rho)
 *
 *   This follows from the fact that the prompt neutron lifetime
 *   is much shorter than the delayed neutron precursor half-lives.
 *   The prompt neutrons adjust quasi-instantaneously, while the
 *   delayed precursors evolve on their natural time scales.
 *
 *   For rho = 0.5$ (half of prompt-critical):
 *     P_after / P_before = 1 / (1 - 0.5) = 2.0   (power doubles)
 *
 *   For rho = 0.9$:
 *     P_after / P_before = 1 / (1 - 0.9) = 10.0  (power x10)
 *
 *   For rho >= beta (>= 1$): prompt-critical, power increases
 *   on the prompt neutron time scale (~1e-4 s), uncontrolled.
 * ================================================================ */

double prompt_jump_ratio(double rho, double beta_total) {
    if (beta_total <= 0.0) return 1.0;
    if (rho >= beta_total) return 1e15;  /* effectively prompt critical */
    return beta_total / (beta_total - rho);
}

void prompt_jump_analysis(double rho, double prompt_life,
                           const double beta[6], const double lambda[6],
                           double *jump_ratio, double *asymp_period) {
    double beta_sum = 0.0;
    int i;
    for (i = 0; i < 6; i++) beta_sum += beta[i];

    if (jump_ratio) {
        if (rho >= beta_sum)
            *jump_ratio = 1e15;
        else
            *jump_ratio = beta_sum / (beta_sum - rho);
    }
    if (asymp_period) {
        if (fabs(rho) < 1e-12) {
            *asymp_period = 1e9;
        } else {
            *asymp_period = inhour_solve_period(rho, prompt_life, beta, lambda);
        }
    }
}

/* ================================================================
 * L4: Reactor Period and Doubling Time
 *
 * Theorem (Reactor Period):
 *   The reactor period T is the time required for the power
 *   to change by a factor of e (e-folding time):
 *
 *     P(t) = P_0 * exp(t / T)
 *
 *   Doubling time: T_d = T * ln(2) ~ 0.693 * T
 *
 *   For safe operation, the doubling time should be kept
 *   sufficiently long (typically > 30 s for power reactors).
 *   A period of 30 s corresponds to a reactivity of
 *   approximately 20-30 pcm, depending on the fuel.
 * ================================================================ */

double doubling_time(double period_T) {
    if (period_T <= 0.0) return 0.0;
    return period_T * log(2.0);
}

double power_from_period(double P0, double t, double period_T) {
    if (period_T == 0.0) return P0;
    return P0 * exp(t / period_T);
}

/* ================================================================
 * L6: Safety Analysis -- Reactivity Limits
 *
 * Theorem (Prompt Criticality Safety Margin):
 *   The prompt-critical limit is rho = beta.
 *   Reactor designs must maintain a safety margin below this.
 *
 *   For U-235 fueled PWRs (beta = 0.006502 = 650 pcm):
 *     - Single control rod withdrawal: typically < 50 pcm
 *     - Bank withdrawal limit: typically < 200 pcm
 *     - Maximum design basis reactivity insertion: ~300 pcm
 *     - Prompt-critical safety margin: ~350 pcm
 *
 *   The "stuck rod" criterion requires that the reactor remain
 *   subcritical with the most reactive control rod fully withdrawn.
 *   This provides defense-in-depth against reactivity accidents.
 * ================================================================ */

double reactivity_insertion_limit(double beta_total, double margin_pcm) {
    return (beta_total * 1e5) - margin_pcm;  /* in pcm */
}

int is_prompt_critical(double rho, double beta_total) {
    return (rho >= beta_total) ? 1 : 0;
}

/* ================================================================
 * ReactorState initialization
 * ================================================================ */

ReactorState reactor_state_init(double nominal_power,
                                 const char *isotope,
                                 const char *reactor_type) {
    ReactorState state;
    memset(&state, 0, sizeof(ReactorState));
    state.power = nominal_power;
    state.power_normalized = 1.0;
    state.reactivity = 0.0;
    state.source = 0.0;
    state.time = 0.0;
    state.prompt_lifetime = prompt_generation_time(reactor_type);
    state.beta_total = delayed_neutron_data(isotope,
                         state.precursors.beta, state.precursors.lambda);
    /* Equilibrium precursor concentrations */
    double Lambda = state.prompt_lifetime;
    double P = state.power;
    int i;
    for (i = 0; i < 6; i++) {
        state.precursors.C[i] = (state.precursors.beta[i] / Lambda) * P
                                / state.precursors.lambda[i];
    }
    state.precursors.total = 0.0;
    for (i = 0; i < 6; i++)
        state.precursors.total += state.precursors.C[i];
    return state;
}
