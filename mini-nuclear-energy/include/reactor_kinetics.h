/**
 * reactor_kinetics.h — Point Reactor Kinetics
 *
 * L4: Point reactor kinetics equations with delayed neutrons
 * L5: RK4 numerical integration for reactor transients
 * L6: Step reactivity insertion, reactor startup, scram
 *
 * Reference: Henry (1975), Nuclear Reactor Analysis, Ch. 5
 *            Hetrick (1993), Dynamics of Nuclear Reactors
 */

#ifndef REACTOR_KINETICS_H
#define REACTOR_KINETICS_H

#include "nuclear_energy.h"

/* ---------- Reactivity conversions ---------- */

/** Convert reactivity from absolute units to dollars.
 *  1 dollar = beta = 0.006502 for U-235.
 *  rho_dollars = rho_abs / beta_total
 *  @param rho_abs     absolute reactivity dk/k
 *  @param beta_total  total delayed neutron fraction
 *  @return            reactivity in dollars                                   */
double reactivity_to_dollars(double rho_abs, double beta_total);

/** Convert reactivity from dollars to absolute.
 *  @param rho_dollars  reactivity in dollars
 *  @param beta_total   total delayed neutron fraction
 *  @return             absolute reactivity dk/k                              */
double reactivity_from_dollars(double rho_dollars, double beta_total);

/** Convert reactivity to pcm (per cent mille, 1 pcm = 1e-5).
 *  @param rho_abs  absolute reactivity
 *  @return         reactivity in pcm                                         */
double reactivity_to_pcm(double rho_abs);

/** Convert pcm to absolute reactivity.
 *  @param rho_pcm  reactivity in pcm
 *  @return         absolute reactivity                                       */
double reactivity_from_pcm(double rho_pcm);

/* ---------- Delayed neutron data ---------- */

/** Get delayed neutron parameters for a given isotope.
 *  Fills arrays beta[6] and lambda[6] with group data.
 *  @param isotope  fissile isotope ("U-235","Pu-239","U-233")
 *  @param beta     output array for beta_i [6]
 *  @param lambda   output array for lambda_i [1/s] [6]
 *  @return         total delayed fraction beta                                */
double delayed_neutron_data(const char *isotope,
                             double beta[6], double lambda[6]);

/** Get the prompt neutron generation time for a reactor type.
 *  @param reactor_type  "PWR", "BWR", "SFR", "thermal", "fast"
 *  @return              prompt generation time Lambda [s]                     */
double prompt_generation_time(const char *reactor_type);

/* ---------- Point kinetics ODE system ---------- */

/** Initialize a reactor state with given parameters.
 *  Sets power to nominal, precursors to equilibrium, reactivity to 0.
 *  @param nominal_power      thermal power [W]
 *  @param isotope            fissile isotope
 *  @param reactor_type       "thermal" or "fast"
 *  @return                   initialized ReactorState                         */
ReactorState reactor_state_init(double nominal_power,
                                 const char *isotope,
                                 const char *reactor_type);

/** Compute the time derivative of point kinetics state.
 *  Evaluates the RHS of the point kinetics ODE system:
 *    dP/dt   = ((rho - beta)/Lambda) * P + sum_i(lambda_i * C_i) + S
 *    dC_i/dt = (beta_i / Lambda) * P - lambda_i * C_i
 *  @param state      current reactor state
 *  @param dP_dt      output: power derivative
 *  @param dC_dt      output: precursor derivatives [6]                         */
void point_kinetics_derivatives(const ReactorState *state,
                                 double *dP_dt, double dC_dt[6]);

/** Single RK4 step for point kinetics (explicit 4th-order Runge-Kutta).
 *  Advances the reactor state by dt seconds.
 *  @param state  reactor state (modified in place)
 *  @param dt     time step [s]                                                */
void point_kinetics_rk4_step(ReactorState *state, double dt);

/** Simulate a reactor transient using RK4 for a specified duration.
 *  @param state         initial reactor state (modified to final state)
 *  @param total_time    simulation duration [s]
 *  @param dt            time step [s]
 *  @param reactivity_func  function pointer: rho(t) = f(t, user_data)
 *  @param user_data     user data passed to reactivity function                */
void point_kinetics_simulate(
    ReactorState *state, double total_time, double dt,
    double (*reactivity_func)(double t, void *user_data),
    void *user_data);

/** Simulate reactor transient and record trajectory.
 *  Records power and reactivity at each time step.
 *  @param state          initial reactor state
 *  @param total_time     simulation duration [s]
 *  @param dt             time step [s]
 *  @param reactivity_func  reactivity as function of time
 *  @param user_data      user data
 *  @param time_out       output array for time values (caller allocates)
 *  @param power_out      output array for power values
 *  @param max_steps      max number of steps to record                        */
int point_kinetics_record_trajectory(
    ReactorState *state, double total_time, double dt,
    double (*reactivity_func)(double t, void *user_data),
    void *user_data,
    double *time_out, double *power_out, int max_steps);

/* ---------- Inhour equation ---------- */

/** Inhour equation: relates reactivity rho to stable reactor period T.
 *  rho = (l/T) / (1 + l/T) + (1/(1 + l/T)) * sum_i(beta_i / (1 + lambda_i*T))
 *  where l = prompt neutron lifetime.
 *  This function computes rho given period T.
 *  @param period_T     stable reactor period [s] (T = P/(dP/dt))
 *  @param prompt_life  prompt neutron lifetime [s]
 *  @param beta         delayed neutron fractions [6]
 *  @param lambda       precursor decay constants [1/s] [6]
 *  @return             reactivity rho corresponding to period T               */
double inhour_equation_rho(double period_T, double prompt_life,
                            const double beta[6], const double lambda[6]);

/** Solve inhour equation for period T given reactivity rho.
 *  Uses Newton-Raphson iteration. Inverse of inhour_equation_rho.
 *  @param rho          reactivity
 *  @param prompt_life  prompt neutron lifetime [s]
 *  @param beta         delayed neutron fractions [6]
 *  @param lambda       precursor decay constants [1/s] [6]
 *  @return             stable reactor period [s]                               */
double inhour_solve_period(double rho, double prompt_life,
                            const double beta[6], const double lambda[6]);

/* ---------- Prompt jump / drop ---------- */

/** Prompt jump approximation: the instantaneous power change
 *  after a step reactivity insertion, before delayed neutrons respond.
 *  P_after / P_before = beta / (beta - rho)   (for rho < beta)
 *  @param rho          step reactivity change
 *  @param beta_total   total delayed fraction
 *  @return             power ratio P_after/P_before                           */
double prompt_jump_ratio(double rho, double beta_total);

/** Compute the prompt jump magnitude and the subsequent asymptotic
 *  period (inverse of the inhour root for the sub-prompt-critical case).
 *  @param rho          step reactivity (< beta for validity)
 *  @param prompt_life  prompt lifetime [s]
 *  @param beta         delayed fractions [6]
 *  @param lambda       precursor decay constants [1/s] [6]
 *  @param jump_ratio   output: prompt jump power ratio
 *  @param asymp_period output: asymptotic stable period [s]                   */
void prompt_jump_analysis(double rho, double prompt_life,
                           const double beta[6], const double lambda[6],
                           double *jump_ratio, double *asymp_period);

/* ---------- Reactor period ---------- */

/** Doubling time: time for power to double.
 *  T_d = T * ln(2) where T is the stable period.
 *  @param period_T  stable period [s]
 *  @return          doubling time [s]                                        */
double doubling_time(double period_T);

/** Compute power evolution using asymptotic period.
 *  P(t) = P0 * exp(t / T) where T is the stable period.
 *  @param P0         initial power [W]
 *  @param t          time [s]
 *  @param period_T   stable period [s]
 *  @return           power at time t [W]                                      */
double power_from_period(double P0, double t, double period_T);

/* ---------- Safety analysis ---------- */

/** Computed reactivity insertion limits.
 *  Prompt critical occurs when rho >= beta (~0.65$).
 *  1$ insertion safety limit for PWR design.
 *  @param beta_total   total delayed fraction
 *  @param margin_pcm   safety margin [pcm]
 *  @return             reactivity limit [pcm]                                 */
double reactivity_insertion_limit(double beta_total, double margin_pcm);

/** Check if a reactivity insertion would cause prompt criticality.
 *  @param rho          reactivity insertion
 *  @param beta_total   total delayed fraction
 *  @return             1 if prompt-critical, 0 if safe                        */
int is_prompt_critical(double rho, double beta_total);

#endif /* REACTOR_KINETICS_H */
