#ifndef NEUTRON_KINETICS_H
#define NEUTRON_KINETICS_H

/* ================================================================
 * Neutron Kinetics & Reactor Dynamics
 *
 * References:
 *   Keepin, "Physics of Nuclear Kinetics" (1965)
 *   Duderstadt & Hamilton §6 (1976)
 *   Hetrick, "Dynamics of Nuclear Reactors" (1993)
 *
 * Knowledge:
 *   L1: Reactivity, generation time, delayed neutron fraction
 *   L2: Prompt vs delayed critical, reactor period
 *   L3: Point kinetics ODE system (stiff)
 *   L4: Point kinetics equations, Inhour equation
 *   L5: Numerical integration (implicit, Gear''s method)
 *   L6: Step reactivity insertion, ramp insertion
 *   L7: Fukushima-type accident scenarios
 * ================================================================ */

#include "neutron_physics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- Reactivity Definitions ---------- */

/**
 * Reactivity from k_eff: rho = (k-1)/k [dimensionless, dk/k]
 * Also commonly expressed in pcm: rho_pcm = rho * 1e5
 *
 * L1: Reactivity definition
 */
double np_reactivity(double k_eff);

/**
 * Reactivity in dollars: rho_dollar = rho / beta_eff
 * 1 dollar = prompt critical threshold.
 *
 * L1: Reactivity in dollars
 */
double np_reactivity_dollars(double rho, double beta_eff);

/**
 * Prompt neutron generation time (from one-group):
 * Lambda = l_inf / k_inf
 * where l_inf = 1/(v*Sigma_a) is the infinite-medium neutron lifetime.
 *
 * L1: Generation time vs lifetime
 */
double np_generation_time(double lifetime_inf, double k_inf);

/**
 * Mean neutron lifetime in infinite medium:
 * l_inf = 1/(v * Sigma_a)
 *
 * L1: Neutron lifetime
 */
double np_neutron_lifetime_inf(double velocity, double Sigma_a);

/* ---------- Point Kinetics ---------- */

/**
 * Initialize delayed neutron data for a given fissile isotope.
 *
 * Pre-loaded data for U-235 (thermal), U-238 (fast), Pu-239 (thermal).
 * Uses the standard 6-group Keepin data.
 *
 * L6: Canonical delayed neutron data
 */
void np_delayed_neutron_init(const char* isotope, np_delayed_neutron_t* dn);

/**
 * Point kinetics equations (6-group delayed neutrons):
 *
 *   dn/dt = (rho - beta)/Lambda * n + sum(lambda_i * C_i)
 *   dC_i/dt = beta_i/Lambda * n - lambda_i * C_i   for i=1..6
 *
 * This is a stiff ODE system (lambda_i span orders of magnitude).
 * Implementation uses implicit Euler with adaptive step size.
 *
 * L4: Point kinetics equations
 * L5: Stiff ODE solver (implicit Euler)
 *
 * @param state  Current kinetics state (updated in-place)
 * @param rho    Reactivity [dk/k] (can be time-varying via callback)
 * @param Lambda Prompt generation time [s]
 * @param dn     Delayed neutron data
 * @param dt     Time step [s]
 * @return 0 on success
 */
int np_point_kinetics_step(np_kinetics_state_t* state,
                           double rho, double Lambda,
                           const np_delayed_neutron_t* dn,
                           double dt);

/**
 * Point kinetics with time-dependent reactivity callback.
 * Integrates over [t_start, t_end] with adaptive steps.
 *
 * L7: Transient analysis (control rod ejection, etc.)
 *
 * @param state       Initial/final state
 * @param Lambda      Generation time
 * @param dn          Delayed neutron data
 * @param t_start     Start time [s]
 * @param t_end       End time [s]
 * @param dt_init     Initial step size [s]
 * @param rho_func    Reactivity function: rho(t, user_data)
 * @param user_data   User data passed to rho_func
 * @return Number of steps taken, or -1 on error
 */
int np_point_kinetics_solve(np_kinetics_state_t* state,
                            double Lambda,
                            const np_delayed_neutron_t* dn,
                            double t_start, double t_end,
                            double dt_init,
                            double (*rho_func)(double t, void* user_data),
                            void* user_data);

/* ---------- Inhour Equation ---------- */

/**
 * Inhour equation: relates reactor period to reactivity for 6-group model.
 *
 * rho = omega*Lambda + sum_{i=1}^6 (omega*beta_i)/(omega + lambda_i)
 *
 * Solve for omega given reactivity rho (find reactor period T = 1/omega).
 * Uses Newton-Raphson iteration.
 *
 * L4: Inhour equation
 *
 * @param rho     Reactivity [dk/k]
 * @param dn      Delayed neutron data
 * @param Lambda  Generation time [s]
 * @param omega_out Output: root omega [s^-1] (stable period omega > -lambda_1)
 * @return 0 if converged, -1 if no stable root exists
 */
int np_inhour_solve(double rho, const np_delayed_neutron_t* dn,
                    double Lambda, double* omega_out);

/**
 * Stable reactor period (asymptotic):
 * T = 1/omega  [s]
 *
 * For small positive rho << beta:
 * T ≈ (beta - rho) / (rho * mean_lambda)
 *
 * L2: Reactor period
 */
double np_reactor_period(double omega);

/**
 * Inhour equation RHS for root-finding:
 * f(omega) = omega*Lambda + sum(omega*beta_i/(omega+lambda_i)) - rho
 *
 * L5: Residual evaluation for Newton iteration
 */
double np_inhour_residual(double omega, double rho,
                          const np_delayed_neutron_t* dn, double Lambda);

/* ---------- Reactivity Feedback ---------- */

/**
 * Doppler reactivity feedback coefficient:
 * alpha_D = d(rho)/dT_f  [dk/k per K]
 *
 * Always negative (stabilizing) for low-enriched UO2 fuel.
 * Typical value: -2 to -4 pcm/K for PWR.
 *
 * L7: Doppler feedback (Fukushima safety relevance)
 */
double np_doppler_feedback(double temperature_K, double reference_temp_K,
                           double fuel_doppler_coeff);

/**
 * Moderator temperature (density) feedback:
 * alpha_M = d(rho)/dT_m  [dk/k per K]
 *
 * Can be positive or negative depending on boron concentration.
 * Negative for most operating PWRs (due to boron).
 *
 * L7: Moderator temperature feedback
 */
double np_moderator_feedback(double temp_K, double ref_temp_K,
                             double mod_coeff, double boron_ppm);

/**
 * Void reactivity coefficient:
 * alpha_V = d(rho)/d(void_fraction)
 *
 * Negative for PWR (safety feature), can be positive for RBMK (Chernobyl issue).
 * L7: Void reactivity feedback (boiling water reactor)
 */
double np_void_feedback(double void_fraction, double void_coeff);

/* ---------- Reactor Transient Scenarios ---------- */

/**
 * Simulate control rod ejection accident (REA).
 * Reactivity insertion: rho(t) = rho_max * (1 - exp(-t/tau_rod))
 *
 * L7: Reactivity insertion accident (safety analysis)
 *
 * @param rho_max    Maximum inserted reactivity (typical: 1-2 dollars)
 * @param tau_rod    Rod ejection time constant [s]
 * @param t_end      Simulation duration [s]
 * @param state      Initial/final state
 * @param Lambda     Generation time
 * @param dn         Delayed neutron data
 * @param n_steps    Number of recorded steps
 * @param t_out      Output time array (size n_steps)
 * @param P_out      Output relative power array (size n_steps)
 * @return 0 on success
 */
int np_simulate_rod_ejection(double rho_max, double tau_rod,
                             double t_end,
                             np_kinetics_state_t* state,
                             double Lambda,
                             const np_delayed_neutron_t* dn,
                             int n_steps, double* t_out, double* P_out);

/**
 * Calculate shutdown margin with given control rod configuration.
 * Shutdown margin = |rho_shutdown| = |k_shutdown - 1|/k_shutdown
 *
 * Must be > 0 at cold, zero-power conditions (typically >1000 pcm).
 *
 * L7: Reactor shutdown margin (safety requirement)
 */
double np_shutdown_margin(double k_shutdown);

#ifdef __cplusplus
}
#endif

#endif /* NEUTRON_KINETICS_H */
