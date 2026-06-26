/**
 * xenon_transient.c -- Xenon-135 Poisoning and Transients
 *
 * Implements the iodine-xenon kinetics that govern the most
 * important fission product poison in thermal reactors.
 * Xe-135 has an enormous thermal neutron absorption cross
 * section (2.65e6 barns), making it a critical factor in
 * reactor operation and control.
 *
 * Knowledge Levels:
 *   L4: I-Xe decay chain kinetics, equilibrium concentration
 *   L5: Xenon oscillation stability analysis
 *   L6: Post-shutdown xenon transient ("xenon pit"),
 *        spatial xenon oscillation in large cores
 *   L7: Operational strategies for xenon override
 *
 * Reference:
 *   Glasstone & Sesonske (1994), Nuclear Reactor Engineering, Ch. 5
 *   Stacey (2007), Nuclear Reactor Physics, Ch. 14
 *   Canosa & Brooks (1966), "Xenon-Induced Oscillations",
 *     Nucl. Sci. Eng. 26, 237
 */

#include "nuclear_energy.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* ================================================================
 * L4: Iodine-Xenon Decay Chain
 *
 * Theorem (I-Xe Poisoning Kinetics):
 *
 *   Xe-135 is produced by two mechanisms:
 *   1. Direct fission yield: gamma_Xe * Sigma_f * phi
 *      (~0.3% of U-235 fissions directly produce Xe-135)
 *   2. Decay of I-135: lambda_I * N_I
 *      (~6.1% of U-235 fissions produce I-135 -> Xe-135)
 *
 *   Xe-135 is removed by two mechanisms:
 *   1. Beta decay: lambda_Xe * N_Xe  (T_1/2 = 9.14 hours)
 *   2. Neutron capture (burnout): sigma_a_Xe * phi * N_Xe
 *
 *   Rate equations:
 *     dN_I/dt  = gamma_I * Sigma_f * phi - lambda_I * N_I
 *     dN_Xe/dt = gamma_Xe * Sigma_f * phi + lambda_I * N_I
 *               - lambda_Xe * N_Xe - sigma_a_Xe * phi * N_Xe
 *
 *   where:
 *     gamma_I  = 0.061   (I-135 cumulative fission yield)
 *     gamma_Xe = 0.003   (Xe-135 direct fission yield)
 *     lambda_I = 2.87e-5 s^-1  (I-135 decay constant, T_1/2=6.7 h)
 *     lambda_Xe = 2.09e-5 s^-1 (Xe-135 decay constant, T_1/2=9.1 h)
 *     sigma_a_Xe = 2.65e-18 cm^2 = 2.65e6 barns (thermal)
 * ================================================================ */

#define GAMMA_I      0.061    /* I-135 cumulative fission yield */
#define GAMMA_XE     0.003    /* Xe-135 direct fission yield */
#define LAMBDA_I     2.87e-5  /* I-135 decay constant [s^-1] */
#define LAMBDA_XE    2.09e-5  /* Xe-135 decay constant [s^-1] */
#define SIGMA_A_XE   2.65e-18 /* Xe-135 microscopic absorption XS [cm^2] */

/**
 * Equilibrium I-135 concentration.
 *
 * Theorem:
 *   Setting dN_I/dt = 0:
 *     N_I_eq = gamma_I * Sigma_f * phi / lambda_I
 *
 *   The equilibrium I-135 concentration is proportional to
 *   the fission rate (Sigma_f * phi) and inversely proportional
 *   to its decay constant.
 *
 *   For a typical PWR (phi = 3e13 n/(cm^2*s), Sigma_f = 0.1 cm^-1):
 *     N_I_eq = 0.061 * 0.1 * 3e13 / 2.87e-5 = 6.38e15 atoms/cm^3
 */
double iodine_equilibrium_conc(double sigma_f, double flux) {
    if (LAMBDA_I <= 0.0) return 0.0;
    return GAMMA_I * sigma_f * flux / LAMBDA_I;
}

/**
 * Equilibrium Xe-135 concentration.
 *
 * Theorem:
 *   Setting dN_Xe/dt = 0 and substituting N_I_eq:
 *     N_Xe_eq = (gamma_I + gamma_Xe) * Sigma_f * phi
 *               / (lambda_Xe + sigma_a_Xe * phi)
 *
 *   At high flux (sigma_a_Xe * phi >> lambda_Xe):
 *     N_Xe_eq ~ (gamma_I + gamma_Xe) * Sigma_f / sigma_a_Xe
 *     The equilibrium Xe-135 poisoning (Sigma_a_Xe):
 *       p_xe = sigma_a_Xe * N_Xe_eq / Sigma_a_fuel
 *
 *   At low flux (lambda_Xe >> sigma_a_Xe * phi):
 *     N_Xe_eq ~ (gamma_I + gamma_Xe) * Sigma_f * phi / lambda_Xe
 *     The Xe-135 concentration is lower due to more decay before burnout.
 *
 *   For a typical PWR at full power:
 *     N_Xe_eq = (0.064 * 0.1 * 3e13) / (2.09e-5 + 2.65e-18 * 3e13)
 *             = 1.92e14 / (2.09e-5 + 7.95e-5)
 *             = 1.92e14 / 1.004e-4
 *             = 1.91e18 atoms/cm^3
 *
 *   Poison reactivity worth:
 *     rho_xe = -Sigma_a_Xe / Sigma_a_fuel
 *     For a PWR: rho_xe ~ -0.03 to -0.04 dk/k (3000-4000 pcm)
 */
double xenon_equilibrium_conc(double sigma_f, double flux) {
    if (flux < 0.0) return 0.0;
    double production = (GAMMA_I + GAMMA_XE) * sigma_f * flux;
    double removal = LAMBDA_XE + SIGMA_A_XE * flux;
    if (removal <= 0.0) return 0.0;
    return production / removal;
}

/**
 * Xenon reactivity worth.
 *
 * Theorem:
 *   The reactivity worth of Xe-135 is:
 *     rho_xe = -sigma_a_Xe * N_Xe / Sigma_a_fuel
 *
 *   For a typical PWR:
 *     Sigma_a_fuel ~ 0.3 cm^-1 (fuel macroscopic absorption)
 *     N_Xe_eq ~ 2e18 atoms/cm^3
 *     rho_xe = -2.65e-18 * 2e18 / 0.3 = -0.0177 dk/k = -1770 pcm
 *
 *   This is a very significant reactivity penalty that must
 *   be compensated by control rod withdrawal or boron dilution.
 */
double xenon_reactivity_worth(double N_Xe, double sigma_a_fuel) {
    if (sigma_a_fuel <= 0.0) return 0.0;
    return -SIGMA_A_XE * N_Xe / sigma_a_fuel;
}

/* ================================================================
 * L6: Post-Shutdown Xenon Transient ("Xenon Pit")
 *
 * Theorem (Xenon Transient After Shutdown):
 *   When a reactor is shut down:
 *
 *   1. I-135 (already present) continues to decay into Xe-135
 *      with its 6.7-hour half-life.
 *
 *   2. Xe-135 removal by neutron capture (burnout) stops
 *      immediately (phi -> 0).
 *
 *   3. Xe-135 removal by beta decay continues (9.1-hour half-life).
 *
 *   The net result is a transient INCREASE in Xe-135 concentration
 *   after shutdown, reaching a peak approximately 8-12 hours later.
 *
 *   The peak Xe-135 concentration can be 3-5x the equilibrium
 *   value, resulting in a reactivity penalty that may prevent
 *   reactor restart until the Xe-135 decays (24-48 hours).
 *
 *   This "xenon pit" or "xenon dead time" is a critical
 *   operational constraint. Reactors must have sufficient
 *   excess reactivity (control rod worth + boron) to override
 *   the xenon peak, or wait for it to decay naturally.
 *
 *   The analytical solution for N_Xe(t) after shutdown:
 *     N_Xe(t) = N_Xe0*exp(-lambda_Xe*t)
 *             + (lambda_I*N_I0/(lambda_I - lambda_Xe))
 *               * (exp(-lambda_Xe*t) - exp(-lambda_I*t))
 *
 *   where N_I0 and N_Xe0 are the equilibrium concentrations
 *   at the moment of shutdown.
 * ================================================================ */

/**
 * Simulate the post-shutdown xenon transient.
 *
 * @param N_I0          I-135 concentration at shutdown [atoms/cm^3]
 * @param N_Xe0         Xe-135 concentration at shutdown [atoms/cm^3]
 * @param t_hours       time after shutdown for which to evaluate [hours]
 * @param N_Xe_out      output: Xe-135 concentration [atoms/cm^3]
 * @param reactivity_out output: reactivity worth [dk/k]
 * @param sigma_a_fuel  fuel macroscopic absorption for reactivity calc
 */
void xenon_post_shutdown(double N_I0, double N_Xe0, double t_hours,
                          double *N_Xe_out, double *reactivity_out,
                          double sigma_a_fuel) {
    double t_seconds = t_hours * 3600.0;

    /* Analytical solution for Xe-135 after shutdown (phi=0) */
    double exp_Xe = exp(-LAMBDA_XE * t_seconds);
    double exp_I  = exp(-LAMBDA_I * t_seconds);

    double coeff;
    if (fabs(LAMBDA_I - LAMBDA_XE) < 1e-10) {
        /* Degenerate case (shouldn't happen for I-Xe) */
        coeff = LAMBDA_I * N_I0 * t_seconds;
    } else {
        coeff = LAMBDA_I * N_I0 / (LAMBDA_I - LAMBDA_XE);
    }

    double N_Xe_t = N_Xe0 * exp_Xe + coeff * (exp_Xe - exp_I);

    if (N_Xe_out) *N_Xe_out = N_Xe_t;
    if (reactivity_out) {
        *reactivity_out = (sigma_a_fuel > 0.0)
            ? -SIGMA_A_XE * N_Xe_t / sigma_a_fuel
            : 0.0;
    }
}

/**
 * Find the peak of the xenon transient after shutdown.
 *
 * Performs a golden-section search for the time of maximum
 * Xe-135 concentration after shutdown.
 *
 * @param N_I0         I-135 concentration at shutdown [atoms/cm^3]
 * @param N_Xe0        Xe-135 concentration at shutdown [atoms/cm^3]
 * @param t_peak_hours output: time of peak [hours]
 * @param N_Xe_peak    output: peak concentration [atoms/cm^3]
 */
void xenon_peak_find(double N_I0, double N_Xe0,
                      double *t_peak_hours, double *N_Xe_peak) {
    /* Search for peak between 0 and 30 hours using iterative refinement */
    double t_min = 0.0, t_max = 30.0;
    double phi = (sqrt(5.0) - 1.0) / 2.0;  /* golden ratio */
    int iter;

    for (iter = 0; iter < 50; iter++) {
        double d = (t_max - t_min) * phi;
        double t1 = t_max - d;
        double t2 = t_min + d;
        double N1, N2;
        xenon_post_shutdown(N_I0, N_Xe0, t1, &N1, NULL, 0.3);
        xenon_post_shutdown(N_I0, N_Xe0, t2, &N2, NULL, 0.3);

        if (N1 > N2) {
            t_max = t2;
        } else {
            t_min = t1;
        }
    }

    double t_peak = (t_min + t_max) / 2.0;
    if (t_peak_hours) *t_peak_hours = t_peak;
    if (N_Xe_peak) {
        xenon_post_shutdown(N_I0, N_Xe0, t_peak, N_Xe_peak, NULL, 0.3);
    }
}

/* ================================================================
 * L6: I-Xe Kinetics Under Varying Power
 *
 * Full I-Xe dynamics simulation for time-varying flux.
 * Uses analytical solution for constant flux within each
 * time step (exponential matrix method).
 *
 * The system:
 *   d/dt [N_I]  = [-lambda_I,              0] * [N_I]
 *         [N_Xe]   [lambda_I, -(lambda_Xe + sigma_a_Xe*phi)]   [N_Xe]
 *                  + [gamma_I * Sigma_f * phi]
 *                    [gamma_Xe * Sigma_f * phi]
 *
 * This 2x2 linear ODE system can be solved analytically
 * when phi is piecewise constant, which is typical for
 * reactor operation (power level changes are stepwise).
 * ================================================================ */

/**
 * Step the iodine-xenon concentrations by dt seconds at constant flux.
 *
 * @param N_I        I-135 concentration (in/out) [atoms/cm^3]
 * @param N_Xe       Xe-135 concentration (in/out) [atoms/cm^3]
 * @param sigma_f    macroscopic fission cross section [cm^-1]
 * @param flux       neutron flux [n/(cm^2*s)]
 * @param dt         time step [s]
 */
void ixenon_step(double *N_I, double *N_Xe,
                  double sigma_f, double flux, double dt) {
    if (!N_I || !N_Xe || dt <= 0.0) return;

    double removal_I = LAMBDA_I;
    double removal_Xe = LAMBDA_XE + SIGMA_A_XE * flux;
    double source_I = GAMMA_I * sigma_f * flux;
    double source_Xe = GAMMA_XE * sigma_f * flux;

    /* Analytical solution for piecewise constant coefficients */
    double exp_I = exp(-removal_I * dt);
    double exp_Xe = exp(-removal_Xe * dt);

    /* Equilibrium values at this flux level */
    double N_I_eq = (removal_I > 0.0) ? source_I / removal_I : 0.0;
    double N_Xe_eq = (removal_Xe > 0.0)
        ? (source_Xe + LAMBDA_I * N_I_eq) / removal_Xe : 0.0;

    /* Exact solution for piecewise-constant coefficients */
    /* I-135: independent first-order */
    double N_I_new = N_I_eq + (*N_I - N_I_eq) * exp_I;

    /* Xe-135: depends on I-135 */
    double coeff;
    if (fabs(removal_I - removal_Xe) < 1e-10) {
        coeff = LAMBDA_I * (*N_I - N_I_eq) * dt;
    } else {
        coeff = LAMBDA_I * (*N_I - N_I_eq) / (removal_Xe - removal_I);
    }

    double N_Xe_new = N_Xe_eq
        + (*N_Xe - N_Xe_eq) * exp_Xe
        + coeff * (exp_I - exp_Xe);

    *N_I = N_I_new;
    *N_Xe = N_Xe_new;
}

/**
 * Simulate I-Xe evolution for a given power history.
 *
 * @param N_I          initial I-135 concentration [atoms/cm^3]
 * @param N_Xe         initial Xe-135 concentration [atoms/cm^3]
 * @param sigma_f      macroscopic fission cross section [cm^-1]
 * @param flux_history flux values [n/(cm^2*s)] (length n_steps)
 * @param dt_history   time step durations [s] (length n_steps)
 * @param n_steps      number of steps
 * @param N_I_out      output I-135 at end of each step (length n_steps)
 * @param N_Xe_out     output Xe-135 at end of each step (length n_steps)
 */
void ixenon_simulate(double N_I, double N_Xe, double sigma_f,
                      const double *flux_history, const double *dt_history,
                      int n_steps, double *N_I_out, double *N_Xe_out) {
    int i;
    for (i = 0; i < n_steps; i++) {
        ixenon_step(&N_I, &N_Xe, sigma_f, flux_history[i], dt_history[i]);
        if (N_I_out) N_I_out[i] = N_I;
        if (N_Xe_out) N_Xe_out[i] = N_Xe;
    }
}

/* ================================================================
 * L7: Samarium-149 Poisoning
 *
 * Theorem (Samarium Poisoning):
 *   Sm-149 is a stable fission product with a large thermal
 *   absorption cross section (sigma_a = 4.01e4 barns).
 *   Unlike Xe-135, Sm-149 is stable (does not decay) and
 *   accumulates monotonically during operation, reaching
 *   an equilibrium concentration:
 *
 *     N_Sm_eq = gamma_Pm * Sigma_f / sigma_a_Sm
 *
 *   where gamma_Pm = 0.0113 (Pm-149 cumulative yield).
 *
 *   After shutdown, Pm-149 (T_1/2 = 53.1 h) decays into Sm-149,
 *   causing a permanent reactivity decrease of ~1% dk/k
 *   that does not recover by decay (Sm-149 is stable).
 *
 *   The Sm-149 poisoning is a "permanent" penalty that
 *   accumulates over the fuel cycle and must be compensated
 *   by burnable poisons and control rods.
 * ================================================================ */

#define GAMMA_PM     0.0113   /* Pm-149 cumulative fission yield */
#define LAMBDA_PM    3.63e-6  /* Pm-149 decay constant [s^-1] (T_1/2=53.1h) */
#define SIGMA_A_SM   4.01e-20 /* Sm-149 microscopic absorption XS [cm^2] = 40100 barns */

/**
 * Pm-149 equilibrium concentration.
 *
 * N_Pm_eq = gamma_Pm * Sigma_f * phi / lambda_Pm
 */
double promethium_equilibrium_conc(double sigma_f, double flux) {
    if (LAMBDA_PM <= 0.0) return 0.0;
    return GAMMA_PM * sigma_f * flux / LAMBDA_PM;
}

/**
 * Sm-149 equilibrium concentration.
 *
 * N_Sm_eq = gamma_Pm * Sigma_f / sigma_a_Sm
 *
 * Note: At equilibrium, Sm-149 concentration is INDEPENDENT
 * of flux (unlike Xe-135), because both production (from Pm-149
 * decay) and removal (neutron capture) are proportional to flux.
 */
double samarium_equilibrium_conc(double sigma_f) {
    if (SIGMA_A_SM <= 0.0) return 0.0;
    return GAMMA_PM * sigma_f / SIGMA_A_SM;
}

/**
 * Sm-149 reactivity worth.
 */
double samarium_reactivity_worth(double N_Sm, double sigma_a_fuel) {
    if (sigma_a_fuel <= 0.0) return 0.0;
    return -SIGMA_A_SM * N_Sm / sigma_a_fuel;
}
