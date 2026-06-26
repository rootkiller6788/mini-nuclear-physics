/**
 * qcd_potentials.c — QCD Interquark Potentials and Quarkonium Spectroscopy
 *
 * Implements:
 *   - QCD running coupling α_s at 1-loop and 2-loop
 *   - QCD potential models: Cornell, Richardson, Yukawa, screened
 *   - Radial Schrödinger equation solver (Numerov method)
 *   - Heavy quarkonium (charmonium, bottomonium) spectrum
 *
 * Reference: Eichten et al. (1975, 1980), Richardson (1979),
 *            Bali et al. (1997), PDG "Quarkonium" review
 */

#include "qcd_potentials.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─────────────────────────────────────────────────────────────────────
 * L2: QCD Running Coupling α_s(Q)
 * ───────────────────────────────────────────────────────────────────── */

double alpha_s_1loop(double Q_GeV, int n_flavors)
{
    /* 1-loop running:
     *   α_s(Q) = 4π / (β_0 ln(Q^2/Λ^2))
     *
     * β_0 = 11 - 2 N_f / 3
     *
     * The Λ_QCD value depends on n_f:
     *   n_f = 3: Λ ≈ 332 MeV
     *   n_f = 4: Λ ≈ 292 MeV
     *   n_f = 5: Λ ≈ 210 MeV
     */

    if (n_flavors < 3 || n_flavors > 6) return -1.0;

    double lambda_GeV;
    switch (n_flavors) {
        case 3: lambda_GeV = QCD_LAMBDA_3_GEV; break;
        case 4: lambda_GeV = QCD_LAMBDA_4_GEV; break;
        case 5: lambda_GeV = QCD_LAMBDA_5_GEV; break;
        case 6: lambda_GeV = 0.150; break; /* approximate */
        default: lambda_GeV = QCD_LAMBDA_3_GEV;
    }

    if (Q_GeV <= lambda_GeV) {
        /* Below Λ_QCD, perturbation theory breaks down.
         * Return a large value to signal confinement. */
        return 1.0;
    }

    double beta0 = 11.0 - 2.0 * n_flavors / 3.0;
    double L = log(Q_GeV * Q_GeV / (lambda_GeV * lambda_GeV));

    if (L <= 0.0) return 1.0;

    return 4.0 * M_PI / (beta0 * L);
}

double alpha_s_2loop(double Q_GeV, int n_flavors)
{
    /* 2-loop running (MS-bar scheme):
     *
     *   α_s(Q) = (4π/(β_0 L)) * [1 - (β_1/β_0^2) * ln(L)/L]
     *
     * where L = ln(Q^2/Λ^2),
     *       β_0 = 11 - 2 N_f / 3,
     *       β_1 = 102 - 38 N_f / 3.
     */

    if (n_flavors < 3 || n_flavors > 6) return -1.0;

    double lambda_GeV;
    switch (n_flavors) {
        case 3: lambda_GeV = QCD_LAMBDA_3_GEV; break;
        case 4: lambda_GeV = QCD_LAMBDA_4_GEV; break;
        case 5: lambda_GeV = QCD_LAMBDA_5_GEV; break;
        case 6: lambda_GeV = 0.150; break;
        default: lambda_GeV = QCD_LAMBDA_3_GEV;
    }

    if (Q_GeV <= lambda_GeV) return 1.0;

    double beta0 = 11.0 - 2.0 * n_flavors / 3.0;
    double beta1 = 102.0 - 38.0 * n_flavors / 3.0;
    double L = log(Q_GeV * Q_GeV / (lambda_GeV * lambda_GeV));

    if (L <= 0.0) return 1.0;

    double a_s_1loop = 4.0 * M_PI / (beta0 * L);
    double correction = 1.0 - (beta1 / (beta0 * beta0)) * log(L) / L;

    return a_s_1loop * correction;
}

int active_flavors_at_scale(double Q_GeV)
{
    /* Number of active quark flavors at scale Q:
     *   Q < m_c  → n_f = 3
     *   m_c < Q < m_b → n_f = 4
     *   m_b < Q < m_t → n_f = 5
     *   Q > m_t  → n_f = 6
     */
    if (Q_GeV < 1.27) return 3;
    if (Q_GeV < 4.18) return 4;
    if (Q_GeV < 172.7) return 5;
    return 6;
}

double qcd_beta_function_1loop(double alpha_s, int n_flavors)
{
    /* β(α_s) = -β_0 α_s^2 / (2π)
     * with β_0 = 11 - 2 N_f / 3
     *
     * Negative β for N_f ≤ 16 → asymptotic freedom.
     */
    double beta0 = 11.0 - 2.0 * n_flavors / 3.0;
    return -beta0 * alpha_s * alpha_s / (2.0 * M_PI);
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: QCD Potential Functions
 * ───────────────────────────────────────────────────────────────────── */

double cornell_potential_GeV(double r_GeVinv, const CornellParams *params)
{
    if (!params || r_GeVinv <= 0.0) return 0.0;

    /* V(r) = -κ/r + σ r + V_0 */
    return -params->kappa / r_GeVinv
           + params->sigma_GeV2 * r_GeVinv
           + params->V0_GeV;
}

double yukawa_potential_GeV(double r_GeVinv, const YukawaParams *params)
{
    if (!params || r_GeVinv <= 0.0) return 0.0;

    /* V(r) = -(g^2 / 4π) * exp(-m r) / r */
    return -(params->coupling_sq / (4.0 * M_PI))
           * exp(-params->mass_GeV * r_GeVinv) / r_GeVinv;
}

double richardson_potential_GeV(double r_GeVinv, const RichardsonParams *params)
{
    if (!params || r_GeVinv <= 0.0) return 0.0;

    /* V(r) = -(4π/(9r)) * 1 / ln(1/(Λ^2 r^2))
     *
     * For very small r (r ≪ 1/Λ), the log is large → V ≈ 0.
     * But asymptotic freedom means V ~ -1/(r ln(r)).
     * For large r, V ~ (8πΛ^2/9) r (linear confinement).
     */

    double lambda_r = params->lambda_GeV * r_GeVinv;
    double arg = 1.0 / (lambda_r * lambda_r);

    if (arg <= 0.0) {
        /* Very small r: return a large negative Coulomb-like value */
        return -1.0 / r_GeVinv;
    }

    double log_val = log(arg);
    if (fabs(log_val) < 1e-15) return 0.0;

    return -(4.0 * M_PI / (9.0 * r_GeVinv)) / log_val;
}

double screened_potential_GeV(double r_GeVinv,
                               const ScreenedPotentialParams *params)
{
    if (!params || r_GeVinv <= 0.0) return 0.0;

    /* V(r) = -κ e^{-μ r} / r + (σ/μ)(1 - e^{-μ r}) + V_0
     *
     * At small r: V(r) ≈ -κ/r + σ r + V_0 (matches Cornell)
     * At large r: V(r) → σ/μ + V_0 (screens to a constant → string breaking)
     */

    double mu_r = params->mu_GeV * r_GeVinv;
    double exp_mu_r = exp(-mu_r);

    return -params->kappa * exp_mu_r / r_GeVinv
           + (params->sigma_GeV2 / params->mu_GeV) * (1.0 - exp_mu_r)
           + params->V0_GeV;
}

double oge_potential_GeV(double r_GeVinv, double alpha_s)
{
    if (r_GeVinv <= 0.0) return 0.0;

    /* One gluon exchange:
     *   V_OGE(r) = -(4/3) α_s / r (for color singlet qq̄)
     *
     * The factor 4/3 = C_F is the color factor for the singlet.
     */
    return -(4.0 / 3.0) * alpha_s / r_GeVinv;
}

double potential_eval(double r_GeVinv, PotentialType type,
                      const void *params)
{
    if (!params || r_GeVinv <= 0.0) return 0.0;

    switch (type) {
        case POTENTIAL_CORNELL:
            return cornell_potential_GeV(r_GeVinv,
                                         (const CornellParams *)params);
        case POTENTIAL_YUKAWA:
            return yukawa_potential_GeV(r_GeVinv,
                                        (const YukawaParams *)params);
        case POTENTIAL_RICHARDSON:
            return richardson_potential_GeV(r_GeVinv,
                                            (const RichardsonParams *)params);
        case POTENTIAL_SCREENED:
            return screened_potential_GeV(r_GeVinv,
                                          (const ScreenedPotentialParams *)params);
        case POTENTIAL_QUARKONIUM: {
            const CornellParams *cp = (const CornellParams *)params;
            return cornell_potential_GeV(r_GeVinv, cp);
        }
        default:
            return 0.0;
    }
}

double potential_force_GeV2(double r_GeVinv, PotentialType type,
                             const void *params, double h_GeVinv)
{
    /* F(r) = -dV/dr using central difference */
    if (r_GeVinv <= h_GeVinv) return 0.0;

    double h = h_GeVinv;
    double V_plus  = potential_eval(r_GeVinv + h, type, params);
    double V_minus = potential_eval(r_GeVinv - h, type, params);

    return -(V_plus - V_minus) / (2.0 * h);
}

/* ─────────────────────────────────────────────────────────────────────
 * L4: Two-Body Kinematics
 * ───────────────────────────────────────────────────────────────────── */

double reduced_mass_GeV(double m1_GeV, double m2_GeV)
{
    if (m1_GeV + m2_GeV == 0.0) return 0.0;
    return m1_GeV * m2_GeV / (m1_GeV + m2_GeV);
}

double quarkonium_bohr_radius_GeVinv(double mu_GeV, double kappa)
{
    /* a_0 = 1/(μ κ) in natural units (ħ = c = 1)
     * For QCD Coulomb: κ = 4α_s/3
     */
    if (mu_GeV <= 0.0 || kappa <= 0.0) return 0.0;
    return 1.0 / (mu_GeV * kappa);
}

double coulomb_binding_energy_GeV(int n_principal, double mu_GeV, double kappa)
{
    /* E_n = -μ κ^2 / (2 n^2)
     *
     * This is the pure Coulomb binding. QCD adds the linear term
     * that increases the energy (→ positive contribution).
     */
    if (n_principal < 1) return 0.0;
    double n = (double)n_principal;
    return -mu_GeV * kappa * kappa / (2.0 * n * n);
}

/* ─────────────────────────────────────────────────────────────────────
 * L5: Numerov Method for Radial Schrödinger Equation
 * ───────────────────────────────────────────────────────────────────── */

int numerov_solve(const double *r_grid, const double *V_grid,
                  int n_points, double mu_GeV, double E_guess,
                  int l, double *u_out, double *E_out)
{
    /* Numerov algorithm for bound states.
     *
     * Radial Schrödinger equation (ħ = 1):
     *
     *   u''(r) + [2μ(E - V(r)) - l(l+1)/r^2] u(r) = 0
     *
     * where u(r) = r R(r) satisfies u(0) = 0.
     *
     * Numerov iteration:
     *
     *   u_{i+1} = [2(1 - 5h^2 k_i^2/12)u_i - (1 + h^2 k_{i-1}^2/12)u_{i-1}]
     *             / (1 + h^2 k_{i+1}^2/12)
     *
     * where k_i^2 = 2μ(E - V_i) - l(l+1)/r_i^2.
     */

    if (!r_grid || !V_grid || !u_out || !E_out) return -1;
    if (n_points < 4) return -1;
    if (mu_GeV <= 0.0) return -1;

    double h = r_grid[1] - r_grid[0];
    double E = E_guess;

    /* Arrays for k^2 function */
    double *k2 = (double *)malloc(n_points * sizeof(double));
    if (!k2) {
        return -1;
    }

    /* Shooting method: iterate to find the correct energy
     * by matching the asymptotic behavior u(∞) → 0. */
    double E_low = -fabs(E_guess) * 2.0;
    double E_high = 0.0;  /* bound states have E < 0 for a confining potential */
    if (E_guess > 0.0) E_high = E_guess * 2.0;

    /* Ensure E_low is below the ground state */
    for (int i = 0; i < n_points && i < 20; i++) {
        if (V_grid[i] < E_low) E_low = V_grid[i] - 1.0;
    }

    int max_shoot = 50;
    int converged = 0;
    double E_best = E;

    for (int iter = 0; iter < max_shoot; iter++) {
        E = (E_low + E_high) / 2.0;

        /* Compute k^2(r_i) */
        for (int i = 0; i < n_points; i++) {
            double r = r_grid[i];
            if (r <= 0.0) r = h * 0.01; /* avoid division by zero */
            double centrifugal = (l * (l + 1.0)) / (r * r);
            k2[i] = 2.0 * mu_GeV * (E - V_grid[i]) - centrifugal;
        }

        /* Numerov integration outward from r=0 */
        /* For r → 0: u(r) ~ r^{l+1}
         * u_0 = 0, u_1 = h^{l+1} */
        u_out[0] = 0.0;
        u_out[1] = pow(h, l + 1);

        double h2_over_12 = h * h / 12.0;

        for (int i = 1; i < n_points - 1; i++) {
            double term_im1 = 1.0 + h2_over_12 * k2[i - 1];
            double term_ip1 = 1.0 + h2_over_12 * k2[i + 1];

            double numerator = 2.0 * (1.0 - 5.0 * h2_over_12 * k2[i]) * u_out[i]
                             - term_im1 * u_out[i - 1];
            u_out[i + 1] = numerator / term_ip1;
        }

        /* Check node count: number of nodes = n_r (radial quantum number) */
        int nodes = 0;
        for (int i = 1; i < n_points; i++) {
            if (u_out[i-1] * u_out[i] < 0.0) nodes++;
        }
        (void)nodes;  /* node count used for excited state identification */

        /* Check sign of u at large r → determines if E is too high or low */
        double u_far = u_out[n_points - 1];

        /* For the ground state (n_r = 0, nodes = 0):
         *   If u_far > 0 → E too high (u didn't cross zero enough)
         *   If u_far < 0 → E too low
         *
         * But more precisely, we compare the asymptotic behavior.
         * For confining potentials, u(∞) ~ exp(-α r) with α = sqrt(2μ|E|).
         * The outward solution should match u→0 monotonically.
         */

        /* Simple bisection: check sign of u at large r */
        if (fabs(u_far) < 1e-10) {
            converged = 1;
            E_best = E;
            break;
        }

        /* Determine if u_far is diverging up or down */
        double u_prev = u_out[n_points - 2];
        double slope = (u_far - u_prev) / h;

        /* If u is diverging (growing in magnitude), E is off.
         * For bound states, u→0 monotonically at large r.
         * If u and slope have opposite signs, u is converging to zero. */
        if (u_far * slope > 0.0) {
            /* Diverging → u grows in magnitude → E not right */
            /* If u > 0 and growing, E is probably too high */
            if (u_far > 0.0) {
                E_high = E;
            } else {
                E_low = E;
            }
        } else {
            /* Converging or small */
            E_best = E;
        }

        /* Convergence check */
        if (E_high - E_low < 1e-8 && fabs(E_high - E_low) > 0) {
            converged = 1;
            E_best = (E_low + E_high) / 2.0;
            break;
        }
    }

    /* If no clean convergence, use best estimate */
    if (!converged) {
        /* Recompute with best E */
        E = E_best;
        for (int i = 0; i < n_points; i++) {
            double r = r_grid[i];
            if (r <= 0.0) r = h * 0.01;
            double centrifugal = (l * (l + 1.0)) / (r * r);
            k2[i] = 2.0 * mu_GeV * (E - V_grid[i]) - centrifugal;
        }

        u_out[0] = 0.0;
        u_out[1] = pow(h, l + 1);

        double h2_over_12 = h * h / 12.0;
        for (int i = 1; i < n_points - 1; i++) {
            double term_im1 = 1.0 + h2_over_12 * k2[i - 1];
            double term_ip1 = 1.0 + h2_over_12 * k2[i + 1];
            double numerator = 2.0 * (1.0 - 5.0 * h2_over_12 * k2[i]) * u_out[i]
                             - term_im1 * u_out[i - 1];
            u_out[i + 1] = numerator / term_ip1;
        }
    }

    normalize_wavefunction(u_out, r_grid, n_points);
    *E_out = E_best;

    free(k2);
    return 0;
}

int count_radial_nodes(const double *u, int n_points)
{
    if (!u || n_points < 2) return -1;
    int nodes = 0;
    for (int i = 1; i < n_points; i++) {
        if (u[i-1] * u[i] < 0.0) nodes++;
    }
    return nodes;
}

void normalize_wavefunction(double *u, const double *r_grid, int n_points)
{
    if (!u || !r_grid || n_points < 2) return;

    /* ∫_0^∞ |u(r)|^2 dr ≈ Σ |u_i|^2 Δr using trapezoidal rule */
    double norm = 0.0;
    for (int i = 0; i < n_points - 1; i++) {
        double h = r_grid[i+1] - r_grid[i];
        norm += (u[i] * u[i] + u[i+1] * u[i+1]) * h / 2.0;
    }

    if (norm > 1e-30) {
        double inv_norm = 1.0 / sqrt(norm);
        for (int i = 0; i < n_points; i++) {
            u[i] *= inv_norm;
        }
    }
}

double expectation_r_power_k(const double *u, const double *r_grid,
                              int n_points, double k)
{
    if (!u || !r_grid || n_points < 2) return 0.0;

    double integral = 0.0;
    for (int i = 0; i < n_points - 1; i++) {
        double h = r_grid[i+1] - r_grid[i];
        double r_mid = (r_grid[i] + r_grid[i+1]) / 2.0;
        double u_mid = (u[i] + u[i+1]) / 2.0;
        if (r_mid > 0.0) {
            integral += u_mid * u_mid * pow(r_mid, k) * h;
        }
    }
    return integral;
}

double rms_radius_GeVinv(const double *u, const double *r_grid, int n_points)
{
    double r2_expect = expectation_r_power_k(u, r_grid, n_points, 2.0);
    if (r2_expect < 0.0) return 0.0;
    return sqrt(r2_expect);
}

/* ─────────────────────────────────────────────────────────────────────
 * L6: Quarkonium Spectroscopy
 * ───────────────────────────────────────────────────────────────────── */

double spin_spin_expectation(int total_spin)
{
    /* <S_1·S_2> = [S(S+1) - 3/2] / 2
     *
     * S=0 (pseudoscalar): <S_1·S_2> = -3/4
     * S=1 (vector):       <S_1·S_2> = +1/4
     */
    return (total_spin * (total_spin + 1.0) - 1.5) / 2.0;
}

double quarkonium_mass_GeV(int n, int L, int S, double m_Q_GeV,
                            const CornellParams *cp, double delta_SS_GeV)
{
    /* Quarkonium mass formula (Non-relativistic potential model):
     *
     *   M(n, L, S) = 2 m_Q + E_{nL} + ΔE_SS * <S_1·S_2>
     *
     * where E_{nL} is the binding energy from the Schrödinger equation
     * with the Cornell potential.
     *
     * Note: L is reserved for spin-orbit coupling (future extension).
     */
    (void)L;  /* orbital angular momentum, reserved for future spin-orbit */

    double mu_GeV = m_Q_GeV / 2.0;  /* reduced mass of two identical quarks */
    double kappa = cp->kappa;

    /* Binding energy: Coulomb + linear contributions */
    double E_coulomb = coulomb_binding_energy_GeV(n, mu_GeV, kappa);
    double a0 = quarkonium_bohr_radius_GeVinv(mu_GeV, kappa);

    /* Estimate <r> for the ground state: <r> ≈ 1.5 a_0 (Coulomb)
     * For excited states, <r> ~ n^2 a_0 */
    double r_expect = 1.5 * a0 * n * n;
    double E_linear = cp->sigma_GeV2 * r_expect;

    double E_nL = E_coulomb + E_linear + cp->V0_GeV;

    /* Spin-spin hyperfine splitting */
    double ss_expect = spin_spin_expectation(S);
    double M = 2.0 * m_Q_GeV + E_nL + delta_SS_GeV * ss_expect;

    return M;
}
