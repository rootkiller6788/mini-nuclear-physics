/**
 * @file nr_kinematics.c
 * @brief Specialized nuclear reaction kinematics — Mandelstam invariants,
 *        kinematical limits, missing-mass spectroscopy, Newton solver.
 *
 * L3: Four-momentum algebra, Mandelstam variables.
 * L4: Lorentz invariance constraints.
 * L5: Numerical root-finding for kinematic equations.
 *
 * Reference: Byckling & Kajantie "Particle Kinematics" (1973),
 *            MIT 22.101 Lecture 6, Krane 11.3-11.5.
 */

#include "../include/nr_kinematics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L3: Mandelstam Invariants
 * ============================================================================
 *
 * For a + A -> b + B:
 *   s = (p_a + p_A)^2 = m_a^2 + m_A^2 + 2*m_A*E_a(lab)   [target at rest]
 *   t = (p_a - p_b)^2 = m_a^2 + m_b^2 - 2*E_a_cm*E_b_cm + 2*k_i*k_f*cos(theta_cm)
 *   u = (p_a - p_B)^2
 *   s + t + u = sum(m_i^2)
 */

double mandelstam_s(double m_a, double m_A, double T_a_lab)
{
    double E_a = m_a + T_a_lab;
    return m_a*m_a + m_A*m_A + 2.0 * m_A * E_a;
}

double mandelstam_t(double m_a, double m_b, double E_a_cm, double E_b_cm,
                     double k_i, double k_f, double cos_theta_cm)
{
    return m_a*m_a + m_b*m_b
         - 2.0 * E_a_cm * E_b_cm
         + 2.0 * k_i * k_f * cos_theta_cm;
}

double mandelstam_sum_rule_check(double s, double t, double u,
                                  double m_a, double m_A, double m_b, double m_B)
{
    double sum_m2 = m_a*m_a + m_A*m_A + m_b*m_b + m_B*m_B;
    double sum_stu = s + t + u;
    if (fabs(sum_m2) < 1e-15) return 1e10;
    return fabs(sum_stu - sum_m2) / fabs(sum_m2);
}

double sqrt_s(double s)
{
    return (s > 0.0) ? sqrt(s) : 0.0;
}

/* ============================================================================
 * L3: Four-Momentum Algebra
 * ============================================================================
 */

/**
 * @brief Construct four-momentum from mass and 3-momentum.
 *
 * p^mu = (E, px, py, pz)
 * E = sqrt(m^2 + p^2)  [natural units c=1]
 *
 * L3: Four-momentum — fundamental object in relativistic kinematics.
 */
void four_momentum_set(double m, double px, double py, double pz, double p[4])
{
    if (!p) return;
    p[0] = sqrt(m*m + px*px + py*py + pz*pz);  /* E */
    p[1] = px;
    p[2] = py;
    p[3] = pz;
}

/**
 * @brief Lorentz boost of a four-momentum along z-axis.
 *
 * p'^0 = gamma*(p^0 - beta*p^3)
 * p'^3 = gamma*(p^3 - beta*p^0)
 * p'^1 = p^1, p'^2 = p^2
 *
 * L3: Lorentz transformation — key structure of special relativity.
 */
void lorentz_boost_z(const double p_in[4], double beta, double p_out[4])
{
    if (!p_in || !p_out) return;
    double gamma = 1.0 / sqrt(1.0 - beta*beta);
    p_out[0] = gamma * (p_in[0] - beta * p_in[3]);
    p_out[1] = p_in[1];
    p_out[2] = p_in[2];
    p_out[3] = gamma * (p_in[3] - beta * p_in[0]);
}

/**
 * @brief Invariant mass squared from four-momentum.
 * m^2 = E^2 - p^2
 * L3: Lorentz invariant — fundamental concept.
 */
double invariant_mass_squared(const double p[4])
{
    if (!p) return 0.0;
    return p[0]*p[0] - p[1]*p[1] - p[2]*p[2] - p[3]*p[3];
}

/**
 * @brief Rapidity — additive under longitudinal boosts.
 * y = 0.5 * ln((E + p_z) / (E - p_z))
 *
 * L3: Rapidity — natural velocity variable for high-energy physics.
 */
double rapidity(const double p[4])
{
    if (!p) return 0.0;
    double E = p[0];
    double pz = p[3];
    double num = E + pz;
    double den = E - pz;
    if (num <= 0.0 || den <= 0.0) return 0.0;
    return 0.5 * log(num / den);
}

/**
 * @brief Pseudorapidity — massless limit of rapidity.
 * eta = -ln(tan(theta/2))
 *
 * L3: Pseudorapidity — widely used in collider physics.
 */
double pseudorapidity(double theta)
{
    double t = tan(theta / 2.0);
    if (t <= 0.0) return 0.0;
    return -log(t);
}

/**
 * @brief Transverse momentum magnitude.
 * p_T = sqrt(p_x^2 + p_y^2)
 *
 * L3: Transverse momentum — invariant under longitudinal boosts.
 */
double transverse_momentum(const double p[4])
{
    if (!p) return 0.0;
    return sqrt(p[1]*p[1] + p[2]*p[2]);
}

/* ============================================================================
 * L4: Kinematical Limits
 * ============================================================================
 */

double ejectile_energy_max(double m_a, double m_A, double m_b, double m_B,
                            double E_a_lab, double Q_val)
{
    /* Maximum ejectile energy at theta_lab = 0.
     * Uses the kinematics formula from Krane Eq. 11.7.
     * E_b_max = [sqrt(m_a*m_b*E_a) + ...]^2 / (m_b + m_B)^2 * ...
     */
    double M_total = m_a + m_A;
    double E_cm = (m_A / M_total) * E_a_lab;
    double E_cm_exit = E_cm + Q_val;
    if (E_cm_exit <= 0.0) return 0.0;
    /* At theta=0 in lab frame, we maximize E_b
     * Simple formula: E_b_max = E_cm_exit * (m_B/(m_b+m_B)) +
     *                          2*sqrt(m_a*m_b*E_a_lab*E_cm_exit*m_B/((m_b+m_B)^2*m_A)) ...
     * More directly, solve the quadratic at theta=0.
     */
    double fac1 = m_b + m_B;
    double fac2 = -2.0 * sqrt(m_a * m_b * E_a_lab);
    double fac3 = (m_A - m_a) * E_a_lab / M_total - m_B * Q_val;
    double disc = fac2*fac2 - 4.0*fac1*fac3;
    if (disc < 0.0) return 0.0;
    double sqrt_Eb = (-fac2 + sqrt(disc)) / (2.0 * fac1);
    return (sqrt_Eb > 0.0) ? sqrt_Eb * sqrt_Eb : 0.0;
}

double ejectile_energy_min(double m_a, double m_A, double m_b, double m_B,
                            double E_a_lab, double Q_val)
{
    /* Minimum ejectile energy at theta_lab = pi (backscattering).
     * This corresponds to the smaller root of the quadratic at theta=pi.
     */
    double M_total = m_a + m_A;
    double E_cm = (m_A / M_total) * E_a_lab;
    double E_cm_exit = E_cm + Q_val;
    if (E_cm_exit <= 0.0) return 0.0;
    double fac1 = m_b + m_B;
    double fac2 = 2.0 * sqrt(m_a * m_b * E_a_lab);  /* cos(pi) = -1 */
    double fac3 = (m_A - m_a) * E_a_lab / M_total - m_B * Q_val;
    double disc = fac2*fac2 - 4.0*fac1*fac3;
    if (disc < 0.0) return 0.0;
    double sqrt_Eb = (-fac2 + sqrt(disc)) / (2.0 * fac1);
    return (sqrt_Eb > 0.0) ? sqrt_Eb * sqrt_Eb : 0.0;
}

double scattering_angle_max(double m_a, double m_A, double m_b, double m_B,
                             double E_a_lab, double Q_val)
{
    /* Heavy ejectile is confined to a forward cone.
     * theta_max = arcsin( ... )
     * For m_b >> m_a, the ejectile cannot go backwards.
     * When no limit: return M_PI.
     */
    double M_total = m_a + m_A;
    double E_cm = (m_A / M_total) * E_a_lab;
    double E_cm_exit = E_cm + Q_val;
    if (E_cm_exit <= 0.0) return M_PI;
    /* gamma = v_cm / v'_b */
    double mu_in  = m_a * m_A / M_total;
    double mu_out = m_b * m_B / (m_b + m_B);
    double v_cm = sqrt(2.0 * E_cm / mu_in);
    double v_b_cm = sqrt(2.0 * E_cm_exit / mu_out);
    double gamma = (v_b_cm > 1e-15) ? v_cm / v_b_cm : 0.0;
    if (gamma >= 1.0) {
        /* Ejectile is confined: sin(theta_max) = 1/gamma */
        return asin(1.0 / gamma);
    }
    /* No kinematic limit on scattering angle */
    return M_PI;
}

double missing_mass(const double p_a[4], const double p_A[4],
                     const double p_b[4])
{
    /* M_miss^2 = (p_a + p_A - p_b)^2
     * Used in missing-mass spectroscopy for (p,2p), (e,e'p).
     */
    if (!p_a || !p_A || !p_b) return 0.0;
    double p_sum[4];
    for (int i = 0; i < 4; i++) p_sum[i] = p_a[i] + p_A[i] - p_b[i];
    double m2_miss = invariant_mass_squared(p_sum);
    return (m2_miss > 0.0) ? sqrt(m2_miss) : 0.0;
}

/* ============================================================================
 * L5: Numerical Kinematics Solver
 * ============================================================================
 */

/**
 * @brief Kinematics equation for E_b: f(x) = 0 where x = sqrt(E_b).
 *
 * f(x) = (m_b+m_B)*x^2 - 2*sqrt(m_a*m_b*E_a)*cos(theta)*x
 *        + (m_A-m_a)*E_a/(m_a+m_A) - m_B*Q
 */
static double f_kinematics(double x, double m_a, double m_A, double m_b,
                           double m_B, double E_a, double Q_val, double theta)
{
    double fac1 = m_b + m_B;
    double fac2 = -2.0 * sqrt(m_a * m_b * E_a) * cos(theta);
    double fac3 = (m_A - m_a) * E_a / (m_a + m_A) - m_B * Q_val;
    return fac1*x*x + fac2*x + fac3;
}

static double df_kinematics(double x, double m_b, double m_B,
                            double m_a, double E_a, double theta)
{
    return 2.0*(m_b + m_B)*x - 2.0*sqrt(m_a*m_b*E_a)*cos(theta);
}

double solve_ejectile_energy(double m_a, double m_A, double m_b, double m_B,
                              double E_a_lab, double Q_val, double theta_lab)
{
    /* Newton-Raphson for sqrt(E_b).
     * Initial guess from CM frame approximation.
     */
    double M_total = m_a + m_A;
    double E_cm = (m_A / M_total) * E_a_lab;
    double E_cm_exit = E_cm + Q_val;
    if (E_cm_exit <= 0.0) return -1.0;

    /* Initial guess: assume CM ejectile momentum */
    double sqrt_Eb_guess = sqrt(E_cm_exit * m_B / (m_b + m_B));

    /* Newton iteration */
    for (int iter = 0; iter < 50; iter++) {
        double f_val = f_kinematics(sqrt_Eb_guess, m_a, m_A, m_b, m_B,
                                     E_a_lab, Q_val, theta_lab);
        double df_val = df_kinematics(sqrt_Eb_guess, m_b, m_B, m_a,
                                       E_a_lab, theta_lab);
        if (fabs(df_val) < 1e-15) return -1.0;
        double delta = f_val / df_val;
        sqrt_Eb_guess -= delta;
        if (fabs(delta) < 1e-12) break;
    }
    if (sqrt_Eb_guess < 0.0) return -1.0;
    return sqrt_Eb_guess * sqrt_Eb_guess;
}

double excitation_energy_from_kinematics(double m_b_obs, double p_b_lab,
                                          double E_b_lab, double m_B_gs,
                                          double s_invariant)
{
    /* E_x = M_B* - M_B_gs
     * where M_B*^2 = s + m_b^2 - 2*sqrt(s)*E_b_cm
     *
     * We need E_b in the overall CM frame (of initial state).
     * Transform using the known s.
     */
    if (s_invariant <= 0.0) return 0.0;
    /* Use invariant method: reconstruct M_B* from s and ejectile
     *
     * Assume target at rest (lab frame). Then:
     * p_target = (m_A, 0, 0, 0) for target mass m_A
     * p_projectile = (E_a, 0, 0, p_a) where E_a depends on s
     *
     * From s = m_a^2 + m_A^2 + 2*m_A*E_a(lab):
     * E_a = (s - m_a^2 - m_A^2) / (2*m_A)
     *
     * The missing mass M_B* is the invariant mass of the unobserved
     * system: M_B*^2 = (p_a + p_A - p_b)^2
     *
     * With target at rest:
     * p_a = (E_a, 0, 0, p_a) where p_a = sqrt(E_a^2 - m_a^2)
     *
     * We need an estimate of the target mass m_A to solve this.
     * Typically m_A is known from the experiment (target material).
     * We use a default of 939 MeV (nucleon mass scale) if not constrained.
     */
    double m_A_est = 939.0;  /* approximate target mass in MeV */
    double m_a_est = 939.0;  /* approximate projectile mass in MeV */

    double E_a = (s_invariant - m_a_est*m_a_est - m_A_est*m_A_est)
                / (2.0 * m_A_est);
    double p_a = 0.0;
    if (E_a > m_a_est) {
        p_a = sqrt(E_a*E_a - m_a_est*m_a_est);
    }

    /* p_b = sqrt(E_b_lab^2 - m_b_obs^2) */
    double p_b = 0.0;
    if (E_b_lab > m_b_obs) {
        p_b = sqrt(E_b_lab*E_b_lab - m_b_obs*m_b_obs);
    }
    (void)p_b;  /* used for completeness of 4-momentum representation */

    /* Four-momentum of unobserved system:
     * p_miss = p_a + p_A - p_b
     *        = (E_a + m_A_est - E_b_lab, -p_b_lab, 0, p_a - p_b_lab)
     * (assuming all along beam axis)
     */
    double E_miss = E_a + m_A_est - E_b_lab;
    double pz_miss = p_a - p_b_lab;
    double M_B_star_sq = E_miss*E_miss - pz_miss*pz_miss;

    if (M_B_star_sq < 0.0) M_B_star_sq = 0.0;
    double M_B_star = sqrt(M_B_star_sq);

    return M_B_star - m_B_gs;
}

double kinematics_jacobian(double theta_cm, double gamma)
{
    double cos_cm = cos(theta_cm);
    double denom = fabs(1.0 + gamma * cos_cm);
    if (denom < 1e-12) return 0.0;
    double numer = pow(1.0 + gamma*gamma + 2.0*gamma*cos_cm, 1.5);
    return numer / denom;
}

void solid_angle_transform(double theta_cm, double gamma,
                            double *theta_lab, double *jacobian)
{
    if (!theta_lab || !jacobian) return;
    double cos_cm = cos(theta_cm);
    double sin_cm = sin(theta_cm);
    *theta_lab = atan2(sin_cm, gamma + cos_cm);
    if (*theta_lab < 0.0) *theta_lab += M_PI;
    *jacobian = kinematics_jacobian(theta_cm, gamma);
}

/* ============================================================================
 * L5: Invariant Mass Reconstruction
 * ============================================================================
 */

/**
 * @brief Reconstruct invariant mass of a decay particle from two daughters.
 *
 * M^2 = m1^2 + m2^2 + 2*(E1*E2 - p1*p2*cos(theta12))
 *
 * Standard technique for resonance identification (e.g., Z -> e+e-).
 *
 * L5: Invariant mass reconstruction — key experimental technique.
 */
double invariant_mass_two_body(double m1, double E1, double p1,
                                double m2, double E2, double p2,
                                double cos_theta12)
{
    double m2_inv = m1*m1 + m2*m2 + 2.0*(E1*E2 - p1*p2*cos_theta12);
    return (m2_inv > 0.0) ? sqrt(m2_inv) : 0.0;
}

/**
 * @brief Opening angle between two particles from a parent decay.
 *
 * cos(theta) = (2*E1*E2 - M^2 + m1^2 + m2^2) / (2*p1*p2)
 *
 * L5: Opening angle — diagnostic for particle decays.
 */
double opening_angle(double M_parent, double m1, double E1, double p1,
                      double m2, double E2, double p2)
{
    double numer = 2.0*E1*E2 - M_parent*M_parent + m1*m1 + m2*m2;
    double denom = 2.0 * p1 * p2;
    if (denom <= 0.0) return 0.0;
    double cos_val = numer / denom;
    if (cos_val > 1.0) cos_val = 1.0;
    if (cos_val < -1.0) cos_val = -1.0;
    return acos(cos_val);
}