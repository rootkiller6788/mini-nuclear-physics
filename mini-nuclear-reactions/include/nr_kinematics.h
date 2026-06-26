/**
 * @file nr_kinematics.h
 * @brief Specialized nuclear reaction kinematics routines.
 *
 * Covers: relativistic invariants, kinematical limits, missing-mass
 * spectroscopy, two-body final state reconstruction.
 *
 * L3: Four-momentum algebra and Mandelstam variables.
 * L4: Lorentz invariance as constraint on reaction products.
 * L5: Numerical root-finding for solving kinematic equations.
 *
 * Reference: Byckling & Kajantie "Particle Kinematics" (1973),
 *            MIT 22.101 Lecture 6, Krane §11.3-11.5.
 */

#ifndef NR_KINEMATICS_H
#define NR_KINEMATICS_H

#include "nuclear_reactions.h"

/* ============================================================================
 * Mandelstam Invariants (L3: Mathematical Structures)
 * ============================================================================
 *
 * For reaction a + A → b + B (four-momenta p_a, p_A, p_b, p_B):
 *   s = (p_a + p_A)² = m_a² + m_A² + 2 m_A E_a(lab)
 *   t = (p_a - p_b)² = m_a² + m_b² - 2(E_a E_b - p_a · p_b)
 *   u = (p_a - p_B)² = m_a² + m_B² - 2(E_a E_B - p_a · p_B)
 *
 * The identity s + t + u = m_a² + m_A² + m_b² + m_B² always holds.
 */

/**
 * @brief Compute Mandelstam s (total CM energy squared).
 *
 * @param m_a,m_A Rest masses (MeV/c²)
 * @param T_a_lab Projectile kinetic energy in lab (MeV)
 * @return s (MeV²)
 */
double mandelstam_s(double m_a, double m_A, double T_a_lab);

/**
 * @brief Compute Mandelstam t (four-momentum transfer squared).
 *
 * For two-body scattering with given CM angle:
 *   t = m_a² + m_b² − 2E_a_cm·E_b_cm + 2k_i·k_f·cos(θ_cm)
 *
 * @param m_a,m_b Rest masses (MeV²)
 * @param E_a_cm,E_b_cm CM energies (MeV)
 * @param k_i,k_f Initial/final wave numbers (MeV)
 * @param cos_theta_cm cos(θ_cm)
 * @return t (MeV²)
 */
double mandelstam_t(double m_a, double m_b, double E_a_cm, double E_b_cm,
                     double k_i, double k_f, double cos_theta_cm);

/**
 * @brief Check if Mandelstam invariants satisfy the sum rule.
 * @return Relative error |s+t+u − Σm²| / Σm²
 */
double mandelstam_sum_rule_check(double s, double t, double u,
                                  double m_a, double m_A, double m_b, double m_B);

/**
 * @brief Compute lab-frame total energy √s in MeV.
 * @param s Mandelstam s (MeV²)
 * @return √s (MeV)
 */
double sqrt_s(double s);

/* ============================================================================
 * Kinematical Limits (L4: conservation-law bounds)
 * ============================================================================
 */

/**
 * @brief Maximum ejectile energy in lab for given projectile energy.
 *
 * Occurs at θ_lab = 0. Two-body kinematics gives a quadratic equation
 * in E_b; the physical root gives the maximum.
 *
 * @param m_a,m_A,m_b,m_B Rest masses (amu)
 * @param E_a_lab Projectile energy (MeV)
 * @param Q_val Q-value (MeV)
 * @return Maximum ejectile energy (MeV)
 */
double ejectile_energy_max(double m_a, double m_A, double m_b, double m_B,
                            double E_a_lab, double Q_val);

/**
 * @brief Minimum ejectile energy in lab.
 * @param m_a,m_A,m_b,m_B Rest masses (amu)
 * @param E_a_lab Projectile energy (MeV)
 * @param Q_val Q-value (MeV)
 * @return Minimum ejectile energy (MeV)
 */
double ejectile_energy_min(double m_a, double m_A, double m_b, double m_B,
                            double E_a_lab, double Q_val);

/**
 * @brief Maximum lab scattering angle for a heavy ejectile.
 *
 * When m_b > m_a (e.g., pickup reaction producing heavy residual),
 * the ejectile is confined to a forward cone:
 *   sin(θ_max) = m_A·√[−Q/(E_a·(m_a+m_A))] · m_b/(m_b+m_B)
 *
 * @return Maximum lab angle (rad), or M_PI if no limit
 */
double scattering_angle_max(double m_a, double m_A, double m_b, double m_B,
                             double E_a_lab, double Q_val);

/**
 * @brief Reconstruct missing mass from measured ejectile momentum.
 *
 * Used in missing-mass spectroscopy (e.g., (p,2p), (e,e'p) reactions).
 *
 *   M_miss² = (p_a + p_A − p_b)²
 *
 * @param p_a,p_A,p_b Four-momenta arrays [E, px, py, pz] in MeV, MeV/c
 * @return Missing mass (MeV/c²)
 */
double missing_mass(const double p_a[4], const double p_A[4],
                     const double p_b[4]);

/* ============================================================================
 * Reaction Kinematics Solver (L5: Numerical Methods)
 * ============================================================================
 */

/**
 * @brief Solve for ejectile lab energy using Newton's method.
 *
 * The kinematics equation for E_b at fixed θ_lab is solved iteratively.
 * This is needed when m_b ≠ m_a and the energy-angle relationship
 * is not simply invertible.
 *
 * L5: Newton-Raphson applied to nuclear kinematics.
 *
 * @param m_a,m_A,m_b,m_B Masses (amu)
 * @param E_a_lab Projectile lab energy (MeV)
 * @param Q_val Q-value (MeV)
 * @param theta_lab Ejectile lab angle (rad)
 * @return E_b_lab (MeV); negative on convergence failure
 */
double solve_ejectile_energy(double m_a, double m_A, double m_b, double m_B,
                              double E_a_lab, double Q_val, double theta_lab);

/**
 * @brief Compute excitation energy of residual nucleus from kinematics.
 *
 * E_x = (M_B* − M_B_gs)c²
 * where M_B* is the invariant mass of the observed final state.
 *
 * @param m_b_obs Observed ejectile mass (MeV/c²)
 * @param p_b_lab Observed ejectile momentum magnitude (MeV/c)
 * @param E_b_lab Observed ejectile total energy (MeV)
 * @param m_B_gs Ground state mass of residual (MeV/c²)
 * @param s_invariant Mandelstam s (MeV²)
 * @return Excitation energy (MeV)
 */
double excitation_energy_from_kinematics(double m_b_obs, double p_b_lab,
                                          double E_b_lab, double m_B_gs,
                                          double s_invariant);

/**
 * @brief Compute the Jacobian dΩ_lab/dΩ_cm for two-body kinematics.
 *
 * Important for transforming differential cross sections between frames.
 *
 * J = (dΩ_lab/dΩ_cm) = sin(θ_lab)/sin(θ_cm) · |dθ_lab/dθ_cm|
 *
 * @param theta_cm CM angle (rad)
 * @param gamma Ratio v_cm / v_b'(cm)
 * @return Jacobian dΩ_lab/dΩ_cm (dimensionless)
 */
double kinematics_jacobian(double theta_cm, double gamma);

/**
 * @brief Compute the lab-frame solid angle transformation factor.
 *
 * dΩ_cm = J · dΩ_lab
 *
 * @param theta_cm CM angle (rad)
 * @param gamma v_cm / v_b'(cm)
 * @param[out] theta_lab Lab angle (rad)
 * @param[out] jacobian Jacobian dΩ_lab/dΩ_cm
 */
void solid_angle_transform(double theta_cm, double gamma,
                            double *theta_lab, double *jacobian);

/**
 * @brief Compute excitation energy of residual nucleus from kinematics.
 * E_x = M_B* - M_B_gs using four-momentum conservation.
 * L5: Excitation energy reconstruction in missing-mass spectroscopy.
 */
double excitation_energy_from_kinematics(double m_b_obs, double p_b_lab,
                                          double E_b_lab, double m_B_gs,
                                          double s_invariant);

/* ============================================================================
 * L3: Four-Momentum Algebra
 * ============================================================================
 */

/**
 * @brief Set four-momentum (E, px, py, pz) from mass and 3-momentum.
 * E = sqrt(m^2 + p^2).  L3: Four-momentum construction.
 */
void four_momentum_set(double m, double px, double py, double pz, double p[4]);

/**
 * @brief Lorentz boost of four-momentum along z-axis.
 * L3: Lorentz transformation — fundamental structure of special relativity.
 */
void lorentz_boost_z(const double p_in[4], double beta, double p_out[4]);

/**
 * @brief Invariant mass squared: m^2 = E^2 - p^2.
 * L3: Lorentz invariant quantity.
 */
double invariant_mass_squared(const double p[4]);

/**
 * @brief Rapidity: y = 0.5 * ln((E+p_z)/(E-p_z)).
 * L3: Additive under longitudinal boosts.
 */
double rapidity(const double p[4]);

/**
 * @brief Pseudorapidity: eta = -ln(tan(theta/2)).
 * L3: Massless limit of rapidity, used in collider physics.
 */
double pseudorapidity(double theta);

/**
 * @brief Transverse momentum magnitude.
 * p_T = sqrt(p_x^2 + p_y^2).  L3: Invariant under longitudinal boosts.
 */
double transverse_momentum(const double p[4]);

/**
 * @brief Invariant mass from two daughter particles.
 * M^2 = m1^2+m2^2 + 2*(E1*E2 - p1*p2*cos(theta12)).
 * L5: Invariant mass reconstruction for resonance identification.
 */
double invariant_mass_two_body(double m1, double E1, double p1,
                                double m2, double E2, double p2,
                                double cos_theta12);

/**
 * @brief Opening angle between two decay products.
 * L5: Diagnostic for particle decays.
 */
double opening_angle(double M_parent, double m1, double E1, double p1,
                      double m2, double E2, double p2);

#endif /* NR_KINEMATICS_H */
