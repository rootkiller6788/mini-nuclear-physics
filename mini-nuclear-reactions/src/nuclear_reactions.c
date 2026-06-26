/**
 * @file nuclear_reactions.c
 * @brief Core nuclear reaction kinematics, cross sections, and neutron physics.
 *
 * Implements all fundamental functions declared in nuclear_reactions.h.
 * Covers L1-L6 knowledge levels: definitions through canonical systems.
 *
 * Reference: Krane "Introductory Nuclear Physics" Ch. 11-12,
 *            MIT 22.101 Applied Nuclear Physics.
 */

#include "../include/nuclear_reactions.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L1: Nuclide Helpers
 * ============================================================================
 */

Nuclide nuclide_create(int Z, int A, double mass_excess)
{
    Nuclide n;
    n.Z = Z;
    n.A = A;
    n.mass_excess = mass_excess;
    static const char *syms[] = {
        "n","H","He","Li","Be","B","C","N","O","F",
        "Ne","Na","Mg","Al","Si","P","S","Cl","Ar","K",
        "Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu",
        "Zn","Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y",
        "Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In",
        "Sn","Sb","Te","I","Xe","Cs","Ba","La","Ce","Pr",
        "Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm",
        "Yb","Lu","Hf","Ta","W","Re","Os","Ir","Pt","Au",
        "Hg","Tl","Pb","Bi","Po","At","Rn","Fr","Ra","Ac",
        "Th","Pa","U","Np","Pu","Am","Cm","Bk","Cf","Es",
        "Fm","Md","No","Lr","Rf","Db","Sg","Bh","Hs","Mt",
        "Ds","Rg","Cn","Nh","Fl","Mc","Lv","Ts","Og"
    };
    if (Z >= 0 && Z <= 118) {
        snprintf(n.symbol, sizeof(n.symbol), "%s%d", syms[Z], A);
    } else {
        snprintf(n.symbol, sizeof(n.symbol), "Z%dA%d", Z, A);
    }
    return n;
}

int nuclide_equals(const Nuclide *a, const Nuclide *b)
{
    if (!a || !b) return 0;
    return (a->Z == b->Z && a->A == b->A);
}

double nuclide_atomic_mass_amu(const Nuclide *n)
{
    if (!n) return 0.0;
    return (double)n->A + n->mass_excess / AMU_TO_MEV;
}

void reaction_channel_init(const Nuclide *a, const Nuclide *A,
                            const Nuclide *b, const Nuclide *B,
                            ReactionChannel *ch)
{
    if (!a || !A || !b || !B || !ch) return;
    ch->projectile = *a;
    ch->target     = *A;
    ch->ejectile   = *b;
    ch->residual   = *B;
    ch->Q_value    = nuclear_Q_value(a, A, b, B);
    ch->is_open    = (ch->Q_value >= 0.0) ? 1 : 0;
}

/* ============================================================================
 * L4: Q-value and Threshold Energies
 * ============================================================================
 */

double nuclear_Q_value(const Nuclide *a, const Nuclide *A,
                        const Nuclide *b, const Nuclide *B)
{
    if (!a || !A || !b || !B) return 0.0;
    return a->mass_excess + A->mass_excess
         - b->mass_excess - B->mass_excess;
}

double threshold_energy_lab(double Q_value, double m_a, double m_A)
{
    if (Q_value >= 0.0) return 0.0;
    return -Q_value * (m_a + m_A) / m_A;
}

double threshold_energy_coulomb(double Q_value, double m_a, double m_A,
                                 int Z_a, int Z_A, int A_a, int A_A)
{
    double E_kin = threshold_energy_lab(Q_value, m_a, m_A);
    double R_a = 1.2 * pow((double)A_a, 1.0/3.0);
    double R_A = 1.2 * pow((double)A_A, 1.0/3.0);
    double V_C = (double)(Z_a * Z_A) * E2_MEV_FM / (R_a + R_A);
    return (E_kin > V_C) ? E_kin : V_C;
}

/* ============================================================================
 * L3-L4: Two-Body Kinematics
 * ============================================================================
 */

static double quadratic_larger_root(double a, double b, double c)
{
    double disc = b*b - 4.0*a*c;
    if (disc < 0.0 || fabs(a) < 1e-15) return -1.0;
    double sqrt_disc = sqrt(disc);
    double r1 = (-b + sqrt_disc) / (2.0 * a);
    double r2 = (-b - sqrt_disc) / (2.0 * a);
    return (r1 > r2) ? r1 : r2;
}

void reaction_kinematics_nr(double m_a, double m_A, double m_b, double m_B,
                             double E_a_lab, double Q_val, double theta_lab,
                             ReactionKinematics *kin)
{
    if (!kin) return;
    memset(kin, 0, sizeof(ReactionKinematics));
    kin->E_a_lab = E_a_lab;
    kin->theta_b_lab = theta_lab;
    kin->phi_b_lab = 0.0;
    kin->reduced_mass = reduced_mass_amu(m_a, m_A);
    double M_total = m_a + m_A;
    kin->E_cm = (m_A / M_total) * E_a_lab;
    kin->k_initial = wave_number_cm(kin->reduced_mass, kin->E_cm);
    double E_cm_exit = kin->E_cm + Q_val;
    if (E_cm_exit <= 0.0) { return; }
    double mu_exit = reduced_mass_amu(m_b, m_B);
    kin->k_final = wave_number_cm(mu_exit, E_cm_exit);
    double fac1 = m_b + m_B;
    double fac2 = -2.0 * sqrt(m_a * m_b * E_a_lab) * cos(theta_lab);
    double fac3 = (m_A - m_a) * E_a_lab / M_total - m_B * Q_val;
    double sqrt_Eb = quadratic_larger_root(fac1, fac2, fac3);
    kin->E_b_lab = (sqrt_Eb > 0.0) ? sqrt_Eb * sqrt_Eb : 0.0;
    kin->E_B_lab = E_a_lab + Q_val - kin->E_b_lab;
    if (kin->E_B_lab < 0.0) kin->E_B_lab = 0.0;
    kin->E_b_cm = E_cm_exit * (m_B / (m_b + m_B));
    kin->E_B_cm = E_cm_exit * (m_b / (m_b + m_B));
    double v_cm = sqrt(2.0 * kin->E_cm / kin->reduced_mass);
    double v_b_cm = sqrt(2.0 * E_cm_exit * m_B / (m_b * (m_b + m_B)));
    double gamma = (v_b_cm > 1e-15) ? v_cm / v_b_cm : 0.0;
    double sin_lab = sin(theta_lab);
    double cos_lab = cos(theta_lab);
    double gs2 = gamma * gamma * sin_lab * sin_lab;
    if (gs2 < 1.0) {
        double sqrt_term = sqrt(1.0 - gs2);
        double c1 = -gamma * sin_lab * sin_lab + cos_lab * sqrt_term;
        double c2 = -gamma * sin_lab * sin_lab - cos_lab * sqrt_term;
        double cos_cm = (c1 >= -1.0 && c1 <= 1.0) ? c1 : c2;
        if (cos_cm < -1.0) cos_cm = -1.0;
        if (cos_cm >  1.0) cos_cm =  1.0;
        kin->theta_cm = acos(cos_cm);
    } else { kin->theta_cm = 0.0; }
    double cos_cm = cos(kin->theta_cm);
    double denom = fabs(1.0 + gamma * cos_cm);
    if (denom > 1e-12) {
        double numer = pow(1.0 + gamma*gamma + 2.0*gamma*cos_cm, 1.5);
        kin->jacobian = numer / denom;
    } else { kin->jacobian = 0.0; }
}

void reaction_kinematics_relativistic(double m_a, double m_A,
                                       double m_b, double m_B,
                                       double T_a_lab, double theta_cm,
                                       ReactionKinematics *kin)
{
    if (!kin) return;
    memset(kin, 0, sizeof(ReactionKinematics));
    double E_a = m_a + T_a_lab;
    double s = m_a*m_a + m_A*m_A + 2.0 * m_A * E_a;
    double sqs = sqrt(s);
    kin->E_cm = sqs - m_a - m_A;
    kin->theta_cm = theta_cm;
    double term_i = (s - (m_a+m_A)*(m_a+m_A)) * (s - (m_a-m_A)*(m_a-m_A));
    double term_f = (s - (m_b+m_B)*(m_b+m_B)) * (s - (m_b-m_B)*(m_b-m_B));
    if (term_i < 0.0 || term_f < 0.0) return;
    double p_i_cm = sqrt(term_i) / (2.0 * sqs);
    double p_f_cm = sqrt(term_f) / (2.0 * sqs);
    double E_b_cm = (s + m_b*m_b - m_B*m_B) / (2.0 * sqs);
    kin->E_b_cm = E_b_cm - m_b;
    kin->E_B_cm = sqs - E_b_cm - m_B;
    double denom_s = (s - m_a*m_a - m_A*m_A);
    double beta = sqrt(1.0 - 4.0*s*m_A*m_A / (denom_s * denom_s));
    double gamma_l = 1.0 / sqrt(1.0 - beta*beta);
    double E_b_lab = gamma_l * (E_b_cm + beta * p_f_cm * cos(theta_cm));
    double p_b_par  = gamma_l * (p_f_cm * cos(theta_cm) + beta * E_b_cm);
    double p_b_perp = p_f_cm * sin(theta_cm);
    kin->E_b_lab = E_b_lab - m_b;
    kin->k_initial = p_i_cm / HBARC_MEV_FM;
    kin->k_final   = p_f_cm / HBARC_MEV_FM;
    kin->theta_b_lab = atan2(p_b_perp, p_b_par);
    if (kin->theta_b_lab < 0.0) kin->theta_b_lab += M_PI;
    kin->E_a_lab = T_a_lab;
    kin->E_B_lab = T_a_lab + m_a + m_A - E_b_lab - m_b - m_B;
}

void cm_to_lab_transform(double theta_cm, double gamma,
                          double dsigmadOmega_cm,
                          double *theta_lab, double *dsigmadOmega_lab)
{
    if (!theta_lab || !dsigmadOmega_lab) return;
    double cos_cm = cos(theta_cm);
    double sin_cm = sin(theta_cm);
    *theta_lab = atan2(sin_cm, gamma + cos_cm);
    if (*theta_lab < 0.0) *theta_lab += M_PI;
    double denom = fabs(1.0 + gamma * cos_cm);
    if (denom < 1e-12) {
        *dsigmadOmega_lab = 0.0;
    } else {
        double numer = pow(1.0 + gamma*gamma + 2.0*gamma*cos_cm, 1.5);
        *dsigmadOmega_lab = dsigmadOmega_cm * denom / numer;
    }
}

/* ============================================================================
 * L3: Kinematic Helper Functions
 * ============================================================================
 */

double reduced_mass_amu(double m1, double m2)
{
    if (m1 <= 0.0 || m2 <= 0.0) return 0.0;
    return m1 * m2 / (m1 + m2);
}

double sommerfeld_parameter(int Z1, int Z2, double mu, double E_cm)
{
    if (E_cm <= 0.0 || mu <= 0.0) return 1e100;
    return 0.1575 * (double)(Z1 * Z2) * sqrt(mu / E_cm);
}

double wave_number_cm(double mu, double E_cm)
{
    if (mu <= 0.0 || E_cm <= 0.0) return 0.0;
    return 0.2187 * sqrt(mu * E_cm);
}

double reduced_wavelength(double k)
{
    return (k > 0.0) ? 1.0 / k : 0.0;
}

double two_mu_over_hbar2(double mu)
{
    if (mu <= 0.0) return 0.0;
    return 0.04785 * mu;
}

/* ============================================================================
 * L4: Cross Section Computations
 * ============================================================================
 */

double rutherford_dsigma_domega(int Z1, int Z2, double E_cm, double theta_cm)
{
    if (E_cm <= 0.0) return 0.0;
    double sh = sin(theta_cm / 2.0);
    if (sh < 1e-10) return 0.0;
    double amp = (double)(Z1 * Z2) * E2_MEV_FM / (4.0 * E_cm);
    double dsig_fm2 = amp * amp / (sh * sh * sh * sh);
    return dsig_fm2 * 0.01;
}

double mott_dsigma_domega(int Z1, int Z2, double E_cm, double theta_cm,
                           double beta)
{
    double ruth = rutherford_dsigma_domega(Z1, Z2, E_cm, theta_cm);
    double s2 = sin(theta_cm / 2.0);
    double mf = 1.0 - beta * beta * s2 * s2;
    if (mf < 0.0) mf = 0.0;
    return ruth * mf;
}

double geometric_cross_section(double r0, int A1, int A2)
{
    double R1 = r0 * pow((double)A1, 1.0/3.0);
    double R2 = r0 * pow((double)A2, 1.0/3.0);
    double sigma_fm2 = M_PI * (R1 + R2) * (R1 + R2);
    return sigma_fm2 * 0.01;
}

double coulomb_barrier(double r0, int Z1, int Z2, int A1, int A2)
{
    double R1 = r0 * pow((double)A1, 1.0/3.0);
    double R2 = r0 * pow((double)A2, 1.0/3.0);
    double R_sum = R1 + R2;
    return (R_sum > 0.0) ? (double)(Z1 * Z2) * E2_MEV_FM / R_sum : 0.0;
}

double gamow_penetration_factor(int Z1, int Z2, double mu, double E_cm)
{
    double eta = sommerfeld_parameter(Z1, Z2, mu, E_cm);
    double exponent = -2.0 * M_PI * eta;
    if (exponent < -700.0) return 0.0;
    if (exponent > 0.0) return 1.0;
    return exp(exponent);
}

double gamow_penetration_factor_l(int Z1, int Z2, double mu,
                                   double E_cm, int l)
{
    double eta = sommerfeld_parameter(Z1, Z2, mu, E_cm);
    if (eta <= 0.0 || E_cm <= 0.0) return 0.0;
    double exponent = -2.0 * M_PI * eta;
    if (l > 0) exponent -= (double)(l * (l + 1)) / eta;
    if (exponent < -700.0) return 0.0;
    if (exponent > 0.0) return 1.0;
    return exp(exponent);
}

double s_factor(double E_cm, double sigma, double eta)
{
    if (E_cm <= 0.0) return 0.0;
    return E_cm * sigma * exp(2.0 * M_PI * eta);
}

/* ============================================================================
 * L6: Neutron Physics
 * ============================================================================
 */

double one_over_v_cross_section(double sigma_thermal, double E_neutron)
{
    if (E_neutron <= 0.0) return sigma_thermal;
    return sigma_thermal * sqrt(0.0253 / E_neutron);
}

double neutron_mean_free_path(double sigma_tot, double density,
                               double molar_mass)
{
    if (sigma_tot <= 0.0 || density <= 0.0 || molar_mass <= 0.0)
        return 1e100;
    double N_A = 6.02214076e23;
    double n_density = density * N_A / molar_mass;
    double sigma_cm2 = sigma_tot * 1.0e-24;
    return 1.0 / (n_density * sigma_cm2);
}

double neutron_xi_average(int A)
{
    if (A == 1) return 1.0;
    if (A <= 0) return 0.0;
    double a = (double)A;
    double ratio = (a + 1.0) / (a - 1.0);
    return 1.0 - ((a-1.0)*(a-1.0) / (2.0*a)) * log(ratio);
}

double collisions_to_thermalize(double E_initial, double E_final,
                                 int A_moderator)
{
    double xi = neutron_xi_average(A_moderator);
    if (xi <= 0.0 || E_final <= 0.0 || E_initial <= E_final) return 0.0;
    return log(E_initial / E_final) / xi;
}

double neutron_lethargy(double E, double E_ref)
{
    if (E <= 0.0 || E_ref <= 0.0) return 0.0;
    return log(E_ref / E);
}

/* ============================================================================
 * L2-L4: Compound Nucleus and Level Statistics
 * ============================================================================
 */

double compound_nucleus_formation_xs(double k, double R)
{
    if (k <= 0.0 || R <= 0.0) return 0.0;
    int l_max = (int)(k * R);
    double lambda_bar = 1.0 / k;
    double l_max_p1 = (double)(l_max + 1);
    double sigma_fm2 = M_PI * lambda_bar * lambda_bar * l_max_p1 * l_max_p1;
    return sigma_fm2 * 0.01;
}

double average_level_spacing_estimate(int A, double S_n)
{
    double a = (double)A / 8.0;
    if (a <= 0.0 || S_n <= 0.0) return 1.0;
    double exponent = 2.0 * sqrt(a * S_n);
    if (exponent > 700.0) return 0.0;
    return exp(-exponent);
}

/* ============================================================================
 * L6: Fission Systematics
 * ============================================================================
 */

double fission_kinetic_energy_viola(int Z_cn, int A_cn)
{
    double z2_a13 = (double)(Z_cn * Z_cn) / pow((double)A_cn, 1.0/3.0);
    return 0.1189 * z2_a13 + 7.3;
}

int fission_light_fragment_A(int A_cn, int Z_cn)
{
    double z2a = (double)(Z_cn * Z_cn) / (double)A_cn;
    double ratio = 0.375 + 0.0125 * (z2a - 35.0);
    if (ratio < 0.28) ratio = 0.28;
    if (ratio > 0.48) ratio = 0.48;
    return (int)(A_cn * ratio);
}