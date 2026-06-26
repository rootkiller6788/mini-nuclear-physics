/**
 * hadron_structure.c — Form Factors, Structure Functions, PDFs, DIS
 *
 * Implements:
 *   - Electromagnetic form factors (Dirac, Pauli, Sachs, dipole, Kelly)
 *   - Deep Inelastic Scattering kinematics (Bjorken x, W, y)
 *   - Structure functions F_1, F_2, Callan-Gross relation
 *   - Parton distribution functions (valence, sea, gluon)
 *   - DGLAP evolution at leading order
 *
 * Reference: Thomson (2013), Halzen & Martin (1984),
 *            PDG "Structure Functions" (2024),
 *            Altarelli & Parisi (1977), Dokshitzer (1977), Gribov & Lipatov (1972)
 */

#include "hadron_structure.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─────────────────────────────────────────────────────────────────────
 * L1: Form Factor Kinematics
 * ───────────────────────────────────────────────────────────────────── */

double form_factor_tau(double Q2_GeV2, double M_GeV)
{
    if (M_GeV <= 0.0) return 0.0;
    return Q2_GeV2 / (4.0 * M_GeV * M_GeV);
}

double sachs_electric(double F1, double F2, double tau)
{
    return F1 - tau * F2;
}

double sachs_magnetic(double F1, double F2)
{
    return F1 + F2;
}

double dipole_form_factor(double Q2_GeV2, double Lambda2_GeV2)
{
    /* G_D(Q^2) = 1 / (1 + Q^2/Λ^2)^2
     *
     * For the proton: Λ^2 ≈ 0.71 GeV^2.
     * This empirical fit works remarkably well for Q^2 < few GeV^2.
     */
    double x = 1.0 + Q2_GeV2 / Lambda2_GeV2;
    return 1.0 / (x * x);
}

double kelly_form_factor_ratio(double Q2_GeV2, double A, double B,
                                double M_GeV)
{
    /* Kelly parameterization: G/G_D = 1 + A τ/(1 + B τ)
     *
     * For the proton electric form factor:
     *   A ≈ -0.24, B ≈ 10.98 (Kelly 2004)
     */
    double tau = form_factor_tau(Q2_GeV2, M_GeV);
    double ratio = 1.0 + A * tau / (1.0 + B * tau);
    return ratio;
}

double proton_charge_radius_dipole_fm(void)
{
    /* <r^2> = -6 dG_E/dQ^2 |_{Q^2=0}
     *
     * For the dipole form factor G_D(Q^2) = 1/(1+Q^2/Λ^2)^2:
     *   dG_D/dQ^2 = -2/(Λ^2) * 1/(1+Q^2/Λ^2)^3
     * At Q^2=0: dG_D/dQ^2 = -2/Λ^2
     *
     * Therefore: <r^2> = -6 * (-2/Λ^2) = 12/Λ^2
     *
     * With Λ^2 = 0.71 GeV^2:
     *   <r^2> = 12/0.71 GeV^-2
     *   r_rms = sqrt(12/0.71) / (ħc) fm
     */
    double Lambda2 = 0.71; /* GeV^2 */
    double r2_GeVinv2 = 12.0 / Lambda2;
    double r_fm = sqrt(r2_GeVinv2) * 0.1973269804; /* convert GeV^-1 to fm */
    return r_fm;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: DIS Kinematics
 * ───────────────────────────────────────────────────────────────────── */

double bjorken_x(double Q2_GeV2, double nu_GeV, double M_GeV)
{
    /* x = Q^2 / (2 M ν)
     *
     * Physical range: 0 < x ≤ 1
     * x = 1 corresponds to elastic scattering (W=M).
     */
    if (M_GeV <= 0.0 || nu_GeV <= 0.0) return 0.0;
    double x = Q2_GeV2 / (2.0 * M_GeV * nu_GeV);
    if (x > 1.0) x = 1.0;
    if (x < 0.0) x = 0.0;
    return x;
}

double dis_invariant_mass_GeV(double M_GeV, double Q2_GeV2, double x)
{
    /* W^2 = M^2 + Q^2 (1-x)/x
     *
     * For elastic scattering: x=1 → W=M.
     * For inelastic: x<1 → W>M.
     * For DIS: W > 2 GeV (above resonance region).
     */
    if (x <= 0.0 || x > 1.0) return M_GeV;
    double W_sq = M_GeV * M_GeV + Q2_GeV2 * (1.0 - x) / x;
    if (W_sq < 0.0) return 0.0;
    return sqrt(W_sq);
}

double dis_inelasticity(double nu_GeV, double E_beam_GeV)
{
    /* y = ν / E_beam
     *
     * Physical range: 0 < y ≤ 1
     */
    if (E_beam_GeV <= 0.0) return 0.0;
    double y = nu_GeV / E_beam_GeV;
    if (y > 1.0) y = 1.0;
    if (y < 0.0) y = 0.0;
    return y;
}

int is_dis_regime(double Q2_GeV2, double W_GeV)
{
    /* DIS regime: Q^2 > 1 GeV^2 AND W > 2 GeV
     * Below these cuts, we are in the resonance or
     * quasi-elastic scattering regime. */
    return (Q2_GeV2 > 1.0 && W_GeV > 2.0) ? 1 : 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: Structure Functions (Quark-Parton Model)
 * ───────────────────────────────────────────────────────────────────── */

double structure_function_F2_proton(double x, int n_flavors,
                                     const double q_dist[],
                                     const double qbar_dist[])
{
    /* F_2^{ep}(x) = x Σ_f e_f^2 [q_f(x) + q̄_f(x)]
     *
     * In the QPM at leading order.
     *
     * q_dist: [u, d, s, c, b] (number distributions, not x times)
     * qbar_dist: [ū, d̄, s̄, c̄, b̄]
     */

    if (!q_dist || !qbar_dist) return 0.0;

    /* Quark charges squared */
    static const double e2[5] = {
        (2.0/3.0)*(2.0/3.0),  /* u: 4/9 */
        (1.0/3.0)*(1.0/3.0),  /* d: 1/9 */
        (1.0/3.0)*(1.0/3.0),  /* s: 1/9 */
        (2.0/3.0)*(2.0/3.0),  /* c: 4/9 */
        (1.0/3.0)*(1.0/3.0)   /* b: 1/9 */
    };

    double F2 = 0.0;
    int nf = (n_flavors > 5) ? 5 : n_flavors;
    for (int f = 0; f < nf; f++) {
        F2 += e2[f] * (q_dist[f] + qbar_dist[f]);
    }
    return x * F2;
}

double callan_gross_ratio(double F2, double F1, double x)
{
    /* Callan-Gross relation for spin-1/2 partons:
     *   F_2 = 2x F_1
     *
     * The ratio R = F_2 / (2x F_1) should equal 1 in the naive QPM.
     * For spin-0 partons, the relation is F_1 = 0, so R → ∞.
     *
     * Early SLAC experiments confirmed R ≈ 1, providing strong
     * evidence that partons are spin-1/2 (quarks).
     */
    if (fabs(F1) < 1e-15 || x <= 0.0) return 1.0;
    return F2 / (2.0 * x * F1);
}

double gottfried_integrand(double F2p, double F2n, double x)
{
    /* Gottfried sum: S_G = ∫ (F_2^p - F_2^n)/x dx
     *
     * This tests the flavor symmetry of the nucleon sea.
     * If the sea is flavor-symmetric (ū = d̄), S_G = 1/3.
     *
     * NMC measurement (1991): S_G = 0.235 ± 0.026
     * → d̄ exceeds ū in the proton ("Gottfried sum rule violation").
     */
    if (x <= 0.0) return 0.0;
    return (F2p - F2n) / x;
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: Parton Distribution Functions — Simple Parameterizations
 * ───────────────────────────────────────────────────────────────────── */

double valence_pdf(double x, double A, double alpha, double beta)
{
    /* x q_v(x) = A x^α (1-x)^β
     *
     * Normalization: ∫_0^1 q_v(x) dx is fixed by valence sum rules.
     * For u_v: A_u = 2 / B(α_u, β_u+1)
     * For d_v: A_d = 1 / B(α_d, β_d+1)
     *
     * where B is the Euler beta function.
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;
    return A * pow(x, alpha) * pow(1.0 - x, beta);
}

double sea_pdf(double x, double A_S, double alpha_S, double beta_S)
{
    /* x S(x) = A_S x^{α_S} (1-x)^{β_S}
     *
     * Sea quarks are generated by gluon splitting at all x.
     * Typically α_S < 0 (sea diverges at low x).
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;
    return A_S * pow(x, alpha_S) * pow(1.0 - x, beta_S);
}

double gluon_pdf(double x, double A_g, double alpha_g, double beta_g)
{
    /* x g(x) = A_g x^{α_g} (1-x)^{β_g}
     *
     * Gluons dominate at low x and carry ~50% of the proton momentum.
     * Typically α_g < 0 at low scales.
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;
    return A_g * pow(x, alpha_g) * pow(1.0 - x, beta_g);
}

/* ─────────────────────────────────────────────────────────────────────
 * L3: Momentum Sum Rule
 * ───────────────────────────────────────────────────────────────────── */

/**
 * Internal: Simpson rule integration of a function f(x) on [0,1].
 */
static double simpson_integrate(double (*f)(double, void*), void *params,
                                double x_min, double x_max, int n_points)
{
    if (n_points < 2 || n_points % 2 != 0) n_points = 100;
    double h = (x_max - x_min) / n_points;
    double integral = f(x_min, params) + f(x_max, params);

    for (int i = 1; i < n_points; i++) {
        double x = x_min + i * h;
        double fx = f(x, params);
        if (i % 2 == 0) {
            integral += 2.0 * fx;
        } else {
            integral += 4.0 * fx;
        }
    }
    return integral * h / 3.0;
}

/**
 * Structure for passing PDF parameters to the integrand function.
 */
typedef struct {
    int n_flavors;
    const double *A_val, *alpha_val, *beta_val;
    const double *A_sea, *alpha_sea, *beta_sea;
    double A_g, alpha_g, beta_g;
} PdfParams;

static double momentum_integrand(double x, void *params)
{
    PdfParams *p = (PdfParams *)params;
    double sum = 0.0;

    /* Valence contributions: ∫ u_v dx = 2, ∫ d_v dx = 1, others = 0 */
    for (int f = 0; f < p->n_flavors; f++) {
        sum += p->A_val[f] * pow(x, p->alpha_val[f]) * pow(1.0 - x, p->beta_val[f]);
    }

    /* Sea contributions (quark + antiquark = 2 * sea per flavor) */
    for (int f = 0; f < p->n_flavors; f++) {
        sum += 2.0 * p->A_sea[f] * pow(x, p->alpha_sea[f]) * pow(1.0 - x, p->beta_sea[f]);
    }

    /* Gluon contribution */
    sum += p->A_g * pow(x, p->alpha_g) * pow(1.0 - x, p->beta_g);

    return sum;
}

double momentum_sum_rule(int n_flavors,
                         const double A_val[], const double alpha_val[],
                         const double beta_val[],
                         const double A_sea[], const double alpha_sea[],
                         const double beta_sea[],
                         double A_g, double alpha_g, double beta_g,
                         int n_points)
{
    PdfParams p;
    p.n_flavors = n_flavors;
    p.A_val = A_val;
    p.alpha_val = alpha_val;
    p.beta_val = beta_val;
    p.A_sea = A_sea;
    p.alpha_sea = alpha_sea;
    p.beta_sea = beta_sea;
    p.A_g = A_g;
    p.alpha_g = alpha_g;
    p.beta_g = beta_g;

    /* Integrate x*Σ(x) + x*g(x) from x_min to 1 */
    /* Use x_min = 1e-4 to avoid the singularity at x=0 */
    double integral = simpson_integrate(momentum_integrand, &p,
                                         1e-4, 1.0, n_points);

    /* Also integrate from 0 to x_min analytically using low-x behavior */
    /* For small x, x*f(x) ~ x^{alpha+1}, integral ~ x_min^{alpha+1}/(alpha+1) */
    double low_x_contrib = 0.0;
    for (int f = 0; f < n_flavors; f++) {
        double alpha_v = p.alpha_val[f] + 1.0;
        if (alpha_v > -1.0) {
            low_x_contrib += p.A_val[f] * pow(1e-4, alpha_v) / alpha_v;
        }
        double alpha_s = p.alpha_sea[f] + 1.0;
        if (alpha_s > -1.0) {
            low_x_contrib += 2.0 * p.A_sea[f] * pow(1e-4, alpha_s) / alpha_s;
        }
    }
    double alpha_g_eff = alpha_g + 1.0;
    if (alpha_g_eff > -1.0) {
        low_x_contrib += A_g * pow(1e-4, alpha_g_eff) / alpha_g_eff;
    }

    return integral + low_x_contrib;
}

/* ─────────────────────────────────────────────────────────────────────
 * L4: DGLAP Splitting Functions (LO)
 * ───────────────────────────────────────────────────────────────────── */

double dglap_P_qq_LO(double x)
{
    /* P_qq(x) = C_F * (1 + x^2) / (1 - x)_+
     *
     * where C_F = 4/3 for QCD and the "+" prescription is:
     *
     *   ∫_0^1 dx f(x)/(1-x)_+ = ∫_0^1 dx (f(x) - f(1))/(1-x)
     *
     * Regular part (for x < 1):
     *   P_qq(x) = C_F * (1 + x^2)/(1 - x)
     *
     * The singularity at x→1 is regularized by the "+" prescription
     * and the virtual corrections (which contribute at x=1).
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;

    double CF = 4.0 / 3.0;
    return CF * (1.0 + x * x) / (1.0 - x);
}

double dglap_P_qg_LO(double x)
{
    /* P_qg(x) = T_R * [x^2 + (1-x)^2]
     *
     * where T_R = 1/2.
     * This is the probability for gluon → qq̄ splitting.
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;

    double TR = 0.5;
    return TR * (x * x + (1.0 - x) * (1.0 - x));
}

double dglap_P_gq_LO(double x)
{
    /* P_gq(x) = C_F * [1 + (1-x)^2] / x
     *
     * This is the probability for quark → gluon splitting.
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;

    double CF = 4.0 / 3.0;
    return CF * (1.0 + (1.0 - x) * (1.0 - x)) / x;
}

double dglap_P_gg_LO(double x)
{
    /* P_gg(x) = 2 C_A [x/(1-x)_+ + (1-x)/x + x(1-x)]
     *
     * where C_A = 3 for SU(3).
     *
     * For x < 1 (excluding the + prescription and δ(1-x) terms):
     */
    if (x <= 0.0 || x >= 1.0) return 0.0;

    double CA = 3.0;
    return 2.0 * CA * (x / (1.0 - x) + (1.0 - x) / x + x * (1.0 - x));
}

/* ─────────────────────────────────────────────────────────────────────
 * L4: DGLAP Evolution Step
 * ───────────────────────────────────────────────────────────────────── */

int dglap_evolve_step(int n_flavors, int n_x, const double *x_grid,
                      const double *Sigma_in, const double *g_in,
                      double *Sigma_out, double *g_out,
                      double dlnQ2, double alpha_s)
{
    if (!x_grid || !Sigma_in || !g_in || !Sigma_out || !g_out) return -1;
    if (n_x < 3) return -1;

    /* DGLAP evolution at LO (single step, Euler method):
     *
     *   dΣ/d ln Q^2 = (α_s/2π) [P_qq ⊗ Σ + 2 n_f P_qg ⊗ g]
     *   dg/d ln Q^2 = (α_s/2π) [P_gq ⊗ Σ + P_gg ⊗ g]
     *
     * The convolution (P ⊗ f)(x) = ∫_x^1 (dy/y) P(x/y) f(y).
     *
     * Numerically, we compute this on a grid in x.
     */

    double prefactor = alpha_s / (2.0 * M_PI) * dlnQ2;

    for (int i = 0; i < n_x; i++) {
        double xi = x_grid[i];
        if (xi <= 0.0 || xi >= 1.0) {
            Sigma_out[i] = Sigma_in[i];
            g_out[i] = g_in[i];
            continue;
        }

        /* Convolution P_qq ⊗ Σ */
        double conv_qq = 0.0;
        double conv_qg = 0.0;
        double conv_gq = 0.0;
        double conv_gg = 0.0;

        for (int j = i; j < n_x; j++) {
            double y = x_grid[j];
            if (y < xi) continue;

            double z = xi / y;  /* splitting fraction */
            if (z >= 1.0 || z <= 0.0) continue;

            double dy;
            if (j == 0) {
                dy = x_grid[1] - x_grid[0];
            } else if (j == n_x - 1) {
                dy = x_grid[n_x - 1] - x_grid[n_x - 2];
            } else {
                dy = (x_grid[j + 1] - x_grid[j - 1]) / 2.0;
            }

            double dyy = dy / y;

            conv_qq += dglap_P_qq_LO(z) * Sigma_in[j] * dyy;
            conv_qg += dglap_P_qg_LO(z) * g_in[j] * dyy;
            conv_gq += dglap_P_gq_LO(z) * Sigma_in[j] * dyy;
            conv_gg += dglap_P_gg_LO(z) * g_in[j] * dyy;
        }

        Sigma_out[i] = Sigma_in[i] + prefactor * (conv_qq + 2.0 * n_flavors * conv_qg);
        g_out[i]     = g_in[i]     + prefactor * (conv_gq + conv_gg);
    }

    return 0;
}
