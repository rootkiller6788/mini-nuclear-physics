/**
 * @file nuclear_structure.c
 * @brief Implementation: nuclear radius, binding energy, density, form factor, radial moments
 *
 * Knowledge coverage:
 *   L1: Radius formula R=r0*A^(1/3), SEMF 5-term energy decomposition
 *   L2: Liquid drop model, Woods-Saxon density, nuclear matter saturation
 *   L3: Fermi-Dirac distributions, numerical radial moment integrals
 *   L4: Bethe-Weizsacker formula, nuclear matter EOS with symmetry energy
 *   L5: Simpson integration for form factors and radial moments
 *   L6: Canonical radius values and binding energies for stable nuclei
 *
 * Course alignment: MIT 22.101 S2-4, Krane Ch.3-4, Wong Ch.2-3
 *
 * References:
 *   Hofstadter, Rev. Mod. Phys. 28, 214 (1956) -- e-scattering radius
 *   Bethe & Bacher, Rev. Mod. Phys. 8, 82 (1936) -- SEMF
 *   Woods & Saxon, Phys. Rev. 95, 577 (1954) -- density distribution
 *   Lattimer & Prakash, Phys. Rep. 333, 121 (2000) -- nuclear EOS
 */
#include "../include/nuclear_structure.h"
#include "../include/nuclear_constants.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define NS_INTEGRATION_POINTS  2000
#define NS_CUTOFF_MULT          12.0

/* helper: cube root with zero protection */
static double cb_root(double x) {
    return (x > 0.0) ? cbrt(x) : 0.0;
}

/* ======================================================================
 * L1: Nuclear Radius -- R = r0 * A^(1/3)  (Hofstadter 1956)
 * ====================================================================== */

NuclearRadius nuclear_radius_compute(double A, double r0) {
    NuclearRadius nr;
    memset(&nr, 0, sizeof(nr));
    nr.A = A;
    nr.r0 = r0;
    nr.radius_fm = r0 * cb_root(A);
    nr.radius_si = nr.radius_fm * NC_FM;
    nr.r0_neutron = NC_R0_NEUTRON;
    nr.radius_neutron_fm = nr.r0_neutron * cb_root(A);
    return nr;
}

NuclearRadius nuclear_radius_with_skin(double A, double Z) {
    NuclearRadius nr = nuclear_radius_compute(A, NC_R0);
    double N = A - Z;
    if (A > 20.0) {
        double asymmetry = (N - Z) / A;
        double skin = 0.10 + 0.35 * asymmetry;
        if (skin < 0.0) skin = 0.0;
        nr.radius_neutron_fm = nr.radius_fm + skin;
        if (nr.radius_neutron_fm < nr.radius_fm)
            nr.radius_neutron_fm = nr.radius_fm;
    }
    return nr;
}

/* ======================================================================
 * L2: Binding Energy -- Bethe-Weizsacker Semi-Empirical Mass Formula
 *
 * B(A,Z) = a_v*A - a_s*A^(2/3) - a_c*Z(Z-1)/A^(1/3)
 *          - a_a*(A-2Z)^2/A + delta(A,Z)
 *
 * Pairing: +a_p/sqrt(A) even-even, 0 odd-A, -a_p/sqrt(A) odd-odd
 * ====================================================================== */

static double pairing_delta(double A, double Z, double a_p) {
    int Ai = (int)(A + 0.5);
    int Zi = (int)(Z + 0.5);
    if (Ai % 2 == 0 && Zi % 2 == 0)
        return +a_p / sqrt(A);
    else if (Ai % 2 == 1)
        return 0.0;
    else
        return -a_p / sqrt(A);
}

BindingEnergy binding_energy_semi_empirical(double A, double Z) {
    return binding_energy_custom(A, Z,
        NC_BW_AV, NC_BW_AS, NC_BW_AC, NC_BW_AA, NC_BW_AP);
}

BindingEnergy binding_energy_custom(double A, double Z,
                                     double a_v, double a_s,
                                     double a_c, double a_a, double a_p) {
    BindingEnergy be;
    memset(&be, 0, sizeof(be));
    be.A = A;
    be.Z = Z;
    be.N = A - Z;
    be.a_v = a_v; be.a_s = a_s; be.a_c = a_c;
    be.a_a = a_a; be.a_p = a_p;

    double A13 = cb_root(A);
    double A23 = A13 * A13;

    be.volume_term    =  a_v * A;
    be.surface_term   = -a_s * A23;
    be.coulomb_term   = -a_c * Z * (Z - 1.0) / A13;
    be.asymmetry_term = -a_a * (A - 2.0 * Z) * (A - 2.0 * Z) / A;
    be.pairing_term   =  pairing_delta(A, Z, a_p);

    be.total_binding = be.volume_term + be.surface_term
        + be.coulomb_term + be.asymmetry_term + be.pairing_term;
    be.binding_per_nucleon = be.total_binding / A;
    be.mass_excess = 0.0;

    return be;
}

void binding_to_mass_excess(BindingEnergy *b) {
    if (!b || b->A <= 0.0) return;
    double mH  = 938.783;   /* hydrogen atomic mass [MeV/c^2] */
    double mn  = 939.565;   /* neutron mass [MeV/c^2] */
    double amu = 931.494;   /* 1 amu [MeV/c^2] */
    b->mass_excess = b->Z * mH + b->N * mn
                     - b->total_binding - b->A * amu;
}

double valley_of_stability_Z(double A) {
    /* d/dZ B(A,Z) = 0 => Z_stable = A / (2 + (a_c/2a_a)*A^(2/3)) */
    double ac2aa = NC_BW_AC / (2.0 * NC_BW_AA);
    return A / (2.0 + ac2aa * pow(A, 2.0/3.0));
}

/* ======================================================================
 * L3: Woods-Saxon (2pF) and 3-parameter Fermi density distributions
 *
 * 2pF: rho(r) = rho_0 / (1 + exp[(r - R)/a])
 * 3pF: rho(r) = rho_0 * (1 + w*(r/R)^2) / (1 + exp[(r - R)/a])
 *
 * rho_0 determined by normalization: integral rho(r) d^3r = A
 * Skin thickness: t_10-90 = 4a * ln(3) ~ 2.3 fm for heavy nuclei
 * ====================================================================== */

WoodsSaxon woods_saxon_init(double A, double r0, double a) {
    WoodsSaxon ws;
    memset(&ws, 0, sizeof(ws));
    ws.A = A;
    ws.R = r0 * cb_root(A);
    ws.a = a;

    double R = ws.R;
    double R3 = R * R * R;
    double vol_factor = 3.0 * A / (4.0 * M_PI * R3);
    /* diffuseness correction from integral expansion */
    double diff_corr = 1.0 + M_PI * M_PI * a * a / (R * R);
    ws.rho0 = vol_factor / diff_corr;
    ws.t = 4.0 * a * log(3.0);
    return ws;
}

double woods_saxon_density(const WoodsSaxon *ws, double r) {
    if (!ws) return 0.0;
    double arg = (r - ws->R) / ws->a;
    if (arg > 50.0) return 0.0;
    if (arg < -50.0) return ws->rho0;
    return ws->rho0 / (1.0 + exp(arg));
}

void woods_saxon_density_array(const WoodsSaxon *ws,
                                const double *r, int n, double *rho) {
    if (!ws || !r || !rho) return;
    for (int i = 0; i < n; i++) {
        rho[i] = woods_saxon_density(ws, r[i]);
    }
}

double woods_saxon_surface_thickness(const WoodsSaxon *ws) {
    return ws ? ws->t : 0.0;
}

Fermi3P fermi_3p_init(double A, double r0, double a, double w) {
    Fermi3P f3p;
    memset(&f3p, 0, sizeof(f3p));
    f3p.A = A;
    f3p.R = r0 * cb_root(A);
    f3p.a = a;
    f3p.w = w;

    double R = f3p.R;
    double R3 = R * R * R;
    double vol_factor = 3.0 * A / (4.0 * M_PI * R3);
    double diff_corr = 1.0 + M_PI * M_PI * a * a / (R * R);
    f3p.rho0 = vol_factor / diff_corr;
    return f3p;
}

double fermi_3p_density(const Fermi3P *f3p, double r) {
    if (!f3p) return 0.0;
    double arg = (r - f3p->R) / f3p->a;
    if (arg > 50.0) return 0.0;
    double w_factor = 1.0 + f3p->w * (r * r) / (f3p->R * f3p->R);
    if (arg < -50.0) return f3p->rho0 * w_factor;
    return f3p->rho0 * w_factor / (1.0 + exp(arg));
}

/* ======================================================================
 * L4: Nuclear Matter Equation of State
 *
 * Expansion of E/A around saturation density rho_sat = 0.16 fm^-3:
 *   E/A(rho,delta) = E/A|_sat + (K/18*rho_sat^2)*(rho-rho_sat)^2
 *                    + [J + L*(rho-rho_sat)/(3*rho_sat)] * delta^2
 *
 * where delta = (rho_n - rho_p)/rho is isospin asymmetry.
 * Pressure vanishes at saturation for symmetric matter (delta=0).
 *
 * Ref: Dutra et al., Phys. Rev. C 85, 035201 (2012)
 * ====================================================================== */

NuclearMatter nuclear_matter_init(void) {
    NuclearMatter nm;
    nm.rho_sat     = 0.16;    /* fm^-3 */
    nm.E_per_A_sat = -16.0;   /* MeV */
    nm.K_inf       = 230.0;   /* MeV */
    nm.J_sym       = 32.0;    /* MeV */
    nm.L_sym       = 50.0;    /* MeV */
    nm.K_sym       = -100.0;  /* MeV */
    nm.m_eff       = 0.70;    /* m_star/m */
    return nm;
}

double nuclear_matter_E_per_A(const NuclearMatter *nm, double rho, double delta) {
    if (!nm || rho <= 0.0) return 0.0;
    double dr = rho - nm->rho_sat;
    double E_sym = nm->J_sym + nm->L_sym * dr / (3.0 * nm->rho_sat);
    double E = nm->E_per_A_sat
        + (nm->K_inf / (18.0 * nm->rho_sat * nm->rho_sat)) * dr * dr
        + E_sym * delta * delta;
    return E;
}

double nuclear_matter_pressure(const NuclearMatter *nm, double rho, double delta) {
    if (!nm || rho <= 0.0) return 0.0;
    double dr = rho - nm->rho_sat;
    double dEdrho = (nm->K_inf / (9.0 * nm->rho_sat * nm->rho_sat)) * dr
        + (nm->L_sym / (3.0 * nm->rho_sat)) * delta * delta;
    /* P = rho^2 * d(E/A)/d(rho) */
    return rho * rho * dEdrho;
}

/* ======================================================================
 * L5: Form Factor -- Fourier transform of nuclear density
 *
 * F(q) = (4*pi/q) * integral_0^Rcut rho(r) * r * sin(qr) dr
 *
 * For q->0: F(0) = 1 by normalization
 * First diffraction minimum at q*R ~ 4.49 (j1 spherical Bessel zero)
 *
 * Ref: Hofstadter (1956), Eq. (18)
 * ====================================================================== */

FormFactor form_factor_alloc(int n_points) {
    FormFactor ff;
    memset(&ff, 0, sizeof(ff));
    ff.n_points = n_points;
    ff.q_values = (double *)calloc((size_t)n_points, sizeof(double));
    ff.F        = (double *)calloc((size_t)n_points, sizeof(double));
    ff.F2       = (double *)calloc((size_t)n_points, sizeof(double));
    return ff;
}

void form_factor_free(FormFactor *ff) {
    if (!ff) return;
    free(ff->q_values);
    free(ff->F);
    free(ff->F2);
    memset(ff, 0, sizeof(FormFactor));
}

void form_factor_woods_saxon(const WoodsSaxon *ws, FormFactor *ff) {
    if (!ws || !ff || ff->n_points < 1) return;

    double R_cut = ws->R + NS_CUTOFF_MULT * ws->a;
    int n = NS_INTEGRATION_POINTS;
    double dr = R_cut / (double)n;

    for (int iq = 0; iq < ff->n_points; iq++) {
        double q = ff->q_values[iq];
        if (q < 1e-12) {
            ff->F[iq]  = 1.0;
            ff->F2[iq] = 1.0;
            continue;
        }

        /* Simpson integration */
        double sum = 0.0;
        for (int j = 0; j <= n; j++) {
            double r = (double)j * dr;
            double rho_r = woods_saxon_density(ws, r);
            double integrand = rho_r * r * sin(q * r);
            if (j == 0 || j == n)
                sum += integrand;
            else if (j % 2 == 1)
                sum += 4.0 * integrand;
            else
                sum += 2.0 * integrand;
        }
        double F_val = (4.0 * M_PI / q) * (dr / 3.0) * sum;
        if (ws->A > 0.0) F_val /= ws->A;
        ff->F[iq]  = F_val;
        ff->F2[iq] = F_val * F_val;
    }
}

/* ======================================================================
 * L6: Radial Moments -- <r^k> = (4*pi/A)*integral rho(r)*r^(k+2) dr
 *
 * Key observable: RMS charge radius <r^2>^(1/2) from:
 *   - Elastic electron scattering (Hofstadter 1956)
 *   - Muonic atom X-ray transitions
 *   - Optical isotope shifts
 *
 * For uniform sphere: <r^2>^(1/2) = sqrt(3/5)*R
 * For Woods-Saxon:   <r^2>^(1/2) ~ sqrt(3/5)*R * [1 + 7*pi^2*a^2/(6*R^2)]^(1/2)
 * ====================================================================== */

RadialMoments radial_moments_alloc(int order) {
    RadialMoments rm;
    memset(&rm, 0, sizeof(rm));
    rm.order = order;
    rm.moments = (double *)calloc((size_t)(order + 1), sizeof(double));
    return rm;
}

void radial_moments_free(RadialMoments *rm) {
    if (!rm) return;
    free(rm->moments);
    memset(rm, 0, sizeof(RadialMoments));
}

void radial_moments_woods_saxon(const WoodsSaxon *ws, RadialMoments *rm) {
    if (!ws || !rm || !rm->moments) return;

    double R_cut = ws->R + NS_CUTOFF_MULT * ws->a;
    int n = NS_INTEGRATION_POINTS;
    double dr = R_cut / (double)n;

    for (int k = 0; k <= rm->order; k++) {
        double sum = 0.0;
        for (int j = 0; j <= n; j++) {
            double r = (double)j * dr;
            double rho_r = woods_saxon_density(ws, r);
            double integrand = rho_r * pow(r, (double)(k + 2));
            if (j == 0 || j == n)
                sum += integrand;
            else if (j % 2 == 1)
                sum += 4.0 * integrand;
            else
                sum += 2.0 * integrand;
        }
        rm->moments[k] = (4.0 * M_PI / ws->A) * (dr / 3.0) * sum;
    }

    /* Derived quantities */
    if (rm->order >= 2) {
        rm->rms = sqrt(rm->moments[2]);
        /* charge RMS corrected for finite proton size (0.84 fm) */
        double rp2 = 0.84 * 0.84;
        rm->rms_ch = sqrt(rm->moments[2] + rp2);
    }
}
