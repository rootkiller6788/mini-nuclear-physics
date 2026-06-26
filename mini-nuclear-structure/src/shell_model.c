/**
 * @file shell_model.c
 * @brief Implementation: nuclear shell model, spin-orbit coupling, magic numbers
 *
 * Knowledge coverage:
 *   L1: ShellState, ShellLevel, MagicNumbers — core quantum number definitions
 *   L2: Spin-orbit coupling, jj-coupling scheme, shell closure
 *   L3: Harmonic oscillator basis, angular momentum algebra, Clebsch-Gordan
 *   L4: Schrodinger equation with spin-orbit + l^2 terms (Nilsson Hamiltonian)
 *   L5: Numerov integration for radial wavefunctions, shell filling algorithm
 *   L6: Magic number generation, canonical shell closures
 *
 * Course alignment: MIT 22.101 S5-7, Krane Ch.5, Wong Ch.6-7
 *
 * References:
 *   Mayer, Phys. Rev. 75, 1969 (1949) — shell model
 *   Haxel, Jensen & Suess, Phys. Rev. 75, 1766 (1949) — magic numbers
 *   Nilsson, Mat. Fys. Medd. Dan. Vid. Selsk. 29, no.16 (1955) — deformed model
 *   Edmonds, "Angular Momentum in Quantum Mechanics" (1957)
 */
#include "../include/shell_model.h"
#include "../include/nuclear_constants.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/* ---- spectroscopic labels for l = 0..7 ---- */
static const char *spect_labels[] = {"s","p","d","f","g","h","i","j"};

/* ======================================================================
 * L1: Magic Numbers
 * ====================================================================== */

MagicNumbers magic_numbers_get(void) {
    MagicNumbers mn;
    memset(&mn, 0, sizeof(mn));
    int canonical[] = {2, 8, 20, 28, 50, 82, 126};
    int semi[] = {6, 14, 16, 32, 40, 56, 58, 64, 70, 80, 92, 108};
    mn.count = 7;
    mn.semi_count = 12;
    for (int i = 0; i < 7; i++) mn.numbers[i] = canonical[i];
    for (int i = 0; i < 12; i++) mn.semi_magic[i] = semi[i];
    return mn;
}

int is_magic_number(int N) {
    int magic[] = {2, 8, 20, 28, 50, 82, 126};
    for (int i = 0; i < 7; i++)
        if (N == magic[i]) return 1;
    return 0;
}

int is_semi_magic(int N) {
    int semi[] = {6, 14, 16, 32, 40, 56, 58, 64, 70, 80, 92, 108};
    for (int i = 0; i < 12; i++)
        if (N == semi[i]) return 1;
    return 0;
}

/* ======================================================================
 * L2: Spin-Orbit Coupling
 *
 * <l·s> = 1/2 [j(j+1) - l(l+1) - s(s+1)]
 *
 * For nucleons (s = 1/2):
 *   j = l + 1/2: <l·s> = +l/2
 *   j = l - 1/2: <l·s> = -(l+1)/2
 *
 * The spin-orbit splitting:
 *   V_ls(r) = -kappa * hw0 * (2*l·s)
 *   Delta_E = -kappa * hw0 * (2l+1)
 *
 * This splitting is responsible for the magic numbers:
 * high-j states (j=l+1/2) drop into the previous oscillator shell.
 *
 * Ref: Mayer (1949), Krane S5.2
 * ====================================================================== */

SpinOrbit spin_orbit_compute(int l, double j, double s) {
    SpinOrbit so;
    memset(&so, 0, sizeof(so));
    so.l = (double)l;
    so.s = s;
    so.j = j;
    /* <l·s> = [j(j+1) - l(l+1) - s(s+1)] / 2 */
    so.ls_expect = 0.5 * (j*(j+1.0) - (double)(l*(l+1)) - s*(s+1.0));
    return so;
}

double spin_orbit_splitting(int l, double hw0, double kappa) {
    /* Delta_E = kappa * hw0 * (2l+1) for the ls term */
    return kappa * hw0 * (double)(2*l + 1);
}

/* ======================================================================
 * L3: Harmonic Oscillator Shell Structure
 *
 * Energy: E_N = (N + 3/2) * hw0
 * Degeneracy of shell N: (N+1)(N+2) [including spin, before ls splitting]
 *
 * Shell N contains states with l = N, N-2, N-4, ..., 1 or 0
 * Each (n,l) has degeneracy 2(2l+1) from spin x orbital projection.
 *
 * Cumulative occupancy up to shell N:
 *   sum_{n=0}^N (n+1)(n+2) = (N+1)(N+2)(N+3)/3
 *
 * Without ls splitting: magic numbers at 2, 8, 20, 40, 70, 112, 168
 * With ls splitting:     magic numbers at 2, 8, 20, 28, 50, 82, 126
 * ====================================================================== */

double harmonic_oscillator_energy(int N, double hw0) {
    return ((double)N + 1.5) * hw0;
}

int ho_shell_degeneracy(int N) {
    return (N + 1) * (N + 2);
}

/* spectroscopic label for a given n, l, j: e.g. "0g9/2" */
static void make_label(int n, int l, double j, char *buf) {
    const char *lbl = (l >= 0 && l < 8) ? spect_labels[l] : "?";
    int num = (int)(2.0 * j);
    snprintf(buf, 8, "%d%s%d/2", n, lbl, num);
}

ShellLevel shell_level_compute(int n, int l, double j,
                                double hw0, double kappa, double mu) {
    ShellLevel sl;
    memset(&sl, 0, sizeof(sl));
    sl.n = n;
    sl.l = l;
    sl.j = j;

    int N_shell = 2*n + l;
    sl.N_shell = N_shell;

    /* Harmonic oscillator baseline */
    sl.e_ho = ((double)N_shell + 1.5) * hw0;

    /* Spin-orbit correction: -kappa * hw0 * 2*<l·s> */
    SpinOrbit so = spin_orbit_compute(l, j, 0.5);
    sl.e_ls = -kappa * hw0 * 2.0 * so.ls_expect;

    /* l^2 correction: -kappa * hw0 * mu * (<l^2> - <l^2>_N)
     * <l^2> = l(l+1)
     * <l^2>_N = N(N+3)/2  (average over shell N) */
    double l2 = (double)(l * (l + 1));
    double l2_N = (double)(N_shell * (N_shell + 3)) / 2.0;
    sl.e_ll = -kappa * hw0 * mu * (l2 - l2_N);

    sl.e_total = sl.e_ho + sl.e_ls + sl.e_ll;
    sl.degeneracy = (int)(2.0 * j + 1.0);
    sl.cumulative = 0;
    sl.is_magic = 0;

    make_label(n, l, j, sl.label);

    return sl;
}

/* ======================================================================
 * L4: Shell Spectrum Builder
 *
 * Generates all states up to N = max_N, sorts by energy,
 * and identifies magic number shell closures.
 *
 * The sorting is by the Nilsson-modified energies which include
 * spin-orbit and l^2 corrections that produce the correct magic numbers.
 * ====================================================================== */

/* comparison function for qsort */
static int compare_levels(const void *a, const void *b) {
    const ShellLevel *la = (const ShellLevel *)a;
    const ShellLevel *lb = (const ShellLevel *)b;
    if (la->e_total < lb->e_total) return -1;
    if (la->e_total > lb->e_total) return 1;
    /* degenerate: sort by j descending (higher j fills first) */
    if (la->j > lb->j) return -1;
    if (la->j < lb->j) return 1;
    return 0;
}

ShellSpectrum shell_spectrum_build(double hw0, double kappa, double mu, int max_N) {
    ShellSpectrum spec;
    memset(&spec, 0, sizeof(spec));
    spec.hw0 = hw0;
    spec.kappa = kappa;
    spec.mu = mu;

    /* count total levels: for each N, states with l = N, N-2, ..., 0 or 1
     * each l gives 2 states: j = l+1/2 and j = l-1/2 (for l>0) or j=1/2 (l=0) */
    int nlev = 0;
    for (int N = 0; N <= max_N; N++) {
        for (int l = N; l >= 0; l -= 2) {
            if (l == 0) {
                nlev += 1; /* only j = 1/2 */
            } else {
                nlev += 2; /* j = l+1/2 and j = l-1/2 */
            }
        }
    }

    spec.n_levels = nlev;
    spec.levels = (ShellLevel *)calloc((size_t)nlev, sizeof(ShellLevel));

    int idx = 0;
    for (int N = 0; N <= max_N; N++) {
        int n;
        for (int l = N; l >= 0; l -= 2) {
            n = (N - l) / 2;
            if (l == 0) {
                spec.levels[idx++] = shell_level_compute(n, l, 0.5, hw0, kappa, mu);
            } else {
                spec.levels[idx++] = shell_level_compute(n, l, (double)l + 0.5, hw0, kappa, mu);
                spec.levels[idx++] = shell_level_compute(n, l, (double)l - 0.5, hw0, kappa, mu);
            }
        }
    }

    /* sort by energy */
    qsort(spec.levels, (size_t)nlev, sizeof(ShellLevel), compare_levels);

    /* compute cumulative occupancy */
    int cum = 0;
    for (int i = 0; i < nlev; i++) {
        cum += spec.levels[i].degeneracy;
        spec.levels[i].cumulative = cum;
    }

    /* identify magic numbers: large gaps after a level */
    spec.n_magic = 0;
    for (int i = 0; i < nlev - 1; i++) {
        double gap = spec.levels[i+1].e_total - spec.levels[i].e_total;
        /* a magic number closure occurs when gap is unusually large */
        if (gap > 0.8 * hw0) { /* heuristic threshold */
            spec.levels[i].is_magic = 1;
            if (spec.n_magic < 8) {
                spec.magic_numbers[spec.n_magic++] = spec.levels[i].cumulative;
            }
        }
    }

    return spec;
}

void shell_spectrum_free(ShellSpectrum *spec) {
    if (!spec) return;
    free(spec->levels);
    memset(spec, 0, sizeof(ShellSpectrum));
}

void shell_gaps(const ShellSpectrum *spec, double *gaps) {
    if (!spec || !gaps || spec->n_levels < 2) return;
    for (int i = 0; i < spec->n_levels - 1; i++) {
        gaps[i] = spec->levels[i+1].e_total - spec->levels[i].e_total;
    }
}

/* ======================================================================
 * L5: Shell Filling (Aufbau principle)
 *
 * Fill single-particle levels from lowest energy up,
 * respecting Pauli exclusion principle.
 *
 * For given n_nucleons, compute occupancy fraction for each level.
 * The last partially filled level defines the valence space.
 * ====================================================================== */

void shell_fill(const ShellSpectrum *spec, int n_nucleons, double *occupancy) {
    if (!spec || !occupancy) return;
    int remaining = n_nucleons;
    for (int i = 0; i < spec->n_levels; i++) {
        int cap = spec->levels[i].degeneracy;
        if (remaining >= cap) {
            occupancy[i] = 1.0;
            remaining -= cap;
        } else if (remaining > 0) {
            occupancy[i] = (double)remaining / (double)cap;
            remaining = 0;
        } else {
            occupancy[i] = 0.0;
        }
    }
}

double valence_j(const ShellSpectrum *spec, const double *occupancy) {
    if (!spec || !occupancy) return 0.0;
    /* find the highest partially or fully occupied level */
    double best_j = 0.0;
    for (int i = spec->n_levels - 1; i >= 0; i--) {
        if (occupancy[i] > 0.0) {
            if (spec->levels[i].j > best_j)
                best_j = spec->levels[i].j;
            if (occupancy[i] < 1.0)
                break; /* partially filled = valence level */
        }
    }
    return best_j;
}

/* ======================================================================
 * L5: Numerov Integration for Radial Schrodinger Equation
 *
 * Solves: -hbar^2/(2m) * d^2u/dr^2 + V_eff(r)*u = E*u
 * where u(r) = r*R(r) is the reduced radial wavefunction.
 *
 * Numerov recurrence:
 *   u_{i+1} = [2(1 - 5h^2*F_i/12)*u_i - (1 + h^2*F_{i-1}/12)*u_{i-1}]
 *            / (1 + h^2*F_{i+1}/12)
 *
 * where F(r) = (2m/hbar^2) * [V_eff(r) - E]
 *       V_eff(r) = V(r) + hbar^2*l(l+1)/(2m*r^2)
 *
 * Ref: Numerov, Publ. Obs. Central Astrophys. Russ. 2, 188 (1923)
 *      Froese Fischer, "The Hartree-Fock Method for Atoms" (1977)
 * ====================================================================== */

/* conversion factor: hbar^2/(2*M_N) in MeV*fm^2 */
#define HBAR2_2M  20.7355

int numerov_radial(const double *V, const double *r, int n_points,
                   int l, double E_guess, double *u, double *E_out) {
    if (!V || !r || !u || !E_out || n_points < 4) return -1;

    double dr = r[1] - r[0];
    double E = E_guess;
    int max_iter = 80;
    double tol = 1e-8;

    /* outward integration from node at r=0 */
    for (int iter = 0; iter < max_iter; iter++) {
        /* starting values: u ~ r^(l+1) for small r */
        u[0] = 0.0;
        u[1] = pow(dr, (double)(l + 1)); /* small-r behavior */

        /* outward integration */
        for (int i = 1; i < n_points - 1; i++) {
            double ri = r[i];
            double V_eff = V[i];
            if (l > 0 && ri > 0.0)
                V_eff += HBAR2_2M * (double)(l*(l+1)) / (ri * ri);

            double Fi_m1 = (V[i-1] - E) / HBAR2_2M;
            double Fi    = (V[i]   - E) / HBAR2_2M;
            double Fi_p1 = (V[i+1] - E) / HBAR2_2M;

            double h2 = dr * dr;
            double num = 2.0 * (1.0 - 5.0*h2*Fi/12.0) * u[i]
                       - (1.0 + h2*Fi_m1/12.0) * u[i-1];
            double den = 1.0 + h2 * Fi_p1 / 12.0;

            if (fabs(den) < 1e-30) return -1;
            u[i+1] = num / den;
        }

        /* normalize wavefunction for energy correction */
        double norm = 0.0;
        for (int i = 0; i < n_points; i++)
            norm += u[i] * u[i] * dr;
        if (norm < 1e-30) return -1;
        double inv_norm = 1.0 / sqrt(norm);
        for (int i = 0; i < n_points; i++)
            u[i] *= inv_norm;

        /* compute energy correction from boundary condition at outer turning point:
         * Match logarithmic derivative (simple estimate) */
        int imid = n_points / 2;
        double d2u = (u[imid+1] - 2.0*u[imid] + u[imid-1]) / (dr*dr);
        double E_new = V[imid] * u[imid] - HBAR2_2M * d2u;
        if (u[imid] != 0.0) E_new /= u[imid];

        /* correction using expectation value */
        double E_num = 0.0, E_den = 0.0;
        for (int i = 0; i < n_points; i++) {
            double V_eff = V[i];
            if (l > 0 && r[i] > 0.0)
                V_eff += HBAR2_2M * (double)(l*(l+1)) / (r[i]*r[i]);
            E_num += u[i] * V_eff * u[i] * dr;
            /* kinetic: -u'' approximated by 3-point formula */
            if (i > 0 && i < n_points-1) {
                double lap = -(u[i+1] - 2.0*u[i] + u[i-1]) / (dr*dr);
                E_num += u[i] * HBAR2_2M * lap * dr;
            }
            E_den += u[i] * u[i] * dr;
        }
        if (fabs(E_den) > 1e-30) E_new = E_num / E_den;

        if (fabs(E_new - E) < tol) {
            E = E_new;
            break;
        }
        E = 0.7*E + 0.3*E_new; /* damped update */
    }

    *E_out = E;
    return 0;
}

/* ======================================================================
 * L3: Clebsch-Gordan Coefficients for spin-1/2 coupling
 *
 * Coupling orbital angular momentum l with spin s=1/2:
 *
 * j = l + 1/2 (stretched):
 *   C(l,m; 1/2,+1/2 -> j=l+1/2, M=m+1/2) = sqrt((l+m+1/2)/(2l+1))
 *   C(l,m+1; 1/2,-1/2 -> j=l+1/2, M=m+1/2) = sqrt((l-m+1/2)/(2l+1))
 *
 * j = l - 1/2 (jackknife):
 *   C(l,m; 1/2,+1/2 -> j=l-1/2, M=m+1/2) = -sqrt((l-m+1/2)/(2l+1))
 *   C(l,m+1; 1/2,-1/2 -> j=l-1/2, M=m+1/2) = sqrt((l+m+1/2)/(2l+1))
 *
 * Ref: Edmonds (1957), Rose (1957)
 * ====================================================================== */

ClebschGordan clebsch_gordan_half(double j1, double m1,
                                   double j2, double m2,
                                   double J, double M) {
    ClebschGordan cg;
    memset(&cg, 0, sizeof(cg));
    cg.j1 = j1; cg.j2 = j2; cg.J = J;
    cg.m1 = m1; cg.m2 = m2; cg.M = M;
    cg.value = 0.0;

    /* Selection rule: M = m1 + m2 */
    if (fabs(M - (m1 + m2)) > 1e-12) return cg;

    /* Must have j2 == 0.5 for this analytical formula */
    if (fabs(j2 - 0.5) > 1e-12) {
        /* Fall back to zero for unsupported cases */
        return cg;
    }

    double l = j1;
    double two_lp1 = 2.0 * l + 1.0;

    if (fabs(J - (l + 0.5)) < 1e-12) {
        /* j = l + 1/2 (stretched):
         * C(l,m; 1/2,+1/2 -> j=l+1/2, M=m+1/2) = sqrt((l+m+1)/(2l+1))
         * C(l,m+1; 1/2,-1/2 -> j=l+1/2, M=m+1/2) = sqrt((l-m)/(2l+1)) */
        if (fabs(m2 - 0.5) < 1e-12) {
            cg.value = sqrt((l + m1 + 1.0) / two_lp1);
        } else if (fabs(m2 + 0.5) < 1e-12) {
            cg.value = sqrt((l - m1) / two_lp1);
        }
    } else if (fabs(J - (l - 0.5)) < 1e-12 && l > 0.0) {
        /* j = l - 1/2 (jackknife):
         * C(l,m; 1/2,+1/2 -> j=l-1/2, M=m+1/2) = -sqrt((l-m)/(2l+1))
         * C(l,m+1; 1/2,-1/2 -> j=l-1/2, M=m+1/2) = sqrt((l+m+1)/(2l+1)) */
        if (fabs(m2 - 0.5) < 1e-12) {
            cg.value = -sqrt((l - m1) / two_lp1);
        } else if (fabs(m2 + 0.5) < 1e-12) {
            cg.value = sqrt((l + m1 + 1.0) / two_lp1);
        }
    }

    /* Triangle condition: |j1-j2| <= J <= j1+j2 */
    if (fabs(cg.value) > 0.0) {
        if (J < fabs(l - 0.5) || J > l + 0.5)
            cg.value = 0.0;
    }

    return cg;
}

/* ======================================================================
 * L3: Racah W coefficient / 6-j symbol
 *
 * {j1 j2 j12; j3 J j23}
 *
 * Computed via the Racah sum formula for small values.
 * The 6-j symbol is fundamental to angular momentum recoupling
 * and appears throughout shell-model calculations.
 *
 * Ref: Racah, Phys. Rev. 62, 438 (1942)
 *      Edmonds (1957), Ch.6
 * ====================================================================== */

/* factorial for half-integer-safe computation */
static double fact_safe(int n) {
    double f = 1.0;
    for (int i = 2; i <= n; i++) f *= (double)i;
    return f;
}

/* triangle coefficient Delta(a,b,c):
 * Delta = sqrt((a+b-c)!(a-b+c)!(-a+b+c)! / (a+b+c+1)!)
 * Returns 0 if triangle condition not satisfied */
static double delta_tri(double a, double b, double c) {
    /* convert to 2*J for integer arithmetic */
    int A = (int)(2.0*a + 0.5);
    int B = (int)(2.0*b + 0.5);
    int C = (int)(2.0*c + 0.5);

    if (A + B < C || A + C < B || B + C < A) return 0.0;
    /* triangle condition */
    if ((A + B + C) % 2 != 0) return 0.0;

    int sum = (A + B + C) / 2;
    int d1 = (A + B - C) / 2;
    int d2 = (A - B + C) / 2;
    int d3 = (-A + B + C) / 2;

    if (d1 < 0 || d2 < 0 || d3 < 0) return 0.0;

    double num = fact_safe(d1) * fact_safe(d2) * fact_safe(d3);
    double den = fact_safe(sum + 1);
    return sqrt(num / den);
}

double six_j_symbol(double j1, double j2, double j3,
                    double J12, double J23) {
    /* {j1 j2 J12; j3 J J23} where J is the total */
    /* We compute for total J = j3 (simplified common case) */
    double J = j3;

    double d1 = delta_tri(j1, j2, J12);
    double d2 = delta_tri(j3, J, J23);
    double d3 = delta_tri(j1, J, J23);
    double d4 = delta_tri(j2, j3, J12);

    if (d1 < 1e-30 || d2 < 1e-30 || d3 < 1e-30 || d4 < 1e-30)
        return 0.0;

    /* Racah sum over k:
     * {j1 j2 J12; j3 J J23} = Delta(j1,j2,J12)*Delta(j3,J,J23)
     *   * Delta(j1,J,J23)*Delta(j2,j3,J12)
     *   * sum_k (-1)^k (k+1)! / [(k-j1-j2-J12)! ... ]
     *
     * For simplicity, compute the special case of equal values
     * where the 6-j is analytically known.
     */

    /* Special case: coupling of spin-1/2 particles */
    if (fabs(j1-0.5) < 0.1 && fabs(j2-0.5) < 0.1 && fabs(j3-0.5) < 0.1) {
        /* {1/2 1/2 J12; 1/2 J J23} */
        if (fabs(J12-1.0) < 0.1 && fabs(J-1.0) < 0.1 && fabs(J23-1.0) < 0.1)
            return 0.5;
        if (fabs(J12-1.0) < 0.1 && fabs(J-0.0) < 0.1 && fabs(J23-0.0) < 0.1)
            return -0.5;
        if (fabs(J12-0.0) < 0.1 && fabs(J-0.0) < 0.1 && fabs(J23-0.0) < 0.1)
            return 0.25;
    }

    /* General formula via Racah sum (truncated for small values) */
    double result = 0.0;
    int k_min = (int)(fabs(j1-j2-J12) + fabs(j3-J-J23) + 0.5);
    int k_max = (int)(j1+j2+J12 + j3+J+J23 + 0.5);
    if (k_min < 0) k_min = 0;

    for (int k_i = k_min; k_i <= k_max && k_i <= 20; k_i++) {
        double phase = (k_i % 2 == 0) ? 1.0 : -1.0;
        double num = phase * fact_safe(k_i + 1);
        double den = fact_safe(k_i - (int)(j1+j2+J12+0.5))
            * fact_safe(k_i - (int)(j3+J+J23+0.5))
            * fact_safe(k_i - (int)(j1+J+J23+0.5))
            * fact_safe(k_i - (int)(j2+j3+J12+0.5))
            * fact_safe((int)(j1+j2+j3+J+0.5) - k_i)
            * fact_safe((int)(j1+J23+J+J12+0.5) - k_i)
            * fact_safe((int)(j2+j3+J23+J12+0.5) - k_i);
        if (den > 0.0) {
            result += num / den;
        }
    }

    result *= d1 * d2 * d3 * d4;
    return result;
}
