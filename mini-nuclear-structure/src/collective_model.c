/**
 * @file collective_model.c
 * @brief Implementation: rotational bands, vibration, BCS pairing, VMI model
 *
 * Knowledge coverage:
 *   L1: MomentOfInertia, RotationalBand, VibrationalSpectrum, BCSPairing
 *   L2: Rigid/non-rigid rotor, anharmonic vibrator, pairing gap
 *   L3: Cranking model, BCS gap equation, SO(3) rotational algebra
 *   L4: I(I+1) rotational rule, BCS gap equation, VMI model
 *   L5: BCS iterative solver, Inglis cranking formula
 *   L6: Canonical rotational bands, vibrational multiplets
 *   L7: Giant resonances (breathing mode, quadrupole)
 *
 * Course alignment: MIT 22.101 S8-9, Krane Ch.5 S7-9, Wong Ch.8-9
 *
 * References:
 *   Bohr & Mottelson, "Nuclear Structure" Vol. II (1975)
 *   Ring & Schuck, "The Nuclear Many-Body Problem" (1980)
 *   Stephens & Simon, Nucl. Phys. A183, 257 (1972) -- backbending
 *   BCS: Bardeen, Cooper & Schrieffer, Phys. Rev. 108, 1175 (1957)
 */
#include "../include/collective_model.h"
#include "../include/nuclear_constants.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/* ======================================================================
 * L1: Moment of Inertia
 *
 * Rigid-body: I_rigid = (2/5)*A*M_N*R0^2*(1 + 0.31*beta2 + 0.44*beta2^2)
 * Irrotational: I_irrot = (3/(4*pi))*A*M_N*R0^2*beta2^2
 *
 * Conversion: hbar^2/(2*M_N) = 20.736 MeV*fm^2
 * I [MeV^-1] = I [M_N*fm^2] / (2*20.736)
 * ====================================================================== */

MomentOfInertia moment_of_inertia_compute(double A, double r0, double beta2) {
    MomentOfInertia moi;
    memset(&moi, 0, sizeof(moi));
    moi.A_mass = A;
    moi.beta2 = beta2;

    double R0 = r0 * cbrt(A);
    double R02 = R0 * R0;
    /* Work in fm^2 * nucleon_mass units:
     * I_rigid = (2/5) * A * M_N * R0^2 */
    double I_rigid_scale = 0.4 * A * R02; /* in M_N*fm^2 */
    /* beta2 correction from Hill-Wheeler expansion */
    double beta2_factor = 1.0 + 0.31 * beta2 + 0.44 * beta2 * beta2;
    moi.I_rigid = I_rigid_scale * beta2_factor / (2.0 * 20.736); /* in MeV^-1 */

    /* Irrotational flow moment */
    moi.I_irrot = (3.0 / (4.0 * M_PI)) * A * R02 * beta2 * beta2 / (2.0 * 20.736);

    moi.I_eff = moi.I_rigid; /* default; to be reduced by pairing */
    moi.pairing_gap = 0.0;
    moi.cranking_freq = 0.0;

    return moi;
}

double moment_of_inertia_pairing_reduced(const MomentOfInertia *moi,
                                          double Delta, double hw0) {
    if (!moi || hw0 <= 0.0) return moi ? moi->I_rigid : 0.0;
    /* Pairing reduction factor: I_eff/I_rigid ~ 1 - f(Delta/hw0)
     * Migdal formula: I_eff/I_rigid ~ Delta/sqrt(Delta^2 + (hw0/2)^2)
     * More precisely, I_eff ~ I_rigid * [1 - g*(Delta/hw0)^2] for small Delta */
    double x = Delta / hw0;
    double reduction;
    if (x < 0.01) {
        reduction = 1.0;
    } else if (x > 2.0) {
        reduction = 0.3; /* saturation at strong pairing */
    } else {
        /* smooth interpolation: I_eff/I_rigid = 1/(1 + (x/0.3)^2)^(1/2) */
        reduction = 1.0 / sqrt(1.0 + (x/0.3)*(x/0.3));
        if (reduction < 0.3) reduction = 0.3;
    }
    return moi->I_rigid * reduction;
}

/* ======================================================================
 * L2: Rotational Band
 *
 * Energy spectrum: E(J) = A*J(J+1) where A = hbar^2/(2*I)
 *
 * For K=0 even-even band: Jpi = 0+, 2+, 4+, 6+, ...
 * Odd spins are forbidden by symmetry (D2 symmetry).
 *
 * Ratio R_42 = E(4+)/E(2+) = 10/3 = 3.333 for ideal rigid rotor.
 * ====================================================================== */

RotationalBand rotational_band_alloc(int n_states, int K, int parity) {
    RotationalBand band;
    memset(&band, 0, sizeof(band));
    band.n_states = n_states;
    band.K = K;
    band.parity = parity;
    band.spin = (double *)calloc((size_t)n_states, sizeof(double));
    band.energy = (double *)calloc((size_t)n_states, sizeof(double));
    band.e2_transition = (double *)calloc((size_t)n_states, sizeof(double));
    return band;
}

void rotational_band_free(RotationalBand *band) {
    if (!band) return;
    free(band->spin);
    free(band->energy);
    free(band->e2_transition);
    memset(band, 0, sizeof(RotationalBand));
}

void rotational_energies_rigid(RotationalBand *band) {
    if (!band || !band->spin || !band->energy) return;

    double A_coeff = 1.0 / (2.0 * band->I_fitted);
    if (band->I_fitted <= 0.0) A_coeff = 0.1; /* default */

    band->A_coeff = A_coeff;

    int idx = 0;
    for (int s = band->K; idx < band->n_states; s++) {
        /* For K=0 even-even: only even spins */
        if (band->K == 0 && band->parity == +1) {
            if (s % 2 != 0) continue; /* skip odd spins */
        }
        double J = (double)s;
        band->spin[idx] = J;
        band->energy[idx] = A_coeff * J * (J + 1.0);
        if (idx == 0 && J < 1.0) band->e_2plus = 0.0;
        if (J > 1.5 && band->e_2plus < 1e-6) {
            band->e_2plus = band->energy[idx];
        }
        idx++;
        if (idx >= band->n_states) break;
    }
    band->n_states = idx;

    /* Compute R_42 = E(4+)/E(2+) */
    double E2 = 0.0, E4 = 0.0;
    for (int i = 0; i < band->n_states; i++) {
        if (fabs(band->spin[i] - 2.0) < 0.01) E2 = band->energy[i];
        if (fabs(band->spin[i] - 4.0) < 0.01) E4 = band->energy[i];
    }
    if (E2 > 0.0) band->r_42 = E4 / E2;
}

void rotational_energies_stretching(RotationalBand *band, double A, double B) {
    if (!band || !band->spin || !band->energy) return;
    band->A_coeff = A;
    band->B_coeff = B;

    int idx = 0;
    for (int s = band->K; idx < band->n_states; s++) {
        if (band->K == 0 && band->parity == +1 && s % 2 != 0) continue;
        double J = (double)s;
        double Jp1 = J * (J + 1.0);
        band->spin[idx] = J;
        band->energy[idx] = A * Jp1 + B * Jp1 * Jp1;
        idx++;
        if (idx >= band->n_states) break;
    }
    band->n_states = idx;
}

void rotational_e2_transitions(RotationalBand *band, double Q0) {
    if (!band || !band->e2_transition) return;
    double factor = 5.0 / (16.0 * M_PI) * Q0 * Q0;

    for (int i = 0; i < band->n_states; i++) {
        double Ji = band->spin[i];
        double Jf = Ji - 2.0;
        if (Jf < (double)band->K) {
            band->e2_transition[i] = 0.0;
            continue;
        }
        /* Alaga rule: B(E2; Ji*K->Jf*K) = (5/16*pi)*Q0^2 * <Ji K 2 0|Jf K>^2
         * For K=0: <J 0 2 0|J-2 0>^2 = 3J(J-1) / [2(2J-1)(2J+1)] */
        if (band->K == 0) {
            double num = 3.0 * Ji * (Ji - 1.0);
            double den = 2.0 * (2.0*Ji - 1.0) * (2.0*Ji + 1.0);
            band->e2_transition[i] = factor * num / den;
        } else {
            /* General formula would use Clebsch-Gordan; set to 1 for K!=0 */
            band->e2_transition[i] = factor;
        }
    }
}

double rotational_backbending_spin(const RotationalBand *band) {
    if (!band || band->n_states < 4) return 0.0;

    /* Compute 2*I/hbar^2 vs (hbar*omega)^2
     * 2I/hbar^2 = (4J-2)/[E(J)-E(J-2)]
     * (hw)^2 = [E(J)-E(J-2)]^2 / 4
     *
     * Backbending detected by non-monotonic behavior of I(omega) */
    double prev_I = 0.0;
    for (int i = 2; i < band->n_states; i += 2) {
        double dE = band->energy[i] - band->energy[i-1];
        if (dE < 1e-10) continue;
        double J = band->spin[i];
        double twoI = (4.0*J - 2.0) / dE;
        if (twoI < prev_I * 0.9 && prev_I > 0.0) {
            return J; /* backbending detected */
        }
        prev_I = twoI;
    }
    return 0.0;
}

/* ======================================================================
 * L3: Vibrational Spectrum
 *
 * Harmonic: E_n = n * hbar_omega  (n = 0, 1, 2, ...)
 *
 * Multi-phonon multiplets (quadrupole phonons, lambda=2):
 *   n=0: 0+
 *   n=1: 2+
 *   n=2: 0+, 2+, 4+  (two-phonon triplet at E=2*hw)
 *   n=3: 0+, 2+, 3+, 4+, 6+ (three-phonon quintet at E=3*hw)
 *
 * Anharmonic: E_n = n*hw + eps*n*(n-1)/2
 * ====================================================================== */

VibrationalSpectrum vib_spectrum_alloc(int n_phonon_max) {
    VibrationalSpectrum spec;
    memset(&spec, 0, sizeof(spec));
    spec.n_phonon_max = n_phonon_max;
    int size = n_phonon_max + 1;
    spec.energies = (double *)calloc((size_t)size, sizeof(double));
    spec.spins = (int *)calloc((size_t)size * 6, sizeof(int));
    spec.multiplicities = (int *)calloc((size_t)size, sizeof(int));
    return spec;
}

void vib_spectrum_free(VibrationalSpectrum *spec) {
    if (!spec) return;
    free(spec->energies);
    free(spec->spins);
    free(spec->multiplicities);
    memset(spec, 0, sizeof(VibrationalSpectrum));
}

void vib_spectrum_harmonic(VibrationalSpectrum *spec, double hbar_omega) {
    if (!spec) return;
    spec->hbar_omega = hbar_omega;
    spec->anharmonicity = 0.0;
    for (int n = 0; n <= spec->n_phonon_max; n++) {
        spec->energies[n] = (double)n * hbar_omega;
        /* Multiplicity of n quadrupole phonons:
         * ground: 1, 1-phonon: 1 (2+), 2-phonon: 3, 3-phonon: 5, ... */
        if (n == 0) spec->multiplicities[n] = 1;
        else if (n == 1) spec->multiplicities[n] = 1;
        else if (n == 2) spec->multiplicities[n] = 3;
        else if (n == 3) spec->multiplicities[n] = 5;
        else spec->multiplicities[n] = 2*n - 1;
    }
}

void vib_spectrum_anharmonic(VibrationalSpectrum *spec,
                              double hbar_omega, double eps) {
    if (!spec) return;
    spec->hbar_omega = hbar_omega;
    spec->anharmonicity = eps;
    for (int n = 0; n <= spec->n_phonon_max; n++) {
        spec->energies[n] = (double)n * hbar_omega
            + eps * (double)(n * (n - 1)) / 2.0;
        if (n == 0) spec->multiplicities[n] = 1;
        else if (n == 1) spec->multiplicities[n] = 1;
        else if (n == 2) spec->multiplicities[n] = 3;
        else if (n == 3) spec->multiplicities[n] = 5;
        else spec->multiplicities[n] = 2*n - 1;
    }
}

/* ======================================================================
 * L4: Pairing Gap & BCS Theory
 *
 * Empirical pairing gap: Delta = 12/sqrt(A) [MeV]
 *
 * Five-point formula for even-odd staggering:
 *   Delta_5(A) = (-1)^A/8 * [M(A-2) - 4M(A-1) + 6M(A) - 4M(A+1) + M(A+2)]
 *
 * BCS gap equation: 1/G = sum_k 1/[2*sqrt((eps_k - lambda)^2 + Delta^2)]
 *
 * Occupation probabilities:
 *   v_k^2 = 1/2 * [1 - (eps_k - lambda)/E_k]
 *   u_k^2 = 1/2 * [1 + (eps_k - lambda)/E_k]
 *   E_k = sqrt((eps_k - lambda)^2 + Delta^2)
 * ====================================================================== */

double pairing_gap_average(double A) {
    return NC_DELTA_COEFF / sqrt(A);
}

double pairing_gap_five_point(double M_Aminus2, double M_Aminus1,
                               double M_A, double M_Aplus1, double M_Aplus2) {
    return (M_Aminus2 - 4.0*M_Aminus1 + 6.0*M_A - 4.0*M_Aplus1 + M_Aplus2) / 8.0;
}

BCSPairing bcs_pairing_alloc(int n_levels, double G) {
    BCSPairing bcs;
    memset(&bcs, 0, sizeof(bcs));
    bcs.n_levels = n_levels;
    bcs.G = G;
    bcs.epsilon = (double *)calloc((size_t)n_levels, sizeof(double));
    bcs.v2 = (double *)calloc((size_t)n_levels, sizeof(double));
    bcs.u2 = (double *)calloc((size_t)n_levels, sizeof(double));
    bcs.E_qp = (double *)calloc((size_t)n_levels, sizeof(double));
    return bcs;
}

void bcs_pairing_free(BCSPairing *bcs) {
    if (!bcs) return;
    free(bcs->epsilon);
    free(bcs->v2);
    free(bcs->u2);
    free(bcs->E_qp);
    memset(bcs, 0, sizeof(BCSPairing));
}

int bcs_solve(BCSPairing *bcs, double pairing_window_hw,
              int max_iter, double tol) {
    if (!bcs || bcs->n_levels < 2) return -1;
    (void)pairing_window_hw; /* reserved for window truncation */

    double G = bcs->G;
    int n = bcs->n_levels;

    /* Initial guess for Fermi energy lambda: middle of spectrum */
    double lambda = bcs->epsilon[n/2];
    double Delta = 1.0; /* initial gap guess [MeV] */

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute occupation numbers and quasiparticle energies */
        double sum_v2 = 0.0;
        double sum_uv = 0.0;  /* sum of u_k * v_k */

        for (int k = 0; k < n; k++) {
            double e = bcs->epsilon[k];
            double de = e - lambda;
            double Ek = sqrt(de*de + Delta*Delta);
            bcs->E_qp[k] = Ek;

            bcs->v2[k] = 0.5 * (1.0 - de / Ek);
            bcs->u2[k] = 0.5 * (1.0 + de / Ek);

            sum_v2 += bcs->v2[k];
            if (Ek > 1e-30) sum_uv += 0.5 * Delta / Ek;
        }

        /* Update Delta from gap equation: Delta = G * sum(u_k * v_k) */
        double Delta_new = G * sum_uv;

        /* Adjust lambda to conserve particle number */
        double N_target = 0.5 * (double)n; /* half-filling as default */
        double dN_dlambda = 0.0;
        for (int k = 0; k < n; k++) {
            double Ek = bcs->E_qp[k];
            if (Ek > 1e-30) {
                dN_dlambda += Delta*Delta / (Ek*Ek*Ek);
            }
        }
        dN_dlambda *= 0.5;

        if (fabs(dN_dlambda) > 1e-30) {
            lambda += (sum_v2 - N_target) / (dN_dlambda + 1e-30);
        }

        /* Convergence check */
        if (fabs(Delta_new - Delta) < tol) {
            Delta = Delta_new;
            bcs->Delta = Delta;
            bcs->lambda = lambda;
            bcs->iterations = iter + 1;
            bcs->converged = 1;
            return 0;
        }

        Delta = 0.5 * Delta + 0.5 * Delta_new; /* damped update */
    }

    bcs->Delta = Delta;
    bcs->lambda = lambda;
    bcs->iterations = max_iter;
    bcs->converged = 0;
    return -1;
}

double bcs_condensation_energy(const BCSPairing *bcs) {
    if (!bcs || bcs->n_levels < 1) return 0.0;

    double E_cond = 0.0;
    double sum_v2 = 0.0;

    for (int k = 0; k < bcs->n_levels; k++) {
        double eps = bcs->epsilon[k];
        double v2 = bcs->v2[k];
        double Eqp = bcs->E_qp[k];

        /* Condensation energy = sum [eps_k - E_k + G*v_k^4] - (G/2)*sum(v_k^2) */
        E_cond += eps - Eqp + bcs->G * v2 * v2;
        sum_v2 += v2;
    }
    E_cond -= 0.5 * bcs->G * sum_v2;

    return E_cond;
}

double bcs_cranking_moment(const BCSPairing *bcs, const double *j2) {
    if (!bcs || !j2 || bcs->n_levels < 2) return 0.0;

    /* Inglis cranking formula with BCS:
     * I_pair = sum_{k,l} j2_kl * (u_k*v_l - v_k*u_l)^2 / (E_k + E_l) */
    double I = 0.0;
    for (int k = 0; k < bcs->n_levels; k++) {
        for (int l = 0; l < bcs->n_levels; l++) {
            double Ek = bcs->E_qp[k];
            double El = bcs->E_qp[l];
            if (Ek + El < 1e-30) continue;
            double uk = sqrt(bcs->u2[k]);
            double vk = sqrt(bcs->v2[k]);
            double ul = sqrt(bcs->u2[l]);
            double vl = sqrt(bcs->v2[l]);
            double cross = uk*vl - vk*ul;
            double j2kl = (k == l) ? j2[k] : 0.0; /* simplified diagonal */
            I += j2kl * cross * cross / (Ek + El);
        }
    }
    return I;
}

/* ======================================================================
 * L6: Variable Moment of Inertia (VMI) Model
 *
 * E(J) = J(J+1)/(2*I_J) + 1/2*C*(I_J - I_0)^2
 *
 * Minimizing dE/dI_J = 0 gives:
 *   I_J^3 - I_0*I_J^2 = J(J+1)/(2*C)
 *
 * Solved by Newton-Raphson iteration.
 *
 * Ref: Mariscotti et al., Phys. Rev. 178, 1864 (1969)
 * ====================================================================== */

double vmi_energy(double J, double I0, double C) {
    if (I0 <= 0.0 || C <= 0.0) return 0.0;

    double Jp1 = J * (J + 1.0);
    double rhs = Jp1 / (2.0 * C);

    /* Newton-Raphson for I_J: f(I) = I^3 - I0*I^2 - rhs = 0 */
    double I = I0; /* initial guess */
    for (int iter = 0; iter < 50; iter++) {
        double I2 = I * I;
        double f  = I*I2 - I0*I2 - rhs;
        double df = 3.0*I2 - 2.0*I0*I;
        if (fabs(df) < 1e-30) break;
        double dI = f / df;
        I -= dI;
        if (fabs(dI) < 1e-12) break;
    }

    /* E(J) = J(J+1)/(2*I) + 1/2*C*(I - I0)^2 */
    double E = Jp1 / (2.0 * I) + 0.5 * C * (I - I0) * (I - I0);
    return E;
}

void vmi_band(const double *J_array, int n, double I0, double C, double *E_out) {
    if (!J_array || !E_out) return;
    for (int i = 0; i < n; i++) {
        E_out[i] = vmi_energy(J_array[i], I0, C);
    }
}

/* ======================================================================
 * L7: Giant Resonances — Collective Nuclear Vibrations
 *
 * Isoscalar Giant Monopole Resonance (breathing mode):
 *   E_GMR ~ 80/A^(1/3) MeV
 *   Provides measure of nuclear incompressibility K_nm.
 *
 * Isoscalar Giant Quadrupole Resonance:
 *   E_GQR ~ 63/A^(1/3) MeV
 *   Shape oscillation probing quadrupole restoring force.
 *
 * Ref: Blaizot, Phys. Rep. 64, 171 (1980)
 *      Youngblood et al., PRL 39, 1188 (1977)
 *      Bertrand, Ann. Rev. Nucl. Sci. 26, 457 (1976)
 * ====================================================================== */

double giant_monopole_energy(double A) {
    if (A <= 0.0) return 0.0;
    return 80.0 / cbrt(A);
}

double giant_quadrupole_energy(double A) {
    if (A <= 0.0) return 0.0;
    return 63.0 / cbrt(A);
}
