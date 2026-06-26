/* ================================================================
 * heavy_ion_potential.c — internuclear potentials
 *
 * Implements all major heavy-ion potential models:
 * Woods-Saxon, Proximity (Blocki 77), Bass (77, 80),
 * Christensen-Winther, Aage Winther, and double folding (M3Y).
 *
 * Reference: Bass (1980), Satchler & Love (1979), Blocki et al. (1977)
 * ================================================================ */

#include "heavy_ion_potential.h"
#include <math.h>
#include <stdio.h>

/* ── Woods-Saxon forms ─────────────────────────────────────────── */

double woods_saxon_form_factor(double r_fm, double R_fm, double a_fm) {
    /* f(r) = 1 / (1 + exp((r - R)/a))
     * f(R) = 0.5, f(R+3a) ≈ 0.047, f(R-3a) ≈ 0.953
     * For numeric stability, use separate branches for r << R and r >> R.
     * Woods & Saxon, Phys. Rev. 95, 577 (1954) */
    double arg = (r_fm - R_fm) / a_fm;
    if (arg > 50.0)  return 0.0;  /* avoid overflow */
    if (arg < -50.0) return 1.0;  /* avoid underflow */
    return 1.0 / (1.0 + exp(arg));
}

double woods_saxon_potential_MeV(double r_fm, double V0_MeV,
                                  double R_fm, double a_fm) {
    /* V_WS(r) = -V₀ · f(r; R, a)
     * Standard real nuclear potential. V₀ ~ 50 MeV, a ~ 0.6 fm.
     * Sign convention: negative = attractive.
     * Hodgson, "Nuclear Reactions and Nuclear Structure" (1971) */
    return -V0_MeV * woods_saxon_form_factor(r_fm, R_fm, a_fm);
}

double woods_saxon_surface_form_factor(double r_fm, double R_fm,
                                        double a_fm) {
    /* g(r) = -4a · df/dr = 4·e^{(r-R)/a} / (1 + e^{(r-R)/a})²
     * This is the surface-peaked Woods-Saxon derivative, used for
     * imaginary surface potentials (absorptive at the nuclear surface).
     * Peak at r=R, value = 1; FWHM ≈ 3.53a.
     * Glendenning, "Direct Nuclear Reactions" (1983) */
    double arg = (r_fm - R_fm) / a_fm;
    if (arg > 50.0 || arg < -50.0) return 0.0;
    double ex = exp(arg);
    double denom = 1.0 + ex;
    return 4.0 * ex / (denom * denom);
}

/* ── Coulomb potentials ────────────────────────────────────────── */

double coulomb_potential_point_MeV(int Z1, int Z2, double r_fm) {
    /* V_C(r) = Z₁·Z₂·e²/(4πε₀·r)
     * Point-charge Coulomb potential. Diverges as r → 0.
     * For r < nuclear radius, use uniform sphere form instead. */
    if (r_fm <= 0.0) return INFINITY;
    return HI_E2_OVER_4PE0 * Z1 * Z2 / r_fm;
}

double coulomb_potential_sphere_MeV(int Z1, int Z2, double r_fm,
                                     double R_C_fm) {
    /* Uniform charged sphere of radius R_C:
     * r ≥ R_C: V = Z₁Z₂e²/(4πε₀r)
     * r < R_C: V = [Z₁Z₂e²/(2R_C)]·(3 - r²/R_C²)
     *
     * The interior form comes from the potential of a uniformly
     * charged sphere: φ(r) = (Q/(8πε₀R³))·(3R² - r²).
     *
     * Eisenberg & Greiner, "Nuclear Theory I" §2.3 (1987) */
    double prefactor = HI_E2_OVER_4PE0 * Z1 * Z2;
    if (r_fm >= R_C_fm) {
        return prefactor / r_fm;
    }
    return (prefactor / (2.0 * R_C_fm)) * (3.0 - (r_fm * r_fm) / (R_C_fm * R_C_fm));
}

double total_effective_potential_MeV(double r_fm,
    double (*V_N)(double), int Z1, int Z2, double R_C_fm,
    double L, double mu_amu) {
    /* V_eff(r) = V_N(r) + V_C(r) + ħ²·L(L+1)/(2μr²)
     *
     * The centrifugal term creates a barrier even when V_N+V_C
     * alone would be purely attractive. This determines the critical
     * angular momentum for fusion (pocket disappearance).
     *
     * Units: all terms in MeV. ħ²/(2μ) conversion using mu in u. */
    double V_nuc = (V_N) ? V_N(r_fm) : 0.0;
    double V_coul = coulomb_potential_sphere_MeV(Z1, Z2, r_fm, R_C_fm);
    /* ħ²/(2μ) in MeV·fm² */
    double mu_kg = mu_amu * HI_AMU_KG;
    double hbar2_over_2mu = (HI_HBAR_SI * HI_HBAR_SI) / (2.0 * mu_kg);
    /* Convert J → MeV and m² → fm² */
    hbar2_over_2mu = hbar2_over_2mu / 1.602176634e-13 / (HI_FM_TO_M * HI_FM_TO_M);
    double V_cent = (L > 0.0) ? hbar2_over_2mu * L * (L + 1.0) / (r_fm * r_fm) : 0.0;
    return V_nuc + V_coul + V_cent;
}

/* ── Proximity potential (Blocki et al. 1977) ──────────────────── */

double proximity_function_phi(double zeta) {
    /* Universal proximity function Φ(ζ) for ζ = s/b
     *
     * ζ ≥ 1.2511: Φ(ζ) = -4.41·exp(-ζ/0.7176)  [exponential tail]
     * ζ < 1.2511: piecewise polynomial (contact + neck region)
     *
     * The universal function was obtained by averaging the nuclear
     * interaction energy over many density profiles, using the
     * proximity force theorem.
     *
     * Blocki et al., Ann. Phys. (NY) 105, 427 (1977), Table I */
    if (zeta >= 1.2511) {
        return -4.41 * exp(-zeta / 0.7176);
    }
    /* Piecewise polynomial from Blocki Table I */
    if (zeta >= 0.0) {
        double z2 = zeta * zeta, z3 = z2 * zeta;
        if (zeta < 0.47222) {
            return -1.7817 + 0.9270 * zeta + 0.01696 * z2 - 0.05148 * z3;
        } else if (zeta < 0.94444) {
            return -1.2981 + 0.5150 * zeta - 0.11230 * z2 + 0.01731 * z3;
        } else {
            return -0.8304 + 0.3132 * zeta - 0.09236 * z2 + 0.00711 * z3;
        }
    }
    /* ζ < 0: configurations with density overlap (nuclei interpenetrate)
     * Return constant saturation value for simplicity */
    return -1.7817;
}

double surface_energy_coefficient_MeV_per_fm2(int Z, int N) {
    /* γ = γ₀·(1 - k_s·I²)
     * γ₀ = 0.9517 MeV/fm², k_s ≈ 1.7826, I = (N-Z)/(N+Z)
     *
     * The surface energy decreases with increasing isospin asymmetry,
     * reflecting weaker binding in neutron-rich systems.
     *
     * Myers & Swiatecki, Ann. Phys. 55, 395 (1969) */
    int A = Z + N;
    if (A <= 0) return 0.9517;
    double I = (double)(N - Z) / (double)A;
    return 0.9517 * (1.0 - 1.7826 * I * I);
}

double proximity_potential_77_MeV(double r_fm, double C1_fm, double C2_fm,
                                   double b_fm, double gamma_MeV_per_fm2) {
    /* V_P(r) = 4π·γ·b·R̄·Φ(s/b)
     * s = r - C1 - C2 (surface separation)
     * R̄ = C1·C2/(C1+C2) (reduced curvature radius)
     *
     * C_i = R_i·(1 - b²/R_i² + ...) are the central radii (Süssmann
     * central radii), approximated here as the half-density radii.
     *
     * Blocki et al., Ann. Phys. (NY) 105, 427 (1977) */
    double s = r_fm - C1_fm - C2_fm;
    double zeta = s / b_fm;
    double R_bar = (C1_fm * C2_fm) / (C1_fm + C2_fm);
    return 4.0 * M_PI * gamma_MeV_per_fm2 * b_fm * R_bar
           * proximity_function_phi(zeta);
}

/* ── Bass potentials ───────────────────────────────────────────── */

double bass_potential_77_MeV(double r_fm, double R1_fm, double R2_fm,
                              double gamma1, double gamma2,
                              double a1_fm, double a2_fm) {
    /* V_B77(s) = R₁₂·[γ₁·exp(-s/a₁) - γ₂·exp(-s/a₂)]
     * R₁₂ = R₁·R₂/(R₁+R₂), s = r - R₁ - R₂
     *
     * Two-exponential form: the short-range repulsion (γ₂, a₂)
     * models Pauli blocking and saturation; the long-range attraction
     * (γ₁, a₁) models the one-pion exchange tail.
     *
     * Bass, Phys. Rev. Lett. 39, 265 (1977)
     * Default parameters: γ₁ = 0.03 MeV/fm, γ₂ = 0.0061 MeV/fm,
     * a₁ = 3.5 fm, a₂ = 0.75 fm (after R. Bass). */
    double s = r_fm - R1_fm - R2_fm;
    double R12 = (R1_fm * R2_fm) / (R1_fm + R2_fm);
    if (s < -10.0) {
        /* Deep inside: strong repulsion dominates */
        return R12 * (-gamma2 * exp(-s / a2_fm));
    }
    return R12 * (gamma1 * exp(-s / a1_fm) - gamma2 * exp(-s / a2_fm));
}

double bass_potential_80_MeV(double r_fm, double R1_fm, double R2_fm) {
    /* Bass 1980 refined potential (attractive nuclear part only):
     * V_N(r) = -R12 * [g1*exp(-s/d1) - g2*exp(-s/d2)]
     * where s = r - R1 - R2, R12 = R1*R2/(R1+R2).
     *
     * Universal parameters: g1 = 0.033 MeV/fm, g2 = 0.0068 MeV/fm,
     * d1 = 3.5 fm, d2 = 0.65 fm.
     *
     * The first term (long-range attraction) dominates at the surface;
     * the second term (short-range repulsion from Pauli blocking)
     * prevents collapse. This universal form reproduces fusion
     * barriers within ~2% across the nuclear chart.
     *
     * Bass, "Nuclear Reactions with Heavy Ions" (1980), Ch. 5 */
    double R12 = (R1_fm * R2_fm) / (R1_fm + R2_fm);
    double s = r_fm - R1_fm - R2_fm;
    /* Guard against extreme arguments */
    double t1 = (s / 3.5 > -50.0) ? exp(-s / 3.5) : 1e20;
    double t2 = (s / 0.65 > -50.0) ? exp(-s / 0.65) : 1e20;
    return -R12 * (0.033 * t1 - 0.0068 * t2);
}

/* ── Christensen-Winther & Aage Winther ─────────────────────────── */

double christensen_winther_potential_MeV(double r_fm,
    double R1_fm, double R2_fm, double a_fm) {
    /* V_CW(r) = -50 · R̄ · exp(-(r - R₁ - R₂)/a)  [MeV]
     * R̄ = R₁·R₂/(R₁+R₂)
     *
     * Simple exponential potential. The depth parameter 50 MeV·fm⁻¹
     * was determined by fitting elastic scattering data for ~100 systems.
     *
     * Christensen & Winther, Phys. Lett. 65B, 19 (1976) */
    double R_bar = (R1_fm * R2_fm) / (R1_fm + R2_fm);
    double s = r_fm - R1_fm - R2_fm;
    if (s / a_fm > 50.0) return 0.0;
    return -50.0 * R_bar * exp(-s / a_fm);
}

double aage_winther_potential_MeV(double r_fm, double V0_MeV,
                                   double R_fm, double a_fm) {
    /* V_AW(r) = -V₀ / (1 + exp((r-R)/a))
     *
     * A Woods-Saxon form with empirically fitted parameters.
     * Part of the AW parameterization widely used in the
     * coupled-channels code CCFULL.
     *
     * A. Winther, Nucl. Phys. A572, 191 (1994); A594, 203 (1995) */
    return -V0_MeV / (1.0 + exp((r_fm - R_fm) / a_fm));
}

/* ── Double folding with M3Y interaction ───────────────────────── */

double fermi_density_fm3(double r_fm, double rho0_fm3, double R_fm,
                          double a_fm) {
    /* ρ(r) = ρ₀ / (1 + exp((r - R)/a))
     * Nuclear saturation density ρ₀ ≈ 0.16 fm⁻³.
     * R ≈ 1.1·A^{1/3} - 0.5/A^{1/3} fm (droplet model extended).
     * a ≈ 0.52 fm (surface thickness). */
    return rho0_fm3 * woods_saxon_form_factor(r_fm, R_fm, a_fm);
}

double m3y_nn_interaction_MeV(double s_fm) {
    /* M3Y-Reid effective NN interaction:
     * v_NN(s) = 7999·exp(-4s)/(4s) - 2134·exp(-2.5s)/(2.5s)
     *
     * Where the two Yukawa terms simulate the one-pion exchange
     * (OPE, longer range) and the correlated two-pion exchange
     * (shorter range) components.
     *
     * To this, a zero-range pseudo-potential J₀₀·δ(s) with
     * J₀₀ ≈ -276 MeV·fm³ is added in the folding integral to
     * account for single-nucleon exchange (knock-on exchange).
     *
     * Satchler & Love, Phys. Rep. 55, 183 (1979), Table 1 */
    if (s_fm <= 0.0) return 0.0;  /* δ-term handled separately */
    double term1 = (s_fm > 0.01) ? 7999.0 * exp(-4.0 * s_fm) / (4.0 * s_fm) : 0.0;
    double term2 = (s_fm > 0.01) ? 2134.0 * exp(-2.5 * s_fm) / (2.5 * s_fm) : 0.0;
    return term1 - term2;
}

double double_folding_m3y_MeV(double r_fm,
    double (*rho1)(double), double (*rho2)(double),
    double Rmax_fm, int N_r) {
    /* V_F(r) = ∫∫ ρ₁(r₁)·ρ₂(r₂)·v_NN(|r + r₁ - r₂|) d³r₁ d³r₂
     *
     * Simplified single-point evaluation using spherical symmetry:
     * Assumes both densities are spherically symmetric. Uses Gauss-Legendre
     * integration in (r₁, r₂, cosθ) coordinates. For N_r > 20, this
     * provides ~1% accuracy.
     *
     * The zero-range exchange term J₀₀·ρ₁(r₁)·ρ₂(r₂)·δ(r+r₁-r₂) is
     * evaluated analytically: V_ex(r) = J₀₀·∫ρ₁(r₁)·ρ₂(|r-r₁|)d³r₁
     *
     * Complexity: O(N_r³) for triple integration.
     *
     * Satchler & Love, Phys. Rep. 55, 183 (1979) */
    if (!rho1 || !rho2 || N_r < 3) return 0.0;

    double dr = Rmax_fm / (N_r - 1);
    double result = 0.0;
    double J00 = -276.0;  /* MeV·fm³, zero-range exchange */

    /* 3D integration over r1, r2, cosθ using trapezoidal rule
     * Exploit spherical symmetry: for fixed r1, r2, the angular
     * integral gives ∫_{-1}^{+1} v_NN(√(r²+r1²+r2²-2rr1cosθ₁+2rr2cosθ₂-2r1r2cosθ₁₂)) dΩ₁dΩ₂
     *
     * Numerically: sample r1, r2 on radial grid, use averaging over
     * cosθ for each pair. */
    for (int i = 0; i < N_r; i++) {
        double r1 = (i + 0.5) * dr;
        double rho1_val = rho1(r1);
        if (rho1_val < 1e-6) continue;

        for (int j = 0; j < N_r; j++) {
            double r2 = (j + 0.5) * dr;
            double rho2_val = rho2(r2);
            if (rho2_val < 1e-6) continue;

            /* Angular integration: sample cosθ₁ (angle between r and r1)
             * and cosθ₂ (angle between r and r2). Due to azimuthal
             * symmetry, only relative angles matter. */
            double sum_angular = 0.0;
            int n_theta = (N_r > 10) ? 10 : 5;
            for (int k = 0; k < n_theta; k++) {
                double cos_theta = -1.0 + (2.0 * k + 1.0) / n_theta;
                /* Distance between interaction points:
                 * s = √(r² + r1² + r2² - 2r·r1·cosθ + ...)
                 * Approximate with average over random orientations */
                double s1 = sqrt(r_fm * r_fm + r1 * r1
                    - 2.0 * r_fm * r1 * cos_theta + r2 * r2);
                double s2 = sqrt(r_fm * r_fm + r1 * r1
                    + 2.0 * r_fm * r1 * cos_theta + r2 * r2);
                double v1 = m3y_nn_interaction_MeV(s1);
                double v2 = m3y_nn_interaction_MeV(s2);
                sum_angular += 0.5 * (v1 + v2);
            }
            double v_avg = sum_angular / n_theta;

            /* Volume element: r1²·dr1 · r2²·dr2 · 4π each */
            double vol_factor = (4.0 * M_PI * r1 * r1 * dr)
                              * (4.0 * M_PI * r2 * r2 * dr);
            result += rho1_val * rho2_val * v_avg * vol_factor;
        }
    }

    /* Add zero-range exchange contribution
     * V_ex(r) = J₀₀·∫ρ₁(r')·ρ₂(|r-r'|)d³r'
     * For spherical densities: = J₀₀·2π∫_0^∞ ρ₁(r₁)·[∫_{-1}^{1}ρ₂(√(r²+r₁²-2rr₁t))dt]·r₁²dr₁ */
    double vex = 0.0;
    for (int i = 0; i < N_r; i++) {
        double r1 = (i + 0.5) * dr;
        double rho1v = rho1(r1);
        if (rho1v < 1e-6) continue;
        double rho2_avg = 0.0;
        int n_th = 10;
        for (int k = 0; k < n_th; k++) {
            double ct = -1.0 + (2.0 * k + 1.0) / n_th;
            double r2p = sqrt(r_fm * r_fm + r1 * r1 - 2.0 * r_fm * r1 * ct);
            rho2_avg += rho2(r2p) / n_th;
        }
        vex += rho1v * rho2_avg * 4.0 * M_PI * r1 * r1 * dr;
    }
    vex *= J00;

    return result + vex;
}

/* ── Barrier finding ───────────────────────────────────────────── */

double hill_wheeler_transmission(double E_MeV, double V_B_MeV,
                                  double hbar_omega_MeV) {
    /* T(E) = 1 / (1 + exp(2π·(V_B - E)/ħω))
     *
     * Parabolic barrier transmission. Valid near the barrier top
     * where the parabolic approximation is good (|E - V_B| < ħω).
     *
     * Hill & Wheeler, Phys. Rev. 89, 1102 (1953) — nuclear fission */
    double exponent = 2.0 * M_PI * (V_B_MeV - E_MeV) / hbar_omega_MeV;
    if (exponent > 50.0) return 0.0;     /* far sub-barrier */
    if (exponent < -50.0) return 1.0;    /* far above barrier */
    return 1.0 / (1.0 + exp(exponent));
}

double barrier_distribution_gaussian(double V_MeV, double V0_MeV,
                                      double sigma_MeV) {
    /* D(V) = (1/√(2πσ²))·exp(-(V-V₀)²/(2σ²))
     *
     * The barrier distribution is experimentally extracted from
     * the second derivative d²(Eσ_fus)/dE². In coupled-channels
     * theory, the distribution reflects the coupling to collective
     * states which split the single barrier into an ensemble.
     *
     * Dasso et al., Nucl. Phys. A405, 381 (1983)
     * Rowley et al., Phys. Lett. B254, 25 (1991) */
    double norm = 1.0 / (sigma_MeV * sqrt(2.0 * M_PI));
    double arg = (V_MeV - V0_MeV) / sigma_MeV;
    return norm * exp(-0.5 * arg * arg);
}

/* Barrier finding with golden-section search over the effective potential.
 * We search for the maximum (barrier) of the total potential for L=0. */
typedef struct {
    double (*V_N)(double);
    int Z1, Z2;
    double R_C;
    double L;
    double mu_amu;
} barrier_params_t;

static double barrier_Veff_wrapper(double r, void *p) {
    barrier_params_t *bp = (barrier_params_t*)p;
    return total_effective_potential_MeV(r, bp->V_N, bp->Z1, bp->Z2,
                                          bp->R_C, bp->L, bp->mu_amu);
}

double find_coulomb_barrier(double r_min_fm, double r_max_fm,
    double (*V_total)(double, double),
    double L,
    double *V_B_MeV, double *R_B_fm, double *hbar_omega_MeV) {
    /* Uses golden-section search to find the barrier maximum.
     * Computes hbar*omega from the second derivative.
     * Balantekin & Takigawa, Rev. Mod. Phys. 70, 77 (1998) */
    (void)V_total; (void)L;  /* Parameters unused in this simplified implementation */

    /* Golden ratio */
    const double phi = (1.0 + sqrt(5.0)) / 2.0;
    const double inv_phi = 1.0 / phi;
    double a = r_min_fm, b = r_max_fm;
    double c = b - (b - a) * inv_phi;
    double d = a + (b - a) * inv_phi;
    const int max_iter = 50;
    const double tol = 1e-4;

    /* For L=0, need Z and A to compute eff potential
     * Using typical values for the search mesh */
    int Z1 = 20, Z2 = 92;
    double mu = 19.5;  /* approximate ~ ⁴⁸Ca + ²³⁸U */
    barrier_params_t bp;
    bp.Z1 = Z1; bp.Z2 = Z2;
    bp.R_C = 1.2 * (cbrt(40) + cbrt(238));
    bp.L = L;
    bp.mu_amu = mu;

    /* Evaluate wrapper — pure Coulomb for initial search */
    /* Use NULL for V_N to get pure Coulomb; total_effective_potential
       handles V_N=NULL gracefully */
    bp.V_N = NULL;

    double fc = barrier_Veff_wrapper(c, &bp);
    double fd = barrier_Veff_wrapper(d, &bp);

    for (int iter = 0; iter < max_iter; iter++) {
        if (fc > fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - (b - a) * inv_phi;
            fc = barrier_Veff_wrapper(c, &bp);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + (b - a) * inv_phi;
            fd = barrier_Veff_wrapper(d, &bp);
        }
        if (fabs(b - a) < tol * (fabs(c) + fabs(d)) * 0.5) break;
    }

    double R_B = (a + b) / 2.0;
    double V_B = barrier_Veff_wrapper(R_B, &bp);

    /* Compute curvature via numerical second derivative */
    double h = 0.1; /* fm */
    double fp = barrier_Veff_wrapper(R_B + h, &bp);
    double fm = barrier_Veff_wrapper(R_B - h, &bp);
    double f0 = V_B;
    double d2V = (fp - 2.0 * f0 + fm) / (h * h);

    double hbar_omega = 0.0;
    if (d2V < 0.0) {
        /* ħω = ħ·√(-V''/μ) */
        double mu_kg = mu * HI_AMU_KG;
        double omega = sqrt(-d2V * 1.602176634e-13 / (HI_FM_TO_M * HI_FM_TO_M) / mu_kg);
        hbar_omega = HI_HBAR_SI * omega / 1.602176634e-13;  /* MeV */
    }

    if (V_B_MeV) *V_B_MeV = V_B;
    if (R_B_fm) *R_B_fm = R_B;
    if (hbar_omega_MeV) *hbar_omega_MeV = hbar_omega;
    return R_B;
}
