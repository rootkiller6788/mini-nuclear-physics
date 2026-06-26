/* ================================================================
 * heavy_ion_structure.c — nuclear structure for heavy-ion physics
 *
 * Implements liquid drop model (Bethe-Weizsäcker), Strutinsky shell
 * corrections, fission barriers, superheavy island predictions,
 * neutron skin, level densities, and separation energies.
 *
 * Reference: Bohr & Mottelson, Nilsson & Ragnarsson, Myers & Swiatecki
 * ================================================================ */

#include "heavy_ion_structure.h"
#include <math.h>
#include <stdio.h>

/* ── Liquid Drop Model ─────────────────────────────────────────── */

double binding_energy_BW_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p) {
    /* Bethe-Weizsäcker semi-empirical mass formula:
     * B(A,Z) = a_v·A - a_s·A^{2/3} - a_c·Z(Z-1)/A^{1/3}
     *          - a_a·(A-2Z)²/A + δ(A,Z)
     *
     * Each term has a clear physical origin:
     * - Volume: saturation of nuclear forces (~16 MeV/A)
     * - Surface: fewer neighbors for surface nucleons
     * - Coulomb: proton-proton repulsion
     * - Asymmetry: Pauli exclusion for N≠Z
     * - Pairing: even-even stability
     *
     * Von Weizsäcker, Z. Phys. 96, 431 (1935)
     * Bethe & Bacher, Rev. Mod. Phys. 8, 82 (1936) */
    if (A <= 0 || Z < 0 || Z > A) return 0.0;
    double A13 = cbrt((double)A);
    double A23 = A13 * A13;

    double E_vol   = a_v * A;
    double E_surf  = a_s * A23;
    double E_coul  = a_c * Z * (Z - 1) / A13;
    double E_asym  = a_a * (A - 2 * Z) * (A - 2 * Z) / (double)A;

    /* Pairing term δ(A,Z) */
    double delta = 0.0;
    if (Z % 2 == 0 && (A - Z) % 2 == 0) {
        delta = a_p / sqrt((double)A);  /* even-even */
    } else if (Z % 2 == 1 && (A - Z) % 2 == 1) {
        delta = -a_p / sqrt((double)A); /* odd-odd */
    }

    return E_vol - E_surf - E_coul - E_asym + delta;
}

double liquid_drop_mass_u(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p) {
    /* M(A,Z) = Z·m_p + N·m_n - B(A,Z) / c²
     *
     * Mass in atomic mass units. Uses:
     * m_p ≈ 1.007276 u, m_n ≈ 1.008665 u
     * 1 u = 931.494 MeV/c²
     *
     * Bohr & Kalckar, Kgl. Danske Videnskab. Selskab
     * Mat.-fys. Medd. 14, No. 10 (1937) — the first application
     * of the liquid drop picture to nuclear masses. */
    double B = binding_energy_BW_MeV(A, Z, a_v, a_s, a_c, a_a, a_p);
    double Z_mass = Z * 1.007276;
    double N_mass = (A - Z) * 1.008665;
    return Z_mass + N_mass - B / HI_AMU_MEV;
}

double mass_excess_liquid_drop_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p) {
    /* Δ = M(A,Z) - A [in u] → convert to MeV
     *
     * Mass excess is the traditional way to tabulate nuclear masses.
     * Δ(¹²C) = 0 by definition. */
    double M_u = liquid_drop_mass_u(A, Z, a_v, a_s, a_c, a_a, a_p);
    return (M_u - (double)A) * HI_AMU_MEV;
}

double fissility_parameter(int Z, int A, double a_c, double a_s) {
    /* x = (Z²/A) / (Z²/A)_crit
     *
     * For the liquid drop: (Z²/A)_crit = 2a_s/a_c ≈ 50
     *
     * x < 0.4: strong fission barrier (> 10 MeV)
     * 0.4 < x < 0.7: moderate barrier
     * x > 0.7: small or vanishing barrier
     * x > 1.0: nucleus unstable against spontaneous fission
     *
     * Bohr & Wheeler, Phys. Rev. 56, 426 (1939) */
    if (A <= 0) return INFINITY;
    double Z2A = (double)(Z * Z) / (double)A;
    double crit = 2.0 * a_s / a_c;
    return Z2A / crit;
}

/* ── Nuclear shapes ────────────────────────────────────────────── */

double nuclear_radius_deformed_fm(double theta_rad, double R0_fm,
    double beta2, double beta4, double gamma_deg) {
    /* R(θ,φ) = R₀·[1 + β₂·Y₂₀(θ) + β₄·Y₄₀(θ) + ...]
     *
     * Y₂₀(θ) = √(5/(16π))·(3cos²θ - 1)
     * Y₄₀(θ) = 3/(16√π)·(35cos⁴θ - 30cos²θ + 3)
     *
     * For axial symmetry (γ=0), the radius depends only on θ.
     * β₂ > 0: prolate (cigar-shaped), β₂ < 0: oblate (disk-shaped).
     *
     * Bohr, Mat. Fys. Medd. Dan. Vid. Selsk. 26, No. 14 (1952) */
    double cos_t = cos(theta_rad);
    double cos2 = cos_t * cos_t;

    /* Y₂₀ */
    double Y20 = sqrt(5.0 / (16.0 * M_PI)) * (3.0 * cos2 - 1.0);
    /* Y₄₀ */
    double cos4 = cos2 * cos2;
    double Y40 = 3.0 / (16.0 * sqrt(M_PI)) * (35.0 * cos4 - 30.0 * cos2 + 3.0);

    /* Triaxial term γ (simplified — full expression involves Y₂₂) */
    double triax = 0.0;
    if (gamma_deg > 1.0) {
        triax = beta2 * sqrt(5.0 / (96.0 * M_PI)) * sin(theta_rad) * sin(theta_rad)
                * cos(2.0 * gamma_deg * M_PI / 180.0);
    }

    return R0_fm * (1.0 + beta2 * Y20 + beta4 * Y40 + triax);
}

double beta2_from_E2plus_MeV(double E_2plus_MeV, int A,
    int Z __attribute__((unused))) {
    /* Grodzins systematics: E(2₁⁺)·B(E2)↑ ≈ const
     *
     * β₂² ≈ (5/(4π))·(3ZR₀²)/(E(2₁⁺)·...)
     *
     * Simplified Grodzins formula:
     * β₂ ≈ 0.8 / √(E(2₁⁺)·A/100)   (for A > 40)
     *
     * Grodzins, Phys. Lett. 2, 88 (1962)
     * Raman et al., At. Data Nucl. Data Tables 78, 1 (2001) */
    if (E_2plus_MeV <= 0.0 || A <= 0) return 0.0;
    double E_scaled = E_2plus_MeV * A / 100.0;
    return 0.8 / sqrt(E_scaled);
}

double moment_of_inertia_rigid_MeV_inv(double A, double R0_fm, double beta2) {
    /* I_rigid = (2/5)·M·R₀²·(1 + 0.31·β₂ + 0.44·β₂² + ...)
     *
     * The rigid-body moment of inertia is an upper bound.
     * Actual moments are ~50% of rigid for well-deformed nuclei
     * (pairing reduction), approaching rigid for high spin.
     *
     * In MeV⁻¹·ħ² units: multiply by ħ² in MeV·s for energy calculation.
     *
     * Bohr & Mottelson, "Nuclear Structure" Vol. 2, §4.2 (1975) */
    double M = A * HI_AMU_MEV;  /* mass in MeV/c² */
    double I_rigid_factor = (2.0 / 5.0) * M * R0_fm * R0_fm;
    /* Deformation enhancement (~31% per unit β₂) */
    double enhance = 1.0 + 0.31 * beta2 + 0.44 * beta2 * beta2;
    double I_rigid = I_rigid_factor * enhance;
    /* Convert to MeV⁻¹ (rotational constant ħ²/(2I)) */
    double hbar_c = HI_HBAR_MEV_S * HI_C_LIGHT / HI_FM_TO_M;
    return hbar_c * hbar_c / (2.0 * I_rigid);  /* rotational constant in MeV */
}

/* ── Shell corrections ─────────────────────────────────────────── */

double shell_correction_Myers_Swiatecki_MeV(int Z, int N) {
    /* Myers-Swiatecki shell correction parametrization.
     *
     * The shell correction is the difference between the actual
     * single-particle energy sum and its Strutinsky average.
     * Negative values indicate extra binding (magic nuclei).
     *
     * Simplified functional form:
     * δE(Z,N) = C·[S(Z)·S(N)] where S(X) captures shell structure.
     *
     * Magic numbers: 2, 8, 20, 28, 50, 82, 126
     * (and predicted 184 for superheavy neutrons).
     *
     * Myers & Swiatecki, Nucl. Phys. 81, 1 (1966)
     * Strutinsky, Nucl. Phys. A95, 420 (1967) */

    /* Shell function: returns negative near magic numbers */
    double shell_func(int X) {
        const int magic[] = {2, 8, 20, 28, 50, 82, 126, 184};
        double min_dist = 100.0;
        for (int i = 0; i < 8; i++) {
            double d = fabs((double)(X - magic[i]));
            if (d < min_dist) min_dist = d;
        }
        /* Exponential decay away from magic numbers */
        double width = 4.0;
        return -12.0 * exp(-min_dist * min_dist / (2.0 * width * width));
    }

    double S_Z = shell_func(Z);
    double S_N = shell_func(N);

    /* The proton and neutron shell effects add coherently.
     * Doubly-magic nuclei get double the correction. */
    return S_Z + S_N;
}

double pairing_energy_MeV(int Z, int N, double delta_MeV) {
    /* Pairing energy from the odd-even mass difference.
     *
     * Empirically: Δ ≈ 12/√A MeV.
     *
     * Even-even: δ_pair = +Δ (extra binding)
     * Odd-A:     δ_pair = 0
     * Odd-odd:   δ_pair = -Δ (reduced binding)
     *
     * The physical origin is the pairing interaction between
     * like nucleons in time-reversed orbits (BCS theory).
     *
     * Madland & Nix, Nucl. Phys. A476, 1 (1988) — global mass model */
    if (Z % 2 == 0 && N % 2 == 0) return +delta_MeV;
    if (Z % 2 == 1 && N % 2 == 1) return -delta_MeV;
    return 0.0;
}

/* ── Fission barriers ──────────────────────────────────────────── */

double fission_barrier_liquid_drop_MeV(double x_fissility) {
    /* B_f^{LD} = 0.83·(1-x)³ for x < 0.7
     *           ≈ 0 for x ≥ 0.7
     *
     * Simplified Cohen-Plasil-Swiatecki parametrization for the
     * rotating liquid drop model fission barrier.
     *
     * The cubic form arises from the expansion of the deformation
     * energy near the spherical shape. For x > 0.7, the barrier
     * vanishes in the liquid drop model (prompt fission).
     *
     * Cohen, Plasil & Swiatecki, Ann. Phys. 82, 557 (1974) */
    if (x_fissility >= 0.7) return 0.0;
    if (x_fissility < 0.0) return 15.0;  /* very stable */
    double one_minus_x = 1.0 - x_fissility;
    return 0.83 * one_minus_x * one_minus_x * one_minus_x;
}

double fission_barrier_shell_corrected_MeV(double B_f_LD_MeV,
    double deltaE_shell_gs_MeV, double deltaE_shell_saddle_MeV) {
    /* B_f(total) = B_f^{LD} + δE(saddle) - δE(gs)
     *
     * Shell corrections generally decrease in magnitude at the
     * saddle point (larger deformation → washed-out shell structure).
     * This means δE_shell_saddle ≈ 0, so:
     * B_f ≈ B_f^{LD} - δE_shell(gs)
     *
     * For magic nuclei with δE_shell(gs) < 0 (extra binding):
     * B_f is INCREASED by the shell correction magnitude.
     * Example: ²⁰⁸Pb has δE_gs ≈ -12 MeV → B_f ≈ 5-8 MeV extra.
     *
     * Bjørnholm & Lynn, Rev. Mod. Phys. 52, 725 (1980) */
    return B_f_LD_MeV + deltaE_shell_saddle_MeV - deltaE_shell_gs_MeV;
}

double saddle_point_beta2(double x_fissility) {
    /* Saddle-point quadrupole deformation estimate.
     *
     * β₂(saddle) ≈ 0.6 for typical actinides (x ≈ 0.7)
     * β₂(saddle) → 0 as x → 1 (saddle merges with ground state)
     * β₂(saddle) → ~0.8 as x → 0 (very stable nuclei have
     *   saddle at large deformation)
     *
     * Hasse & Myers, "Geometrical Relationships of Macroscopic
     * Nuclear Physics" (1988) */
    if (x_fissility >= 1.0) return 0.0;
    if (x_fissility <= 0.0) return 0.8;
    /* Interpolate smoothly */
    return 0.8 - 0.2 * x_fissility;
}

double spontaneous_fission_log10_half_life_years(int Z, int A) {
    /* Swiatecki's semi-empirical systematics:
     *
     * log₁₀(T_{1/2}^{SF}/yr) = k·((Z²/A)_crit - Z²/A)
     *
     * where (Z²/A)_crit ≈ 47, k ≈ 5-7.
     *
     * This captures the exponential sensitivity of SF lifetimes
     * to the fissility parameter. A change of 1 in Z²/A changes
     * the half-life by ~5 orders of magnitude.
     *
     * Swiatecki, Phys. Rev. 100, 937 (1955) — original
     * Smolańczuk et al., Phys. Rev. C 52, 1871 (1995) — SHE update */
    if (A <= 0) return -10.0;
    double Z2A = (double)(Z * Z) / (double)A;
    double crit = 47.0;
    double diff = crit - Z2A;
    if (diff <= 0.0) return -10.0;  /* instant fission */
    return 5.0 * diff;
}

/* ── Superheavy nuclei ─────────────────────────────────────────── */

int is_superheavy_magic(int Z, int N) {
    /* Predicted magic numbers for superheavy nuclei:
     *
     * Proton: Z = 114, 120, 126
     * Neutron: N = 184
     *
     * Theoretical predictions from various models:
     * - Nilsson-Strutinsky: Z=114, N=184
     * - Relativistic mean field: Z=120, N=172; Z=126, N=184
     * - Skyrme-HFB: Z=126, N=184
     *
     * Sobiczewski et al., Phys. Lett. 22, 500 (1966)
     * Nilsson et al., Nucl. Phys. A131, 1 (1969)
     * Bender et al., Rev. Mod. Phys. 75, 121 (2003) */
    int z_magic = (Z == 114 || Z == 120 || Z == 126);
    int n_magic = (N == 184);
    return (z_magic && n_magic) ? 1 : 0;
}

double island_of_stability_score(int Z, int N) {
    /* Quantitative stability score combining multiple factors:
     *
     * 1. Shell correction (more negative = more stable)
     * 2. Fission barrier height (proxy for SF stability)
     * 3. Neutron excess favorability
     *
     * Score > 0: enhanced stability
     * Score ≈ 0: typical stability
     * Score < 0: unstable
     *
     * This is a synthetic metric, not a rigorous theoretical prediction.
     * It captures the qualitative expectations from microscopic-
     * macroscopic and self-consistent models. */

    double shell_corr = shell_correction_Myers_Swiatecki_MeV(Z, N);
    int A = Z + N;

    /* Fission barrier estimate */
    double a_c = 0.711, a_s = 17.80;
    double x = fissility_parameter(Z, A, a_c, a_s);
    double B_f = fission_barrier_liquid_drop_MeV(x);
    B_f = fission_barrier_shell_corrected_MeV(B_f, shell_corr, 0.0);

    /* Neutron excess factor: N/Z should be ~1.5 for heavy nuclei */
    double nz = (double)N / (double)Z;
    double nz_opt = 1.55;
    double nz_penalty = -2.0 * (nz - nz_opt) * (nz - nz_opt);

    /* Proximity to magic numbers (bonus) */
    double magic_bonus = 0.0;
    if (is_superheavy_magic(Z, N)) magic_bonus = 3.0;

    /* Combine: shell correction magnitude + barrier + N/Z + magic */
    double score = (-shell_corr) / 3.0    /* ~0-4 for good shells */
                 + B_f / 2.0              /* ~0-4 for fission barrier */
                 + nz_penalty             /* ~0 to -4 */
                 + magic_bonus;           /* +3 for doubly-magic */

    return score;
}

/* ── Neutron-rich properties ───────────────────────────────────── */

double neutron_skin_thickness_fm(int Z, int N, double A) {
    /* Δr_np = r_n(rms) - r_p(rms)
     *
     * Droplet model parametrization (Myers & Swiatecki):
     * Δr_np ≈ 0.9·(N-Z)/A + 0.03 [fm]
     *
     * For ²⁰⁸Pb: Δr_np ≈ 0.16 fm (experiment: 0.15-0.20 fm)
     * For ⁴⁸Ca: Δr_np ≈ 0.12 fm
     * For neutron halo nuclei (¹¹Li): Δr_np ≈ 0.9 fm
     *
     * Myers & Swiatecki, Ann. Phys. 55, 395 (1969)
     * Trzcinska et al., Phys. Rev. Lett. 87, 082501 (2001) */
    if (A <= 0.0) return 0.0;
    double I = (N - Z) / A;
    return 0.9 * I + 0.03;
}

double neutron_separation_energy_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p) {
    /* S_n = B(A,Z) - B(A-1,Z)
     *
     * Calculated from the BW mass formula. Experimentally,
     * S_n ranges from ~16 MeV (light stable) to ~5 MeV (actinides)
     * to ~2 MeV at the neutron drip line.
     *
     * The two-neutron separation energy S_{2n} = B(A,Z)-B(A-2,Z)
     * is a key observable for shell closures: a sudden drop
     * marks a shell gap. */
    if (A <= 1) return 0.0;
    double B_A = binding_energy_BW_MeV(A, Z, a_v, a_s, a_c, a_a, a_p);
    double B_A1 = binding_energy_BW_MeV(A-1, Z, a_v, a_s, a_c, a_a, a_p);
    return B_A - B_A1;
}

double proton_separation_energy_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p) {
    /* S_p = B(A,Z) - B(A-1,Z-1)
     *
     * The proton separation energy includes a Coulomb contribution
     * from the reduced charge. S_p is typically larger than S_n
     * due to the Coulomb barrier, except in very neutron-deficient
     * nuclei where p emission becomes competitive. */
    if (A <= 1 || Z <= 0) return 0.0;
    double B_A = binding_energy_BW_MeV(A, Z, a_v, a_s, a_c, a_a, a_p);
    double B_A1 = binding_energy_BW_MeV(A-1, Z-1, a_v, a_s, a_c, a_a, a_p);
    return B_A - B_A1;
}

double two_neutron_separation_energy_MeV(int A, int Z,
    double a_v, double a_s, double a_c, double a_a, double a_p) {
    /* S_{2n} = B(A,Z) - B(A-2,Z)
     *
     * The 2n separation energy is smoother than S_n because
     * it averages over odd-even staggering. A sudden drop
     * in S_{2n} indicates a shell closure.
     *
     * Example: for Sn isotopes, S_{2n} drops from ~16 MeV
     * at N=64 to ~12 MeV at N=82 (magic), then rises again. */
    if (A <= 2) return 0.0;
    double B_A = binding_energy_BW_MeV(A, Z, a_v, a_s, a_c, a_a, a_p);
    double B_A2 = binding_energy_BW_MeV(A-2, Z, a_v, a_s, a_c, a_a, a_p);
    return B_A - B_A2;
}

int neutron_drip_line_estimate(int Z) {
    /* N_drip(Z): approximate neutron number at the drip line
     * where S_n → 0.
     *
     * KUTY mass formula global fit:
     * N_drip(Z) ≈ Z + 4·Z^{2/3} + 20 (for Z > 20)
     *
     * The drip line is the boundary of nuclear existence.
     * Beyond it, neutrons are unbound (S_n < 0).
     *
     * Koura et al., Prog. Theor. Phys. 113, 305 (2005)
     * Erler et al., Nature 486, 509 (2012) — DFT predictions */
    if (Z <= 0) return 0;
    if (Z <= 20) return (int)(1.5 * Z + 5);
    return (int)(Z + 4.0 * pow((double)Z, 2.0 / 3.0) + 20);
}

/* ── Level density ─────────────────────────────────────────────── */

double level_density_fermi_gas_per_MeV(double E_star_MeV, double a_MeV_inv) {
    /* ρ(E*) = (√π/12)·exp(2√(a·E*)) / (a^{1/4}·E*^{5/4})
     *
     * The Bethe formula for the Fermi gas level density.
     * Valid for E* > 1 MeV (below which discrete levels dominate).
     *
     * a ≈ A/8 MeV⁻¹ (Fermi gas) but actual values range from
     * A/13 (near closed shells) to A/7 (mid-shell).
     *
     * Bethe, Phys. Rev. 50, 332 (1936) — original derivation
     * Gilbert & Cameron, Can. J. Phys. 43, 1446 (1965) — systematics */
    if (E_star_MeV <= 0.0 || a_MeV_inv <= 0.0) return 0.0;
    double arg = 2.0 * sqrt(a_MeV_inv * E_star_MeV);
    if (arg > 100.0) arg = 100.0;  /* avoid overflow */
    double numer = sqrt(M_PI) / 12.0 * exp(arg);
    double denom = pow(a_MeV_inv, 0.25) * pow(E_star_MeV, 1.25);
    return numer / denom;
}

double level_density_parameter_per_MeV(int A, double shell_corr_MeV) {
    /* a = ã·(1 + δS·f(E*))
     *
     * The level density parameter a is enhanced near closed shells
     * (where the Fermi surface has low single-particle level density)
     * and suppressed mid-shell.
     *
     * Asymptotic Fermi gas value: ã = A/8 MeV⁻¹.
     * Shell correction: δS = |shell_corr| affects a by ~20-30%.
     *
     * Ignatyuk et al., Sov. J. Nucl. Phys. 21, 255 (1975) */
    double a_tilde = A / 8.0;
    double f = 1.0 - exp(-0.05 * A);  /* damping with mass */
    double delta_S = -shell_corr_MeV / 20.0;  /* scaled shell correction */
    if (delta_S > 0.5) delta_S = 0.5;
    if (delta_S < -0.3) delta_S = -0.3;
    return a_tilde * (1.0 + delta_S * f);
}

double nuclear_temperature_MeV(double E_star_MeV, double a_per_MeV) {
    /* T = sqrt(E_star / a)  (Fermi gas temperature).
       For typical CN: E* ~ 30 MeV, A ~ 200 -> a ~ 25 MeV^-1 -> T ~ 1.1 MeV.
       At T ~ 5 MeV shell effects wash out; at T ~ 10 MeV a approaches
       the asymptotic Fermi gas value. */
    if (a_per_MeV <= 0.0) return 0.0;
    return sqrt(E_star_MeV / a_per_MeV);
}
