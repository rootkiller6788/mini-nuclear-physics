#ifndef ALPHA_DECAY_H
#define ALPHA_DECAY_H

/**
 * Alpha Decay Physics
 * ====================
 *
 * α decay:  ᴬZX → ᴬ⁻⁴_{Z-2}Y + ⁴₂He + Q_α
 *
 * Theory (Gamow 1928, Condon & Gurney 1929):
 * Alpha particle tunnels through Coulomb barrier.
 *
 * Decay width:  Γ = ℏ·f·P
 *   f = knocking frequency ≈ v/(2R)  (alpha hits barrier)
 *   P = barrier penetration ≈ exp(-2G) (Gamow factor)
 *
 * Gamow factor:  G = ∫_{R}^{b} √[2μ(V(r)-Q)/ℏ²] dr
 *   For Coulomb barrier V(r) = 2(Z-2)e²/(4πε₀r):
 *   G ≈ (2Z_d α_fs / β) · [arccos(√x) - √(x(1-x))]
 *   where x = R/b, b = 2Z_d e²/(4πε₀ Q), β = v/c
 *
 * Geiger-Nuttall Law (1911):
 *   log₁₀(t½) = a·Z_d/√Q + b
 *   empirical linear relationship between log(half-life) and Z/√E.
 *
 * Reference: Krane Ch.8
 *            Gamow, Z. Phys. 51, 204 (1928)
 *            Rasmussen, "Alpha-, Beta-, and Gamma-ray Spectroscopy" (1965)
 */

#include "radioactivity.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Alpha Q-value ───────────────────────────────────────────────── */

/**
 * Q-value for alpha decay using nuclear masses in u.
 *
 * Q_α = [M_parent - M_daughter - M_α] · 931.494 MeV/u
 *
 * @param M_parent_u    mass of parent nucleus [u]
 * @param M_daughter_u  mass of daughter nucleus [u]
 * @return              Q_α in MeV
 */
double alpha_qvalue_MeV(double M_parent_u, double M_daughter_u);

/**
 * Q-value from mass excess (in keV).
 * Convenience wrapper.
 */
double alpha_qvalue_from_me_keV(double parent_me_keV,
                                 double daughter_me_keV);

/**
 * Kinetic energy of alpha particle (corrected for recoil):
 * T_α = Q_α · (A-4)/A
 *
 * @param Q_MeV    α-decay Q-value [MeV]
 * @param A_parent mass number of parent
 * @return         T_α [MeV]
 */
double alpha_kinetic_energy_MeV(double Q_MeV, int A_parent);

/**
 * Recoil energy of daughter nucleus:
 * T_d = Q_α · 4/A
 */
double alpha_recoil_energy_MeV(double Q_MeV, int A_parent);

/* ─── Nuclear Radius ──────────────────────────────────────────────── */

/**
 * Nuclear radius: R = r₀ · A^{1/3}
 *
 * r₀ ≈ 1.2 fm (charge radius) to 1.4 fm (matter radius)
 *
 * @param A    mass number
 * @param r0   radius parameter [fm]
 * @return     radius [fm]
 */
double nuclear_radius_fm(int A, double r0);

/**
 * Nuclear radius with standard r₀ = 1.2 fm.
 */
static inline double nuclear_radius_standard_fm(int A) {
    double r0 = 1.2;
    return r0 * pow((double)A, 1.0/3.0);
}

/* ─── Coulomb Barrier ─────────────────────────────────────────────── */

/**
 * Height of Coulomb barrier at nuclear surface:
 * V_C(R) = 2·Z_d·e² / (4πε₀·R)
 *
 * In MeV:  V_C = 2·Z_d · 1.44 MeV·fm / R(fm)
 *
 * @param Z_daughter  proton number of daughter (Z - 2 for alpha)
 * @param R_fm        nuclear radius [fm]
 * @return            Coulomb barrier height [MeV]
 */
double coulomb_barrier_MeV(int Z_daughter, double R_fm);

/**
 * Outer turning point b for alpha particle:
 * b = 2·Z_d·e²/(4πε₀·Q_α)  (where V_C(b) = Q_α)
 *
 * For Q in MeV, b in fm:  b = 2·Z_d · 1.44 / Q_MeV
 *
 * @param Z_daughter  proton number of daughter
 * @param Q_MeV       alpha Q-value [MeV]
 * @return            outer turning point [fm]
 */
double alpha_outer_turning_point_fm(int Z_daughter, double Q_MeV);

/* ─── Gamow Factor ────────────────────────────────────────────────── */

/**
 * Full Gamow factor for alpha decay:
 *
 * G = (2·Z_d · e²)/(ℏ·v) · [arccos(√x) - √(x(1-x))]
 *
 * where x = R/b = (Coulomb barrier radius)/(outer turning point)
 *       v = √(2Q/μ)  reduced-velocity
 *       μ = m_α·(A-4)/A  reduced mass
 *
 * @param Z_daughter  proton number of daughter (Z_parent - 2)
 * @param A_parent    mass number of parent
 * @param Q_MeV       Q-value [MeV]
 * @return            Gamow factor G (dimensionless)
 */
double gamow_factor_full(int Z_daughter, int A_parent, double Q_MeV);

/**
 * Simplified (parabolic) Gamow factor:
 *
 * G_approx = (2π·Z_d·α_fs)/β  where β = v/c  ≈ sqrt(2Q/(μ c²))
 *
 * But the commonly used simple form:
 *   G = 2π·Z_d·α_fs · √(2μc²/Q)
 *
 * More precisely, the semiclassical approximation:
 *   G ≈ (π·Z_d·α_fs)/√(2Q/(μc²))  =  π·Z_d·α_fs·√(μc²/(2Q))
 *
 * @param Z_daughter  daughter Z
 * @param A_parent    parent mass number
 * @param Q_MeV       Q-value [MeV]
 * @return            approximate Gamow factor
 */
double gamow_factor_approx(int Z_daughter, int A_parent, double Q_MeV);

/**
 * Barrier penetration probability:
 * P = exp(-2G)
 *
 * @param G  Gamow factor
 * @return   tunneling probability P ∈ (0,1)
 */
static inline double barrier_penetration(double G) {
    return exp(-2.0 * G);
}

/* ─── Alpha Decay Width / Half-life ───────────────────────────────── */

/**
 * Estimate alpha decay width:
 * Γ = ℏ·f·P
 *
 * f ≈ v/(2R)  — frequency of alpha particle hitting barrier
 *
 * Γ [MeV] = ℏ [MeV·s] · v [m/s] / (2·R [m]) · P
 *
 * Half-life:  t½ = ℏ·ln(2) / Γ
 *
 * @param Z_daughter  daughter Z
 * @param A_parent    parent A
 * @param Q_MeV       Q-value [MeV]
 * @param R0_fm       nuclear radius parameter [fm] (typically 1.2)
 * @return            estimated partial half-life [s]
 */
double alpha_half_life_estimate(int Z_daughter, int A_parent,
                                double Q_MeV, double R0_fm);

/**
 * Hindrance factor: ratio of experimental to theoretical transition rate.
 *
 * HF = t½_exp / t½_theory
 *
 * HF = 1 for even-even → ground state (favored)
 * HF = 10-100 for odd-A nuclei
 * HF = 10³-10⁴ for odd-odd nuclei
 * HF = 10⁴-10⁶ for hindered transitions (ΔJ > 4, Δπ ≠ 0)
 *
 * @param t12_exp     experimental half-life [s]
 * @param t12_theory  theoretical (Gamow) half-life [s]
 * @return            hindrance factor (≥ 1)
 */
double hindrance_factor(double t12_exp, double t12_theory);

/* ─── Geiger-Nuttall Law ──────────────────────────────────────────── */

/**
 * Geiger-Nuttall linear fit parameters:
 *   log₁₀(t½[s]) = a · Z_d / √(Q_α[MeV]) + b
 *
 * Here we use the Buchmann-Gallagher-Rasmussen systematics.
 *
 * @param Z_daughter  daughter proton number
 * @param Q_MeV       alpha Q-value
 * @return            predicted log₁₀(t½ [s])
 */
double geiger_nuttall_log10_t12(int Z_daughter, double Q_MeV);

/**
 * Geiger-Nuttall: predict half-life [s] directly.
 */
double geiger_nuttall_half_life(int Z_daughter, double Q_MeV);

/**
 * Geiger-Nuttall: predict Q_α from measured half-life.
 * Inverse of the law, useful for estimating unknown masses.
 */
double geiger_nuttall_Q_from_half_life(int Z_daughter, double t12_s);

/* ─── Alpha Spectroscopy ──────────────────────────────────────────── */

/**
 * Energy loss of alpha particle in matter (Bethe-Bloch simplified).
 *
 * dE/dx [MeV/cm] ≈ const · Z²/(v²) · ... (stopping power)
 *
 * For alphas in air at STP: ~constant at 1-10 MeV.
 * Range in air: R[cm] ≈ 0.318 · E_MeV^{3/2}  (Geiger's rule)
 *
 * @param E_MeV  alpha energy [MeV]
 * @return       approximate range in air at STP [cm]
 */
double alpha_range_air_cm(double E_MeV);

/**
 * Alpha range in a different medium:
 * R_m ≈ R_air · (ρ_air/ρ_m) · √(A_m/A_air)
 *
 * Bragg-Kleeman rule.
 *
 * @param E_MeV      alpha energy [MeV]
 * @param rho_g_cm3  density of medium [g/cm³]
 * @param A_medium   effective atomic mass of medium
 * @return           range in medium [cm]
 */
double alpha_range_medium_cm(double E_MeV, double rho_g_cm3, double A_medium);

/** Group velocities of emitted alphas; for fine-structure analysis. */
double alpha_velocity_m_per_s(double E_MeV);

#ifdef __cplusplus
}
#endif

#endif /* ALPHA_DECAY_H */
