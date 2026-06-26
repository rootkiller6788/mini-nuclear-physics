/**
 * @file nr_models.h
 * @brief Nuclear reaction models — Optical, Hauser-Feshbach, DWBA, Coupled-Channels.
 *
 * Classification of nuclear reactions (Wong §7.1):
 *   Direct reactions:     τ ∼ 10⁻²² s, forward-peaked angular distributions
 *   Compound-nucleus:     τ ∼ 10⁻¹⁶ s, symmetric angular distributions
 *   Pre-equilibrium:      τ ∼ 10⁻²⁰–10⁻¹⁷ s, intermediate characteristics
 *
 * L2: Bohr independence hypothesis for compound nucleus formation.
 * L4: Optical model — fundamental framework for average nuclear scattering.
 * L4: Hauser-Feshbach — statistical theory of compound reactions.
 * L4: DWBA — distorted-wave Born approximation for direct reactions.
 * L8: Coupled-channels — advanced quantum-mechanical framework.
 *
 * Reference: Feshbach "Theoretical Nuclear Physics" (1992),
 *            Satchler "Direct Nuclear Reactions" (1983),
 *            Hauser & Feshbach, Physical Review 87, 366 (1952).
 */

#ifndef NR_MODELS_H
#define NR_MODELS_H

#include "nuclear_reactions.h"
#include "nr_resonance.h"

/* ============================================================================
 * Optical Model Potential (L4: Fundamental Framework)
 * ============================================================================
 */

/**
 * @brief Compute the optical model potential at radius r.
 *
 * U(r) = −V_R·f(r,R_R,a_R) − iW_V·f(r,R_W,a_W) − iW_D·g(r,R_D,a_D)
 *        + V_SO·(l·s)·(ħ/m_πc)²·(1/r)·h(r,R_SO,a_SO)
 *        + V_Coulomb(r)
 *
 * Woods-Saxon form factor:
 *   f(r,R,a) = 1 / (1 + exp((r − R)/a))
 *
 * Surface-peaked derivative:
 *   g(r,R,a) = −4a · df/dr = 4 · exp((r−R)/a) / (1 + exp((r−R)/a))²
 *
 * L4: Woods-Saxon potential — universal shape for nuclear mean field.
 * Reference: Woods & Saxon, Physical Review 95, 577 (1954).
 *
 * @param r Radial coordinate (fm)
 * @param opt Optical model parameters
 * @return Complex potential value U(r) (MeV); real part stored in *V_re, imag in *V_im
 */
void optical_potential(double r, const OpticalPotential *opt,
                        double *V_re, double *V_im);

/**
 * @brief Woods-Saxon form factor.
 *
 * f_WS(r,R,a) = 1 / (1 + exp((r − R)/a))
 *
 * R = r₀ · A^{1/3}
 *
 * @param r Radial coordinate (fm)
 * @param R Radius (fm)
 * @param a Diffuseness (fm)
 * @return Woods-Saxon shape (dimensionless, 0 to 1)
 */
double woods_saxon(double r, double R, double a);

/**
 * @brief Derivative of Woods-Saxon (surface-peaked form factor).
 *
 * g(r,R,a) = 4 · f · (1 − f) = 4 · exp((r−R)/a) / (1 + exp((r−R)/a))²
 *
 * @param r Radial coordinate (fm)
 * @param R Radius (fm)
 * @param a Diffuseness (fm)
 * @return Surface form factor (dimensionless)
 */
double woods_saxon_derivative(double r, double R, double a);

/**
 * @brief Coulomb potential of a uniform charge distribution.
 *
 * For r ≥ R_c: V_C(r) = Z₁·Z₂·e² / r
 * For r < R_c: V_C(r) = (Z₁·Z₂·e² / 2R_c) · (3 − (r/R_c)²)
 *
 * @param r Radial coordinate (fm)
 * @param R_c Coulomb radius (fm), = r_c · A^{1/3}
 * @param Z1, Z2 Atomic numbers of projectile and target
 * @return Coulomb potential (MeV)
 */
double coulomb_potential_uniform(double r, double R_c, int Z1, int Z2);

/**
 * @brief Compute s-wave strength function.
 *
 * S₀ = ⟨Γ_n⁰⟩ / D
 *
 * where ⟨Γ_n⁰⟩ = ⟨Γ_n⟩ / √E is the average reduced neutron width,
 * and D is the average level spacing. The strength function
 * characterizes the coupling between single-particle and compound states.
 *
 * @param avg_reduced_width Average reduced neutron width (MeV^{1/2})
 * @param avg_level_spacing Average s-wave level spacing (MeV)
 * @return Strength function S₀ (dimensionless, ×10⁴)
 */
double strength_function_s0(double avg_reduced_width, double avg_level_spacing);

/**
 * @brief Compute the volume integral per nucleon of the optical potential.
 *
 * J_V/A = (1/A) ∫ V(r) d³r ≈ (4πV_R/A) · ∫₀^∞ f(r,R,a) r² dr
 *
 * This is a key observable for optical model systematics.
 *
 * @param opt Optical potential parameters
 * @return Volume integral per nucleon (MeV·fm³)
 */
double volume_integral_per_nucleon(const OpticalPotential *opt);

/**
 * @brief Compute the RMS radius of the real optical potential.
 *
 * ⟨r²⟩^{1/2} = [∫ V(r) r⁴ dr / ∫ V(r) r² dr]^{1/2}
 *
 * @param opt Optical potential parameters
 * @return RMS radius (fm)
 */
double rms_radius_optical(const OpticalPotential *opt);

/* ============================================================================
 * Hauser-Feshbach Statistical Model (L4: Fundamental Law)
 * ============================================================================
 */

/**
 * @brief Hauser-Feshbach cross section for compound-nucleus reaction a→b.
 *
 * σ_ab = (π/k_a²) · Σ_{Jπ} g_J · [T_a(Jπ) · T_b(Jπ) / Σ_c T_c(Jπ)] · W_ab
 *
 * where W_ab is the width fluctuation correction factor.
 *
 * This formula averages over all compound-nucleus resonances, valid
 * when the average level spacing D ≪ Γ (strongly overlapping resonances).
 *
 * L4: Hauser-Feshbach formula — fundamental statistical law for compound reactions.
 *
 * @param k_a Wave number in entrance channel (fm⁻¹)
 * @param T_a Entrance channel transmission coefficient
 * @param T_b Exit channel transmission coefficient
 * @param sum_T_c Sum of transmission coefficients over all open channels
 * @param g_J Spin statistical factor g_J = (2J+1)/(2I+1)(2i+1)
 * @param W_ab Width fluctuation correction factor (≈ 1 + 2δ_{ab}/Γ correlation)
 * @return Cross section σ_ab (barn)
 */
double hauser_feshbach_cross_section(double k_a, double T_a, double T_b,
                                      double sum_T_c, double g_J, double W_ab);

/**
 * @brief Width fluctuation correction using the Moldauer approach.
 *
 * For elastic channel (a=b): W_aa = (Γ_a/Γ)² / ⟨Γ_a²/Γ²⟩
 * which can be larger than 1 due to resonance-elastic enhancement.
 *
 * Simplest approximation (Moldauer 1980):
 *   W_aa ≈ 1 + 2/(ν_a + 2)  where ν_a is the effective number of degrees of freedom.
 *
 * @param T_a,T_b Channel transmission coefficients
 * @param sum_T_c Sum over all channels
 * @param is_elastic 1 if a==b (elastic enhancement), 0 otherwise
 * @return Width fluctuation correction factor
 */
double width_fluctuation_correction(double T_a, double T_b,
                                     double sum_T_c, int is_elastic);

/**
 * @brief Compute the effective number of open channels.
 *
 * ν_eff = (Σ_c T_c)² / Σ_c T_c²
 *
 * This measures the effective number of independently contributing channels.
 *
 * @param T Array of transmission coefficients
 * @param n_channels Number of channels
 * @return Effective number of channels
 */
double effective_open_channels(const double *T, int n_channels);

/* ============================================================================
 * Direct Reactions — DWBA (L4: Fundamental Framework)
 * ============================================================================
 */

/**
 * @brief Compute the zero-range DWBA form factor for a (d,p) stripping reaction.
 *
 * F_lj(r) ≈ S_{lj}^{1/2} · φ_{nlj}(r)
 *
 * where φ_{nlj} is the single-particle wave function of the transferred
 * neutron in the residual nucleus, bound by a Woods-Saxon well.
 *
 * L6: Stripping reaction form factor — canonical direct reaction.
 *
 * @param r Radial coordinate (fm)
 * @param S Spectroscopic factor
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param binding_energy Neutron separation energy (MeV, positive)
 * @param r0 Reduced radius (fm), typically 1.25
 * @param a Diffuseness (fm), typically 0.65
 * @return Form factor amplitude (fm^{-3/2})
 */
double dwba_form_factor_stripping(double r, double S, int n, int l,
                                   double binding_energy, double r0, double a);

/**
 * @brief Compute the DWBA transition amplitude in zero-range approximation.
 *
 * T_fi = ∫ χ_f^{(-)*}(k_f, r) F(r) χ_i^{(+)}(k_i, r) d³r
 *
 * where χ_i, χ_f are distorted waves in the incident and exit channels,
 * and F(r) is the form factor.
 *
 * The cross section is:
 *   dσ/dΩ = (μ_i μ_f / (4π²ħ⁴)) (v_f/v_i) |T_fi|²
 *
 * L4: DWBA transition amplitude — fundamental quantity for direct reactions.
 *
 * @param r_match Matching radius for asymptotic form (fm)
 * @param F Form factor at r_match (fm^{-3/2})
 * @param chi_i Incident-channel wave function at r_match
 * @param chi_f Exit-channel wave function at r_match
 * @param mu_i,mu_f Reduced masses in entrance and exit channels (amu)
 * @param k_i,k_f Wave numbers (fm⁻¹)
 * @param[out] result Filled with DWBA results
 */
void dwba_transition_amplitude(double r_match, double F,
                                double chi_i, double chi_f,
                                double mu_i, double mu_f,
                                double k_i, double k_f,
                                DWBA_Result *result);

/**
 * @brief Compute matching radius for DWBA radial integrals.
 *
 * r_match ≈ 1.25 · (A_a^{1/3} + A_A^{1/3})
 *
 * @param A1,A2 Mass numbers of interacting nuclei
 * @param r0 Radius parameter (fm)
 * @return Matching radius (fm)
 */
double dwba_matching_radius(int A1, int A2, double r0);

/* ============================================================================
 * Coupled-Channels (L8: Advanced Topics)
 * ============================================================================
 */

/**
 * @brief Compute the coupled-channels coupling matrix element for rotational excitation.
 *
 * Collective model coupling (Tamura 1965):
 *   ⟨I'K'|V_coup|IK⟩ = −β_λ · R·(dV/dr) · ⟨I'K'λμ|IK⟩ · Y*_{λμ}
 *
 * where β_λ is the deformation parameter and ⟨I'K'λμ|IK⟩ is the
 * Clebsch-Gordan coefficient for rotational coupling.
 *
 * L8: Coupled-channels — essential for deformed nuclei.
 *
 * @param beta_lambda Deformation parameter β_λ
 * @param R Nuclear radius (fm)
 * @param dVdr Derivative of optical potential at r=R (MeV/fm)
 * @param cg_coeff Clebsch-Gordan coefficient ⟨I' K' λ μ | I K⟩
 * @return Coupling matrix element (MeV)
 */
double rotational_coupling_element(double beta_lambda, double R,
                                    double dVdr, double cg_coeff);

/**
 * @brief Simplified Clebsch-Gordan coefficient for I→I' quadrupole coupling.
 *
 * For λ=2 (E2), K=0 band:
 *   ⟨I+2 0 2 0 | I 0⟩ = √(3/2) · [I(I−1)/((2I−1)(2I+3))]^{1/2}
 *
 * @param I Initial spin
 * @param I_final Final spin
 * @return Approximate CG coefficient for K=0, λ=2
 */
double clebsch_gordan_rotational(int I, int I_final);

/**
 * @brief Vibrational coupling matrix element (one-phonon).
 * L8: Collective vibrational excitation coupling.
 */
double vibrational_coupling_element(double beta_lambda, double R,
                                     double dVdr, int lambda);

/**
 * @brief Compute the volume integral per nucleon of the optical potential.
 * J_V/A = (1/A) * integral V(r) d^3r
 * L4: Key observable for optical model systematics.
 */
double volume_integral_per_nucleon(const OpticalPotential *opt);

/**
 * @brief RMS radius of the real optical potential.
 * L4: Geometry observable from optical model.
 */
double rms_radius_optical(const OpticalPotential *opt);

/**
 * @brief Becchetti-Greenlees global optical potential parameters.
 * Sets standard parameters for proton/neutron scattering.
 * L5: Global optical model parameterization.
 */
void optical_potential_bg(OpticalPotential *opt, int is_proton,
                           double E_lab, int A, int Z);

/**
 * @brief Transmission coefficient from optical model.
 * T_l = 1 / (1 + exp((l - l_max)/d))
 * L5: Grazing angular momentum transmission.
 */
double transmission_coefficient_optical(double k, double R,
                                         int l, double V_abs, double E_cm);

/**
 * @brief Full Hauser-Feshbach over multiple Jpi states.
 * sigma_ab = (pi/k_a^2) * sum_Jpi g_J * T_a(Jpi)*T_b(Jpi) / sum_c T_c(Jpi)
 * L4: Multi-Jpi Hauser-Feshbach for nuclear data evaluation.
 */
double hauser_feshbach_full(double k_a,
                             const double *T_a_J,
                             const double *T_b_J,
                             const double **T_all_J,
                             const double *g_J,
                             int n_Jpi, int n_channels,
                             int channel_a, int channel_b);

#endif /* NR_MODELS_H */
