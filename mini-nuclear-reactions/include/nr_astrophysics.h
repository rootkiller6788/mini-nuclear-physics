/**
 * @file nr_astrophysics.h
 * @brief Nuclear astrophysics — thermonuclear reaction rates and stellar nucleosynthesis.
 *
 * Nuclear reactions power stars and synthesize the elements.
 * Key concepts: Gamow peak, S-factor, Maxwell-Boltzmann averaged cross sections,
 * electron screening, reaction networks.
 *
 * L2: Thermonuclear reaction rate concept.
 * L4: Gamow peak and S-factor formalism.
 * L7: Applications — solar neutrino fluxes, CNO cycle, pp-chain.
 * L9: Research frontiers — explosive nucleosynthesis, r-process sites.
 *
 * Reference: Iliadis "Nuclear Physics of Stars" (2007, 2nd ed 2015),
 *            Rolfs & Rodney "Cauldrons in the Cosmos" (1988),
 *            Burbidge, Burbidge, Fowler & Hoyle, Rev. Mod. Phys. 29, 547 (1957).
 */

#ifndef NR_ASTROPHYSICS_H
#define NR_ASTROPHYSICS_H

#include "nuclear_reactions.h"

/* ============================================================================
 * Thermonuclear Reaction Rates (L4: Fundamental Law)
 * ============================================================================
 */

/**
 * @brief Compute the Gamow peak energy for a non-resonant charged-particle reaction.
 *
 * E₀ = [π·Z₁·Z₂·e²·(μc²/2)^{1/2}·k_B T / ħ]^{2/3}
 *
 * In numerical form:
 *   E₀ ≈ 0.1220 · (Z₁²·Z₂²·μ)¹ᐟ³ · T₉²ᐟ³   (MeV)
 *
 * where T₉ = T / 10⁹ K.
 *
 * The Gamow peak is the energy at which the product of the
 * Maxwell-Boltzmann distribution exp(−E/k_BT) and the Coulomb
 * penetrability exp(−2πη) is maximized.
 *
 * L4: Gamow peak — optimal energy for thermonuclear burning.
 * Reference: Gamow & Teller, Physical Review 53, 608 (1938).
 *
 * @param Z1,Z2 Atomic numbers
 * @param mu Reduced mass (amu)
 * @param T9 Temperature in GK (10⁹ K)
 * @return Gamow peak energy E₀ (MeV)
 */
double gamow_peak_energy(int Z1, int Z2, double mu, double T9);

/**
 * @brief Compute the Gamow window width (FWHM of the integrand).
 *
 * ΔE₀ = 4 · (E₀·k_B·T / 3)^{1/2}
 *
 * In numerical form:
 *   ΔE₀ ≈ 0.2368 · (Z₁²·Z₂²·μ)¹ᐟ⁶ · T₉⁵ᐟ⁶   (MeV)
 *
 * @param Z1,Z2 Atomic numbers
 * @param mu Reduced mass (amu)
 * @param T9 Temperature (GK)
 * @return Gamow window width ΔE₀ (MeV)
 */
double gamow_window_width(int Z1, int Z2, double mu, double T9);

/**
 * @brief Compute the non-resonant thermonuclear reaction rate.
 *
 * ⟨σv⟩ = (8/πμ)^{1/2} (k_B T)^{-3/2} ∫₀^∞ S(E) exp(−E/k_B T − 2πη) dE
 *
 * For constant S-factor S₀, the integral can be approximated by
 * the method of steepest descent (Gamow peak approximation):
 *
 * ⟨σv⟩ ≈ (2/μ)^{1/2} · ΔE₀/(k_B T)^{3/2} · S₀ · exp(−3E₀/k_B T)
 *
 * More precisely using the saddle-point approximation:
 *   ⟨σv⟩ = S₀ · (8/πμ)^{1/2} · (k_B T)^{-3/2}
 *         · ∫₀^∞ exp(−E/k_B T − b/√E) dE
 *
 * where b = 31.28 · Z₁·Z₂·√μ (μ in amu, energies in MeV).
 *
 * L4: Thermonuclear reaction rate — fundamental quantity for stellar physics.
 * L7: Application — compute energy generation in stellar cores.
 *
 * @param S0 S-factor at zero energy (MeV·barn), typically 10⁻³–10 MeV·barn
 * @param Z1,Z2 Atomic numbers
 * @param mu Reduced mass (amu)
 * @param T9 Temperature (GK)
 * @return N_A·⟨σv⟩ in cm³ mol⁻¹ s⁻¹
 */
double nonresonant_reaction_rate(double S0, int Z1, int Z2, double mu, double T9);

/**
 * @brief Compute narrow-resonance thermonuclear reaction rate.
 *
 * For an isolated narrow resonance (Γ ≪ ΔE₀):
 *   N_A⟨σv⟩ = N_A · (2π/μ k_B T)^{3/2} · ħ² · (ωγ)_R · exp(−E_R/k_B T)
 *
 * where ωγ = g·Γ_a·Γ_b/Γ is the resonance strength.
 *
 * L4: Narrow-resonance contribution to stellar reaction rates.
 *
 * @param E_R Resonance energy in CM (MeV)
 * @param omega_gamma Resonance strength ωγ (MeV)
 * @param mu Reduced mass (amu)
 * @param T9 Temperature (GK)
 * @return N_A⟨σv⟩ (cm³ mol⁻¹ s⁻¹)
 */
double narrow_resonance_rate(double E_R, double omega_gamma, double mu, double T9);

/**
 * @brief Compute resonance strength ωγ from resonance parameters.
 *
 * ωγ = g · Γ_a · Γ_b / Γ
 *
 * @param res Resonance parameters
 * @return Resonance strength ωγ (MeV)
 */
double resonance_strength(const ResonanceParams *res);

/**
 * @brief Numerically integrate the thermonuclear reaction rate.
 *
 * ⟨σv⟩ = (8/πμ)^{1/2} (k_B T)^{-3/2} ∫₀^∞ S(E) exp(−E/k_B T − 2πη(E)) dE
 *
 * Uses Simpson's rule. S(E) is provided as a function pointer.
 *
 * L5: Numerical integration of Maxwell-Boltzmann-averaged cross section.
 *
 * @param S_func Function S(E) returning MeV·barn
 * @param Z1,Z2 Atomic numbers
 * @param mu Reduced mass (amu)
 * @param T9 Temperature (GK)
 * @param E_min,E_max Integration limits (MeV)
 * @param N Number of integration points (must be odd for Simpson)
 * @return N_A⟨σv⟩ (cm³ mol⁻¹ s⁻¹)
 */
double integrate_reaction_rate(double (*S_func)(double), int Z1, int Z2,
                                double mu, double T9,
                                double E_min, double E_max, int N);

/* ============================================================================
 * Electron Screening (L7: Applications)
 * ============================================================================
 */

/**
 * @brief Electron screening enhancement factor (weak screening).
 *
 * f_scr = exp(0.188 · Z₁·Z₂ · √(ρ·ξ/T₆³))
 *
 * where ξ = Σ_i (X_i·Z_i²/A_i + X_i·Z_i/A_i) is the screening factor
 * and ρ is the density in g/cm³.
 *
 * In the weak-screening regime (Salpeter 1954), the plasma Debye-Hückel
 * screening reduces the effective Coulomb barrier.
 *
 * L7: Electron screening in stellar plasmas — enhances reaction rates at low energy.
 *
 * @param Z1,Z2 Atomic numbers
 * @param rho Density (g/cm³)
 * @param T6 Temperature (MK = 10⁶ K)
 * @param xi Screening factor (dimensionless)
 * @return Enhancement factor f_scr (≥ 1)
 */
double weak_screening_factor(int Z1, int Z2, double rho, double T6, double xi);

/**
 * @brief Strong screening enhancement (ion-sphere model).
 *
 * For dense, low-temperature plasmas where Γ_Coulomb ≫ 1:
 *   f_scr ≈ exp(H_12 / k_B T)
 *
 * where H_12 is the screening energy computed from the ion-sphere model.
 *
 * L8: Strong screening — advanced plasma physics relevant to white dwarfs.
 *
 * @param Z1,Z2 Atomic numbers
 * @param A1,A2 Mass numbers
 * @param rho Density (g/cm³)
 * @param T6 Temperature (MK)
 * @return Enhancement factor f_scr
 */
double strong_screening_factor(int Z1, int Z2, int A1, int A2,
                                double rho, double T6);

/* ============================================================================
 * Stellar Reaction Networks (L7: Applications)
 * ============================================================================
 */

/**
 * @brief pp-chain energy generation rate.
 *
 * For the full pp-chain (4p → ⁴He + 2e⁺ + 2ν_e):
 *   ε_pp ≈ 2.4×10⁶ · ρ · X² · T₉^{-2/3}
 *         · exp(−3.38/T₉^{1/3})   (erg g⁻¹ s⁻¹)
 *
 * This is the dominant energy source for low-mass main-sequence stars
 * (M ≤ 1.3 M⊙).
 *
 * L7: pp-chain — canonical stellar energy generation mechanism.
 *
 * @param rho Density (g/cm³)
 * @param X Hydrogen mass fraction
 * @param T9 Temperature (GK)
 * @return Energy generation rate ε (erg g⁻¹ s⁻¹)
 */
double pp_chain_energy_rate(double rho, double X, double T9);

/**
 * @brief CNO cycle energy generation rate.
 *
 * For the CN cycle (dominant at T₉ ≈ 0.02–0.1):
 *   ε_CNO ≈ 8.7×10²⁷ · ρ · X · X_CNO · T₉^{-2/3}
 *          · exp(−15.23/T₉^{1/3})   (erg g⁻¹ s⁻¹)
 *
 * This dominates for massive main-sequence stars (M ≥ 1.3 M⊙).
 *
 * L7: CNO cycle — Bethe-Weizsäcker cycle for hydrogen burning.
 * Reference: Bethe, Physical Review 55, 434 (1939).
 *
 * @param rho Density (g/cm³)
 * @param X Hydrogen mass fraction
 * @param X_CNO CNO catalyst mass fraction (C+N+O)
 * @param T9 Temperature (GK)
 * @return Energy generation rate ε (erg g⁻¹ s⁻¹)
 */
double cno_cycle_energy_rate(double rho, double X, double X_CNO, double T9);

/**
 * @brief Triple-alpha reaction rate (helium burning).
 *
 * 3α → ¹²C proceeds via the Hoyle state at 7.65 MeV in ¹²C.
 *
 * For T₉ ≈ 0.1:
 *   N_A²⟨σv⟩_{3α} ≈ 3.9×10⁻⁹ · T₉^{-3} · exp(−4.26/T₉)  (cm⁶ mol⁻² s⁻¹)
 *
 * L7: Triple-alpha process — bridges the A=5,8 instability gaps.
 * L9: Hoyle state prediction — classic example of anthropic fine-tuning argument.
 *
 * @param T9 Temperature (GK)
 * @return N_A²⟨σv⟩_{3α} (cm⁶ mol⁻² s⁻¹)
 */
double triple_alpha_rate(double T9);

/**
 * @brief Compute the energy-integrated neutrino production spectrum
 * from the pp-chain.
 *
 * Flux components (pp, pep, hep, ⁷Be, ⁸B) at Earth.
 * Returns the total flux in cm⁻² s⁻¹ normalized to solar constant.
 *
 * L7: Solar neutrino flux — connects nuclear astrophysics to neutrino physics.
 *
 * @param pp_termination_fraction Fraction of pp-chain terminations via pp-I/II/III
 * @param S11 S-factor for p+p → d+e⁺+ν_e (MeV·barn, ~4×10⁻²²)
 * @param S33 S-factor for ³He+³He → ⁴He+2p
 * @param S34 S-factor for ³He+⁴He → ⁷Be+γ
 * @param S17 S-factor for ⁷Be+p → ⁸B+γ
 * @param T9_core Solar core temperature (GK, ~0.0155)
 * @param[out] flux_pp pp neutrino flux (cm⁻² s⁻¹)
 * @param[out] flux_B8 ⁸B neutrino flux (cm⁻² s⁻¹)
 */
void solar_neutrino_fluxes(double S11, double S33, double S34, double S17,
                            double T9_core, double *flux_pp, double *flux_B8);

/**
 * @brief Carbon burning energy generation rate.
 * ^12C+^12C at T9 ~ 0.5-1.0. L7: Advanced stellar evolution.
 */
double carbon_burning_rate(double rho, double X_C, double T9);

/**
 * @brief Oxygen burning energy generation rate.
 * ^16O+^16O at T9 ~ 1.5-2.5. L7: Pre-supernova burning stage.
 */
double oxygen_burning_rate(double rho, double X_O, double T9);

/**
 * @brief Neon photodisintegration rate.
 * ^20Ne+gamma -> ^16O+^4He at T9 ~ 1.0-1.5. L7: Neon burning.
 */
double neon_photodisintegration_rate(double rho, double T9);

/**
 * @brief Iron-peak fraction in Nuclear Statistical Equilibrium.
 * L7: NSE at T9 > 3 — silicon burning freeze-out.
 * L9: Research frontier — supernova nucleosynthesis.
 */
double nse_iron_fraction(double T9, double rho, double Ye);

/**
 * @brief r-process path approximation.
 * Follows S_n ~ 2-3 MeV equilibrium condition.
 * L9: Rapid neutron capture in explosive environments.
 */
void r_process_path(double neutron_density, double T9,
                     int *Z_path, int *A_path, int N_isotopes);

/**
 * @brief Primordial helium mass fraction from BBN.
 * Y_p = 2*(n/p) / (1 + n/p) based on n/p freeze-out.
 * L7: Big Bang nucleosynthesis.
 */
double primordial_helium_mass_fraction(double T_freeze_MeV);

/**
 * @brief Deuterium bottleneck temperature in BBN.
 * L7: Key temperature controlling onset of primordial nucleosynthesis.
 */
double deuterium_bottleneck_temperature(void);

#endif /* NR_ASTROPHYSICS_H */
