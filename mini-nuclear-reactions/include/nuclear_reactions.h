/** 
 * @file nuclear_reactions.h
 * @brief Nuclear Reactions — Core Definitions and Data Structures
 * 
 * Domain: Nuclear reaction theory as covered in MIT 22.101 (Applied Nuclear Physics),
 * Krane "Introductory Nuclear Physics" Ch.11-12, and Wong "Introductory Nuclear Physics".
 * 
 * This header defines the fundamental data types and constants for describing
 * nuclear reactions: projectiles, targets, reaction channels, kinematics,
 * cross sections, and resonance parameters.
 * 
 * Nine-level knowledge coverage:
 * L1: Core definitions — projectile, target, reaction channel, nuclide structs
 * L2: Core concepts — conservation laws, reaction Q-value, cross section definition
 * L3: Math structures — complex amplitudes, partial wave decomposition
 * L4: Fundamental laws — energy/momentum conservation in two-body reactions
 * 
 * Reference curricula: MIT 22.101, Berkeley PHYS 221, Caltech Ph 205, Cambridge Part II/III
 */

#ifndef NUCLEAR_REACTIONS_H
#define NUCLEAR_REACTIONS_H

#include <stddef.h>
#include <math.h>

/* ============================================================================
 * L1: Core Definitions — Fundamental Data Types
 * ============================================================================
 *
 * A nuclear reaction A(a,b)B means projectile 'a' incident on target 'A'
 * producing ejectile 'b' and residual nucleus 'B'.
 *
 * Notation follows Krane §11.1 and MIT 22.101 conventions:
 *   a + A → b + B   or equivalently   A(a,b)B
 */

/** Conversion constant: atomic mass unit to MeV/c^2 */
#define AMU_TO_MEV 931.49410242

/** Fine-structure constant */
#define ALPHA_FS (1.0 / 137.035999084)

/** Classical electron radius (fm) */
#define R_E_FM 2.8179403262

/** hbar*c in MeV·fm */
#define HBARC_MEV_FM 197.3269804

/** π */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/** Elementary charge squared in MeV·fm (e²/(4πε₀) convention) */
#define E2_MEV_FM 1.439964475

/**
 * @struct Nuclide
 * @brief Represents a nuclear species with Z (proton number) and A (mass number).
 *
 * The nuclide is the fundamental entity in nuclear reactions.
 * Mass excess Δ = M(A,Z) − A·u is stored in MeV.
 *
 * L1: Definition of a nuclear species.
 * L2: Implements the concept of nuclide identity — Z and A uniquely determine
 *     the species within the chart of nuclides (Krane §1.4).
 */
typedef struct {
    int Z;              /**< Proton number (atomic number) */
    int A;              /**< Mass number (nucleon count A = Z + N) */
    double mass_excess; /**< Mass excess Δ in MeV (Δ = M − A·u) */
    char symbol[16];    /**< Chemical symbol, e.g. "He4", "U238" */
} Nuclide;

/**
 * @struct ReactionChannel
 * @brief Describes one exit channel of a nuclear reaction.
 *
 * A(a,b)B — a single channel characterized by the outgoing particles
 * and the Q-value of that specific rearrangement.
 *
 * L1: Definition of a reaction channel.
 * L2: The set of all open channels constitutes the reaction's
 *     accessible phase space (Krane §11.2).
 */
typedef struct {
    Nuclide projectile;  /**< Incident particle */
    Nuclide target;      /**< Target nucleus */
    Nuclide ejectile;    /**< Outgoing light particle */
    Nuclide residual;    /**< Residual heavy nucleus */
    double Q_value;      /**< Reaction Q-value in MeV (computed from masses) */
    int is_open;         /**< Flag: channel is energetically open at given energy */
} ReactionChannel;

/**
 * @struct ReactionKinematics
 * @brief Holds the kinematic variables for a two-body nuclear reaction.
 *
 * Describes the complete kinematic state: energies, angles, momenta
 * in both laboratory (lab) and center-of-mass (CM) frames.
 *
 * L3: Mathematical structure for two-body scattering kinematics.
 * L4: Implements relativistic/non-relativistic energy-momentum conservation.
 */
typedef struct {
    /* Lab frame quantities */
    double E_a_lab;      /**< Projectile kinetic energy in lab (MeV) */
    double theta_b_lab;  /**< Ejectile scattering angle in lab (rad) */
    double phi_b_lab;    /**< Ejectile azimuthal angle in lab (rad) */
    double E_b_lab;      /**< Ejectile energy in lab (MeV) */
    double E_B_lab;      /**< Residual energy in lab (MeV) */

    /* CM frame quantities */
    double E_cm;         /**< Total kinetic energy in CM frame (MeV) */
    double theta_cm;     /**< CM scattering angle (rad) */
    double E_b_cm;       /**< Ejectile energy in CM (MeV) */
    double E_B_cm;       /**< Residual energy in CM (MeV) */

    /* Reduced mass and momentum */
    double reduced_mass; /**< Reduced mass μ = m_a*m_A/(m_a+m_A) in amu */
    double k_initial;    /**< Initial wave number (fm⁻¹) */
    double k_final;      /**< Final wave number (fm⁻¹) */

    /* Frame transformation Jacobian */
    double jacobian;     /**< dΩ_lab / dΩ_cm */
} ReactionKinematics;

/**
 * @struct CrossSection
 * @brief Represents a nuclear reaction cross section.
 *
 * Contains differential, total, and angle-integrated cross sections
 * in units of barns (1 barn = 100 fm² = 10⁻²⁴ cm²).
 *
 * L1: Definition of cross section as effective area for reaction.
 * L2: Cross section connects microscopic interaction probability
 *     to macroscopic observable rate (Krane §11.6).
 */
typedef struct {
    double total;               /**< Total cross section σ_tot (barn) */
    double elastic;             /**< Elastic scattering cross section σ_el (barn) */
    double reaction;            /**< Reaction (non-elastic) cross section σ_r (barn) */
    double differential[180];   /**< dσ/dΩ at 1° intervals (barn/sr) */
    double angle_integrated;    /**< Integrated dσ/dΩ over selected range (barn) */
    double uncertainty;         /**< Estimated uncertainty (barn) */
} CrossSection;

/**
 * @struct ResonanceParams
 * @brief Parameters describing an isolated nuclear resonance.
 *
 * Follows the Breit-Wigner formalism (Krane §11.9).
 * For a resonance with spin J at energy E_R:
 *   σ(E) = π·λ̵²·g·Γ_a·Γ_b / ((E − E_R)² + Γ²/4)
 *
 * L1: Definition of resonance parameters.
 * L4: Breit-Wigner formula — fundamental law of resonant scattering.
 */
typedef struct {
    double E_R;         /**< Resonance energy (MeV) */
    double Gamma_total; /**< Total width Γ (MeV) */
    double Gamma_a;     /**< Entrance channel partial width Γ_a (MeV) */
    double Gamma_b;     /**< Exit channel partial width Γ_b (MeV) */
    double Gamma_gamma; /**< Radiative width Γ_γ (MeV) */
    int    J;           /**< Resonance spin (×2ħ, i.e. 2J) */
    int    l;           /**< Orbital angular momentum of incident channel */
    double S_n;         /**< Neutron strength function (×10⁴) */
    double g_factor;    /**< Statistical spin factor g = (2J+1)/((2I+1)(2i+1)) */
} ResonanceParams;
	
/**
 * @struct OpticalPotential
 * @brief Parameters of the nuclear optical model potential.
 *
 * The optical potential U(r) = V·f(r,R_V,a_V) + iW·f(r,R_W,a_W) + spin-orbit term
 * describes the average interaction of a nucleon with the target nucleus.
 * Real part V accounts for elastic scattering; imaginary part W for absorption.
 *
 * L2: Optical model — core concept for describing average nuclear scattering.
 * L3: Complex potential is the mathematical structure linking scattering to absorption.
 * L4: Schrödinger equation with complex potential yields both scattering and reaction cross sections.
 *
 * Reference: Becchetti & Greenlees (1969), Koning & Delaroche (2003)
 */
typedef struct {
    double V_R;      /**< Real volume potential depth (MeV) */
    double r_R;      /**< Real radius parameter r_R (fm); R_R = r_R * A^{1/3} */
    double a_R;      /**< Real diffuseness parameter a_R (fm) */
    double W_V;      /**< Imaginary volume absorption depth (MeV) */
    double W_D;      /**< Imaginary surface absorption depth (MeV) */
    double r_I;      /**< Imaginary radius parameter r_I (fm) */
    double a_I;      /**< Imaginary diffuseness parameter a_I (fm) */
    double V_SO;     /**< Spin-orbit potential depth (MeV) */
    double r_SO;     /**< Spin-orbit radius parameter r_SO (fm) */
    double a_SO;     /**< Spin-orbit diffuseness parameter a_SO (fm) */
    double r_C;      /**< Coulomb radius parameter r_C (fm); R_C = r_C * A^{1/3} */
    int    A_target; /**< Target mass number for A^{1/3} scaling */
    int    Z_target; /**< Target proton number for Coulomb term */
} OpticalPotential;

/**
 * @struct HauserFeshbachResult
 * @brief Result of a Hauser-Feshbach statistical model calculation.
 *
 * The HF model (Hauser & Feshbach 1952) computes compound-nucleus
 * cross sections averaged over many overlapping resonances.
 *
 * σ_ab = σ_CN · T_a·T_b / Σ_c T_c
 *
 * L4: Hauser-Feshbach formula — fundamental statistical law of compound reactions.
 * L5: Computational method for averaging over unresolved resonances.
 */
typedef struct {
    double sigma_ab;                /**< Cross section for channel a→b (barn) */
    double transmission_entrance;   /**< Entrance channel transmission T_a */
    double transmission_exit;       /**< Exit channel transmission T_b */
    double sum_transmissions;       /**< Sum over all open channels Σ T_c */
    double width_fluctuation_corr;  /**< Width fluctuation correction factor */
    int    n_open_channels;         /**< Number of open exit channels */
} HauserFeshbachResult;

/**
 * @struct DWBA_Result
 * @brief Result of a Distorted Wave Born Approximation calculation.
 *
 * DWBA is the standard method for computing direct reaction cross sections
 * such as (d,p) stripping and (p,d) pickup reactions (Satchler 1983).
 *
 * dσ/dΩ = (μ_i μ_f / (4π²ħ⁴)) (k_f/k_i) |T_fi|²
 *
 * L4: DWBA — fundamental framework for direct nuclear reactions.
 * L6: Canonical application: deuteron stripping (d,p) reactions.
 */
typedef struct {
    double cross_section;           /**< Differential cross section at angle θ (mb/sr) */
    double spectroscopic_factor;   /**< Extracted spectroscopic factor S */
    double form_factor;            /**< Radial form factor at r_match (fm^{-3/2}) */
    double radial_integral;        /**< Radial overlap integral */
    double chi_i;                  /**< Incident-channel distorted wave at r_match */
    double chi_f;                  /**< Exit-channel distorted wave at r_match */
} DWBA_Result;

/**
 * @struct AstrophysicalRate
 * @brief Thermonuclear reaction rate for stellar astrophysics.
 *
 * The reaction rate per particle pair at temperature T is:
 *   ⟨σv⟩ = (8/πμ)^{1/2} (k_B T)^{-3/2} ∫_0^∞ S(E) exp(−E/k_B T − 2πη) dE
 *
 * L7: Application — nuclear astrophysics (stellar nucleosynthesis).
 *
 * Reference: Iliadis "Nuclear Physics of Stars" (2007), Rolfs & Rodney (1988).
 */
typedef struct {
    double temperature;       /**< Temperature T₉ in GK (10⁹ K) */
    double rate;              /**< Reaction rate N_A⟨σv⟩ in cm³ mol⁻¹ s⁻¹ */
    double gamow_peak;        /**< Gamow peak energy E₀ (MeV) */
    double gamow_width;       /**< Gamow window width ΔE₀ (MeV) */
    double S_factor;          /**< Astrophysical S-factor at E₀ (MeV·barn) */
    double screening_factor;  /**< Electron screening enhancement factor */
} AstrophysicalRate;

/**
 * @struct FissionFragment
 * @brief Characterization of nuclear fission products.
 *
 * L1: Definition of fission fragment properties.
 * L6: Canonical system — neutron-induced fission of ²³⁵U, ²³⁹Pu.
 */
typedef struct {
    int    A_light;        /**< Light fragment mass number */
    int    A_heavy;        /**< Heavy fragment mass number */
    int    Z_light;        /**< Light fragment atomic number */
    int    Z_heavy;        /**< Heavy fragment atomic number */
    double KE_light;       /**< Light fragment kinetic energy (MeV) */
    double KE_heavy;       /**< Heavy fragment kinetic energy (MeV) */
    double prompt_neutrons; /**< Average prompt neutrons emitted */
    double total_energy;   /**< Total energy release (MeV) */
} FissionFragment;

/* ============================================================================
 * L6: Canonical Nuclear Reaction Systems — Energy & Kinematics
 * ============================================================================
 */

/**
 * @brief Compute the reaction Q-value from mass excesses.
 *
 * Q = ΔM_a + ΔM_A − ΔM_b − ΔM_B  (all masses in energy units)
 *
 * Equivalent to Q = (m_a + m_A − m_b − m_B)c².
 * A positive Q means the reaction is exothermic (releases energy).
 *
 * L4: Q-value equation — direct consequence of energy conservation.
 * Reference: Krane Eq. 11.3, MIT 22.101 Lecture 5.
 *
 * @param a Projectile nuclide (e.g., neutron, proton, alpha)
 * @param A Target nuclide
 * @param b Ejectile nuclide
 * @param B Residual nuclide
 * @return Q-value in MeV
 */
double nuclear_Q_value(const Nuclide *a, const Nuclide *A,
                        const Nuclide *b, const Nuclide *B);

/**
 * @brief Compute the lab-frame threshold energy for an endothermic reaction.
 *
 * E_th(lab) = −Q · (m_a + m_A) / m_A    for Q < 0
 *
 * This is the minimum projectile energy required for the reaction to occur,
 * accounting for momentum conservation (some energy goes into CM motion).
 *
 * L4: Threshold energy formula — consequence of energy+linear momentum conservation.
 * Reference: Krane Eq. 11.5.
 *
 * @param Q_value Reaction Q-value in MeV (must be < 0 for threshold to be meaningful)
 * @param m_a Projectile rest mass in amu
 * @param m_A Target rest mass in amu
 * @return Threshold energy in MeV (lab frame), or 0 if Q >= 0
 */
double threshold_energy_lab(double Q_value, double m_a, double m_A);

/**
 * @brief Compute threshold energy with Coulomb barrier correction.
 *
 * E_th,eff = −Q·(m_a+m_A)/m_A + V_Coulomb
 *
 * where V_Coulomb = Z_a·Z_A·e² / (r₀·(A_a^{1/3} + A_A^{1/3}))
 *
 * L4: Extended threshold including Coulomb repulsion for charged-particle reactions.
 * L6: Canonical application — α-particle induced reactions.
 *
 * @param Q_value Q-value (MeV)
 * @param m_a Projectile mass (amu)
 * @param m_A Target mass (amu)
 * @param Z_a Projectile atomic number
 * @param Z_A Target atomic number
 * @param A_a Projectile mass number
 * @param A_A Target mass number
 * @return Effective threshold energy (MeV)
 */
double threshold_energy_coulomb(double Q_value, double m_a, double m_A,
                                 int Z_a, int Z_A, int A_a, int A_A);

/**
 * @brief Relativistic two-body reaction kinematics in lab frame.
 *
 * Given projectile energy and scattering angle, computes all final-state
 * kinematic quantities using relativistic energy-momentum conservation.
 *
 * Uses the invariant method: s = m_a² + m_A² + 2m_A·E_a(lab)
 *
 * L4: Relativistic kinematics for high-energy nuclear reactions.
 * Reference: Hagedorn "Relativistic Kinematics" (1963), Byckling & Kajantie.
 *
 * @param m_a,m_A,m_b,m_B Rest masses in MeV/c²
 * @param T_a_lab Projectile kinetic energy in lab (MeV)
 * @param theta_cm CM scattering angle (rad)
 * @param[out] kin Filled with kinematic variables
 */
void reaction_kinematics_relativistic(double m_a, double m_A,
                                       double m_b, double m_B,
                                       double T_a_lab, double theta_cm,
                                       ReactionKinematics *kin);

/**
 * @brief Non-relativistic two-body reaction kinematics.
 *
 * Computes ejectile energy and angle relationships using classical
 * two-body scattering kinematics (valid for E << particle rest masses).
 *
 * Lab-frame ejectile energy:
 *   E_b(lab) = [cos(θ) ± √(cos²(θ) + (m_B/m_b)·(Q/E_a)·(m_A/(m_a+m_A)))]²
 *            × [E_a·m_a·m_b / (m_b+m_B)²]
 *
 * L4: Non-relativistic energy-momentum conservation.
 * Reference: Krane §11.2, Evans "The Atomic Nucleus" Ch.12.
 *
 * @param m_a,m_A,m_b,m_B Rest masses in amu
 * @param E_a_lab Projectile energy in lab (MeV)
 * @param Q_val Q-value (MeV)
 * @param theta_lab Ejectile lab scattering angle (rad)
 * @param[out] kin Filled kinematic variables
 */
void reaction_kinematics_nr(double m_a, double m_A, double m_b, double m_B,
                             double E_a_lab, double Q_val, double theta_lab,
                             ReactionKinematics *kin);

/**
 * @brief Transform scattering angle and cross section from CM to lab frame.
 *
 * tan(θ_lab) = sin(θ_cm) / (γ + cos(θ_cm))
 * where γ = v_cm / v_b'(cm) is the ratio of CM velocity to ejectile velocity in CM.
 *
 * dσ/dΩ_lab = dσ/dΩ_cm · |dΩ_cm/dΩ_lab|
 *
 * The Jacobian is:
 *   J = (1 + γ² + 2γ·cos(θ_cm))^{3/2} / |1 + γ·cos(θ_cm)|
 *
 * L3: Frame transformation Jacobian — mathematical structure.
 *
 * @param theta_cm CM scattering angle (rad)
 * @param gamma CM-to-ejectile velocity ratio
 * @param dsigmadOmega_cm Cross section in CM frame (barn/sr)
 * @param[out] theta_lab Lab angle (rad)
 * @param[out] dsigmadOmega_lab Cross section in lab frame (barn/sr)
 */
void cm_to_lab_transform(double theta_cm, double gamma,
                          double dsigmadOmega_cm,
                          double *theta_lab, double *dsigmadOmega_lab);

/**
 * @brief Compute the reduced mass for a two-body system.
 *
 * μ = m₁·m₂ / (m₁ + m₂)
 *
 * @param m1 First mass (amu)
 * @param m2 Second mass (amu)
 * @return Reduced mass (amu)
 */
double reduced_mass_amu(double m1, double m2);

/**
 * @brief Compute the Sommerfeld parameter (η) for charged-particle reactions.
 *
 * η = Z₁·Z₂·e² / (ħ·v) = Z₁·Z₂·α·c / v
 *   ≈ 0.1575 · Z₁·Z₂ · √(μ/E_cm)
 *
 * with μ in amu, E_cm in MeV.
 *
 * The Sommerfeld parameter governs Coulomb barrier penetration.
 * The Gamow factor is exp(−2πη).
 *
 * L2: Concept of Coulomb barrier penetration probability.
 * L4: Gamow factor — fundamental to charged-particle reactions.
 *
 * @param Z1,Z2 Atomic numbers of interacting nuclei
 * @param mu Reduced mass (amu)
 * @param E_cm CM kinetic energy (MeV)
 * @return Sommerfeld parameter η (dimensionless)
 */
double sommerfeld_parameter(int Z1, int Z2, double mu, double E_cm);

/**
 * @brief Compute the wave number k in the CM frame.
 *
 * k = √(2μE_cm) / ħ
 * with μ in amu, E_cm in MeV → k in fm⁻¹.
 *
 * Numerical: k ≈ 0.2187 · √(μ·E_cm)  with μ in amu, E in MeV.
 *
 * @param mu Reduced mass (amu)
 * @param E_cm CM kinetic energy (MeV)
 * @return Wave number k (fm⁻¹)
 */
double wave_number_cm(double mu, double E_cm);

/**
 * @brief Compute the reduced wavelength λ̵ = 1/k (ħ/p) in fm.
 * @param k Wave number (fm⁻¹)
 * @return Reduced wavelength (fm)
 */
double reduced_wavelength(double k);

/**
 * @brief Convert MeV to fm⁻² for Schrördinger equation use.
 *
 * 2μ/ħ² = 2·μ_amu·931.5 / (ħc)²
 *       ≈ 0.04785 · μ_amu   (fm⁻² MeV⁻¹)
 *
 * @param mu Reduced mass (amu)
 * @return 2μ/ħ² (fm⁻² MeV⁻¹)
 */
double two_mu_over_hbar2(double mu);

/* ============================================================================
 * Cross Section Computations (L4: Fundamental Laws)
 * ============================================================================
 */

/**
 * @brief Compute Rutherford differential cross section (classical).
 *
 * dσ/dΩ = (Z₁Z₂e² / 16πϵ₀E_cm)² · 1 / sin⁴(θ_cm/2)
 *
 * Valid for non-relativistic, spinless point particles.
 * This is the exact classical solution to Coulomb scattering.
 *
 * L4: Rutherford formula — fundamental law of Coulomb scattering.
 * L6: Canonical system — α-particle scattering off nuclei (Rutherford 1911).
 * Reference: Krane Eq. 11.11.
 *
 * @param Z1,Z2 Atomic numbers
 * @param E_cm CM kinetic energy (MeV)
 * @param theta_cm CM scattering angle (rad)
 * @return Differential cross section (barn/sr)
 */
double rutherford_dsigma_domega(int Z1, int Z2, double E_cm, double theta_cm);

/**
 * @brief Compute Mott scattering cross section (relativistic, spin-1/2).
 *
 * Adds the Mott correction factor to Rutherford:
 *   dσ/dΩ_Mott = dσ/dΩ_Ruth · [1 − β²·sin²(θ/2)]
 *
 * where β = v/c. For electrons, reduces cross section at large angles
 * due to the spin of the scattered particle.
 *
 * L4: Mott formula — relativistic extension with spin effects.
 * Reference: Mott & Massey "Theory of Atomic Collisions".
 *
 * @param Z1,Z2 Atomic numbers
 * @param E_cm CM kinetic energy (MeV)
 * @param theta_cm CM scattering angle (rad)
 * @param beta v/c of projectile
 * @return Mott dσ/dΩ (barn/sr)
 */
double mott_dsigma_domega(int Z1, int Z2, double E_cm, double theta_cm,
                           double beta);

/**
 * @brief Compute geometric cross section (black-disk approximation).
 *
 * σ_geo = π · (R₁ + R₂)²
 * with R = r₀ · A^{1/3}, r₀ ≈ 1.2 fm.
 *
 * This gives the approximate total reaction cross section for
 * strongly interacting particles at high energies.
 *
 * L2: Geometric cross section — simplest model connecting nuclear size to reaction probability.
 * L6: Used to estimate total reaction cross section for heavy-ion collisions.
 *
 * @param r0 Radius parameter (fm), typically 1.2–1.4 fm
 * @param A1,A2 Mass numbers of the two nuclei
 * @return Geometric cross section (barn)
 */
double geometric_cross_section(double r0, int A1, int A2);

/**
 * @brief Compute Coulomb barrier height between two nuclei.
 *
 * V_C = Z₁·Z₂·e² / (R₁ + R₂)
 * where Rᵢ = r₀·Aᵢ^{1/3} (or different radius parameterization).
 *
 * @param r0 Radius parameter (fm)
 * @param Z1,Z2 Atomic numbers
 * @param A1,A2 Mass numbers
 * @return Coulomb barrier height (MeV)
 */
double coulomb_barrier(double r0, int Z1, int Z2, int A1, int A2);

/**
 * @brief Compute the Gamow factor for charged-particle barrier penetration.
 *
 * P_Gamow ≈ exp(−2πη) = exp(−2π · Z₁Z₂e²/ħv)
 *
 * This is the leading-order WKB penetration factor for s-wave (l=0).
 * More accurately, the penetration for angular momentum l:
 *   P_l ≈ exp[−2 ∫_{R}^{r_t} √(2μ(V_C(r) + ħ²l(l+1)/2μr² − E)/ħ²) dr]
 *
 * L4: Gamow factor — quantum tunneling through Coulomb barrier.
 * L6: Essential for understanding stellar fusion rates (Gamow 1928).
 *
 * @param Z1,Z2 Atomic numbers
 * @param mu Reduced mass (amu)
 * @param E_cm CM kinetic energy (MeV)
 * @return Gamow penetration factor (dimensionless, 0 to 1)
 */
double gamow_penetration_factor(int Z1, int Z2, double mu, double E_cm);

/**
 * @brief Compute S-factor from cross section.
 *
 * S(E) = E·σ(E)·exp(2πη)
 *
 * The S-factor removes the dominant Coulomb energy dependence,
 * revealing the nuclear physics contribution. It varies slowly with energy
 * for non-resonant reactions.
 *
 * L2: Astrophysical S-factor — isolates nuclear from Coulomb effects.
 * L7: Key observable for nuclear astrophysics.
 *
 * @param E_cm CM energy (MeV)
 * @param sigma Cross section at that energy (barn)
 * @param eta Sommerfeld parameter
 * @return S-factor (MeV·barn)
 */
double s_factor(double E_cm, double sigma, double eta);

/* ============================================================================
 * Neutron Physics (L6: Canonical Systems)
 * ============================================================================
 */

/**
 * @brief Compute 1/v neutron absorption cross section at thermal energies.
 *
 * For many nuclei, σ_abs ∝ 1/v ∝ 1/√E. This scales from a known
 * thermal value σ_0 at E_0 = 0.0253 eV.
 *
 * σ(E) = σ_0 · √(E_0 / E)
 *
 * L6: Canonical 1/v law for neutron cross sections.
 * Reference: Krane §12.3, Mughabghab "Atlas of Neutron Resonances".
 *
 * @param sigma_thermal Thermal cross section at 0.0253 eV (barn)
 * @param E_neutron Neutron kinetic energy (eV)
 * @return Cross section at energy E (barn)
 */
double one_over_v_cross_section(double sigma_thermal, double E_neutron);

/**
 * @brief Compute neutron mean free path in a material.
 *
 * λ = 1 / (n · σ_tot)
 * where n = ρ·N_A/M is the number density of target nuclei.
 *
 * L6: Neutron transport basic quantity.
 *
 * @param sigma_tot Total neutron cross section (barn)
 * @param density Material density (g/cm³)
 * @param molar_mass Molar mass (g/mol)
 * @return Mean free path (cm)
 */
double neutron_mean_free_path(double sigma_tot, double density,
                               double molar_mass);

/**
 * @brief Neutron moderation — average logarithmic energy loss per collision.
 *
 * ξ = 1 − (A−1)²/(2A)·ln[(A+1)/(A−1)]
 *
 * For A >> 1: ξ ≈ 2/(A + 2/3)
 *
 * Average number of collisions to thermalize from E₀ to E_th:
 *   n = ln(E₀/E_th) / ξ
 *
 * L6: Neutron moderation physics (Fermi age theory).
 *
 * @param A Mass number of moderator nucleus
 * @return Average logarithmic energy decrement ξ
 */
double neutron_xi_average(int A);

/* ============================================================================
 * L6: Neutron Physics — Additional Functions
 * ============================================================================
 */

/**
 * @brief Number of collisions to thermalize a neutron.
 * n = ln(E_initial / E_final) / xi
 * L6: Fermi age theory application.
 */
double collisions_to_thermalize(double E_initial, double E_final, int A_moderator);

/**
 * @brief Neutron lethargy variable.
 * u = ln(E_ref / E)
 * L2: Lethargy — standard variable in slowing-down theory.
 */
double neutron_lethargy(double E, double E_ref);

/* ============================================================================
 * L6: Fission — Canonical System
 * ============================================================================
 */

/**
 * @brief Fission total kinetic energy from Viola systematics.
 * KE = 0.1189 * Z^2/A^{1/3} + 7.3  (MeV)
 * L6: Viola-Seaborg fission systematics (Viola 1985).
 */
double fission_kinetic_energy_viola(int Z_cn, int A_cn);

/**
 * @brief Most probable light fragment mass number.
 * L6: Fission fragment mass distribution.
 */
int fission_light_fragment_A(int A_cn, int Z_cn);

/* ============================================================================
 * L2-L4: Compound Nucleus and Level Statistics
 * ============================================================================
 */

/**
 * @brief Compound nucleus formation cross section (sharp cutoff).
 * sigma_CN = pi * lambda_bar^2 * (l_max+1)^2
 * L2: Bohr independence hypothesis.
 */
double compound_nucleus_formation_xs(double k, double R);

/**
 * @brief Average s-wave level spacing estimate (Fermi gas).
 * D_0 ~ exp(-2*sqrt(a * S_n)), a ~ A/8 MeV^{-1}
 * L4: Level spacing for resonance statistics.
 */
double average_level_spacing_estimate(int A, double S_n);

/* ============================================================================
 * L1: Nuclide Constructors and Accessors
 * ============================================================================
 */

/**
 * @brief Create a Nuclide with given Z, A, mass excess.
 * L1: Fundamental nuclide constructor.
 */
Nuclide nuclide_create(int Z, int A, double mass_excess);

/**
 * @brief Test if two nuclides are identical.
 * L1: Nuclide identity definition.
 */
int nuclide_equals(const Nuclide *a, const Nuclide *b);

/**
 * @brief Compute atomic mass in amu from nuclide data.
 * L1: Mass excess to atomic mass conversion.
 */
double nuclide_atomic_mass_amu(const Nuclide *n);

/**
 * @brief Initialize a reaction channel from four nuclides.
 * L2: Reaction channel construction.
 */
void reaction_channel_init(const Nuclide *a, const Nuclide *A,
                            const Nuclide *b, const Nuclide *B,
                            ReactionChannel *ch);

/**
 * @brief Gamow penetrability for angular momentum l.
 * P_l ~ exp(-2*pi*eta - l(l+1)/eta)
 * L5: WKB barrier penetration with centrifugal correction.
 */
double gamow_penetration_factor_l(int Z1, int Z2, double mu,
                                   double E_cm, int l);

#endif /* NUCLEAR_REACTIONS_H */
