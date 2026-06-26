/**
 * @file nuclear_structure.h
 * @brief Core nuclear structure: radius, binding energy, density distributions
 *
 * Knowledge coverage:
 *   L1 Definitions: NuclearRadius, BindingEnergy, NuclearDensity, LiquidDrop params
 *   L2 Core Concepts: Liquid drop model, nuclear incompressibility,
 *                     Woods-Saxon density, charge/matter radii
 *   L3 Math Structures: Fermi-Dirac distribution family, radial moments
 *   L4 Fundamental Laws: Bethe–Weizsäcker formula, nuclear matter saturation
 *
 * Course alignment:
 *   MIT 22.101 §2–4  (Nuclear sizes, binding energies)
 *   Krane Ch.3–4      (Nuclear properties, liquid drop model)
 *   Wong Ch.2–3       (Bulk nuclear properties)
 *
 * References:
 *   Bethe & Bacher, Rev. Mod. Phys. 8, 82 (1936) — mass formula
 *   Weizsäcker, Z. Phys. 96, 431 (1935) — mass formula
 *   Hofstadter, Rev. Mod. Phys. 28, 214 (1956) — electron scattering
 *   Myers & Swiatecki, Ann. Phys. 55, 395 (1969) — droplet model
 */

#ifndef NUCLEAR_STRUCTURE_H
#define NUCLEAR_STRUCTURE_H

#include "nuclear_constants.h"
#include <stdlib.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ========================================================================
 * L1: Core Data Types — Nuclear radius, binding, density
 * ======================================================================== */

/**
 * @brief Nuclear radius parametrization
 *
 * The nuclear radius follows the empirical A^(1/3) law:
 *   R = r0 · A^(1/3)
 * where r0 ≈ 1.20 fm from electron scattering.
 *
 * For neutron distributions, a slightly larger r0 (≈1.22 fm) is used
 * to account for the neutron skin in neutron-rich nuclei.
 *
 * Ref: Hofstadter (1956), Krane §3.1
 */
typedef struct {
    double r0;              /**< radius parameter [fm] (default 1.20) */
    double A;               /**< mass number */
    double radius_fm;       /**< computed radius [fm] */
    double radius_si;       /**< computed radius [m] */
    double r0_neutron;      /**< neutron radius parameter [fm] */
    double radius_neutron_fm; /**< neutron distribution radius [fm] */
} NuclearRadius;

/**
 * @brief Liquid-drop model decomposition of binding energy
 *
 * The semi-empirical mass formula (SEMF) / Bethe-Weizsäcker formula
 * expresses the nuclear binding energy B(A,Z) as:
 *   B = a_v·A - a_s·A^(2/3) - a_c·Z(Z-1)/A^(1/3)
 *       - a_a·(A-2Z)^2/A + δ(A,Z)
 *
 * Each term corresponds to a distinct physical mechanism:
 * - Volume: saturation of nuclear forces (∝A)
 * - Surface: reduced binding at nuclear surface (∝A^(2/3))
 * - Coulomb: electrostatic repulsion (∝Z^2/A^(1/3))
 * - Asymmetry: Pauli exclusion energy cost for N≠Z
 * - Pairing: even-odd staggering from nucleon pairing
 *
 * Ref: Krane §3.3, Wong §2.3
 */
typedef struct {
    double A;               /**< mass number */
    double Z;               /**< atomic number */
    double N;               /**< neutron number N = A - Z */
    double a_v;             /**< volume coefficient [MeV] */
    double a_s;             /**< surface coefficient [MeV] */
    double a_c;             /**< Coulomb coefficient [MeV] */
    double a_a;             /**< asymmetry coefficient [MeV] */
    double a_p;             /**< pairing coefficient [MeV] */
    double volume_term;     /**< +a_v·A [MeV] */
    double surface_term;    /**< -a_s·A^(2/3) [MeV] */
    double coulomb_term;    /**< -a_c·Z(Z-1)/A^(1/3) [MeV] */
    double asymmetry_term;  /**< -a_a·(A-2Z)^2/A [MeV] */
    double pairing_term;    /**< ±a_p/√A or ±a_p/A^(3/4) [MeV] */
    double total_binding;   /**< total binding energy B [MeV] */
    double binding_per_nucleon; /**< B/A [MeV] */
    double mass_excess;     /**< mass excess = Z·m_H + N·m_n - B - A·u [MeV] */
} BindingEnergy;

/**
 * @brief Woods-Saxon (Fermi-Dirac) nuclear density distribution
 *
 * The two-parameter Fermi (2pF) distribution:
 *   ρ(r) = ρ₀ / (1 + exp[(r - R)/a])
 *
 * where ρ₀ is the central density (~0.16 nucleons/fm³),
 * R = r₀ · A^(1/3) is the half-density radius, and
 * a ≈ 0.5 fm is the surface diffuseness.
 *
 * This is a core definition (L1) that appears throughout
 * nuclear structure calculations.
 *
 * Ref: Woods & Saxon, Phys. Rev. 95, 577 (1954)
 */
typedef struct {
    double A;               /**< mass number */
    double rho0;            /**< central density [nucleons/fm^3] */
    double R;               /**< half-density radius [fm] */
    double a;               /**< surface diffuseness [fm] */
    double t;               /**< skin thickness t = 4·a·ln(3) [fm] */
} WoodsSaxon;

/**
 * @brief Three-parameter Fermi (3pF) density distribution
 *
 * Extends Woods-Saxon with a central depression or enhancement
 * parameter w, relevant for lighter nuclei (A < 40) and
 * for describing charge density distributions measured by
 * elastic electron scattering.
 *
 *   ρ(r) = ρ₀ · (1 + w·(r/R)²) / (1 + exp[(r - R)/a])
 *
 * Ref: Sick, Nucl. Phys. A218, 509 (1974)
 */
typedef struct {
    double A;               /**< mass number */
    double rho0;            /**< central density [nucleons/fm^3] */
    double R;               /**< half-density radius [fm] */
    double a;               /**< surface diffuseness [fm] */
    double w;               /**< central depression parameter (dimensionless) */
} Fermi3P;

/**
 * @brief Nuclear matter properties derived from density functional theory
 *
 * Captures the equation of state (EOS) of infinite nuclear matter:
 * - Saturation density ρ_sat ~ 0.16 fm⁻³
 * - Binding energy per nucleon at saturation E/A ~ −16 MeV
 * - Incompressibility K ~ 230 MeV
 * - Symmetry energy J ~ 32 MeV
 *
 * These are fundamental constants of nuclear physics (L1 definitions)
 * that underpin all nuclear structure models.
 *
 * Ref: Blaizot, Phys. Rep. 64, 171 (1980)
 */
typedef struct {
    double rho_sat;         /**< saturation density [fm^-3] */
    double E_per_A_sat;     /**< energy per nucleon at saturation [MeV] */
    double K_inf;           /**< incompressibility of infinite nuclear matter [MeV] */
    double J_sym;           /**< symmetry energy at saturation [MeV] */
    double L_sym;           /**< slope of symmetry energy [MeV] */
    double K_sym;           /**< symmetry incompressibility [MeV] */
    double m_eff;           /**< effective mass ratio m_star/m at saturation */
} NuclearMatter;

/* ========================================================================
 * L2: Core Concept — Charge distribution and form factors
 * ======================================================================== */

/**
 * @brief Nuclear charge density form factor
 *
 * The form factor F(q) is the Fourier transform of the charge density ρ_ch(r):
 *   F(q) = (4π/q) ∫₀^∞ ρ_ch(r) · r · sin(qr/ħ) dr
 *
 * For point-like charge distribution, F(q) = 1.
 * Deviation from unity measures the finite nuclear size.
 *
 * This is the central observable in elastic electron-nucleus scattering
 * experiments that established the nuclear size systematics.
 *
 * Ref: Hofstadter (1956), De Vries et al., ADNDT 36, 495 (1987)
 */
typedef struct {
    int n_points;           /**< number of q points */
    double *q_values;       /**< momentum transfer [fm^-1] */
    double *F;              /**< form factor F(q) */
    double *F2;             /**< squared form factor |F(q)|^2 */
} FormFactor;

/**
 * @brief Radial moments of nuclear density
 *
 * The k-th radial moment:
 *   ⟨r^k⟩ = (4π/A) ∫₀^∞ ρ(r) r^(k+2) dr
 *
 * Key moments:
 * - ⟨r²⟩^(1/2) = RMS charge radius (measured in isotope shifts, muonic atoms)
 * - ⟨r⁴⟩ / ⟨r²⟩² = kurtosis (measures sharpness of surface)
 *
 * These are directly connected to experimental observables
 * (L1 definitions → L4 measurable quantities).
 *
 * Ref: Friar & Negele, Adv. Nucl. Phys. 8, 219 (1975)
 */
typedef struct {
    int order;              /**< highest moment order computed */
    double *moments;        /**< moments[0] = normalization, moments[1] = ⟨r⟩, etc. */
    double rms;             /**< RMS radius ⟨r²⟩^(1/2) [fm] */
    double rms_ch;          /**< charge RMS radius [fm] (accounting for proton size) */
} RadialMoments;

/* ─── API: Nuclear Radius ─────────────────────────────────────────────── */

/**
 * @brief Compute nuclear radius for given mass number
 * @param A Mass number
 * @param r0 Radius parameter [fm] (use NC_R0 for default)
 * @return NuclearRadius struct with computed values
 *
 * Complexity: O(1)
 * Theorem: R = r0 · A^(1/3)  (Hofstadter 1956)
 */
NuclearRadius nuclear_radius_compute(double A, double r0);

/**
 * @brief Compute nuclear radius with neutron skin
 * @param A Mass number
 * @param Z Atomic number
 * @return NuclearRadius with separate proton and neutron radii
 *
 * The neutron skin thickness Δr_np = r_n − r_p is approximately
 * proportional to the neutron excess (N−Z)/A.
 * For ^208Pb, Δr_np ≈ 0.16–0.20 fm.
 *
 * Ref: Abrahamyan et al. (PREX), Phys. Rev. Lett. 108, 112502 (2012)
 */
NuclearRadius nuclear_radius_with_skin(double A, double Z);

/* ─── API: Binding Energy ─────────────────────────────────────────────── */

/**
 * @brief Compute binding energy via Bethe-Weizsäcker semi-empirical mass formula
 * @param A Mass number
 * @param Z Atomic number
 * @return BindingEnergy with full term decomposition
 *
 * Complexity: O(1)
 * Theorem: B(A,Z) = a_v·A − a_s·A^(2/3) − a_c·Z(Z−1)/A^(1/3)
 *                    − a_a·(A−2Z)²/A + δ(A,Z)
 *
 * The pairing term δ(A,Z):
 *   +a_p/√A  for even-even nuclei
 *   0         for odd-A nuclei
 *   −a_p/√A  for odd-odd nuclei
 *
 * Ref: Bethe & Bacher (1936), Krane §3.3
 */
BindingEnergy binding_energy_semi_empirical(double A, double Z);

/**
 * @brief Compute binding energy with custom coefficients
 * @param A Mass number
 * @param Z Atomic number
 * @param a_v Volume coefficient [MeV]
 * @param a_s Surface coefficient [MeV]
 * @param a_c Coulomb coefficient [MeV]
 * @param a_a Asymmetry coefficient [MeV]
 * @param a_p Pairing coefficient [MeV]
 * @return BindingEnergy with full decomposition
 *
 * Allows fitting to specific mass regions.
 * Different coefficient sets exist for different mass ranges.
 */
BindingEnergy binding_energy_custom(double A, double Z,
                                     double a_v, double a_s,
                                     double a_c, double a_a, double a_p);

/**
 * @brief Compute mass excess from binding energy
 * @param b BindingEnergy struct (must have total_binding computed)
 *
 * Mass excess Δ = M(A,Z) − A·u = Z·m_p + N·m_n − B − A·u
 * where u = 1 amu = 931.494102 MeV/c².
 *
 * This connects the theoretical binding energy to the tabulated
 * Atomic Mass Evaluation (AME) data.
 *
 * Complexity: O(1)
 */
void binding_to_mass_excess(BindingEnergy *b);

/**
 * @brief Compute the valley of β-stability
 *
 * For fixed A, the most stable Z minimizes the binding energy formula.
 * Setting ∂B/∂Z|_A = 0 yields:
 *   Z_stable ≈ A / (2 + a_c/(2a_a) · A^(2/3))
 *
 * This explains why N > Z for heavy stable nuclei.
 *
 * @param A Mass number
 * @return Most stable Z (may be non-integer)
 *
 * Ref: Krane §3.3, Eq. (3.28)
 */
double valley_of_stability_Z(double A);

/* ─── API: Nuclear Density ────────────────────────────────────────────── */

/**
 * @brief Initialize a Woods-Saxon density distribution
 * @param A Mass number
 * @param r0 Radius parameter [fm]
 * @param a Diffuseness [fm] (NC_DIFFUSENESS_A for default)
 * @return WoodsSaxon struct
 *
 * The central density ρ₀ is determined by normalization:
 *   ∫ ρ(r) d³r = A
 *
 * For heavy nuclei (A ≫ 1), ρ₀ ≈ 3A/(4πR³) · [1 + π²a²/R²]⁻¹
 * which approaches the nuclear matter saturation density ~0.16 fm⁻³.
 */
WoodsSaxon woods_saxon_init(double A, double r0, double a);

/**
 * @brief Evaluate Woods-Saxon density at radius r
 * @param ws Woods-Saxon parameters
 * @param r Radius [fm]
 * @return ρ(r) [nucleons/fm³]
 *
 * Complexity: O(1)
 * Formula: ρ(r) = ρ₀ / (1 + exp[(r − R)/a])
 */
double woods_saxon_density(const WoodsSaxon *ws, double r);

/**
 * @brief Evaluate Woods-Saxon density at multiple radii
 * @param ws Woods-Saxon parameters
 * @param r Array of radii [fm]
 * @param n Number of points
 * @param rho Output density array [nucleons/fm³]
 *
 * Complexity: O(n)
 */
void woods_saxon_density_array(const WoodsSaxon *ws,
                                const double *r, int n, double *rho);

/**
 * @brief Compute surface thickness of Woods-Saxon distribution
 * @param ws Woods-Saxon parameters
 * @return t = 4·a·ln(3) [fm] — distance from 10% to 90% of central density
 *
 * This is the standard measure of nuclear surface diffuseness.
 * Typical values: t ≈ 2.3 fm for medium-heavy nuclei.
 */
double woods_saxon_surface_thickness(const WoodsSaxon *ws);

/**
 * @brief Initialize 3-parameter Fermi distribution
 * @param A Mass number
 * @param r0 Half-density radius parameter [fm]
 * @param a Diffuseness [fm]
 * @param w Central modification parameter
 * @return Fermi3p struct
 */
Fermi3P fermi_3p_init(double A, double r0, double a, double w);

/**
 * @brief Evaluate 3pF density at r
 * @param f3p Fermi3P parameters
 * @param r Radius [fm]
 * @return ρ(r) [nucleons/fm³]
 */
double fermi_3p_density(const Fermi3P *f3p, double r);

/* ─── API: Nuclear Matter Properties ──────────────────────────────────── */

/**
 * @brief Initialize nuclear matter saturation properties
 *
 * Sets the canonical values from Skyrme/Gogny DFT fits:
 *   ρ_sat = 0.16 fm⁻³
 *   E/A|_sat = −16.0 MeV
 *   K_∞ = 230 MeV
 *   J = 32 MeV
 *   L = 50 MeV
 *   m_star/m = 0.70
 *
 * Ref: Dutra et al., Phys. Rev. C 85, 035201 (2012) — 240 Skyrme parametrizations
 */
NuclearMatter nuclear_matter_init(void);

/**
 * @brief Compute energy per nucleon in infinite nuclear matter
 *
 * Expansion of E/A around saturation density ρ_sat
 * for asymmetric matter with isospin asymmetry δ = (ρ_n − ρ_p)/ρ:
 *
 *   E/A(ρ, δ) = E/A|_sat + K_∞/(18ρ_sat²) · (ρ−ρ_sat)²
 *              + [J + L·(ρ−ρ_sat)/(3ρ_sat)] · δ² + ...
 *
 * @param nm NuclearMatter parameters
 * @param rho Density [fm⁻³]
 * @param delta Isospin asymmetry δ = (N−Z)/A
 * @return Energy per nucleon E/A [MeV]
 *
 * Ref: Lattimer & Prakash, Phys. Rep. 333, 121 (2000)
 */
double nuclear_matter_E_per_A(const NuclearMatter *nm, double rho, double delta);

/**
 * @brief Compute nuclear matter pressure
 * @param nm NuclearMatter parameters
 * @param rho Density [fm⁻³]
 * @param delta Isospin asymmetry
 * @return Pressure P = ρ² · ∂(E/A)/∂ρ [MeV/fm³]
 *
 * The pressure vanishes at saturation density for symmetric matter (δ=0).
 * This is the condition that defines ρ_sat.
 */
double nuclear_matter_pressure(const NuclearMatter *nm, double rho, double delta);

/* ─── API: Form Factor ────────────────────────────────────────────────── */

/**
 * @brief Allocate and initialize a FormFactor struct
 * @param n_points Number of q-space points
 * @return FormFactor with allocated arrays
 * @note Caller must call form_factor_free()
 */
FormFactor form_factor_alloc(int n_points);

/**
 * @brief Free FormFactor memory
 */
void form_factor_free(FormFactor *ff);

/**
 * @brief Compute form factor from Woods-Saxon density
 *
 * F(q) = (4π/q) ∫₀^∞ ρ(r) r sin(qr) dr
 *
 * Uses Simpson integration with cutoff at R_cut = R + 10a.
 *
 * @param ws Woods-Saxon parameters (normalized to A)
 * @param ff Pre-allocated FormFactor with q_values filled
 *
 * For q → 0, F(0) = 1 by normalization.
 * The form factor oscillates with zeros at qR ≈ 4.49, 7.73, ...
 * (spherical Bessel function j₁ zeros).
 *
 * Ref: Hofstadter (1956), Eq. (18)
 */
void form_factor_woods_saxon(const WoodsSaxon *ws, FormFactor *ff);

/* ─── API: Radial Moments ─────────────────────────────────────────────── */

/**
 * @brief Allocate RadialMoments
 * @param order Highest moment order to compute
 * @return RadialMoments with allocated array
 * @note Caller must call radial_moments_free()
 */
RadialMoments radial_moments_alloc(int order);

/**
 * @brief Free RadialMoments memory
 */
void radial_moments_free(RadialMoments *rm);

/**
 * @brief Compute radial moments from Woods-Saxon density
 * @param ws Woods-Saxon density parameters
 * @param rm Pre-allocated RadialMoments (order set by allocation)
 *
 * ⟨r^k⟩ = (4π/A) ∫₀^∞ ρ(r) r^(k+2) dr
 *
 * Key results:
 * - ⟨r²⟩^(1/2) ≈ √(3/5) · R · [1 + 7π²a²/(6R²)]^(1/2)
 *   which approaches √(3/5)·R for large A (uniform sphere limit)
 *
 * Complexity: O(order × n_points) for numerical integration
 */
void radial_moments_woods_saxon(const WoodsSaxon *ws, RadialMoments *rm);

#ifdef __cplusplus
}
#endif

#endif /* NUCLEAR_STRUCTURE_H */
