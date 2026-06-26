#ifndef DECAY_CHAIN_H
#define DECAY_CHAIN_H

/**
 * Radioactive Decay Chains & Bateman Equations
 * =============================================
 *
 * The Bateman equations describe the time evolution of a sequential
 * radioactive decay chain:
 *
 *   dN₁/dt = -λ₁N₁
 *   dNᵢ/dt =  λ_{i-1}N_{i-1} - λᵢNᵢ    (i ≥ 2)
 *
 * General solution (Bateman 1910):
 *
 *   N_n(t) = N₁(0) · (Π_{j=1}^{n-1} λ_j) · Σ_{i=1}^{n}
 *            [ e^{-λ_i t} / Π_{j=1, j≠i}^{n} (λ_j - λ_i) ]
 *
 * Reference: H. Bateman, Proc. Cambridge Phil. Soc. 15, 423 (1910)
 *            D.S. Sivia, "Data Analysis" Ch.8
 *            Krane Ch.7, "Radioactive Decay Chains"
 */

#include "radioactivity.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Decay Chain Data Structure ──────────────────────────────────── */

/** Maximum length of a decay chain we handle symbolically. */
#define CHAIN_MAX_LENGTH 16

/**
 * A linear decay chain: P₁ → P₂ → ... → Pₙ → (stable).
 * Each member has its own Nuclide data and decay constant.
 */
typedef struct {
    char    name[128];               /** descriptive name (e.g. "U-238 series") */
    int     length;                  /** number of nuclides in chain            */
    Nuclide nuclides[CHAIN_MAX_LENGTH]; /** chain members in decay order       */
    double  lambda[CHAIN_MAX_LENGTH];   /** decay constants [s⁻¹]              */
    double  branching[CHAIN_MAX_LENGTH-1]; /** branching from i→i+1 (1.0 = 100%) */
} DecayChain;

/**
 * Initialize an empty decay chain with a name.
 */
DecayChain decay_chain_create(const char *name);

/**
 * Add a nuclide as the next member in the chain.
 * @param n       the nuclide to add
 * @param br_prev branching ratio from previous member to this one
 * @return        0 on success, -1 if chain is full
 */
int decay_chain_add(DecayChain *chain, const Nuclide *n, double br_prev);

/**
 * Print the chain members and their properties.
 */
void decay_chain_print(const DecayChain *chain);

/* ─── Bateman Equations ───────────────────────────────────────────── */

/**
 * Compute N_i(t) for each member i of a decay chain, given initial
 * condition N₁(0) = N0_parent, all others initially zero.
 *
 * Uses the analytic Bateman solution.
 *
 * @param chain      decay chain with λᵢ set
 * @param N0_parent  initial number of parent atoms
 * @param t          elapsed time [s]
 * @param N_out      output array [length chain->length], filled with N_i(t)
 * @return           0 on success, -1 on error (chain length > CHAIN_MAX_LENGTH)
 */
int bateman_solve(const DecayChain *chain, double N0_parent,
                  double t, double *N_out);

/**
 * Compute activities A_i(t) = λ_i · N_i(t) for all chain members.
 *
 * @param chain   decay chain
 * @param N0_p    initial parent atom count
 * @param t       elapsed time [s]
 * @param A_out   output activities [Bq], length chain->length
 * @return        0 on success
 */
int bateman_activities(const DecayChain *chain, double N0_p,
                       double t, double *A_out);

/**
 * Bateman solution for 2-member chain (parent → daughter):
 *
 * N₁(t) = N₁₀ e^{-λ₁t}
 * N₂(t) = N₁₀·λ₁/(λ₂-λ₁)·[e^{-λ₁t} - e^{-λ₂t}] + N₂₀·e^{-λ₂t}
 *
 * Returns N₂(t).  If |λ₁ - λ₂| < ε, uses limiting form:
 *   N₂(t) = N₁₀·λ₁·t·e^{-λ₁t} + N₂₀·e^{-λ₁t}
 */
double bateman_2member_N2(double N10, double N20,
                          double lam1, double lam2, double t);

/**
 * Bateman solution for 3-member chain (grandparent → parent → daughter):
 *
 * N₃(t) = N₁₀·λ₁·λ₂ · [ e^{-λ₁t}/((λ₂-λ₁)(λ₃-λ₁))
 *                       + e^{-λ₂t}/((λ₁-λ₂)(λ₃-λ₂))
 *                       + e^{-λ₃t}/((λ₁-λ₃)(λ₂-λ₃)) ]
 */
double bateman_3member_N3(double N10, double lam1, double lam2,
                          double lam3, double t);

/**
 * Matrix exponential approach for a general decay network.
 * Suitable for non-linear (branching) chains.
 *
 * dN/dt = Λ · N   where Λ is the transition rate matrix.
 *
 * Λ_ij =  b_{j→i}·λ_j   for i ≠ j  (production rate of i from j)
 * Λ_ii = -λ_i                      (total decay rate of i)
 *
 * @param N0        initial amounts [length n]
 * @param lambda    decay constants [length n]
 * @param branch    branching matrix [n×n], branch[i][j] = fraction j→i
 * @param t         time [s]
 * @param N_out     output amounts [length n]
 * @param n         number of species
 * @param nsteps    number of time steps for numerical integration
 * @return          0 on success
 */
int decay_network_solve(const double *N0, const double *lambda,
                        const double *branch, double t,
                        double *N_out, int n, int nsteps);

/* ─── Radioactive Equilibrium ─────────────────────────────────────── */

/** Equilibrium type for a parent-daughter pair. */
typedef enum {
    EQUILIBRIUM_NONE,       /** t½(parent) << t½(daughter) — no eq.    */
    EQUILIBRIUM_SECULAR,    /** t½(parent) >> t½(daughter), t ≫ t½(d)  */
    EQUILIBRIUM_TRANSIENT,  /** t½(parent) > t½(daughter), limited time */
    EQUILIBRIUM_IDENTICAL   /** t½(parent) ≈ t½(daughter), special case */
} EquilibriumType;

/**
 * Determine the equilibrium type for a parent-daughter pair.
 *
 * Secular:  λ₁ ≪ λ₂  (t½₁ ≫ t½₂). After t ≫ 1/λ₂,
 *           A₂/A₁ ≈ λ₂/(λ₂-λ₁) ≈ 1.  N₂/N₁ ≈ λ₁/λ₂.
 *
 * Transient: λ₁ < λ₂ but not extreme. For t ≫ 1/(λ₂-λ₁),
 *            N₂/N₁ → λ₁/(λ₂-λ₁),  A₂/A₁ → λ₂/(λ₂-λ₁).
 *
 * @param lam_parent   decay constant of parent [s⁻¹]
 * @param lam_daughter decay constant of daughter [s⁻¹]
 * @param t            elapsed time [s]
 * @return             equilibrium type
 */
EquilibriumType equilibrium_classify(double lam_parent,
                                      double lam_daughter, double t);

/**
 * Secular equilibrium activity ratio (parent >> daughter half-life).
 * A_daughter / A_parent → 1  as t → ∞
 * N_daughter / N_parent → lam_parent / lam_daughter
 */
double secular_equilibrium_N_ratio(double lam_parent, double lam_daughter);

/**
 * Transient equilibrium:
 * N_d/N_p = λ_p / (λ_d - λ_p)   (asymptotic)
 * A_d/A_p = λ_d / (λ_d - λ_p)   > 1
 */
double transient_equilibrium_A_ratio(double lam_parent, double lam_daughter);

/**
 * Time to reach equilibrium within fraction f (e.g. f=0.99 for 99%):
 *
 * For secular equilibrium, t_eq ≈ ln(λ_d/(f·(λ_d-λ_p))) / (λ_d-λ_p)
 * Approximation: t_eq ≈ 7 · t½_daughter  (reaches 99% in ~7 half-lives)
 */
double time_to_equilibrium(double lam_parent, double lam_daughter,
                           double fraction);

/* ─── Major Natural Decay Chains ──────────────────────────────────── */

/**
 * Initialize the four natural decay chains:
 *   - Uranium-238 series  (4n+2): ²³⁸U → ... → ²⁰⁶Pb  (14 steps)
 *   - Uranium-235 series  (4n+3): ²³⁵U → ... → ²⁰⁷Pb  (11 steps)
 *   - Thorium-232 series  (4n):   ²³²Th → ... → ²⁰⁸Pb  (10 steps)
 *   - Neptunium-237 series(4n+1): ²³⁷Np → ... → ²⁰⁵Tl  (extinct, 11 steps)
 */
DecayChain *uranium238_series(void);
DecayChain *uranium235_series(void);
DecayChain *thorium232_series(void);
DecayChain *neptunium237_series(void);

/** Free a heap-allocated decay chain. */
void decay_chain_free(DecayChain *chain);

/**
 * Compute total energy released by complete decay of a chain
 * from parent to final stable nuclide.
 *
 * @param chain  the decay chain
 * @return       sum of all Q-values in MeV
 */
double chain_total_energy_MeV(const DecayChain *chain);

/**
 * Compute time for the parent number to drop to 1/e of original
 * along the chain. Returns sum of mean lifetimes.
 */
double chain_total_mean_lifetime(const DecayChain *chain);

#ifdef __cplusplus
}
#endif

#endif /* DECAY_CHAIN_H */
