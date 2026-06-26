#ifndef MINI_HADRON_STRUCTURE_HADRON_H
#define MINI_HADRON_STRUCTURE_HADRON_H

/**
 * hadron.h — Core Hadron Data Structures and Classification
 *
 * Reference: Griffiths "Introduction to Elementary Particles" (2008),
 *            PDG Review of Particle Physics,
 *            Close "An Introduction to Quarks and Partons"
 *
 * Knowledge coverage: L1 Definitions (Quark flavors, hadron types, quantum numbers)
 *
 * Covers the quark model classification of hadrons:
 *   - Mesons: quark-antiquark bound states (bosons)
 *   - Baryons: three-quark bound states (fermions)
 *   - Exotic hadrons: tetraquarks, pentaquarks, glueballs, hybrids
 *   - Quantum number taxonomy: J^P, isospin, strangeness, charm, bottom, top
 */

#include <stdint.h>
#include <stddef.h>

/* ─── L1: Fundamental Constants ─────────────────────────────────────── */

/* hbar*c in GeV*fm, essential for all hadronic scale calculations */
#define HADRON_HBAR_C_GEV_FM  0.1973269804

/* Proton mass in GeV (PDG 2024 reference) */
#define HADRON_PROTON_MASS_GEV  0.93827208816

/* Pion mass in GeV (charged pion) */
#define HADRON_PION_MASS_GEV    0.13957039

/* Kaon mass in GeV (charged kaon) */
#define HADRON_KAON_MASS_GEV    0.493677

/* Fermi constant (weak interaction scale, GeV^-2) */
#define HADRON_GF_GEV_MINUS2    1.1663787e-5

/* ─── L1: Quark Flavor Enumeration ──────────────────────────────────── */

typedef enum {
    QUARK_UP      = 0,   /* u: charge +2/3, mass ~2.2 MeV */
    QUARK_DOWN    = 1,   /* d: charge -1/3, mass ~4.7 MeV */
    QUARK_STRANGE = 2,   /* s: charge -1/3, mass ~93 MeV */
    QUARK_CHARM   = 3,   /* c: charge +2/3, mass ~1.27 GeV */
    QUARK_BOTTOM  = 4,   /* b: charge -1/3, mass ~4.18 GeV */
    QUARK_TOP     = 5    /* t: charge +2/3, mass ~172.7 GeV */
} QuarkFlavor;

/* ─── L1: Hadron Type Enumeration ───────────────────────────────────── */

typedef enum {
    HADRON_MESON        = 0,  /* qq_bar bound state, integer spin */
    HADRON_BARYON        = 1,  /* qqq bound state, half-integer spin */
    HADRON_ANTIBARYON    = 2,  /* anti-qqq bound state */
    HADRON_TETRAQUARK    = 3,  /* qq qq_bar exotic meson (e.g., Z_c(3900)) */
    HADRON_PENTAQUARK    = 4,  /* qqqq q_bar exotic baryon (e.g., P_c(4450)) */
    HADRON_GLUEBALL      = 5,  /* bound state of gluons (predicted by QCD) */
    HADRON_HYBRID        = 6   /* qq_bar + excited gluon */
} HadronType;

/* ─── L1: Parity Enumeration ────────────────────────────────────────── */

typedef enum {
    PARITY_PLUS  =  1,
    PARITY_MINUS = -1
} Parity;

/* ─── L1: Quantum Numbers (J^P, I, S, C, B, T) ─────────────────────── */

/**
 * QuantumNumbers — Complete set of hadronic quantum numbers
 *
 * J   = total angular momentum (value stored as 2*J for half-integer support)
 * P   = parity (±1)
 * C   = charge conjugation parity (±1, 0 for non-eigenstates)
 * G   = G-parity for mesons (±1, 0 for non-eigenstates)
 * I   = isospin (value stored as 2*I)
 * I3  = third component of isospin (value stored as 2*I3)
 * S   = strangeness
 * Cq  = charm
 * Bq  = bottomness
 * Tq  = topness
 */
typedef struct {
    int J_times_2;    /* 2 * total angular momentum (e.g., 1 for spin-1/2, 2 for spin-1) */
    int P;            /* parity: +1 or -1 */
    int C;            /* C-parity: +1, -1, or 0 (not an eigenstate) */
    int G;            /* G-parity: +1, -1, or 0 */
    int I_times_2;    /* 2 * isospin */
    int I3_times_2;   /* 2 * I3 */
    int S;            /* strangeness */
    int Cq;           /* charm quantum number */
    int Bq;           /* bottomness quantum number */
    int Tq;           /* topness */
} QuantumNumbers;

/* ─── L1: Hadron Particle Entry ─────────────────────────────────────── */

/**
 * HadronParticle — Complete entry for a hadron in the particle data table
 *
 * This struct encodes all measurable properties of a hadron
 * in the PDG convention.
 *
 * mass_GeV: pole mass or Breit-Wigner mass in GeV
 * width_GeV: total decay width in GeV (zero for stable particles)
 * quark_content[4]: flavor content array [q1, q2, q3, q4] for up to 4 valence quarks
 * n_valence_quarks: number of valence quarks (2 for mesons, 3 for baryons, 4/5 for exotic)
 */
typedef struct {
    char            name[32];        /* Particle name, e.g., "proton", "pi+" */
    int             pdg_code;        /* PDG Monte Carlo numbering code */
    HadronType      type;            /* Meson, Baryon, etc. */
    double          mass_GeV;        /* Mass in GeV */
    double          width_GeV;       /* Total decay width in GeV */
    QuantumNumbers  qn;              /* Quantum numbers */
    int             n_valence_quarks;/* Number of valence quarks */
    QuarkFlavor     quark_content[5];/* Valence quark flavors (up to 5 for pentaquarks) */
} HadronParticle;

/* ─── L1: Isospin Multiplet ─────────────────────────────────────────── */

/**
 * IsospinMultiplet — Collection of particles in the same isospin representation
 *
 * For example:
 *   pion triplet: pi+, pi0, pi- (I=1)
 *   nucleon doublet: proton, neutron (I=1/2)
 *   Delta quadruplet: Delta++, Delta+, Delta0, Delta- (I=3/2)
 */
typedef struct {
    char     name[32];          /* Multiplet name, e.g., "pion", "nucleon" */
    int      I_times_2;         /* 2 * total isospin */
    int      n_members;         /* Number of members = 2I+1 */
    HadronParticle* members;    /* Array of member particles */
} IsospinMultiplet;

/* ─── L2: Core API Functions ────────────────────────────────────────── */

/**
 * Initialize a QuantumNumbers struct with standard values.
 * J_times_2: twice the spin (1 => spin-1/2, 2 => spin-1, etc.)
 * Returns 0 on success, -1 on invalid input.
 */
int quantum_numbers_init(QuantumNumbers *qn, int J_times_2, int P,
                         int C, int G, int I_times_2, int I3_times_2,
                         int S, int Cq, int Bq, int Tq);

/**
 * Determine if a combination of flavor and spin yields a valid
 * hadron under the Pauli exclusion principle (for baryons).
 *
 * For baryons (qqq), the total wavefunction
 *   Ψ = ψ_space × ψ_spin × ψ_flavor × ψ_color
 * must be antisymmetric under exchange of any two identical quarks.
 * Since ψ_color is always antisymmetric (color singlet),
 * ψ_space × ψ_spin × ψ_flavor must be symmetric.
 *
 * Returns: 1 if allowed, 0 if forbidden by Pauli principle.
 */
int pauli_allowed_baryon(const QuarkFlavor quarks[3], int total_spin_times_2);

/**
 * Compute the G-parity of a meson from its I, C, and quark content.
 * G = C * (-1)^I for neutral non-strange mesons.
 * For charged mesons, G is still defined via the neutral member.
 *
 * Returns G-parity value (±1).
 */
int g_parity_meson(int C_parity, int I_times_2);

/**
 * Check if a neutral meson is a C-parity eigenstate.
 * Only neutral mesons with all additive quantum numbers = 0
 * and quark content consisting of a flavor and its own anti-flavor
 * are C eigenstates.
 *
 * Returns: 1 if C eigenstate, 0 otherwise.
 */
int is_c_eigenstate(const HadronParticle *h);

/**
 * Calculate the hypercharge Y from strangeness and baryon number.
 * Y = B + S + C + B_bar + T (generalized Gell-Mann–Nishijima formula)
 * or simply Y = B + S for old convention (u,d,s only).
 *
 * Returns hypercharge.
 */
double hypercharge_olds(double baryon_number, double strangeness);

/**
 * Calculate the generalized hypercharge including all heavy flavors.
 * Y = B + S - (C + B_bar + T)/3  in one convention, or
 * Y = B + S + C + B_bar + T    in the expanded convention.
 * Here we use the expanded convention: Y' = B + S + C + B_bar + T.
 */
double hypercharge_generalized(double baryon_number, double S,
                               double charm, double bottomness, double topness);

/**
 * Gell-Mann–Nishijima formula: Q = I3 + Y/2
 * Relates electric charge Q (in units of e), third component of
 * isospin I3, and hypercharge Y.
 *
 * Returns electric charge in units of |e|.
 */
double gell_mann_nishijima_charge(double I3, double hypercharge);

/**
 * Calculate the baryon number from quark content.
 * B = (n_q - n_qbar) / 3
 *
 * For mesons: B=0, for baryons: B=1, for antibaryons: B=-1.
 */
double baryon_number_from_quarks(int n_quarks, int n_antiquarks);

/**
 * Determine the isospin decomposition of a state from its quark content.
 * Computes I and I3 for a given set of quark flavors.
 *
 * For SU(2) isospin: u quark has I=1/2, I3=+1/2;
 *                    d quark has I=1/2, I3=-1/2.
 * Heavy quarks have I=0.
 *
 * Returns 0 on success.
 */
int isospin_from_quarks(const QuarkFlavor *quarks, int n_quarks,
                        int *I_times_2_out, int *I3_times_2_out);

/**
 * Print a human-readable summary of a HadronParticle.
 * Outputs: name, type, mass, width, J^P, I, and quark content.
 */
void hadron_print(const HadronParticle *h);

/**
 * Look up a well-known hadron by its PDG code or name.
 * Populates the provided HadronParticle struct.
 * Returns 0 on success, -1 if not found.
 */
int hadron_lookup_pdg(int pdg_code, HadronParticle *out);

/* ─── L2: SU(3) Flavor Multiplet Classification ─────────────────────── */

/**
 * Classify a meson into its SU(3)_flavor multiplet.
 *
 * Returns the dimension of the multiplet:
 *   1  = singlet (eta_prime, omega, phi, ...)
 *   8  = octet (pi, K, eta_8, rho, K*, omega_8, ...)
 *   3  = triplet (D, D_s, ...) — actually SU(4) subgroups
 *   -1 = unknown
 *
 * For light quarks (u,d,s): 3 × 3_bar = 1 ⊕ 8
 * For heavy-light: classification requires extended flavor symmetry.
 */
int meson_su3_multiplet(const QuarkFlavor quark, const QuarkFlavor antiquark);

/**
 * Classify a baryon into its SU(3)_flavor multiplet.
 *
 * For three light quarks: 3 × 3 × 3 = 1_A ⊕ 8_M ⊕ 8_M' ⊕ 10_S
 *
 * Returns the dimension:
 *   1  = flavor singlet (Lambda_1)
 *   8  = flavor octet (N, Lambda, Sigma, Xi)
 *   10 = flavor decuplet (Delta, Sigma*, Xi*, Omega)
 *   -1 = unknown (contains heavy quarks beyond SU(3) scope)
 */
int baryon_su3_multiplet(const QuarkFlavor quarks[3]);

#endif /* MINI_HADRON_STRUCTURE_HADRON_H */
