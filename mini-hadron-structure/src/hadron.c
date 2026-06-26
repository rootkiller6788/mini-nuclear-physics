/**
 * hadron.c — Hadron Classification and Quantum Number Arithmetic
 *
 * Implements the quark model taxonomy of hadrons:
 *   - Mesons (qq̄): bosons, integer spin
 *   - Baryons (qqq): fermions, half-integer spin
 *   - Exotics: tetraquarks (qq q̄q̄), pentaquarks (qqqq q̄), glueballs, hybrids
 *
 * Reference: PDG "Review of Particle Physics" (2024),
 *            Griffiths "Introduction to Elementary Particles" (2008) Ch.5
 */

#include "hadron.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

/* ─────────────────────────────────────────────────────────────────────
 * L1: Quantum Numbers Initialization
 * ───────────────────────────────────────────────────────────────────── */

int quantum_numbers_init(QuantumNumbers *qn, int J_times_2, int P,
                         int C, int G, int I_times_2, int I3_times_2,
                         int S, int Cq, int Bq, int Tq)
{
    if (!qn) return -1;

    /* Validate parity */
    if (P != PARITY_PLUS && P != PARITY_MINUS) return -1;

    /* Validate C-parity: +1, -1, or 0 */
    if (C != 1 && C != -1 && C != 0) return -1;

    /* Validate G-parity */
    if (G != 1 && G != -1 && G != 0) return -1;

    /* J must be non-negative */
    if (J_times_2 < 0) return -1;

    /* I and I3 must satisfy |I3| ≤ I */
    if (I3_times_2 > I_times_2 || I3_times_2 < -I_times_2) return -1;

    /* I3_times_2 and I_times_2 must have the same parity
     * (I3 = -I, -I+1, ..., I-1, I) */
    if ((I_times_2 - I3_times_2) % 2 != 0) return -1;

    qn->J_times_2   = J_times_2;
    qn->P           = P;
    qn->C           = C;
    qn->G           = G;
    qn->I_times_2   = I_times_2;
    qn->I3_times_2  = I3_times_2;
    qn->S           = S;
    qn->Cq          = Cq;
    qn->Bq          = Bq;
    qn->Tq          = Tq;

    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: Pauli Exclusion for Baryons
 * ───────────────────────────────────────────────────────────────────── */

int pauli_allowed_baryon(const QuarkFlavor quarks[3], int total_spin_times_2)
{
    if (!quarks) return 0;

    /* Check if there are any identical quarks */
    int has_identical = 0;

    if (quarks[0] == quarks[1]) { has_identical = 1; }
    if (quarks[0] == quarks[2]) { has_identical = 1; }
    if (quarks[1] == quarks[2]) { has_identical = 1; }

    /* If all three quarks are different (e.g., uds), always allowed */
    if (!has_identical) return 1;

    /* For identical quarks, the total wavefunction must be antisymmetric.
     * ψ_color is always antisymmetric (color singlet = ε_{ijk} / √6).
     * Therefore ψ_space × ψ_spin × ψ_flavor must be symmetric.
     *
     * For ground state baryons (L=0), ψ_space is symmetric.
     * So we need ψ_spin × ψ_flavor to be symmetric.
     *
     * Three identical quarks (e.g., uuu for Δ++):
     *   - Flavor part is trivially symmetric (all same).
     *   - Spin part: for S=3/2, spin wavefunction is symmetric → allowed.
     *     For S=1/2, spin wavefunction is mixed symmetry → forbidden
     *     (cannot combine with flavor to make overall symmetric).
     *
     * Two identical quarks + one different (e.g., uud for proton):
     *   - The flavor wavefunction has mixed symmetry.
     *   - Can combine with mixed symmetry spin wavefunctions
     *     to give overall symmetric → S=1/2 allowed.
     *   - S=3/2 requires symmetric flavor → not available for uud.
     *   Actually, for uud, S=1/2 is allowed (proton), S=3/2 also allowed?
     *   Wait: Δ+ is uud with S=3/2. The flavor part for uud is
     *   symmetric under exchange of the two u quarks.
     *   So both S=1/2 (proton) and S=3/2 (Δ+) are allowed for uud.
     *
     * The Pauli principle applies most strictly to three IDENTICAL
     * quarks (all the same flavor). For these:
     *   S=3/2 (fully symmetric spin) → allowed
     *   S=1/2 (mixed symmetry spin) → forbidden
     */

    /* Check if all three are identical */
    if (quarks[0] == quarks[1] && quarks[1] == quarks[2]) {
        /* All three identical → only S=3/2 allowed */
        return (total_spin_times_2 == 3) ? 1 : 0;
    }

    /* For two identical + one different, both S=1/2 and S=3/2 are allowed */
    return 1;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: G-Parity and C-Parity
 * ───────────────────────────────────────────────────────────────────── */

int g_parity_meson(int C_parity, int I_times_2)
{
    /* G = C * (-1)^I for mesons composed of u, d quarks
     *
     * For a meson with isospin I:
     *   G = (-1)^{I} C
     *
     * where C is the C-parity of the neutral member.
     *
     * Examples:
     *   π (I=1, C=+1 for π^0): G = (-1)^1 * (+1) = -1
     *   ρ (I=1, C=-1 for ρ^0): G = (-1)^1 * (-1) = +1
     *   ω (I=0, C=-1): G = (-1)^0 * (-1) = -1
     *   η (I=0, C=+1): G = (-1)^0 * (+1) = +1
     */
    int I = I_times_2 / 2;
    int sign = (I % 2 == 1) ? -1 : 1;
    return sign * C_parity;
}

int is_c_eigenstate(const HadronParticle *h)
{
    if (!h) return 0;

    /* Only truly neutral particles can be C eigenstates:
     * all additive quantum numbers must be zero, and the
     * quark content must be symmetric (flavor = anti-flavor). */

    if (h->qn.S != 0 || h->qn.Cq != 0 || h->qn.Bq != 0 || h->qn.Tq != 0)
        return 0;

    /* For mesons: must be flavor-self-conjugate */
    if (h->type == HADRON_MESON) {
        if (h->n_valence_quarks == 2) {
            /* Check if quark and antiquark are flavor-conjugate */
            if (h->quark_content[0] == h->quark_content[1])
                return 1;
        }
        return 0;
    }

    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: Hypercharge (Gell-Mann–Nishijima)
 * ───────────────────────────────────────────────────────────────────── */

double hypercharge_olds(double baryon_number, double strangeness)
{
    /* Y = B + S (original Gell-Mann–Nishijima convention) */
    return baryon_number + strangeness;
}

double hypercharge_generalized(double baryon_number, double S,
                               double charm, double bottomness, double topness)
{
    /* Extended Gell-Mann–Nishijima:
     * Y = B + S + C + B_bar + T */
    return baryon_number + S + charm + bottomness + topness;
}

double gell_mann_nishijima_charge(double I3, double hypercharge)
{
    /* Q = I3 + Y/2 */
    return I3 + hypercharge / 2.0;
}

double baryon_number_from_quarks(int n_quarks, int n_antiquarks)
{
    /* B = (n_q - n_qbar)/3 */
    return (double)(n_quarks - n_antiquarks) / 3.0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: Isospin from Quark Content
 * ───────────────────────────────────────────────────────────────────── */

int isospin_from_quarks(const QuarkFlavor *quarks, int n_quarks,
                        int *I_times_2_out, int *I3_times_2_out)
{
    if (!quarks || !I_times_2_out || !I3_times_2_out) return -1;

    /* Isospin only applies to u and d quarks.
     * u, d form an isospin doublet: I=1/2
     *   u: I3 = +1/2
     *   d: I3 = -1/2
     *
     * For antiquarks:
     *   ū: I3 = -1/2
     *   d̄: I3 = +1/2
     *
     * s, c, b, t have I = 0.
     */

    double I3_total = 0.0;
    int u_count = 0, d_count = 0;

    for (int i = 0; i < n_quarks; i++) {
        switch (quarks[i]) {
            case QUARK_UP:
                u_count++;
                I3_total += 0.5;
                break;
            case QUARK_DOWN:
                d_count++;
                I3_total -= 0.5;
                break;
            default:
                /* s, c, b, t have I=0, I3=0 */
                break;
        }
    }

    /* Total I3 */
    *I3_times_2_out = (int)(2.0 * I3_total + 0.5);

    /* For a system with N_u u quarks and N_d d quarks:
     * The possible total I values range from |N_u - N_d|/2
     * up to (N_u + N_d)/2 in integer steps.
     * We return the minimum (lowest) isospin. */
    int min_I_times_2 = abs(u_count - d_count);

    /* Return the most likely (lowest) isospin */
    *I_times_2_out = min_I_times_2;

    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * L1: Hadron Printing and Lookup
 * ───────────────────────────────────────────────────────────────────── */

void hadron_print(const HadronParticle *h)
{
    if (!h) {
        printf("(null hadron)\n");
        return;
    }

    const char *type_names[] = {
        "Meson", "Baryon", "Antibaryon",
        "Tetraquark", "Pentaquark", "Glueball", "Hybrid"
    };
    const char *flavor_names[] = {
        "u", "d", "s", "c", "b", "t"
    };

    const char *tname = (h->type <= HADRON_HYBRID)
                        ? type_names[h->type] : "Unknown";

    printf("Hadron: %s\n", h->name);
    printf("  PDG: %d, Type: %s\n", h->pdg_code, tname);
    printf("  Mass: %.6f GeV, Width: %.6e GeV\n", h->mass_GeV, h->width_GeV);

    double spin = h->qn.J_times_2 / 2.0;
    printf("  J^P = %.1f%c", spin, h->qn.P > 0 ? '+' : '-');
    if (h->qn.C != 0) printf(", C = %c", h->qn.C > 0 ? '+' : '-');
    printf("\n");

    double I = h->qn.I_times_2 / 2.0;
    double I3 = h->qn.I3_times_2 / 2.0;
    printf("  I = %.1f, I3 = %.1f, S = %d, C = %d, B' = %d\n",
           I, I3, h->qn.S, h->qn.Cq, h->qn.Bq);

    printf("  Quark content: ");
    for (int i = 0; i < h->n_valence_quarks; i++) {
        printf("%s ", flavor_names[h->quark_content[i]]);
    }
    printf("\n");
}

/* Internal hadron database — ground-state hadrons (subset of PDG) */
typedef struct {
    int pdg_code;
    const char *name;
    HadronType type;
    double mass_GeV;
    double width_GeV;
    int J_times_2;
    int P, C, G;
    int I_times_2, I3_times_2;
    int S, Cq, Bq, Tq;
    int n_valence_quarks;
    QuarkFlavor quarks[5];
} HadronEntry;

#define MAX_BUILTIN_HADRONS 40

static const HadronEntry BUILTIN_HADRONS[] = {
    /* ─── Light Mesons ─── */
    { 211,  "pi+",   HADRON_MESON, 0.13957039, 2.5284e-17,
      0, PARITY_MINUS, 0, PARITY_MINUS, 2, 2, 0,0,0,0,
      2, {QUARK_UP, QUARK_DOWN} },
    { 111,  "pi0",   HADRON_MESON, 0.1349768, 7.81e-9,
      0, PARITY_MINUS, PARITY_PLUS, PARITY_MINUS, 2, 0, 0,0,0,0,
      2, {QUARK_UP, QUARK_UP} },
    { 321,  "K+",    HADRON_MESON, 0.493677, 5.314e-17,
      0, PARITY_MINUS, 0, 0, 1, 1, 1,0,0,0,
      2, {QUARK_UP, QUARK_STRANGE} },
    { 311,  "K0",    HADRON_MESON, 0.497611, 0.0,
      0, PARITY_MINUS, 0, 0, 1, -1, 1,0,0,0,
      2, {QUARK_DOWN, QUARK_STRANGE} },
    { 221,  "eta",   HADRON_MESON, 0.547862, 1.31e-6,
      0, PARITY_MINUS, PARITY_PLUS, PARITY_PLUS, 0, 0, 0,0,0,0,
      2, {QUARK_UP, QUARK_UP} },
    { 331,  "eta'",  HADRON_MESON, 0.95778, 0.188e-3,
      0, PARITY_MINUS, PARITY_PLUS, PARITY_PLUS, 0, 0, 0,0,0,0,
      2, {QUARK_UP, QUARK_UP} },

    /* ─── Light Vector Mesons ─── */
    { 213,  "rho+",  HADRON_MESON, 0.77526, 0.1491,
      2, PARITY_MINUS, 0, PARITY_PLUS, 2, 2, 0,0,0,0,
      2, {QUARK_UP, QUARK_DOWN} },
    { 113,  "rho0",  HADRON_MESON, 0.77526, 0.1491,
      2, PARITY_MINUS, PARITY_MINUS, PARITY_PLUS, 2, 0, 0,0,0,0,
      2, {QUARK_UP, QUARK_UP} },
    { 223,  "omega", HADRON_MESON, 0.78266, 8.49e-3,
      2, PARITY_MINUS, PARITY_MINUS, PARITY_MINUS, 0, 0, 0,0,0,0,
      2, {QUARK_UP, QUARK_UP} },
    { 333,  "phi",   HADRON_MESON, 1.019461, 4.249e-3,
      2, PARITY_MINUS, PARITY_MINUS, PARITY_MINUS, 0, 0, 0,0,0,0,
      2, {QUARK_STRANGE, QUARK_STRANGE} },

    /* ─── Charmed Mesons ─── */
    { 421,  "D0",    HADRON_MESON, 1.86484, 1.61e-12,
      0, PARITY_MINUS, 0, 0, 1, -1, 0,1,0,0,
      2, {QUARK_CHARM, QUARK_UP} },
    { 431,  "Ds+",   HADRON_MESON, 1.96834, 1.33e-12,
      0, PARITY_MINUS, 0, 0, 0, 0, 1,1,0,0,
      2, {QUARK_CHARM, QUARK_STRANGE} },
    { 441,  "eta_c", HADRON_MESON, 2.9839, 32.0e-3,
      0, PARITY_MINUS, PARITY_PLUS, PARITY_PLUS, 0, 0, 0,0,0,0,
      2, {QUARK_CHARM, QUARK_CHARM} },

    /* ─── J/psi and excited charmonium ─── */
    { 443,  "J/psi", HADRON_MESON, 3.096900, 92.6e-6,
      2, PARITY_MINUS, PARITY_MINUS, PARITY_MINUS, 0, 0, 0,0,0,0,
      2, {QUARK_CHARM, QUARK_CHARM} },

    /* ─── Bottom Mesons ─── */
    { 521,  "B+",    HADRON_MESON, 5.27934, 4.02e-13,
      0, PARITY_MINUS, 0, 0, 1, 1, 0,0,-1,0,
      2, {QUARK_UP, QUARK_BOTTOM} },
    { 531,  "Bs0",   HADRON_MESON, 5.36692, 4.35e-13,
      0, PARITY_MINUS, 0, 0, 0, 0, 0,0,-1,0,
      2, {QUARK_STRANGE, QUARK_BOTTOM} },
    { 553,  "Upsilon", HADRON_MESON, 9.46030, 54.02e-6,
      2, PARITY_MINUS, PARITY_MINUS, PARITY_MINUS, 0, 0, 0,0,0,0,
      2, {QUARK_BOTTOM, QUARK_BOTTOM} },

    /* ─── Baryon Octet (J^P = 1/2^+) ─── */
    { 2212, "proton", HADRON_BARYON, 0.93827208816, 0.0,
      1, PARITY_PLUS, 0, 0, 1, 1, 0,0,0,0,
      3, {QUARK_UP, QUARK_UP, QUARK_DOWN} },
    { 2112, "neutron", HADRON_BARYON, 0.93956542052, 0.0,
      1, PARITY_PLUS, 0, 0, 1, -1, 0,0,0,0,
      3, {QUARK_UP, QUARK_DOWN, QUARK_DOWN} },
    { 3122, "Lambda0", HADRON_BARYON, 1.115683, 2.50e-15,
      1, PARITY_PLUS, 0, 0, 0, 0, -1,0,0,0,
      3, {QUARK_UP, QUARK_DOWN, QUARK_STRANGE} },
    { 3222, "Sigma+", HADRON_BARYON, 1.18937, 8.209e-15,
      1, PARITY_PLUS, 0, 0, 2, 2, -1,0,0,0,
      3, {QUARK_UP, QUARK_UP, QUARK_STRANGE} },
    { 3212, "Sigma0", HADRON_BARYON, 1.192642, 8.9e-6,
      1, PARITY_PLUS, 0, 0, 2, 0, -1,0,0,0,
      3, {QUARK_UP, QUARK_DOWN, QUARK_STRANGE} },
    { 3112, "Sigma-", HADRON_BARYON, 1.197449, 4.45e-15,
      1, PARITY_PLUS, 0, 0, 2, -2, -1,0,0,0,
      3, {QUARK_DOWN, QUARK_DOWN, QUARK_STRANGE} },
    { 3322, "Xi0",   HADRON_BARYON, 1.31486, 2.27e-15,
      1, PARITY_PLUS, 0, 0, 1, 1, -2,0,0,0,
      3, {QUARK_UP, QUARK_STRANGE, QUARK_STRANGE} },
    { 3312, "Xi-",   HADRON_BARYON, 1.32171, 4.02e-15,
      1, PARITY_PLUS, 0, 0, 1, -1, -2,0,0,0,
      3, {QUARK_DOWN, QUARK_STRANGE, QUARK_STRANGE} },

    /* ─── Baryon Decuplet (J^P = 3/2^+) ─── */
    { 2224, "Delta++", HADRON_BARYON, 1.2322, 0.117,
      3, PARITY_PLUS, 0, 0, 3, 3, 0,0,0,0,
      3, {QUARK_UP, QUARK_UP, QUARK_UP} },
    { 2214, "Delta+", HADRON_BARYON, 1.2322, 0.117,
      3, PARITY_PLUS, 0, 0, 3, 1, 0,0,0,0,
      3, {QUARK_UP, QUARK_UP, QUARK_DOWN} },
    { 2114, "Delta0", HADRON_BARYON, 1.2322, 0.117,
      3, PARITY_PLUS, 0, 0, 3, -1, 0,0,0,0,
      3, {QUARK_UP, QUARK_DOWN, QUARK_DOWN} },
    { 1114, "Delta-", HADRON_BARYON, 1.2322, 0.117,
      3, PARITY_PLUS, 0, 0, 3, -3, 0,0,0,0,
      3, {QUARK_DOWN, QUARK_DOWN, QUARK_DOWN} },
    { 3224, "Sigma*+", HADRON_BARYON, 1.38280, 0.0360,
      3, PARITY_PLUS, 0, 0, 2, 2, -1,0,0,0,
      3, {QUARK_UP, QUARK_UP, QUARK_STRANGE} },
    { 3214, "Sigma*0", HADRON_BARYON, 1.3837, 0.036,
      3, PARITY_PLUS, 0, 0, 2, 0, -1,0,0,0,
      3, {QUARK_UP, QUARK_DOWN, QUARK_STRANGE} },
    { 3114, "Sigma*-", HADRON_BARYON, 1.3872, 0.0394,
      3, PARITY_PLUS, 0, 0, 2, -2, -1,0,0,0,
      3, {QUARK_DOWN, QUARK_DOWN, QUARK_STRANGE} },
    { 3324, "Xi*0",  HADRON_BARYON, 1.53180, 0.0091,
      3, PARITY_PLUS, 0, 0, 1, 1, -2,0,0,0,
      3, {QUARK_UP, QUARK_STRANGE, QUARK_STRANGE} },
    { 3314, "Xi*-",  HADRON_BARYON, 1.5350, 0.0099,
      3, PARITY_PLUS, 0, 0, 1, -1, -2,0,0,0,
      3, {QUARK_DOWN, QUARK_STRANGE, QUARK_STRANGE} },
    { 3334, "Omega-", HADRON_BARYON, 1.67245, 8.21e-15,
      3, PARITY_PLUS, 0, 0, 0, 0, -3,0,0,0,
      3, {QUARK_STRANGE, QUARK_STRANGE, QUARK_STRANGE} },
};

int hadron_lookup_pdg(int pdg_code, HadronParticle *out)
{
    if (!out) return -1;

    int n_entries = sizeof(BUILTIN_HADRONS) / sizeof(BUILTIN_HADRONS[0]);
    for (int i = 0; i < n_entries; i++) {
        if (BUILTIN_HADRONS[i].pdg_code == pdg_code) {
            const HadronEntry *e = &BUILTIN_HADRONS[i];
            strncpy(out->name, e->name, 31);
            out->name[31] = '\0';
            out->pdg_code = e->pdg_code;
            out->type = e->type;
            out->mass_GeV = e->mass_GeV;
            out->width_GeV = e->width_GeV;
            quantum_numbers_init(&out->qn,
                                 e->J_times_2, e->P, e->C, e->G,
                                 e->I_times_2, e->I3_times_2,
                                 e->S, e->Cq, e->Bq, e->Tq);
            out->n_valence_quarks = e->n_valence_quarks;
            for (int j = 0; j < e->n_valence_quarks && j < 5; j++) {
                out->quark_content[j] = e->quarks[j];
            }
            return 0;
        }
    }
    return -1;
}

/* ─────────────────────────────────────────────────────────────────────
 * L2: SU(3) Flavor Multiplet Classification
 * ───────────────────────────────────────────────────────────────────── */

int meson_su3_multiplet(const QuarkFlavor quark, const QuarkFlavor antiquark)
{
    /* For light quarks (u,d,s): 3 ⊗ 3̄ = 1 ⊕ 8
     *
     * To determine if a qq̄ pair is in the singlet or octet:
     *   - Singlet: (uū + dd̄ + ss̄)/√3  (flavor trace)
     *   - Octet:  the 8 orthogonal combinations
     *
     * The projection is onto the singlet if quark == antiquark
     * for all flavors equally weighted, but the actual singlet
     * octet decomposition depends on the specific state.
     *
     * For a specific qq̄ state:
     *   - If quark = antiquark = (u or d or s): mixture of 1 and 8
     *   - If quark ≠ antiquark: purely 8
     *
     * We return:
     *   8 for most cases (octet dominant)
     *   1 for pure singlet (eta' approximately)
     */

    /* Beyond light flavors (c, b, t): extended symmetry */
    if (quark > QUARK_STRANGE || antiquark > QUARK_STRANGE) {
        return -1; /* Beyond SU(3) scope */
    }

    if (quark == antiquark) {
        return 8; /* Actually a mixture of 1 and 8, but 8 is the usual assignment */
    } else {
        return 8; /* Flavor-off-diagonal → octet */
    }
}

int baryon_su3_multiplet(const QuarkFlavor quarks[3])
{
    if (!quarks) return -1;

    /* Check if any quark is beyond SU(3) scope */
    for (int i = 0; i < 3; i++) {
        if (quarks[i] > QUARK_STRANGE) return -1;
    }

    /* Count quark types */
    int n_u = 0, n_d = 0, n_s = 0;
    for (int i = 0; i < 3; i++) {
        if (quarks[i] == QUARK_UP) n_u++;
        else if (quarks[i] == QUARK_DOWN) n_d++;
        else if (quarks[i] == QUARK_STRANGE) n_s++;
    }

    /* Decuplet (10): n_s = 0 → Δ (uuu, uud, udd, ddd)
     *                n_s = 1 → Σ* (uus, uds, dds)
     *                n_s = 2 → Ξ* (uss, dss)
     *                n_s = 3 → Ω (sss)
     *
     * Octet (8): non-symmetric combinations
     */

    if (n_u == 3) return 10;      /* Δ++ */
    if (n_u == 2 && n_d == 1) return (n_s == 0) ? 8 : 10; /* p vs Δ+ */
    if (n_u == 1 && n_d == 2) return (n_s == 0) ? 8 : 10; /* n vs Δ0 */
    if (n_d == 3) return 10;      /* Δ- */
    if (n_s == 3) return 10;      /* Ω- */

    /* Contains strange quark(s) */
    if (n_s == 1 && n_u + n_d == 2) return 8; /* Σ or Λ */
    if (n_s == 2 && n_u + n_d == 1) return 8; /* Ξ */
    if (n_s == 1 && n_u + n_d == 2) return 10; /* Σ* */

    return 8; /* Default to octet for mixed states */
}
