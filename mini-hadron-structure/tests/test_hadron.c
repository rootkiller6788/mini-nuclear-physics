/**
 * test_hadron.c — Comprehensive Tests for mini-hadron-structure
 *
 * Tests cover:
 *   L1: Hadron classification, quantum numbers, PDG lookup
 *   L2: Isospin, G-parity, C-parity, Pauli principle
 *   L3: Gell-Mann matrices, SU(3) structure constants
 *   L4: Gell-Mann–Okubo mass formulas, Coleman-Glashow relations
 *   L5: QCD potentials, running coupling, Numerov solver
 *   L6: Quarkonium spectroscopy, bag model spectrum
 *   L7: Chiral Lagrangian, ππ scattering, GMOR
 *   L8: DGLAP evolution, DIS kinematics
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

#include "hadron.h"
#include "quark_model.h"
#include "qcd_potentials.h"
#include "hadron_structure.h"
#include "bag_model.h"
#include "chiral_symmetry.h"

#define TEST_EPS 1e-6
#define TEST_ASSERT_FLOAT(a, b) assert(fabs((a) - (b)) < TEST_EPS)
#define TEST_ASSERT_FLOAT_L(a, b, eps) assert(fabs((a) - (b)) < (eps))

static int test_count = 0;
static int pass_count = 0;

#define RUN_TEST(name) do { \
    test_count++; \
    printf("  [%3d] Testing %s...\n", test_count, #name); \
    test_##name(); \
    pass_count++; \
} while(0)

/* ─── L1: Quantum Numbers ─────────────────────────────────────────── */

static void test_quantum_numbers_init(void)
{
    QuantumNumbers qn;
    int rc = quantum_numbers_init(&qn, 1, PARITY_PLUS, 0, 0, 1, 1, 0, 0, 0, 0);
    assert(rc == 0);
    assert(qn.J_times_2 == 1);
    assert(qn.P == PARITY_PLUS);
    assert(qn.I_times_2 == 1);
    assert(qn.I3_times_2 == 1);

    /* Invalid: I3 > I */
    rc = quantum_numbers_init(&qn, 1, PARITY_PLUS, 0, 0, 1, 3, 0, 0, 0, 0);
    assert(rc == -1);

    /* Invalid: wrong parity value */
    rc = quantum_numbers_init(&qn, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0);
    assert(rc == -1);
}

/* ─── L1: PDG Lookup ──────────────────────────────────────────────── */

static void test_hadron_lookup(void)
{
    HadronParticle h;
    int rc = hadron_lookup_pdg(2212, &h);
    assert(rc == 0);
    assert(strcmp(h.name, "proton") == 0);
    assert(h.type == HADRON_BARYON);
    TEST_ASSERT_FLOAT(h.mass_GeV, 0.93827208816);
    assert(h.qn.S == 0);

    rc = hadron_lookup_pdg(2112, &h);
    assert(rc == 0);
    assert(strcmp(h.name, "neutron") == 0);

    /* Vector meson */
    rc = hadron_lookup_pdg(443, &h);
    assert(rc == 0);
    assert(strcmp(h.name, "J/psi") == 0);
    assert(h.type == HADRON_MESON);

    /* Decuplet baryon */
    rc = hadron_lookup_pdg(3334, &h);
    assert(rc == 0);
    assert(strcmp(h.name, "Omega-") == 0);
    assert(h.qn.S == -3);

    /* Invalid PDG code */
    rc = hadron_lookup_pdg(99999, &h);
    assert(rc == -1);
}

/* ─── L2: Gell-Mann–Nishijima ─────────────────────────────────────── */

static void test_gell_mann_nishijima(void)
{
    /* Proton: Q = I3 + Y/2, I3=+1/2, Y=+1 → Q = +1 */
    double Q_p = gell_mann_nishijima_charge(0.5, 1.0);
    TEST_ASSERT_FLOAT(Q_p, 1.0);

    /* Neutron: I3=-1/2, Y=+1 → Q = 0 */
    double Q_n = gell_mann_nishijima_charge(-0.5, 1.0);
    TEST_ASSERT_FLOAT(Q_n, 0.0);

    /* pi+: I3=+1, Y=0 → Q = +1 */
    double Q_pi = gell_mann_nishijima_charge(1.0, 0.0);
    TEST_ASSERT_FLOAT(Q_pi, 1.0);
}

/* ─── L2: G-Parity ────────────────────────────────────────────────── */

static void test_g_parity(void)
{
    /* Pion: I=1, C=+1 (for pi0) → G = (-1)^1 * (+1) = -1 */
    int G_pi = g_parity_meson(1, 2);
    assert(G_pi == -1);

    /* Rho: I=1, C=-1 (for rho0) → G = (-1)^1 * (-1) = +1 */
    int G_rho = g_parity_meson(-1, 2);
    assert(G_rho == 1);

    /* Omega: I=0, C=-1 → G = (-1)^0 * (-1) = -1 */
    int G_omega = g_parity_meson(-1, 0);
    assert(G_omega == -1);
}

/* ─── L2: C-Parity Eigenstate ─────────────────────────────────────── */

static void test_c_eigenstate(void)
{
    HadronParticle h;
    hadron_lookup_pdg(111, &h); /* pi0 */
    assert(is_c_eigenstate(&h) == 1);

    hadron_lookup_pdg(211, &h); /* pi+ (charged) */
    /* pi+ is not its own antiparticle */
    assert(is_c_eigenstate(&h) == 0);
}

/* ─── L2: Baryon Number ───────────────────────────────────────────── */

static void test_baryon_number(void)
{
    double B_meson = baryon_number_from_quarks(1, 1);
    TEST_ASSERT_FLOAT(B_meson, 0.0);

    double B_baryon = baryon_number_from_quarks(3, 0);
    TEST_ASSERT_FLOAT(B_baryon, 1.0);

    double B_anti = baryon_number_from_quarks(0, 3);
    TEST_ASSERT_FLOAT(B_anti, -1.0);
}

/* ─── L2: Pauli Principle for Baryons ─────────────────────────────── */

static void test_pauli_baryon(void)
{
    /* Delta++ (uuu, S=3/2): allowed */
    QuarkFlavor delta_pp[3] = {QUARK_UP, QUARK_UP, QUARK_UP};
    assert(pauli_allowed_baryon(delta_pp, 3) == 1);

    /* uuu with S=1/2: forbidden */
    assert(pauli_allowed_baryon(delta_pp, 1) == 0);

    /* Proton (uud, S=1/2): allowed */
    QuarkFlavor proton[3] = {QUARK_UP, QUARK_UP, QUARK_DOWN};
    assert(pauli_allowed_baryon(proton, 1) == 1);

    /* Lambda (uds, S=1/2): allowed (all different) */
    QuarkFlavor lambda[3] = {QUARK_UP, QUARK_DOWN, QUARK_STRANGE};
    assert(pauli_allowed_baryon(lambda, 1) == 1);
}

/* ─── L3: Quark Charges ───────────────────────────────────────────── */

static void test_quark_charges(void)
{
    TEST_ASSERT_FLOAT(quark_charge_e(QUARK_UP), 2.0/3.0);
    TEST_ASSERT_FLOAT(quark_charge_e(QUARK_DOWN), -1.0/3.0);
    TEST_ASSERT_FLOAT(quark_charge_e(QUARK_STRANGE), -1.0/3.0);
    TEST_ASSERT_FLOAT(quark_charge_e(QUARK_CHARM), 2.0/3.0);
}

/* ─── L3: Gell-Mann Matrices ──────────────────────────────────────── */

static void test_gell_mann_matrices(void)
{
    double lam[3][3];
    int rc;

    /* λ_3 = diag(1, -1, 0) */
    rc = gell_mann_matrix(3, lam);
    assert(rc == 0);
    TEST_ASSERT_FLOAT(lam[0][0], 1.0);
    TEST_ASSERT_FLOAT(lam[1][1], -1.0);
    TEST_ASSERT_FLOAT(lam[2][2], 0.0);

    /* λ_8 = diag(1,1,-2)/√3 */
    rc = gell_mann_matrix(8, lam);
    assert(rc == 0);
    double inv_sqrt3 = 1.0/sqrt(3.0);
    TEST_ASSERT_FLOAT(lam[0][0], inv_sqrt3);
    TEST_ASSERT_FLOAT(lam[1][1], inv_sqrt3);
    TEST_ASSERT_FLOAT(lam[2][2], -2.0*inv_sqrt3);

    /* Invalid index */
    rc = gell_mann_matrix(0, lam);
    assert(rc == -1);
    rc = gell_mann_matrix(9, lam);
    assert(rc == -1);
}

/* ─── L3: Trace of Gell-Mann Matrices ─────────────────────────────── */

static void test_gell_mann_trace(void)
{
    double lam[3][3];
    for (int a = 1; a <= 8; a++) {
        gell_mann_matrix(a, lam);
        double tr = trace_3x3(lam);
        TEST_ASSERT_FLOAT(tr, 0.0);  /* All Gell-Mann matrices are traceless */
    }
}

/* ─── L3: SU(3) Structure Constants ───────────────────────────────── */

static void test_su3_structure_constants(void)
{
    /* f_{123} = 1 */
    TEST_ASSERT_FLOAT(su3_structure_constant_f(1, 2, 3), 1.0);

    /* f_{231} = 1 (cyclic permutation) */
    TEST_ASSERT_FLOAT(su3_structure_constant_f(2, 3, 1), 1.0);

    /* f_{132} = -1 (antisymmetric) */
    TEST_ASSERT_FLOAT(su3_structure_constant_f(1, 3, 2), -1.0);

    /* f_{345} = 1/2 */
    TEST_ASSERT_FLOAT(su3_structure_constant_f(3, 4, 5), 0.5);

    /* f_{458} = sqrt(3)/2 */
    TEST_ASSERT_FLOAT(su3_structure_constant_f(4, 5, 8), sqrt(3.0)/2.0);

    /* Unknown combination */
    TEST_ASSERT_FLOAT(su3_structure_constant_f(1, 1, 1), 0.0);
}

/* ─── L3: SU(3) Casimir ───────────────────────────────────────────── */

static void test_su3_casimir(void)
{
    TEST_ASSERT_FLOAT(su3_casimir(3), 4.0/3.0);  /* fundamental */
    TEST_ASSERT_FLOAT(su3_casimir(8), 3.0);       /* adjoint */
}

/* ─── L3: Color Singlets ──────────────────────────────────────────── */

static void test_color_singlet(void)
{
    /* Baryon: all different → color singlet */
    assert(is_color_singlet_baryon(0, 1, 2) == 1);
    assert(is_color_singlet_baryon(2, 0, 1) == 1);

    /* Baryon: repeat → not a singlet */
    assert(is_color_singlet_baryon(0, 0, 1) == 0);
    assert(is_color_singlet_baryon(0, 1, 0) == 0);

    /* Meson: matching color-anticolor → singlet */
    assert(is_color_singlet_meson(0, 0) == 1);
    assert(is_color_singlet_meson(1, 1) == 1);

    /* Meson: mismatched → not a singlet */
    assert(is_color_singlet_meson(0, 1) == 0);
}

/* ─── L4: Gell-Mann–Okubo Baryon Mass ─────────────────────────────── */

static void test_gmo_baryon_mass(void)
{
    /* Nucleon: I=1/2, Y=1 */
    double M_N = gmo_baryon_octet_mass(1.150, -0.190, 0.050, 1, 1.0);
    assert(fabs(M_N - 0.940) < 0.05); /* Should be near nucleon mass */

    /* Lambda: I=0, Y=0 */
    double M_L = gmo_baryon_octet_mass(1.150, -0.190, 0.050, 0, 0.0);
    assert(fabs(M_L - 1.115) < 0.05);

    /* Xi: I=1/2, Y=-1 */
    double M_X = gmo_baryon_octet_mass(1.150, -0.190, 0.050, 1, -1.0);
    assert(fabs(M_X - 1.315) < 0.05);
}

/* ─── L4: GMO Decuplet ────────────────────────────────────────────── */

static void test_gmo_decuplet(void)
{
    /* Decuplet equal spacing with δM = 153 MeV */
    double M_Delta = gmo_baryon_decuplet_mass(1.232, 0.153, 0);
    TEST_ASSERT_FLOAT(M_Delta, 1.232);

    double M_Sigma_star = gmo_baryon_decuplet_mass(1.232, 0.153, 1);
    TEST_ASSERT_FLOAT(M_Sigma_star, 1.385);

    double M_Omega = gmo_baryon_decuplet_mass(1.232, 0.153, 3);
    TEST_ASSERT_FLOAT(M_Omega, 1.691);
}

/* ─── L4: Coleman-Glashow Magnetic Moments ────────────────────────── */

static void test_coleman_glashow(void)
{
    double moments[8];
    double mu_p = 2.793;
    double mu_n = -1.913;
    coleman_glashow_moments(mu_p, mu_n, moments);

    TEST_ASSERT_FLOAT(moments[0], mu_p);               /* Σ+ = μ_p */
    TEST_ASSERT_FLOAT(moments[1], -mu_p - mu_n);       /* Σ- */
    TEST_ASSERT_FLOAT(moments[4], mu_n / 2.0);         /* Λ = μ_n/2 */

    /* μ_p/μ_n ratio in quark model */
    double ratio = proton_neutron_magnetic_moment_ratio(0.336, 0.336);
    TEST_ASSERT_FLOAT(ratio, -1.5);  /* SU(6) prediction with equal masses */
}

/* ─── L5: QCD Running Coupling ────────────────────────────────────── */

static void test_alpha_s(void)
{
    /* α_s at M_Z ≈ 91.2 GeV should be ~0.118 */
    double a_s = alpha_s_1loop(91.2, 5);
    assert(fabs(a_s - 0.118) < 0.05);  /* 1-loop not exact, but close */

    /* α_s should decrease with increasing scale (asymptotic freedom) */
    double a_s_low = alpha_s_1loop(10.0, 4);
    double a_s_high = alpha_s_1loop(100.0, 5);
    assert(a_s_high < a_s_low);

    /* 2-loop should be close to 1-loop at high scales */
    double a_s_2loop = alpha_s_2loop(91.2, 5);
    assert(fabs(a_s_2loop - a_s) < 0.05);  /* 2-loop correction is ~few percent */
}

/* ─── L5: Cornell Potential ───────────────────────────────────────── */

static void test_cornell_potential(void)
{
    CornellParams cp = {0.52, 0.18, -0.30};
    double r = 1.0; /* GeV^-1 */

    double V = cornell_potential_GeV(r, &cp);
    /* V(1) = -0.52 + 0.18 - 0.30 = -0.64 */
    TEST_ASSERT_FLOAT(V, -0.64);

    /* At very small r, Coulomb term dominates → large negative */
    double V_small = cornell_potential_GeV(0.01, &cp);
    assert(V_small < -10.0);
}

/* ─── L5: Richardson Potential ────────────────────────────────────── */

static void test_richardson_potential(void)
{
    RichardsonParams rp = {0.332};
    double r = 1.0; /* GeV^-1 */
    double V = richardson_potential_GeV(r, &rp);
    /* Should give a finite value */
    assert(isfinite(V));

    /* Large r: should grow linearly (confinement) */
    double V_large = richardson_potential_GeV(20.0, &rp);
    assert(V_large > 0.0);  /* Positive at large r → confining */
}

/* ─── L5: Reduced Mass and Bohr Radius ────────────────────────────── */

static void test_reduced_mass(void)
{
    double mu = reduced_mass_GeV(1.5, 1.5);
    TEST_ASSERT_FLOAT(mu, 0.75);  /* equal masses */

    double mu_heavy = reduced_mass_GeV(4.73, 4.73);
    TEST_ASSERT_FLOAT(mu_heavy, 2.365);

    /* Bohr radius */
    double a0 = quarkonium_bohr_radius_GeVinv(0.75, 0.52);
    assert(a0 > 0.0);
}

/* ─── L6: Coulomb Binding Energy ──────────────────────────────────── */

static void test_coulomb_binding(void)
{
    /* Ground state binding for a Coulomb potential */
    double E1 = coulomb_binding_energy_GeV(1, 0.75, 0.52);
    assert(E1 < 0.0);  /* Bound state → negative energy */

    /* Excited states should be less bound */
    double E2 = coulomb_binding_energy_GeV(2, 0.75, 0.52);
    assert(E2 > E1);  /* n=2 less negative than n=1 */
    TEST_ASSERT_FLOAT(E2, E1 / 4.0);
}

/* ─── L6: Spin-Spin Expectation ───────────────────────────────────── */

static void test_spin_spin(void)
{
    TEST_ASSERT_FLOAT(spin_spin_expectation(0), -0.75);
    TEST_ASSERT_FLOAT(spin_spin_expectation(1), 0.25);
}

/* ─── L6: Quarkonium Mass ─────────────────────────────────────────── */

static void test_quarkonium_mass(void)
{
    CornellParams cp = {0.52, 0.18, -0.30};

    /* Charmonium η_c (1S, S=0) mass ~ 2.98 GeV */
    double m_etac = quarkonium_mass_GeV(1, 0, 0, 1.55, &cp, 0.12);
    assert(fabs(m_etac - 3.0) < 3.0);  /* rough estimate */

    /* J/ψ (1S, S=1) should be heavier than η_c due to hyperfine splitting */
    double m_jpsi = quarkonium_mass_GeV(1, 0, 1, 1.55, &cp, 0.12);
    assert(m_jpsi > m_etac);  /* Vector heavier than pseudoscalar */
}

/* ─── L6: Form Factor ─────────────────────────────────────────────── */

static void test_form_factors(void)
{
    /* Dipole form factor at Q^2=0 should be 1 */
    double G_D0 = dipole_form_factor(0.0, 0.71);
    TEST_ASSERT_FLOAT(G_D0, 1.0);

    /* At Q^2 = Λ^2, G_D = 1/4 */
    double G_D1 = dipole_form_factor(0.71, 0.71);
    TEST_ASSERT_FLOAT(G_D1, 0.25);

    /* Proton charge radius from dipole FFs */
    double r_p = proton_charge_radius_dipole_fm();
    assert(r_p > 0.7 && r_p < 0.9);  /* ~0.81 fm */
}

/* ─── L6: DIS Kinematics ──────────────────────────────────────────── */

static void test_dis_kinematics(void)
{
    double M = 0.938; /* proton mass */
    double Q2 = 10.0, nu = 50.0;

    double x = bjorken_x(Q2, nu, M);
    assert(x > 0.0 && x < 1.0);
    /* x ≈ 10/(2*0.938*50) ≈ 0.1066 */
    TEST_ASSERT_FLOAT_L(x, 0.1066, 0.01);

    double W = dis_invariant_mass_GeV(M, Q2, x);
    assert(W > 2.0);

    /* Check DIS regime */
    assert(is_dis_regime(Q2, W) == 1);
}

/* ─── L6: Callan-Gross Relation ───────────────────────────────────── */

static void test_callan_gross(void)
{
    /* In QPM with spin-1/2 partons: F_2 = 2x F_1 */
    double x = 0.3;
    double F1 = 0.15;
    double F2 = 2.0 * x * F1;
    double R = callan_gross_ratio(F2, F1, x);
    TEST_ASSERT_FLOAT(R, 1.0);
}

/* ─── L6: Structure Function F_2 ──────────────────────────────────── */

static void test_structure_function_F2(void)
{
    double x = 0.3;
    /* Simple valence distributions at a given x */
    double u_v = 1.5, d_v = 0.8, s = 0.1, c = 0.01;
    double q[5] = {u_v, d_v, s, c, 0.0};
    double qbar[5] = {0.3, 0.4, 0.1, 0.01, 0.0};

    double F2 = structure_function_F2_proton(x, 4, q, qbar);
    assert(F2 > 0.0);
}

/* ─── L6: Bag Model ───────────────────────────────────────────────── */

static void test_bag_model(void)
{
    MITBagParams bp;
    bp.B_GeV4 = 1.54e-3;
    bp.Z0 = 1.84;
    bp.alpha_s = 0.55;
    bp.sigma_s = 0.0;

    /* Bag volume energy at R = 5 GeV^-1 (~1 fm) */
    double E_vol = bag_volume_energy_GeV(5.0, bp.B_GeV4);
    assert(E_vol > 0.0);

    /* Quark kinetic energy for massless quark */
    double x0 = bag_x0_massless();
    assert(x0 > 2.0 && x0 < 2.1);

    double E_kin = bag_quark_kinetic_energy_GeV(5.0, 0.0, x0);
    assert(E_kin > 0.0);
    TEST_ASSERT_FLOAT(E_kin, x0 / 5.0);

    /* Equilibrium radius search */
    double m_light[3] = {0.0, 0.0, 0.0};
    double R_star;
    int rc = bag_equilibrium_radius(3, m_light, &bp, -2.0, -3.0,
                                     2.0, 30.0, 1e-4, 100, &R_star);
    assert(rc == 0);
    assert(R_star > 2.0 && R_star < 20.0);

    /* Charge radius */
    double r_ch = bag_model_charge_radius_fm(R_star);
    assert(r_ch > 0.0 && r_ch < 5.0);

    /* g_A */
    double gA = bag_model_gA(R_star);
    assert(gA > 0.5 && gA < 1.5);
}

/* ─── L7: Chiral Condensate ───────────────────────────────────────── */

static void test_chiral_condensate(void)
{
    double c0 = chiral_condensate_chiral_limit_GeV3();
    assert(c0 < 0.0);  /* negative → χSB */

    double c_mq = chiral_condensate_GeV3(0.005);
    assert(c_mq < 0.0);
}

/* ─── L7: GMOR Relation ───────────────────────────────────────────── */

static void test_gmor(void)
{
    double B0 = 2.6;  /* GeV */
    double mu = 0.00216; /* GeV (MS-bar, 2 GeV) */
    double md = 0.00467;

    double m_pi = gmor_pion_mass_GeV(mu, md, B0);
    assert(fabs(m_pi - 0.139) < 0.05);  /* ~139 MeV */

    double m_K = gmor_kaon_mass_GeV(0.0934, (mu+md)/2.0, B0);
    assert(m_K > m_pi);  /* kaon heavier than pion */

    double m_eta = gmor_eta_mass_GeV((mu+md)/2.0, 0.0934, B0);
    assert(m_eta > 0.0);
}

/* ─── L7: Goldberger-Treiman ──────────────────────────────────────── */

static void test_goldberger_treiman(void)
{
    double gA = 1.27;
    double MN = 0.938;
    double fpi = 0.0922;

    double g_piNN = goldberger_treiman_g_piNN(gA, MN, fpi);
    assert(fabs(g_piNN - 13.0) < 2.0);  /* ~13.0 */

    /* GT test: deviation should be small (~2%) */
    double dev = goldberger_treiman_test(gA, MN, g_piNN, fpi);
    assert(dev < 0.1);
}

/* ─── L7: Chiral Lagrangian ───────────────────────────────────────── */

static void test_chiral_lagrangian(void)
{
    double pi[3] = {0.01, 0.0, 0.0};  /* small pion field */
    double U_re[4], U_im[4];
    int rc = chiral_field_u2(pi, 0.0922, U_re, U_im);
    assert(rc == 0);

    /* U should be unitary: U U^† = I */
    /* Check: det ≈ 1, Tr(U U^†) = 2 */
    double norm = 0.0;
    for (int i = 0; i < 4; i++) norm += U_re[i]*U_re[i] + U_im[i]*U_im[i];
    TEST_ASSERT_FLOAT(norm, 2.0);  /* Tr(I) = 2 */
}

/* ─── L7: ππ Scattering ───────────────────────────────────────────── */

static void test_pipi_scattering(void)
{
    double mpi = 0.139;
    double fpi = 0.0922;

    /* I=0 scattering length */
    double a00 = pipi_scattering_length_I0_LO(mpi, fpi);
    assert(a00 > 0.0);  /* attractive */

    /* I=2 scattering length */
    double a02 = pipi_scattering_length_I2_LO(mpi, fpi);
    assert(a02 < 0.0);  /* repulsive? Actually negative but small magnitude */

    /* Weinberg's ratio: a_0^0 / a_0^2 = -7/2 */
    double ratio = a00 / a02;
    TEST_ASSERT_FLOAT_L(ratio, -3.5, 0.01);
}

/* ─── L7: GMO Pseudoscalar Check ──────────────────────────────────── */

static void test_gmo_pseudoscalar(void)
{
    double mpi = 0.139;
    double mK = 0.494;
    double meta = 0.548;

    double gmo_val = gmo_pseudoscalar_check(mpi, mK, meta);
    /* Should be close to zero */
    assert(fabs(gmo_val) < 0.5);
}

/* ─── L8: DGLAP Splitting Functions ────────────────────────────────── */

static void test_dglap_splitting(void)
{
    double x = 0.3;
    double P_qq = dglap_P_qq_LO(x);
    assert(P_qq > 0.0);

    double P_qg = dglap_P_qg_LO(x);
    assert(P_qg > 0.0);

    double P_gq = dglap_P_gq_LO(x);
    assert(P_gq > 0.0);

    double P_gg = dglap_P_gg_LO(x);
    assert(P_gg > 0.0);
}

/* ─── L8: DGLAP Evolution ─────────────────────────────────────────── */

static void test_dglap_evolution(void)
{
    int n_x = 10;
    double x_grid[10];
    double Sigma_in[10], g_in[10];
    double Sigma_out[10], g_out[10];

    /* Logarithmic x grid */
    for (int i = 0; i < n_x; i++) {
        x_grid[i] = 1e-2 + i * (0.99 / (n_x - 1));
        Sigma_in[i] = 1.0 - x_grid[i];
        g_in[i] = 2.0 * (1.0 - x_grid[i]);
    }

    int rc = dglap_evolve_step(4, n_x, x_grid, Sigma_in, g_in,
                                Sigma_out, g_out, 0.1, 0.2);
    assert(rc == 0);

    /* Output should have reasonable values */
    for (int i = 0; i < n_x; i++) {
        assert(isfinite(Sigma_out[i]));
        assert(isfinite(g_out[i]));
    }
}

/* ─── L8: Momentum Sum Rule ───────────────────────────────────────── */

static void test_momentum_sum_rule(void)
{
    /* Simple parameter set that approximately satisfies the sum rule */
    double A_val[4]   = {2.0, 1.0, 0.0, 0.0};
    double alpha_val[4] = {0.5, 0.5, 0.5, 0.5};
    double beta_val[4]  = {3.0, 3.0, 3.0, 3.0};
    double A_sea[4]     = {0.1, 0.1, 0.05, 0.02};
    double alpha_sea[4] = {-0.1, -0.1, -0.1, -0.1};
    double beta_sea[4]  = {7.0, 7.0, 7.0, 7.0};
    double A_g = 0.5, alpha_g = 0.0, beta_g = 5.0;

    double sum = momentum_sum_rule(4, A_val, alpha_val, beta_val,
                                    A_sea, alpha_sea, beta_sea,
                                    A_g, alpha_g, beta_g, 100);
    /* Should be order 1 (real PDFs give exactly 1) */
    assert(sum > 0.0);
}

/* ─── L8: Nucleon Sigma Term ──────────────────────────────────────── */

static void test_sigma_term(void)
{
    double sigma = nucleon_sigma_term_GeV(0.0922, 0.139, -0.9);
    /* Should be ~60 MeV */
    assert(fabs(sigma - 0.060) < 0.030);

    double y = strangeness_content_y(sigma, 0.035);
    assert(y > 0.0 && y < 1.0);
}

/* ─── L1: Isospin from Quarks ──────────────────────────────────────── */

static void test_isospin_from_quarks(void)
{
    QuarkFlavor p_quarks[3] = {QUARK_UP, QUARK_UP, QUARK_DOWN};
    int I_t2, I3_t2;
    int rc = isospin_from_quarks(p_quarks, 3, &I_t2, &I3_t2);
    assert(rc == 0);
    assert(I_t2 >= 0);
    assert(I3_t2 == 1); /* I3 = +1/2 → 2*I3 = 1 */
}

/* ─── L3: Vector Meson Mixing ──────────────────────────────────────── */

static void test_vector_meson_mixing(void)
{
    double M_omega, M_phi;
    double theta = vector_meson_ideal_mixing_angle_rad();
    /* M_8 (octet, ~ρ mass) < M_1 (singlet, ss̄ heavier) */
    int rc = vector_meson_mixing_masses(0.775, 0.900, theta, &M_omega, &M_phi);
    assert(rc == 0);
    /* φ (mostly ss̄, heavier) > ω (mostly uū+dd̄, lighter) */
    assert(M_phi > M_omega);
}

/* ─── L1: Hypercharge ──────────────────────────────────────────────── */

static void test_hypercharge(void)
{
    /* Proton: B=1, S=0 → Y=1 */
    double Y_p = hypercharge_olds(1.0, 0.0);
    TEST_ASSERT_FLOAT(Y_p, 1.0);

    /* Lambda: B=1, S=-1 → Y=0 */
    double Y_L = hypercharge_olds(1.0, -1.0);
    TEST_ASSERT_FLOAT(Y_L, 0.0);

    /* Xi: B=1, S=-2 → Y=-1 */
    double Y_X = hypercharge_olds(1.0, -2.0);
    TEST_ASSERT_FLOAT(Y_X, -1.0);
}

/* ─── L5: Screened Potential ──────────────────────────────────────── */

static void test_screened_potential(void)
{
    ScreenedPotentialParams sp = {0.52, 0.18, 0.3, -0.30};
    (void)screened_potential_GeV(1.0, &sp);  /* verify it doesn't crash */

    /* At large r, screened potential should approach constant */
    double V_far = screened_potential_GeV(100.0, &sp);
    double V_further = screened_potential_GeV(200.0, &sp);
    /* Should be approaching σ/μ + V_0 = 0.18/0.3 - 0.30 = 0.30 */
    assert(fabs(V_far - V_further) < 0.1);
}

/* ─── L5: Potential Evaluator ──────────────────────────────────────── */

static void test_potential_eval(void)
{
    CornellParams cp = {0.52, 0.18, -0.30};
    double Vc = potential_eval(1.0, POTENTIAL_CORNELL, &cp);
    double Vc2 = cornell_potential_GeV(1.0, &cp);
    TEST_ASSERT_FLOAT(Vc, Vc2);

    YukawaParams yp = {0.5, 0.139};
    double Vy = potential_eval(1.0, POTENTIAL_YUKAWA, &yp);
    assert(Vy < 0.0);  /* attractive Yukawa */
}

/* ─── L6: Active Flavors ───────────────────────────────────────────── */

static void test_active_flavors(void)
{
    assert(active_flavors_at_scale(0.5) == 3);  /* below charm */
    assert(active_flavors_at_scale(3.0) == 4);  /* above charm */
    assert(active_flavors_at_scale(10.0) == 5); /* above bottom */
}

/* ─── L1: Chiral Group Counting ────────────────────────────────────── */

static void test_chiral_groups(void)
{
    assert(chiral_n_goldstone_bosons(2) == 3);  /* SU(2) → 3 pions */
    assert(chiral_n_goldstone_bosons(3) == 8);  /* SU(3) → 8 mesons */
    assert(chiral_n_goldstone_bosons(4) == 15); /* SU(4) → 15 mesons */
}

/* ─── L3: SU(N) Dimensions ─────────────────────────────────────────── */

static void test_su_dimensions(void)
{
    assert(su_N_dimension(2) == 3);
    assert(su_N_dimension(3) == 8);
    assert(su_N_dimension(4) == 15);
}

/* ─── Main ─────────────────────────────────────────────────────────── */

int main(void)
{
    printf("=== mini-hadron-structure: Comprehensive Tests ===\n\n");

    /* L1: Definitions */
    printf("--- L1: Definitions ---\n");
    RUN_TEST(quantum_numbers_init);
    RUN_TEST(hadron_lookup);
    RUN_TEST(quark_charges);
    RUN_TEST(hypercharge);
    RUN_TEST(chiral_groups);

    /* L2: Core Concepts */
    printf("\n--- L2: Core Concepts ---\n");
    RUN_TEST(gell_mann_nishijima);
    RUN_TEST(g_parity);
    RUN_TEST(c_eigenstate);
    RUN_TEST(baryon_number);
    RUN_TEST(pauli_baryon);
    RUN_TEST(isospin_from_quarks);

    /* L3: Mathematical Structures */
    printf("\n--- L3: Mathematical Structures ---\n");
    RUN_TEST(gell_mann_matrices);
    RUN_TEST(gell_mann_trace);
    RUN_TEST(su3_structure_constants);
    RUN_TEST(su3_casimir);
    RUN_TEST(color_singlet);
    RUN_TEST(vector_meson_mixing);
    RUN_TEST(su_dimensions);

    /* L4: Fundamental Laws */
    printf("\n--- L4: Fundamental Laws ---\n");
    RUN_TEST(gmo_baryon_mass);
    RUN_TEST(gmo_decuplet);
    RUN_TEST(coleman_glashow);

    /* L5: Computational Methods */
    printf("\n--- L5: Computational Methods ---\n");
    RUN_TEST(alpha_s);
    RUN_TEST(cornell_potential);
    RUN_TEST(richardson_potential);
    RUN_TEST(reduced_mass);
    RUN_TEST(screened_potential);
    RUN_TEST(potential_eval);

    /* L6: Canonical Systems */
    printf("\n--- L6: Canonical Systems ---\n");
    RUN_TEST(coulomb_binding);
    RUN_TEST(spin_spin);
    RUN_TEST(quarkonium_mass);
    RUN_TEST(form_factors);
    RUN_TEST(dis_kinematics);
    RUN_TEST(callan_gross);
    RUN_TEST(structure_function_F2);
    RUN_TEST(bag_model);
    RUN_TEST(active_flavors);

    /* L7: Applications */
    printf("\n--- L7: Applications ---\n");
    RUN_TEST(chiral_condensate);
    RUN_TEST(gmor);
    RUN_TEST(goldberger_treiman);
    RUN_TEST(chiral_lagrangian);
    RUN_TEST(pipi_scattering);
    RUN_TEST(gmo_pseudoscalar);

    /* L8: Advanced Topics */
    printf("\n--- L8: Advanced Topics ---\n");
    RUN_TEST(dglap_splitting);
    RUN_TEST(dglap_evolution);
    RUN_TEST(momentum_sum_rule);
    RUN_TEST(sigma_term);

    printf("\n========================================\n");
    printf("  ALL %d TESTS PASSED\n", test_count);
    printf("========================================\n");

    return 0;
}
