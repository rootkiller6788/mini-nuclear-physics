#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "radioactivity.h"
#include "alpha_decay.h"
#include "beta_decay.h"
#include "gamma_decay.h"
#include "decay_chain.h"
#include "nuclear_medicine.h"
#include "radioactive_dating.h"

#define EPS 1.0e-10

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(n) do { printf("  TEST %s... ", n); } while(0)
#define CHECK(c,m) do { tests_run++; if(c) { tests_passed++; printf("PASS\n"); } else { printf("FAIL: %s\n", m); } } while(0)

/* L1: Definitions */
static void test_l1_definitions(void) {
    TEST("nuclide_create");
    Nuclide u = nuclide_create("U", 92, 238, 47308.0,
                                4.468e9 * 3.1536e7, DECAY_ALPHA, 90, 234);
    CHECK(u.Z == 92 && u.A == 238 && !u.is_stable, "U-238 not created");

    TEST("nuclide_accessors");
    double lam = nuclide_decay_constant(&u);
    CHECK(lam > 0.0 && lam < 1.0e-15, "lambda for U-238");
    double tau = nuclide_mean_lifetime(&u);
    CHECK(tau > 1.0e16, "mean lifetime large");

    TEST("nuclide_print stable");
    Nuclide pb = nuclide_create("Pb", 82, 206, -23800.0, -1.0, DECAY_STABLE, 0, 0);
    CHECK(pb.is_stable == 1, "Pb-206 stable");
}

/* L2: Core Concepts -- decay law */
static void test_l2_decay_law(void) {
    TEST("decay_law_N t1/2");
    double lam = 0.1;
    double t12 = log(2.0) / lam;
    double N = decay_law_N(1000.0, lam, t12);
    CHECK(fabs(N - 500.0) < EPS, "N(t1/2) = N0/2");

    TEST("fraction_remaining");
    CHECK(fabs(fraction_remaining(lam, t12) - 0.5) < EPS, "f(t1/2)=0.5");

    TEST("activity_from_mass");
    double A = activity_from_mass(1.0, 238.0, 4.468e9 * 3.1536e7);
    CHECK(A > 1.0e4 && A < 1.5e4, "U-238 ~12.4 kBq/g");

    TEST("unit_conversions");
    CHECK(fabs(bq_to_ci(3.7e10) - 1.0) < EPS, "Bq to Ci");
    CHECK(fabs(ci_to_bq(1.0) - 3.7e10) < 1.0e-4, "Ci to Bq");
}

/* L3: Poisson statistics */
static void test_l3_statistics(void) {
    TEST("poisson_normalization");
    double sum = 0.0;
    for (int k = 0; k <= 20; k++) sum += decay_poisson_prob(k, 5.0);
    CHECK(fabs(sum - 1.0) < 0.02, "Poisson sum ~1");

    TEST("count_uncertainty");
    CHECK(fabs(decay_count_uncertainty(100.0) - 10.0) < EPS, "sigma=sqrt(k)");

    TEST("expected_count");
    double mu = decay_expected_count(1e6, 0.1, 1.0);
    CHECK(mu > 0.0 && mu < 1e6, "mu in range");

    TEST("mixture_activity");
    double N0[] = {1e10, 1e10};
    double lam_arr[] = {0.1, 0.01};
    double Amix = mixture_activity(N0, lam_arr, 2, 0.0);
    CHECK(Amix > 0.0, "mixture A(0) > 0");
}

/* L4: Fundamental Laws */
static void test_l4_qvalues(void) {
    TEST("qvalue_beta_minus");
    CHECK(qvalue_beta_minus_keV(0.0, -1000.0) > 0.0, "Q(beta-) positive");

    TEST("qvalue_beta_plus");
    CHECK(qvalue_beta_plus_keV(5000.0, 3000.0) > 0.0, "Q(beta+) positive");

    TEST("qvalue_alpha");
    double Qa = qvalue_alpha_keV(47308.0, 40610.0);
    CHECK(Qa > 4000.0 && Qa < 5000.0, "U-238 Q-alpha ~4.27 MeV");

    TEST("branching_ratio");
    double t12_partial = partial_half_life(100.0, 0.5);
    CHECK(fabs(t12_partial - 200.0) < EPS, "partial t1/2");
}

static void test_l4_gamow(void) {
    TEST("gamow_factor_approx");
    double G = gamow_factor_approx(90, 238, 4.27);
    CHECK(G > 30.0 && G < 120.0, "U-238 Gamow factor");

    TEST("coulomb_barrier");
    double Vc = coulomb_barrier_MeV(90, nuclear_radius_standard_fm(238));
    CHECK(Vc > 0.0, "Coulomb barrier positive");
}

static void test_l4_bateman(void) {
    TEST("bateman_2member");
    double N2 = bateman_2member_N2(1e10, 0.0, 1e-10, 1e-6, 1e7);
    double N1 = 1e10 * exp(-1e-10 * 1e7);
    double ratio = N2 / N1;
    CHECK(fabs(ratio - 1e-10/1e-6) < 0.02, "secular eq N ratio");

    TEST("bateman_3member");
    double N3 = bateman_3member_N3(1e10, 1e-5, 1e-4, 1e-3, 100.0);
    CHECK(N3 >= 0.0, "N3 non-negative");
}

/* L5: Computational Methods */
static void test_l5_numerical(void) {
    TEST("fermi_integral_f");
    double f = fermi_integral_f(16, 1.71, 0, 101);
    CHECK(f > 1.0 && f < 10000.0, "Fermi integral for 32P");

    TEST("kurie_fit_endpoint");
    double E[] = {100.0, 200.0, 300.0, 400.0, 500.0};
    double K[] = {400.0, 300.0, 200.0, 100.0, 0.0};
    double Q, slope;
    double r2 = kurie_fit_endpoint(E, K, 5, &Q, &slope);
    CHECK(r2 > 0.9, "Kurie linear fit R^2");
}

/* L6: Canonical Systems */
static void test_l6_natural_chains(void) {
    TEST("U-238 series");
    DecayChain *c = uranium238_series();
    CHECK(c != NULL && c->length > 0, "chain created");

    TEST("chain lifetime");
    double tau = chain_total_mean_lifetime(c);
    CHECK(tau >= 0.0, "total mean lifetime");
    decay_chain_free(c);

    TEST("equilibrium_classify");
    EquilibriumType eq = equilibrium_classify(1e-18, 1e-6, 1e7);
    CHECK(eq == EQUILIBRIUM_SECULAR, "secular equilibrium detected");
}

/* L7: Applications */
static void test_l7_medical(void) {
    TEST("medical_isotope Tc-99m");
    const MedicalIsotope *mi = medical_isotope_by_index(0);
    CHECK(mi != NULL && mi->Z == 43, "Tc-99m in DB");

    TEST("medical_isotope_find");
    const MedicalIsotope *f18 = medical_isotope_find("F-18");
    CHECK(f18 != NULL && f18->mode == DECAY_BETA_PLUS, "F-18 found");

    TEST("tc99m_generator_peak");
    double tmax = tc99m_generator_peak_time_h();
    CHECK(tmax > 10.0 && tmax < 30.0, "peak ~23h");

    TEST("effective_half_life");
    double teff = effective_half_life_h(6.0, 12.0);
    CHECK(teff > 0.0 && teff < 6.0, "teff < min(tphys, tbiol)");
}

static void test_l7_dating(void) {
    TEST("radiocarbon modern");
    double age = radiocarbon_age_yr(1.0, 1);
    CHECK(fabs(age) < 0.01, "modern = age 0");

    TEST("radiocarbon 1 t1/2");
    age = radiocarbon_age_yr(0.5, 1);
    CHECK(fabs(age - 5730.0) < 10.0, "1 half-life age");

    TEST("upb_age");
    double age_u = upb_age_yr(1.0, 4.468e9);
    CHECK(age_u > 0.0, "U-Pb age positive");

    TEST("concordia");
    double a238, a235; int conc;
    concordia_ages(0.5, 0.3, &a238, &a235, &conc);
    CHECK(a238 > 0.0 && a235 > 0.0, "concordia ages positive");
}

/* L8: Advanced Topics */
static void test_l8_advanced(void) {
    TEST("hindrance_factor");
    CHECK(hindrance_factor(1e10, 1e6) > 1.0, "HF > 1");

    TEST("beta_spectrum_massive_nu");
    double spec = beta_spectrum_massive_nu(0.95, 1.0, 10.0, 0, 0);
    CHECK(spec >= 0.0, "massive nu spectrum");

    TEST("K-Ar age");
    double age_ka = k_ar_age_yr(0.001, 0.01);
    CHECK(age_ka > 0.0, "K-Ar age positive");

    TEST("Sargent rule");
    double lam2 = sargent_rule_lambda(1.0, 1e-5, 2.0);
    CHECK(lam2 > 1e-5, "Sargent Q^5 scaling");
}

int main(void) {
    printf("=== mini-radioactivity Test Suite ===\n\n");
    test_l1_definitions();
    test_l2_decay_law();
    test_l3_statistics();
    test_l4_qvalues();
    test_l4_gamow();
    test_l4_bateman();
    test_l5_numerical();
    test_l6_natural_chains();
    test_l7_medical();
    test_l7_dating();
    test_l8_advanced();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
