/* test_core.c — tests for heavy-ion core definitions and kinematics */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "heavy_ion_core.h"

static int tests_run = 0, tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond, msg) do { \
    if (!(cond)) { printf("FAIL: %s\n", msg); return; } \
} while(0)

static void test_nuclear_radius(void) {
    TEST("nuclear_radius");
    double R = nuclear_radius(208.0, 1.2);
    CHECK(fabs(R - 1.2 * cbrt(208.0)) < 0.01, "R = r0 * A^{1/3}");
    /* 208^{1/3} ≈ 5.925 → R ≈ 7.11 fm */
    CHECK(fabs(R - 7.11) < 0.1, "Pb-208 radius ~7.11 fm");
    PASS();
}

static void test_touching_distance(void) {
    TEST("touching_distance");
    /* ⁴⁸Ca + ²³⁸U: A1^{1/3}≈3.63, A2^{1/3}≈6.20 */
    double R = touching_distance(48.0, 238.0, 1.36);
    double expected = 1.36 * (cbrt(48.0) + cbrt(238.0));
    CHECK(fabs(R - expected) < 0.01, "R_touch consistent");
    CHECK(R > 10.0 && R < 15.0, "reasonable for Ca+U (~13 fm)");
    PASS();
}

static void test_coulomb_barrier(void) {
    TEST("coulomb_barrier_MeV");
    /* ⁴⁸Ca (Z=20) + ²³⁸U (Z=92): V_C ≈ 20*92*1.44/13.3 ≈ 199 MeV */
    double V = coulomb_barrier_MeV(20, 92, 48.0, 238.0, 1.2);
    CHECK(V > 150.0 && V < 250.0, "reasonable Ca+U Coulomb barrier");
    CHECK(V > 0.0, "barrier positive");
    PASS();
}

static void test_reduced_mass(void) {
    TEST("reduced_mass_amu");
    double mu = reduced_mass_amu(48.0, 238.0);
    double expected = 48.0 * 238.0 / (48.0 + 238.0);
    CHECK(fabs(mu - expected) < 0.01, "μ = A1·A2/(A1+A2)");
    CHECK(mu > 30.0 && mu < 45.0, "Ca+U μ ≈ 40 u");
    PASS();
}

static void test_sommerfeld_parameter(void) {
    TEST("sommerfeld_parameter");
    /* η ≈ Z1·Z2/(137·β); for Ca+U at 200 MeV: η ≈ 129 */
    double eta = sommerfeld_parameter(20, 92, 200.0, 39.94);
    CHECK(eta > 50.0, "η >> 1 for heavy ions (classical)");
    CHECK(eta < 300.0, "η ≈ 129 for Ca+U at 200 MeV");
    PASS();
}

static void test_wave_number(void) {
    TEST("wave_number_cm");
    double k = wave_number_cm(200.0, 39.94);
    CHECK(k > 10.0, "k > 10 fm⁻¹ for Ca+U at barrier");
    CHECK(k < 100.0, "k reasonable");
    PASS();
}

static void test_grazing_angular_momentum(void) {
    TEST("grazing_angular_momentum");
    double L = grazing_angular_momentum(200.0, 39.94, 20, 92, 48.0, 238.0, 1.36);
    CHECK(L > 0.0, "L_graz positive for above-barrier energy");
    CHECK(L < 500.0, "L_graz not excessive");
    PASS();
}

static void test_distance_closest_approach(void) {
    TEST("distance_closest_approach");
    /* Pure Coulomb: r_min = η/k + √((η/k)²+b²) */
    double eta = 50.0, k_inv = 0.02;
    double r_min_headon = distance_closest_approach_fm(0.0, eta, k_inv);
    /* b=0: r_min = 2η/k = 2*50*0.02 = 2.0 fm */
    CHECK(fabs(r_min_headon - 2.0) < 0.01, "head-on: r_min = 2η/k");
    double r_min_off = distance_closest_approach_fm(1.0, eta, k_inv);
    CHECK(r_min_off > r_min_headon, "larger b → larger r_min");
    PASS();
}

static void test_rutherford_angle(void) {
    TEST("rutherford_angle_rad");
    /* b→0: θ→π (backscattering) */
    double theta = rutherford_angle_rad(1e-6, 50.0, 0.02);
    CHECK(theta > 2.0, "near head-on → large angle");
    /* b→∞: θ→0 */
    theta = rutherford_angle_rad(100.0, 50.0, 0.02);
    CHECK(theta < 0.5, "large b → small angle");
    PASS();
}

static void test_fusion_regime(void) {
    TEST("fusion_regime_classify");
    CHECK(fusion_regime_classify(180.0, 200.0) == HI_FUSION_SUB_BARRIER, "sub-barrier");
    CHECK(fusion_regime_classify(200.0, 200.0) == HI_FUSION_NEAR_BARRIER, "at barrier");
    CHECK(fusion_regime_classify(205.0, 200.0) == HI_FUSION_ABOVE_BARRIER, "above-barrier");
    PASS();
}

static void test_reaction_regime(void) {
    TEST("reaction_regime_classify");
    CHECK(reaction_regime_classify(2.0) == HI_REACTION_COULOMB_EXCITATION, "CoulEx");
    CHECK(reaction_regime_classify(5.0) == HI_REACTION_FUSION, "fusion regime");
    CHECK(reaction_regime_classify(30.0) == HI_REACTION_DEEP_INELASTIC, "DI");
    CHECK(reaction_regime_classify(100.0) == HI_REACTION_MULTIFRAGMENTATION, "multifrag");
    CHECK(reaction_regime_classify(500.0) == HI_REACTION_SPALLATION, "spallation");
    CHECK(reaction_regime_classify(2000.0) == HI_REACTION_RELATIVISTIC, "relativistic");
    PASS();
}

static void test_cm_energy_conversion(void) {
    TEST("cm_energy_from_lab_MeV");
    /* Non-relativistic: E_cm = A_targ/(A_proj+A_targ)*E_lab */
    double E_cm = cm_energy_from_lab_MeV(250.0, 48.0, 238.0);
    double expected = 238.0 / (48.0 + 238.0) * 250.0;
    CHECK(fabs(E_cm - expected) < 5.0, "CM energy conversion correct");
    PASS();
}

static void test_excitation_energy(void) {
    TEST("excitation_energy_MeV");
    double E_star = excitation_energy_MeV(200.0, -30.0);
    CHECK(E_star == 170.0, "E* = E_cm + Q_gg");
    PASS();
}

int main(void) {
    printf("=== test_core: Heavy-Ion Core Kinematics ===\n");
    test_nuclear_radius();
    test_touching_distance();
    test_coulomb_barrier();
    test_reduced_mass();
    test_sommerfeld_parameter();
    test_wave_number();
    test_grazing_angular_momentum();
    test_distance_closest_approach();
    test_rutherford_angle();
    test_fusion_regime();
    test_reaction_regime();
    test_cm_energy_conversion();
    test_excitation_energy();
    printf("Results: %d/%d passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
