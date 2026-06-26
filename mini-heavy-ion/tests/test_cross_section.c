/* test_cross_section.c — tests for heavy-ion cross sections */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "heavy_ion_cross_section.h"

static int tests_run = 0, tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond, msg) do { \
    if (!(cond)) { printf("FAIL: %s\n", msg); return; } \
} while(0)

static void test_rutherford_differential(void) {
    TEST("rutherford_differential_mb_per_sr");
    /* At θ=π/2 (90° CM), η=50, k_inv=0.02:
     * sin²(θ/2)=sin²(45°)=0.5
     * dσ/dΩ = (50*0.02/(2*0.5))² = (0.5/0.5)² = 1 fm²/sr = 10 mb/sr */
    double dsig = rutherford_differential_mb_per_sr(M_PI/2.0, 50.0, 0.02);
    CHECK(dsig > 1.0, "Rutherford cross section positive");
    CHECK(!isinf(dsig), "finite at 90°");
    PASS();
}

static void test_wong_fusion(void) {
    TEST("wong_fusion_cross_section_mb");
    /* At barrier: σ ≈ πR_B²·ħω/(4E)·ln(2) */
    double sig = wong_fusion_cross_section_mb(200.0, 200.0, 12.0, 4.0);
    CHECK(sig > 0.0, "fusion σ > 0 at barrier");
    CHECK(sig < 5000.0, "reasonable for heavy system");
    PASS();
}

static void test_wong_sub_barrier(void) {
    TEST("wong_sub_barrier_cross_section_mb");
    double sig_sub = wong_fusion_cross_section_mb(190.0, 200.0, 12.0, 4.0);
    double sig_at = wong_fusion_cross_section_mb(200.0, 200.0, 12.0, 4.0);
    CHECK(sig_sub < sig_at, "sub-barrier < at barrier");
    PASS();
}

static void test_wong_above_barrier(void) {
    TEST("wong_above_barrier_cross_section_mb");
    double sig = wong_above_barrier_cross_section_mb(250.0, 200.0, 12.0);
    CHECK(sig > 0.0, "above-barrier cross section positive");
    /* Classical geometric limit: ≈ πR²(1-V/E) */
    double expected = M_PI * 12.0 * 12.0 * (1.0 - 200.0/250.0) * 10.0;
    CHECK(fabs(sig - expected) < 50.0, "matches classical limit");
    PASS();
}

static void test_fusion_evaporation_cross_section(void) {
    TEST("fusion_evaporation_cross_section_mb");
    double sig = fusion_evaporation_cross_section_mb(1000.0, 0.5, 0.01);
    CHECK(sig == 5.0, "σ_ER = σ_cap·P_CN·P_surv = 1000*0.5*0.01 = 5");
    PASS();
}

static void test_survival_probability(void) {
    TEST("survival_probability_simple");
    double P = survival_probability_simple(30.0, 8.0, 25.0, 25.5);
    CHECK(P >= 0.0 && P <= 1.0, "probability in [0,1]");
    PASS();
}

static void test_glas_mosel(void) {
    TEST("glas_mosel_cross_section_mb");
    double sig = glas_mosel_cross_section_mb(200.0, 20, 92, 48.0, 238.0, 1.36);
    CHECK(sig > 0.0, "Glas-Mosel σ > 0 above barrier");
    PASS();
}

static void test_rutherford_integrated(void) {
    TEST("rutherford_integrated_angle_range_mb");
    /* Integration over a finite angular range gives finite result */
    double sig = rutherford_integrated_angle_range_mb(M_PI/6.0, M_PI/2.0, 50.0, 0.02);
    CHECK(sig > 0.0, "integrated Rutherford finite");
    CHECK(sig < 1e6, "reasonable magnitude");
    PASS();
}

static void test_wilczynski_angle(void) {
    TEST("wilczynski_deflection_angle_rad");
    double theta = wilczynski_deflection_angle_rad(100.0, 50.0, 80.0, 5.0);
    CHECK(theta > 0.0, "deflection angle positive");
    PASS();
}

static void test_deep_inelastic_cross_section(void) {
    TEST("deep_inelastic_cross_section_geometric_mb");
    /* σ_DI ≈ (π/k²)(L_graz² - L_crit²) */
    double sig = deep_inelastic_cross_section_geometric_mb(80.0, 120.0, 0.02);
    CHECK(sig > 0.0, "DI cross section positive");
    PASS();
}

static void test_total_reaction_cross_section(void) {
    TEST("total_reaction_cross_section_mb");
    double sig = total_reaction_cross_section_mb(200.0, 20, 92, 48.0, 238.0, 1.36);
    CHECK(sig > 0.0, "reaction cross section positive");
    PASS();
}

int main(void) {
    printf("=== test_cross_section: Cross Sections ===\n");
    test_rutherford_differential();
    test_wong_fusion();
    test_wong_sub_barrier();
    test_wong_above_barrier();
    test_fusion_evaporation_cross_section();
    test_survival_probability();
    test_glas_mosel();
    test_rutherford_integrated();
    test_wilczynski_angle();
    test_deep_inelastic_cross_section();
    test_total_reaction_cross_section();
    printf("Results: %d/%d passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
