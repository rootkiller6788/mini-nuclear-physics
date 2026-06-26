/* test_structure.c — tests for nuclear structure in heavy-ion context */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "heavy_ion_structure.h"

static int tests_run = 0, tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond, msg) do { \
    if (!(cond)) { printf("FAIL: %s\n", msg); return; } \
} while(0)

static void test_binding_energy_BW(void) {
    TEST("binding_energy_BW_MeV");
    /* ²⁰⁸Pb: Z=82, N=126, A=208
     * Expected B ≈ 1636 MeV (~7.87 MeV/A) */
    double B = binding_energy_BW_MeV(208, 82, 15.75, 17.80, 0.711, 23.70, 11.18);
    CHECK(B > 1500.0 && B < 1800.0, "²⁰⁸Pb binding ~1636 MeV");
    double B_per_A = B / 208.0;
    CHECK(fabs(B_per_A - 7.87) < 1.0, "B/A ≈ 7.87 MeV");
    PASS();
}

static void test_liquid_drop_mass(void) {
    TEST("liquid_drop_mass_u");
    double M = liquid_drop_mass_u(208, 82, 15.75, 17.80, 0.711, 23.70, 11.18);
    CHECK(M > 207.0 && M < 209.0, "²⁰⁸Pb mass near 208 u");
    PASS();
}

static void test_fissility_parameter(void) {
    TEST("fissility_parameter");
    /* ²³⁸U: Z=92, A=238, Z²/A ≈ 35.6, crit ≈ 50 → x ≈ 0.71 */
    double x = fissility_parameter(92, 238, 0.711, 17.80);
    CHECK(x > 0.6 && x < 0.8, "²³⁸U fissility ~0.71");
    PASS();
}

static void test_fission_barrier_liquid_drop(void) {
    TEST("fission_barrier_liquid_drop_MeV");
    /* At x=0.6: B_f ≈ 0.83*(0.4)³ = 0.83*0.064 ≈ 0.053 */
    double B_f = fission_barrier_liquid_drop_MeV(0.6);
    CHECK(B_f > 0.0 && B_f < 0.1, "x=0.6 → B_f ≈ 0.053");
    /* At x=0.71 (very fissile): B_f = 0 (barrier vanished in LD) */
    B_f = fission_barrier_liquid_drop_MeV(0.71);
    CHECK(B_f == 0.0, "x>=0.7 → B_f = 0 (no LD barrier)");
    /* At x=0: B_f = 0.83*(1-0)^3 = 0.83 */
    B_f = fission_barrier_liquid_drop_MeV(0.0);
    CHECK(fabs(B_f - 0.83) < 0.01, "x=0 → B_f = 0.83");
    PASS();
}

static void test_fission_barrier_shell_corrected(void) {
    TEST("fission_barrier_shell_corrected_MeV");
    /* Shell corrections increase the barrier */
    double B_f_LD = 0.5;
    double B_f_tot = fission_barrier_shell_corrected_MeV(B_f_LD, -5.0, 0.0);
    CHECK(B_f_tot > B_f_LD, "shell ↑ → barrier ↑");
    CHECK(fabs(B_f_tot - 5.5) < 0.01, "B_f = B_f_LD - δE_gs = 0.5+5.0 = 5.5");
    PASS();
}

static void test_shell_correction(void) {
    TEST("shell_correction_Myers_Swiatecki_MeV");
    double dE = shell_correction_Myers_Swiatecki_MeV(82, 126);
    CHECK(dE < -5.0, "doubly-magic ²⁰⁸Pb: large negative shell correction");
    /* Mid-shell: Z=40, N=60 should have near-zero correction */
    double dE_mid = shell_correction_Myers_Swiatecki_MeV(40, 60);
    CHECK(fabs(dE_mid) < fabs(dE), "mid-shell correction smaller");
    PASS();
}

static void test_pairing_energy(void) {
    TEST("pairing_energy_MeV");
    CHECK(pairing_energy_MeV(82, 126, 1.0) > 0.0, "even-even: positive");
    CHECK(pairing_energy_MeV(82, 125, 1.0) == 0.0, "odd-A: zero");
    CHECK(pairing_energy_MeV(81, 125, 1.0) < 0.0, "odd-odd: negative");
    PASS();
}

static void test_is_superheavy_magic(void) {
    TEST("is_superheavy_magic");
    CHECK(is_superheavy_magic(114, 184) == 1, "Z=114 N=184 is doubly-magic");
    CHECK(is_superheavy_magic(120, 184) == 1, "Z=120 N=184 is doubly-magic");
    CHECK(is_superheavy_magic(126, 184) == 1, "Z=126 N=184 is doubly-magic");
    CHECK(is_superheavy_magic(114, 180) == 0, "not N=184");
    PASS();
}

static void test_island_of_stability_score(void) {
    TEST("island_of_stability_score");
    double s_magic = island_of_stability_score(114, 184);
    double s_off = island_of_stability_score(114, 170);
    CHECK(s_magic > s_off, "magic nucleus more stable");
    PASS();
}

static void test_neutron_skin_thickness(void) {
    TEST("neutron_skin_thickness_fm");
    /* ²⁰⁸Pb: N-Z=44, A=208, I≈0.21 → Δr ≈ 0.9*0.21+0.03 ≈ 0.22 fm */
    double dr = neutron_skin_thickness_fm(82, 126, 208.0);
    CHECK(dr > 0.1 && dr < 0.3, "Pb skin ~0.2 fm");
    /* Symmetric: skin ≈ 0 */
    double dr_sym = neutron_skin_thickness_fm(50, 50, 100.0);
    CHECK(fabs(dr_sym - 0.03) < 0.02, "symmetric → small skin");
    PASS();
}

static void test_separation_energies(void) {
    TEST("separation_energies");
    double Sn = neutron_separation_energy_MeV(208, 82, 15.75, 17.80, 0.711, 23.70, 11.18);
    CHECK(Sn > 0.0, "S_n > 0 for stable nucleus");
    double Sp = proton_separation_energy_MeV(208, 82, 15.75, 17.80, 0.711, 23.70, 11.18);
    CHECK(Sp > 0.0, "S_p > 0 for stable nucleus");
    PASS();
}

static void test_beta2_from_E2plus(void) {
    TEST("beta2_from_E2plus_MeV");
    /* ²³⁸U: E(2+) ≈ 0.045 MeV, A=238; scaling gives small beta2 */
    double b2 = beta2_from_E2plus_MeV(0.045, 238, 92);
    CHECK(b2 > 0.0, "beta2 positive for deformed nucleus");
    CHECK(b2 < 10.0, "beta2 bounded");
    PASS();
}

static void test_level_density(void) {
    TEST("level_density_fermi_gas_per_MeV");
    double rho = level_density_fermi_gas_per_MeV(30.0, 25.0);
    CHECK(rho > 1.0, "level density > 1 MeV⁻¹ at high E*");
    double rho_low = level_density_fermi_gas_per_MeV(1.0, 25.0);
    CHECK(rho_low < rho, "lower E* → fewer levels");
    PASS();
}

static void test_neutron_drip_line(void) {
    TEST("neutron_drip_line_estimate");
    int N_drip = neutron_drip_line_estimate(50);
    CHECK(N_drip > 50, "Sn Z=50: N_drip >> Z");
    CHECK(N_drip > 80, "Sn drip line beyond N=80");
    PASS();
}

int main(void) {
    printf("=== test_structure: Nuclear Structure for Heavy Ions ===\n");
    test_binding_energy_BW();
    test_liquid_drop_mass();
    test_fissility_parameter();
    test_fission_barrier_liquid_drop();
    test_fission_barrier_shell_corrected();
    test_shell_correction();
    test_pairing_energy();
    test_is_superheavy_magic();
    test_island_of_stability_score();
    test_neutron_skin_thickness();
    test_separation_energies();
    test_beta2_from_E2plus();
    test_level_density();
    test_neutron_drip_line();
    printf("Results: %d/%d passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
