/* test_potential.c — tests for heavy-ion internuclear potentials */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "heavy_ion_potential.h"

static int tests_run = 0, tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond, msg) do { \
    if (!(cond)) { printf("FAIL: %s\n", msg); return; } \
} while(0)

static void test_woods_saxon_form_factor(void) {
    TEST("woods_saxon_form_factor");
    CHECK(fabs(woods_saxon_form_factor(5.0, 5.0, 0.5) - 0.5) < 0.01, "f(R)=0.5");
    CHECK(woods_saxon_form_factor(3.0, 5.0, 0.5) > 0.95, "f(R-4a)≈1");
    CHECK(woods_saxon_form_factor(7.0, 5.0, 0.5) < 0.05, "f(R+4a)≈0");
    PASS();
}

static void test_woods_saxon_potential(void) {
    TEST("woods_saxon_potential_MeV");
    /* V_WS = -V0 * f(r,R,a); at r=R, V = -V0/2 */
    double V = woods_saxon_potential_MeV(5.0, 50.0, 5.0, 0.5);
    CHECK(fabs(V + 25.0) < 0.1, "V(R) = -V0/2 = -25 MeV");
    CHECK(V < 0.0, "nuclear potential is attractive");
    PASS();
}

static void test_woods_saxon_surface(void) {
    TEST("woods_saxon_surface_form_factor");
    double g = woods_saxon_surface_form_factor(5.0, 5.0, 0.5);
    CHECK(fabs(g - 1.0) < 0.01, "peak value = 1 at r=R");
    double g_off = woods_saxon_surface_form_factor(7.0, 5.0, 0.5);
    CHECK(g_off < 0.1, "small far from surface");
    PASS();
}

static void test_coulomb_point(void) {
    TEST("coulomb_potential_point_MeV");
    /* Ca(Z=20)+U(Z=92) at r=13 fm: V ≈ 20*92*1.44/13 ≈ 204 MeV */
    double V = coulomb_potential_point_MeV(20, 92, 13.0);
    CHECK(fabs(V - 203.6) < 0.5, "Ca+U point Coulomb at 13 fm");
    PASS();
}

static void test_coulomb_sphere(void) {
    TEST("coulomb_potential_sphere_MeV");
    double V_out = coulomb_potential_sphere_MeV(20, 92, 15.0, 12.0);
    double V_pt = coulomb_potential_point_MeV(20, 92, 15.0);
    CHECK(fabs(V_out - V_pt) < 0.01, "outside → point Coulomb");
    /* Inside sphere at same r: V_sphere(r) < V_point(r) for same r */
    double V_in_sph = coulomb_potential_sphere_MeV(20, 92, 6.0, 12.0);
    double V_in_pt = coulomb_potential_point_MeV(20, 92, 6.0);
    CHECK(V_in_sph < V_in_pt, "inside sphere: V_sphere < V_point at same r");
    PASS();
}

static void test_proximity_phi(void) {
    TEST("proximity_function_phi");
    CHECK(proximity_function_phi(0.0) < 0.0, "Φ(0) negative (attractive)");
    CHECK(proximity_function_phi(3.0) < 0.0, "Φ(3) still attractive");
    CHECK(proximity_function_phi(3.0) > proximity_function_phi(0.0), "Φ increases with ζ");
    PASS();
}

static void test_surface_energy_coefficient(void) {
    TEST("surface_energy_coefficient_MeV_per_fm2");
    /* Symmetric N=Z: I=0, γ = γ₀ = 0.9517 */
    double gamma1 = surface_energy_coefficient_MeV_per_fm2(50, 50);
    CHECK(fabs(gamma1 - 0.9517) < 0.01, "N=Z → γ₀");
    /* Asymmetric: γ decreases */
    double gamma2 = surface_energy_coefficient_MeV_per_fm2(50, 82);
    CHECK(gamma2 < gamma1, "asymmetric → reduced γ");
    PASS();
}

static void test_bass_potential_80(void) {
    TEST("bass_potential_80_MeV");
    /* At large separation, the potential should be very small */
    double V = bass_potential_80_MeV(20.0, 5.0, 7.0);
    CHECK(fabs(V) < 1.0, "far away → potential vanishes");
    PASS();
}

static void test_proximity_potential(void) {
    TEST("proximity_potential_77_MeV");
    double V = proximity_potential_77_MeV(15.0, 5.0, 7.0, 1.0, 0.9517);
    CHECK(V < 0.0, "proximity potential attractive near touching");
    PASS();
}

static void test_christensen_winther(void) {
    TEST("christensen_winther_potential_MeV");
    double V = christensen_winther_potential_MeV(12.0, 5.0, 7.0, 0.63);
    CHECK(V < 0.0, "CW potential attractive");
    PASS();
}

static void test_hill_wheeler_transmission(void) {
    TEST("hill_wheeler_transmission");
    CHECK(hill_wheeler_transmission(200.0, 200.0, 4.0) == 0.5, "T(V_B)=0.5");
    CHECK(hill_wheeler_transmission(210.0, 200.0, 4.0) > 0.9, "above barrier");
    CHECK(hill_wheeler_transmission(190.0, 200.0, 4.0) < 0.1, "below barrier");
    PASS();
}

static void test_barrier_distribution(void) {
    TEST("barrier_distribution_gaussian");
    double D = barrier_distribution_gaussian(200.0, 200.0, 3.0);
    CHECK(D > 0.0, "normalized positive");
    CHECK(D > barrier_distribution_gaussian(205.0, 200.0, 3.0), "peak at V₀");
    PASS();
}

static void test_fermi_density(void) {
    TEST("fermi_density_fm3");
    double rho = fermi_density_fm3(5.0, 0.16, 5.0, 0.5);
    CHECK(fabs(rho - 0.08) < 0.01, "ρ(R) = ρ₀/2");
    PASS();
}

static void test_m3y_interaction(void) {
    TEST("m3y_nn_interaction_MeV");
    double v1 = m3y_nn_interaction_MeV(1.0);
    double v2 = m3y_nn_interaction_MeV(3.0);
    CHECK(fabs(v1) > fabs(v2), "interaction decreases with distance");
    PASS();
}

int main(void) {
    printf("=== test_potential: Heavy-Ion Potentials ===\n");
    test_woods_saxon_form_factor();
    test_woods_saxon_potential();
    test_woods_saxon_surface();
    test_coulomb_point();
    test_coulomb_sphere();
    test_proximity_phi();
    test_surface_energy_coefficient();
    test_bass_potential_80();
    test_proximity_potential();
    test_christensen_winther();
    test_hill_wheeler_transmission();
    test_barrier_distribution();
    test_fermi_density();
    test_m3y_interaction();
    printf("Results: %d/%d passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
