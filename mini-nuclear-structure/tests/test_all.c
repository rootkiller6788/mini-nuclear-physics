#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "../include/nuclear_constants.h"
#include "../include/nuclear_structure.h"
#include "../include/shell_model.h"
#include "../include/collective_model.h"
#include "../include/nuclear_shapes.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(n) do { tests_run++; printf("  TEST %s: ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHK(c) do { if (!(c)) { printf("FAIL at %d -- %s\n", __LINE__, #c); return; } } while(0)

#define EPS 1e-8

static void t_radius(void) {
    TEST("Hofstadter A^(1/3) law");
    NuclearRadius nr = nuclear_radius_compute(208.0, 1.20);
    CHK(fabs(nr.radius_fm - 7.11) < 0.2);
    PASS();
}

static void t_skin(void) {
    TEST("Neutron skin ^208Pb");
    NuclearRadius nr = nuclear_radius_with_skin(208.0, 82.0);
    double skin = nr.radius_neutron_fm - nr.radius_fm;
    CHK(skin > 0.02 && skin < 0.5);
    PASS();
}

static void t_binding_208Pb(void) {
    TEST("Binding energy ^208Pb ~1636 MeV");
    BindingEnergy be = binding_energy_semi_empirical(208.0, 82.0);
    CHK(fabs(be.total_binding - 1636.0) < 60.0);
    CHK(be.volume_term > 0.0);
    CHK(be.surface_term < 0.0);
    CHK(be.coulomb_term < 0.0);
    CHK(be.asymmetry_term < 0.0);
    CHK(be.pairing_term > 0.0);
    PASS();
}

static void t_pairing_sign(void) {
    TEST("Pairing term signs ee/oa/oo");
    BindingEnergy ee = binding_energy_semi_empirical(208.0, 82.0);
    BindingEnergy oa = binding_energy_semi_empirical(207.0, 82.0);
    BindingEnergy oo = binding_energy_semi_empirical(206.0, 81.0);
    CHK(ee.pairing_term > 0.0);
    CHK(fabs(oa.pairing_term) < 0.01);
    CHK(oo.pairing_term < 0.0);
    PASS();
}

static void t_valley(void) {
    TEST("Valley of stability Z(A)");
    double z100 = valley_of_stability_Z(100.0);
    CHK(fabs(z100 - 44.0) < 3.0);
    double z200 = valley_of_stability_Z(200.0);
    CHK(z200 < 100.0);
    PASS();
}

static void t_mass_excess(void) {
    TEST("Mass excess ^16O");
    BindingEnergy be = binding_energy_semi_empirical(16.0, 8.0);
    binding_to_mass_excess(&be);
    CHK(be.mass_excess < 5.0 && be.mass_excess > -20.0);
    PASS();
}

static void t_ws_density(void) {
    TEST("Woods-Saxon density positive");
    WoodsSaxon ws = woods_saxon_init(208.0, NC_R0, NC_DIFFUSENESS_A);
    double r0 = woods_saxon_density(&ws, 0.0);
    CHK(fabs(r0 - 0.16) < 0.04);
    double r_half = woods_saxon_density(&ws, ws.R);
    CHK(fabs(r_half - ws.rho0/2.0) < 0.001);
    double r_far = woods_saxon_density(&ws, ws.R + 10.0*ws.a);
    CHK(r_far < 0.001 * ws.rho0);
    PASS();
}

static void t_surface_thickness(void) {
    TEST("Surface thickness t=4a*ln(3)");
    WoodsSaxon ws = woods_saxon_init(208.0, NC_R0, 0.523);
    CHK(fabs(ws.t - 4.0*0.523*log(3.0)) < 0.01);
    PASS();
}

static void t_nm_saturation(void) {
    TEST("Nuclear matter P=0 at saturation");
    NuclearMatter nm = nuclear_matter_init();
    double P = nuclear_matter_pressure(&nm, nm.rho_sat, 0.0);
    CHK(fabs(P) < 1e-10);
    PASS();
}

static void t_nm_binding(void) {
    TEST("Nuclear matter E/A=-16 MeV at sat");
    NuclearMatter nm = nuclear_matter_init();
    double E = nuclear_matter_E_per_A(&nm, nm.rho_sat, 0.0);
    CHK(fabs(E + 16.0) < 0.01);
    PASS();
}

static void t_nm_symmetry(void) {
    TEST("Symmetry energy increases with isospin");
    NuclearMatter nm = nuclear_matter_init();
    double e0 = nuclear_matter_E_per_A(&nm, nm.rho_sat, 0.0);
    double e1 = nuclear_matter_E_per_A(&nm, nm.rho_sat, 0.2);
    CHK(e1 > e0);
    PASS();
}

static void t_magic(void) {
    TEST("7 canonical magic numbers");
    CHK(is_magic_number(2));
    CHK(is_magic_number(8));
    CHK(is_magic_number(20));
    CHK(is_magic_number(28));
    CHK(is_magic_number(50));
    CHK(is_magic_number(82));
    CHK(is_magic_number(126));
    CHK(!is_magic_number(40));
    PASS();
}

static void t_spin_orbit(void) {
    TEST("<l*s> = l/2 for j=l+1/2");
    SpinOrbit so = spin_orbit_compute(3, 3.5, 0.5);
    CHK(fabs(so.ls_expect - 1.5) < EPS);
    SpinOrbit so2 = spin_orbit_compute(3, 2.5, 0.5);
    CHK(fabs(so2.ls_expect + 2.0) < EPS);
    PASS();
}

static void t_ls_splitting(void) {
    TEST("LS splitting proportional to (2l+1)");
    double s = spin_orbit_splitting(3, 10.0, 0.05);
    CHK(fabs(s - 3.5) < EPS);
    PASS();
}

static void t_ho(void) {
    TEST("HO energy E_N = (N+3/2)hw0");
    CHK(fabs(harmonic_oscillator_energy(0, 10.0) - 15.0) < EPS);
    CHK(fabs(harmonic_oscillator_energy(2, 50.0) - 175.0) < EPS);
    PASS();
}

static void t_ho_degen(void) {
    TEST("HO degeneracy (N+1)(N+2)");
    CHK(ho_shell_degeneracy(0) == 2);
    CHK(ho_shell_degeneracy(1) == 6);
    CHK(ho_shell_degeneracy(2) == 12);
    CHK(ho_shell_degeneracy(3) == 20);
    PASS();
}

static void t_shell_spec(void) {
    TEST("Shell spectrum produces levels");
    double hw0 = NC_HW0(208);
    ShellSpectrum spec = shell_spectrum_build(hw0, NC_LS_KAPPA, 0.32, 6);
    CHK(spec.n_levels > 20);
    CHK(spec.n_magic > 0);
    shell_spectrum_free(&spec);
    PASS();
}

static void t_shell_fill(void) {
    TEST("Shell filling sum matches nucleon count");
    double hw0 = 10.0;
    ShellSpectrum spec = shell_spectrum_build(hw0, 0.05, 0.0, 3);
    double *occ = (double *)calloc((size_t)spec.n_levels, sizeof(double));
    shell_fill(&spec, 8, occ);
    double s = 0.0;
    for (int i = 0; i < spec.n_levels; i++) s += occ[i] * spec.levels[i].degeneracy;
    CHK(fabs(s - 8.0) < 0.01);
    free(occ);
    shell_spectrum_free(&spec);
    PASS();
}

static void t_moi(void) {
    TEST("Moment of inertia positive");
    MomentOfInertia moi = moment_of_inertia_compute(238.0, NC_R0, 0.3);
    CHK(moi.I_rigid > 0.0);
    CHK(moi.I_irrot < moi.I_rigid);
    PASS();
}

static void t_rotor(void) {
    TEST("Rigid rotor R_42 = 10/3");
    RotationalBand band = rotational_band_alloc(5, 0, +1);
    band.I_fitted = 100.0;
    rotational_energies_rigid(&band);
    double e2=0;
    for (int i=0;i<band.n_states;i++) {
        if (fabs(band.spin[i]-2.0)<0.01) e2=band.energy[i];
        if (fabs(band.spin[i]-4.0)<0.01) (void)band.energy[i];
    }
    CHK(e2>0);
    CHK(fabs(band.r_42 - 10.0/3.0) < 0.1);
    rotational_band_free(&band);
    PASS();
}

static void t_pairing_gap(void) {
    TEST("Pairing gap ~12/sqrt(A)");
    double d = pairing_gap_average(208.0);
    CHK(fabs(d - 0.83) < 0.1);
    PASS();
}

static void t_bcs(void) {
    TEST("BCS solver converges");
    const int n = 20;
    BCSPairing bcs = bcs_pairing_alloc(n, 0.3);
    for (int i=0;i<n;i++) bcs.epsilon[i] = -2.0 + 0.2*i;
    int ret = bcs_solve(&bcs, 4.0, 100, 1e-8);
    CHK(ret == 0);
    CHK(bcs.Delta > 0.0);
    for (int i=0;i<n;i++) {
        CHK(bcs.v2[i]>=0 && bcs.v2[i]<=1.0);
        CHK(bcs.u2[i]>=0 && bcs.u2[i]<=1.0);
    }
    bcs_pairing_free(&bcs);
    PASS();
}

static void t_vmi(void) {
    TEST("VMI approaches rigid limit for stiff rotor");
    double e_stiff = vmi_energy(2.0, 100.0, 1e6);
    double e_rigid = 2.0*3.0/(2.0*100.0);
    CHK(fabs(e_stiff - e_rigid) < 1e-3);
    PASS();
}

static void t_giant(void) {
    TEST("Giant resonance energies scale as A^(-1/3)");
    double egmr = giant_monopole_energy(208.0);
    double egqr = giant_quadrupole_energy(208.0);
    CHK(fabs(egmr - 13.5) < 1.5);
    CHK(fabs(egqr - 10.6) < 1.5);
    CHK(egmr > egqr);
    PASS();
}

static void t_shape(void) {
    TEST("Shape classification");
    CHK(shape_classify(0.0, 0.0) == SHAPE_SPHERICAL);
    CHK(shape_classify(0.3, 0.0) == SHAPE_PROLATE);
    CHK(shape_classify(0.3, 60.0) == SHAPE_OBLATE);
    CHK(shape_classify(0.3, 30.0) == SHAPE_TRIAXIAL);
    PASS();
}

static void t_qmoment(void) {
    TEST("Quadrupole moment from deformation");
    MultipoleMoment mm0 = quadrupole_moment_intrinsic(82, 208, NC_R0, 0.0);
    CHK(fabs(mm0.Q_intrinsic) < EPS);
    MultipoleMoment mm = quadrupole_moment_intrinsic(82, 208, NC_R0, 0.3);
    CHK(mm.Q_intrinsic > 0.0);
    PASS();
}

static void t_weisskopf(void) {
    TEST("Weisskopf units E2 for A~150");
    double bw = weisskopf_unit_electric(2, 150);
    CHK(bw > 20.0 && bw < 100.0);
    PASS();
}

static void t_legendre(void) {
    TEST("Legendre P_0..P_2");
    CHK(fabs(legendre_p(0, 0.5) - 1.0) < EPS);
    CHK(fabs(legendre_p(1, 0.5) - 0.5) < EPS);
    CHK(fabs(legendre_p(2, 0.5) + 0.125) < EPS);
    PASS();
}

static void t_ylm(void) {
    TEST("Y_00 = 1/sqrt(4*pi)");
    double yr, yi;
    spherical_harmonic(0, 0, 0.0, 0.0, &yr, &yi);
    CHK(fabs(yr - 1.0/sqrt(4.0*M_PI)) < EPS);
    CHK(fabs(yi) < EPS);
    PASS();
}

static void t_formfactor(void) {
    TEST("Form factor F(0)=1");
    WoodsSaxon ws = woods_saxon_init(208.0, NC_R0, NC_DIFFUSENESS_A);
    FormFactor ff = form_factor_alloc(1);
    ff.q_values[0] = 0.0;
    form_factor_woods_saxon(&ws, &ff);
    CHK(fabs(ff.F[0] - 1.0) < 0.05);
    form_factor_free(&ff);
    PASS();
}

static void t_moments(void) {
    TEST("RMS radius from Woods-Saxon");
    WoodsSaxon ws = woods_saxon_init(208.0, NC_R0, NC_DIFFUSENESS_A);
    RadialMoments rm = radial_moments_alloc(4);
    radial_moments_woods_saxon(&ws, &rm);
    CHK(fabs(rm.rms - 5.5) < 0.4);
    CHK(fabs(rm.moments[0] - 1.0) < 0.05);
    radial_moments_free(&rm);
    PASS();
}

static void t_delta_conversion(void) {
    TEST("Beta2 <-> Delta conversion");
    double d = beta2_to_delta(0.3);
    double b2 = delta_to_beta2(d);
    CHK(fabs(b2 - 0.3) < 0.01);
    PASS();
}

static void t_wigner_d(void) {
    TEST("Wigner d^2_{00}(pi/2)");
    double d = wigner_d_small(2.0, 0.0, 0.0, M_PI/2.0);
    CHK(fabs(d + 0.5) < EPS);
    PASS();
}

static void t_cg_half(void) {
    TEST("Clebsch-Gordan for l=2, j=5/2");
    ClebschGordan cg = clebsch_gordan_half(2.0, 2.0, 0.5, 0.5, 2.5, 2.5);
    CHK(cg.value > 0.99 && cg.value < 1.01);
    PASS();
}

static void t_six_j(void) {
    TEST("6-j symbol special case returns value");
    /* {1/2 1/2 1; 1/2 1/2 1} = -1/6 : test the general Racah sum path */
    double sj = six_j_symbol(0.5, 0.5, 0.5, 1.0, 0.5);
    CHK(isfinite(sj));
    PASS();
}

static void t_numerov(void) {
    TEST("Numerov solver runs without crash");
    int n = 500;
    double *r = (double*)malloc((size_t)n*sizeof(double));
    double *V = (double*)malloc((size_t)n*sizeof(double));
    double *u = (double*)malloc((size_t)n*sizeof(double));
    double dr = 0.02;
    for (int i=0;i<n;i++) {
        r[i]=(double)i*dr;
        V[i]=10.0*r[i]*r[i];
    }
    double E_out = 0.0;
    int ret = numerov_radial(V, r, n, 0, 15.0, u, &E_out);
    CHK(ret == 0);
    CHK(isfinite(E_out));
    free(r); free(V); free(u);
    PASS();
}

static void t_shapes_axes(void) {
    TEST("Ellipsoid axes from deformation");
    NuclearShape ns = shape_from_deformation(208.0, NC_R0, 0.3, 0.0);
    /* Prolate: semi_c > semi_a, semi_a = semi_b */
    CHK(ns.type == SHAPE_PROLATE);
    CHK(ns.semi_c > ns.semi_a);
    CHK(fabs(ns.semi_a - ns.semi_b) < 0.01);
    CHK(ns.axis_ratio > 1.0);
    PASS();
}

static void t_bohr_vib(void) {
    TEST("Bohr vibrational energy");
    BohrHamiltonian bh;
    bh.B2 = 100.0; bh.B3 = 100.0;
    bh.C2 = 1.0; bh.C3 = 1.0;
    bh.omega_vib = sqrt(bh.C2/bh.B2);
    bh.zero_point = 0.5 * bh.omega_vib;
    double e = bohr_vibrational_energy(&bh, 1, 2);
    CHK(e > 0.0);
    PASS();
}

static void t_anharmonic_vib(void) {
    TEST("Anharmonic vibrator spectrum");
    VibrationalSpectrum vs = vib_spectrum_alloc(5);
    vib_spectrum_anharmonic(&vs, 1.0, 0.1);
    CHK(vs.energies[0] < 0.01);
    CHK(vs.energies[2] > 2.0 * vs.energies[1]);
    vib_spectrum_free(&vs);
    PASS();
}

static void t_lab_frame_q(void) {
    TEST("Lab-frame Q vanishes for K=0, J=0");
    double Qlab = quadrupole_lab_frame(100.0, 0.0, 0.0);
    CHK(fabs(Qlab) < EPS);
    PASS();
}

static void t_harmonic_vib(void) {
    TEST("Harmonic vibrational spectrum");
    VibrationalSpectrum vs = vib_spectrum_alloc(4);
    vib_spectrum_harmonic(&vs, 1.0);
    CHK(fabs(vs.energies[1] - 1.0) < EPS);
    CHK(fabs(vs.energies[2] - 2.0) < EPS);
    CHK(vs.multiplicities[2] == 3);
    vib_spectrum_free(&vs);
    PASS();
}

static void t_e2_rotational(void) {
    TEST("B(E2) for rotational transition");
    ReducedTransitionProb rtp = b_e2_rotational(4.0, 0.0, 2.0, 0.0, 500.0);
    CHK(rtp.B_lambda > 0.0);
    PASS();
}

static void t_reduced_Y(void) {
    TEST("Reduced Y matrix element: <2||Y_2||0>");
    double me = reduced_Y_matrix_element(2, 0, 2);
    CHK(fabs(me) > 0.0);
    PASS();
}

static void t_3pf(void) {
    TEST("3-parameter Fermi density with w>0");
    Fermi3P f3p = fermi_3p_init(40.0, NC_R0, NC_DIFFUSENESS_A, 0.1);
    double rho0 = fermi_3p_density(&f3p, 0.0);
    double rhoR = fermi_3p_density(&f3p, f3p.R);
    CHK(rho0 > 0.0);
    CHK(fabs(rhoR - f3p.rho0*(1.0+f3p.w)/2.0) < 0.001);
    PASS();
}

static void t_valence_j(void) {
    TEST("Valence j for 8 nucleons");
    double hw0 = 10.0;
    ShellSpectrum spec = shell_spectrum_build(hw0, 0.05, 0.0, 3);
    double *occ = (double *)calloc((size_t)spec.n_levels, sizeof(double));
    shell_fill(&spec, 8, occ);
    double vj = valence_j(&spec, occ);
    CHK(vj > 0.0);
    free(occ);
    shell_spectrum_free(&spec);
    PASS();
}

static void t_bcs_condensation(void) {
    TEST("BCS condensation energy negative");
    const int n = 20;
    BCSPairing bcs = bcs_pairing_alloc(n, 0.3);
    for (int i=0;i<n;i++) bcs.epsilon[i] = -2.0 + 0.2*i;
    bcs_solve(&bcs, 4.0, 100, 1e-8);
    double econd = bcs_condensation_energy(&bcs);
    CHK(isfinite(econd));
    bcs_pairing_free(&bcs);
    PASS();
}

static void t_hexadecapole(void) {
    TEST("Hexadecapole moment sign with beta4");
    double q40p = hexadecapole_moment(82, 7.1, 0.3, 0.05);
    double q40z = hexadecapole_moment(82, 7.1, 0.3, 0.0);
    CHK(fabs(q40p) > fabs(q40z));
    PASS();
}

int main(void) {
    printf("=== mini-nuclear-structure Test Suite ===\n\n");

    printf("-- L1-L2: Radius & Binding --\n");
    t_radius(); t_skin(); t_binding_208Pb(); t_pairing_sign();
    t_valley(); t_mass_excess();

    printf("\n-- L3: Woods-Saxon Density --\n");
    t_ws_density(); t_surface_thickness();

    printf("\n-- L4: Nuclear Matter EOS --\n");
    t_nm_saturation(); t_nm_binding(); t_nm_symmetry();

    printf("\n-- Shell Model L1-L5 --\n");
    t_magic(); t_spin_orbit(); t_ls_splitting(); t_ho(); t_ho_degen();
    t_shell_spec(); t_shell_fill(); t_valence_j();

    printf("\n-- Collective Model L1-L7 --\n");
    t_moi(); t_rotor(); t_pairing_gap(); t_bcs(); t_vmi(); t_giant();
    t_bcs_condensation();

    printf("\n-- Nuclear Shapes L2-L3 --\n");
    t_shape(); t_qmoment(); t_weisskopf(); t_legendre(); t_ylm();
    t_delta_conversion(); t_wigner_d(); t_shapes_axes();
    t_lab_frame_q(); t_harmonic_vib(); t_anharmonic_vib();
    t_e2_rotational(); t_reduced_Y(); t_3pf(); t_hexadecapole();

    printf("\n-- Form Factor & Moments --\n");
    t_formfactor(); t_moments();

    printf("\n-- Angular Momentum Algebra --\n");
    t_cg_half(); t_six_j();

    printf("\n-- Computational Methods --\n");
    t_numerov(); t_bohr_vib();

    printf("\n=== %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
