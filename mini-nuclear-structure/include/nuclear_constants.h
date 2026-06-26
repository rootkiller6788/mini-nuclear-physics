/**
 * @file nuclear_constants.h
 * @brief Physical constants and semi-empirical parameters for nuclear physics
 *
 * References:
 * - Krane, "Introductory Nuclear Physics" (1988)
 * - IAEA Nuclear Data Tables
 * - NIST CODATA 2018
 *
 * All constants in SI units unless marked otherwise.
 * Nuclear energies commonly expressed in MeV (1 MeV = 1.602176634e-13 J).
 *
 * Course alignment:
 *   MIT 22.101 (Applied Nuclear Physics)
 *   MIT 22.02 (Intro to Applied Nuclear Physics)
 */

#ifndef NUCLEAR_CONSTANTS_H
#define NUCLEAR_CONSTANTS_H

/* M_PI for platforms without _USE_MATH_DEFINES (e.g. Windows MinGW) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Fundamental Physical Constants (SI) ─────────────────────────────── */

/** Planck constant divided by 2π [J·s] — NIST CODATA 2018 */
#define NC_HBAR          1.054571817e-34

/** Speed of light in vacuum [m/s] */
#define NC_C             2.99792458e8

/** Elementary charge [C] */
#define NC_E_CHARGE      1.602176634e-19

/** Vacuum permittivity [F/m] */
#define NC_EPSILON0      8.8541878128e-12

/** Vacuum permeability [N/A^2] */
#define NC_MU0           1.25663706212e-6

/** Nucleon mass (average of proton and neutron) [kg] */
#define NC_M_NUCLEON     1.67492749804e-27

/** Proton mass [kg] */
#define NC_M_PROTON      1.67262192369e-27

/** Neutron mass [kg] */
#define NC_M_NEUTRON     1.67492749804e-27

/** Electron mass [kg] */
#define NC_M_ELECTRON    9.1093837015e-31

/** Unified atomic mass unit [kg] */
#define NC_AMU           1.66053906660e-27

/** Fine-structure constant (dimensionless) */
#define NC_ALPHA         7.2973525693e-3

/** Boltzmann constant [J/K] */
#define NC_K_BOLTZMANN   1.380649e-23

/** GeV to Joules conversion factor */
#define NC_GEV_TO_J      1.602176634e-10

/* ─── Nuclear Units ───────────────────────────────────────────────────── */

/** 1 fm (femtometer) in meters — characteristic nuclear length scale */
#define NC_FM            1.0e-15

/** 1 barn in m^2 — nuclear cross-section unit */
#define NC_BARN          1.0e-28

/** 1 MeV in Joules */
#define NC_MEV_TO_J      1.602176634e-13

/** 1 MeV/c^2 in kg */
#define NC_MEVC2_TO_KG   1.782661921e-30

/* ─── Nuclear Radius Parameters ───────────────────────────────────────── */

/** Radius parameter r0 [fm] — from electron scattering experiments
 *  Empirical range: 1.20–1.25 fm
 *  Ref: Hofstadter, Rev. Mod. Phys. 28, 214 (1956) */
#define NC_R0            1.20

/** Radius parameter for neutron distribution [fm]
 *  Often slightly larger than proton r0 due to neutron skin */
#define NC_R0_NEUTRON    1.22

/** Surface diffuseness parameter [fm] — Woods-Saxon distribution
 *  Typical value from fits to elastic electron-nucleus scattering */
#define NC_DIFFUSENESS_A 0.523

/* ─── Bethe–Weizsäcker Semi-Empirical Mass Formula Coefficients ───────── */

/** Volume term coefficient a_v [MeV]
 *  Source: modern fit to AME2016 atomic mass evaluation */
#define NC_BW_AV         15.75

/** Surface term coefficient a_s [MeV]
 *  Accounts for reduced binding of surface nucleons */
#define NC_BW_AS         17.80

/** Coulomb term coefficient a_c [MeV]
 *  Electrostatic repulsion energy among Z protons */
#define NC_BW_AC         0.711

/** Asymmetry term coefficient a_a [MeV]
 *  Pauli exclusion principle energy cost for N≠Z */
#define NC_BW_AA         23.70

/** Pairing term coefficient a_p [MeV]
 *  Empirical pairing energy from even-odd staggering */
#define NC_BW_AP         11.18

/** Wigner term coefficient a_W [MeV] — for N≈Z nuclei
 *  Ref: Myers & Swiatecki, Ann. Phys. 55, 395 (1969) */
#define NC_BW_AW         12.0

/* ─── Shell Model Parameters ──────────────────────────────────────────── */

/** Harmonic oscillator energy ħω0 [MeV] — standard parametrization
 *  ħω0 = 41 · A^(-1/3)  [Blomqvist & Molinari, Nucl. Phys. A106, 345 (1968)] */
#define NC_HW0_COEFF     41.0

/** Spin-orbit coupling strength C [MeV] — Nilsson model parameter
 *  V_ls = -C · l · s / ħ^2    Typical C ≈ 2 · κ · ħω0 with κ ≈ 0.05–0.08 */
#define NC_LS_COEFF      0.44

/** Surface-peaked spin-orbit term strength (dimensionless)
 *  Ref: Bohr & Mottelson, Nuclear Structure vol. I (1969) */
#define NC_LS_KAPPA      0.0637

/* ─── Pairing Gap Parameters ──────────────────────────────────────────── */

/** Average pairing gap coefficient [MeV] — Δ ≈ 12/√A
 *  From even-odd mass differences systematics */
#define NC_DELTA_COEFF   12.0

/** BCS pairing strength G [MeV] — typical for mid-shell nuclei */
#define NC_G_PAIRING     0.175

/* ─── Deformation Parameters ──────────────────────────────────────────── */

/** Quadrupole deformation β2 typical range */
#define NC_BETA2_MAX     0.4

/** Hexadecapole deformation β4 typical range */
#define NC_BETA4_MAX     0.1

/** Moment of inertia rigid-body scale [MeV·fm^2] */
#define NC_MOI_SCALE     0.0138

/* ─── Reaction / Scattering ───────────────────────────────────────────── */

/** Nucleon-nucleon scattering length (singlet) [fm]
 *  From low-energy np scattering */
#define NC_SCAT_LEN_S    23.715

/** Effective range (singlet) [fm] */
#define NC_EFF_RANGE_S   2.73

/** π-meson (pion) mass [MeV/c^2] — Yukawa force mediator */
#define NC_PION_MASS_MEV 139.57039

/** Pion Compton wavelength [fm] — range of NN force */
#define NC_PION_LAMBDA   1.414

/* ─── Astrophysical Nuclear Constants ─────────────────────────────────── */

/** Gamow peak energy in stars — approximate [keV] */
#define NC_GAMOW_PEAK_DEFAULT 15.0

/** Solar core temperature [K] — T ~ 1.57×10^7 K ≈ 1.35 keV */
#define NC_SOLAR_CORE_TEMP 1.57e7

/* ─── Helper Macros ───────────────────────────────────────────────────── */

/** Convert MeV to SI energy (Joules) */
#define NC_MEV_TO_SI(e_mev)  ((e_mev) * NC_MEV_TO_J)

/** Convert fm to SI (meters) */
#define NC_FM_TO_SI(r_fm)    ((r_fm) * NC_FM)

/** Harmonic oscillator energy for mass number A [MeV] */
#define NC_HW0(A)            (NC_HW0_COEFF / cbrt((double)(A)))

/** Approximate pairing gap for mass number A [MeV] */
#define NC_DELTA_AVG(A)      (NC_DELTA_COEFF / sqrt((double)(A)))

/** Nuclear radius R = r0 * A^(1/3) [fm] */
#define NC_RADIUS_FM(A)      (NC_R0 * cbrt((double)(A)))

#endif /* NUCLEAR_CONSTANTS_H */
