/**
 * fission.c -- Fission Physics Implementation
 *
 * Implements nuclear fission energy release, neutron yield,
 * cross section database, and fission product distribution.
 *
 * Knowledge Levels:
 *   L1: Nuclide cross section database, energy constants
 *   L2: Fission chain reaction fundamentals, neutron yield
 *   L3: Watt fission spectrum (continuous probability distribution)
 *   L4: Energy partitioning theorem, macroscopic cross section relations
 *
 * Reference:
 *   MIT 22.101, Todreas & Kazimi, Ch. 1-2
 *   ENDF/B-VIII.0 evaluated nuclear data library
 *   Watt (1952), "Energy Spectrum of Neutrons from Thermal Fission", Phys. Rev. 87, 1037
 *   James (1969), "Energy Released in Fission", J. Nucl. Energy 23, 517
 */

#include "nuclear_energy.h"
#include "fission.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>

/* ================================================================
 * L1: Nuclide Microscopic Cross Section Database
 *
 * Thermal (0.0253 eV) cross sections from ENDF/B-VIII evaluated data.
 * All cross sections in barns (1 barn = 1e-24 cm^2).
 *
 * sigma_a    = total absorption = sigma_f + sigma_gamma
 * sigma_f    = fission cross section
 * sigma_gamma = radiative capture cross section
 * sigma_s    = elastic scattering cross section
 * nu_bar     = average neutrons per fission
 * atomic_mass = mass number (A)
 *
 * The database covers:
 *   Fissile:  U-235, U-233, Pu-239, Pu-241
 *   Fertile:  U-238, Pu-240
 *   Poisons:  Xe-135 (sigma_a = 2.65e6 b!), Sm-149
 *   Moderator/Coolant: H-1, O-16
 *   Control:  B-10 (sigma_a = 3835 b)
 *   Structure: Zr-90, Fe-56
 * ================================================================ */

static const NuclideMicroscopicCS nuclide_db[] = {
    {"U-235",  680.9,  585.1,  95.8,   14.0,   2.4367, 235},
    {"U-238",    2.68,   0.0,   2.68,   9.38,   0.0,    238},
    {"Pu-239", 1011.3,  747.4, 263.9,    7.8,   2.8736, 239},
    {"Pu-240",  289.5,    0.056, 289.4,  1.6,   2.939, 240},
    {"Pu-241", 1377.0, 1011.0, 366.0,   11.0,   2.934, 241},
    {"Xe-135", 2.65e6,  0.0, 2.65e6,   3.92,    0.0,    135},
    {"Sm-149", 4.01e4,  0.0, 4.01e4,   3.57,    0.0,    149},
    {"H-1",      0.332,  0.0,   0.332, 20.47,   0.0,     1},
    {"O-16",     0.00019,0.0, 1.9e-4,  3.76,    0.0,    16},
    {"B-10",   3835.0,   0.0, 3835.0,   2.23,    0.0,    10},
    {"Zr-90",    0.185,  0.0,   0.185,  6.40,    0.0,    90},
    {"Fe-56",    2.59,   0.0,   2.59,  11.22,    0.0,    56},
    {"U-233",  575.0,   531.1,  43.9,   12.6,    2.4968, 233},
};
#define NUCLIDE_COUNT (sizeof(nuclide_db)/sizeof(nuclide_db[0]))

/* ---------- Molar masses [g/mol] for fissile isotopes ---------- */

static double molar_mass_fissile(const char *isotope) {
    if      (strcmp(isotope, "U-235") == 0) return 235.0439;
    else if (strcmp(isotope, "Pu-239")== 0) return 239.0522;
    else if (strcmp(isotope, "U-233") == 0) return 233.0396;
    else if (strcmp(isotope, "Pu-241")== 0) return 241.0569;
    else return 235.0439; /* default U-235 */
}

/* ================================================================
 * L2: Fission Energy Release
 *
 * Theorem (Energy-Fission Relationship):
 *   For a nuclear reactor at steady thermal power P [W],
 *   the fission rate N' [fissions/s] is:
 *     N' = P / E_f
 *   where E_f = energy released per fission [J].
 *
 *   The fissile mass consumption rate [g/s] is:
 *     dm/dt = N' * M / N_A
 *   where M = molar mass [g/mol], N_A = 6.02214076e23 mol^-1.
 *
 *   Numerical verification for a 3000 MWth PWR:
 *     E_f(U-235) = 200 MeV = 3.204e-11 J
 *     N' = 3.0e9 / 3.204e-11 = 9.36e19 fissions/s
 *     dm/dt = 9.36e19 * 235.04 / 6.022e23 = 3.65e1 mg/s = 3.15 kg/day
 * ================================================================ */

double fission_energy_per_fission_mev(const char *isotope) {
    if (!isotope) return 200.0;
    if      (strcmp(isotope, "U-235") == 0) return 200.0;
    else if (strcmp(isotope, "Pu-239")== 0) return 210.0;
    else if (strcmp(isotope, "U-233") == 0) return 198.5;
    else if (strcmp(isotope, "Pu-241")== 0) return 212.0;
    else return 200.0;
}

double fission_energy_per_fission_joules(const char *isotope) {
    return fission_energy_per_fission_mev(isotope) * NE_MEV_TO_J;
}

double fissions_per_second_from_power(double power_watts, const char *isotope) {
    double e_per_fission = fission_energy_per_fission_joules(isotope);
    if (e_per_fission <= 0.0) return 0.0;
    return power_watts / e_per_fission;
}

double fissile_consumption_rate(double power_watts, const char *isotope) {
    double n_fissions = fissions_per_second_from_power(power_watts, isotope);
    double mm = molar_mass_fissile(isotope);
    return n_fissions * mm / NE_NAVOGADRO;
}

double total_fissions_from_burnup(double burnup_MWd_per_kg,
                                   double heavy_metal_mass_kg) {
    double total_energy_MWd = burnup_MWd_per_kg * heavy_metal_mass_kg;
    /* 1 MWd = 1e6 W * 86400 s = 8.64e10 J */
    double total_energy_J = total_energy_MWd * 8.64e10;
    double e_per_fission = 200.0 * NE_MEV_TO_J;
    if (e_per_fission <= 0.0) return 0.0;
    return total_energy_J / e_per_fission;
}

/* ================================================================
 * L2: Neutron Yield -- nu_bar
 *
 * Theorem (Neutron Economy Condition):
 *   For a self-sustaining chain reaction, the effective multiplication
 *   factor k_eff must equal 1. Since k_eff = nu_bar * P_FNL * P_TNL *
 *   (usable fissions per absorption), nu_bar must exceed unity by
 *   enough to compensate for leakage and parasitic absorption.
 *
 *   nu_bar increases approximately linearly with incident neutron
 *   energy: nu(E) = nu_thermal + C * (E - 0.0253 eV)
 *   where C ~ 0.1-0.15 MeV^-1 for fissile isotopes.
 *
 *   Thermal (0.0253 eV) values from ENDF/B-VIII:
 *     U-235: 2.4367,  Pu-239: 2.8736,  U-233: 2.4968
 * ================================================================ */

double nu_bar(const char *isotope) {
    if (!isotope) return 2.4367;
    if      (strcmp(isotope, "U-235") == 0) return 2.4367;
    else if (strcmp(isotope, "Pu-239")== 0) return 2.8736;
    else if (strcmp(isotope, "U-233") == 0) return 2.4968;
    else if (strcmp(isotope, "Pu-241")== 0) return 2.934;
    else {
        const NuclideMicroscopicCS *nc = lookup_nuclide(isotope);
        if (nc) return nc->nu_bar;
        return 2.4367;
    }
}

/* ================================================================
 * L3: Watt Fission Spectrum
 *
 * Theorem (Watt Spectrum, 1952):
 *   The energy distribution of prompt neutrons from thermal
 *   neutron-induced fission of U-235 follows the Watt spectrum:
 *
 *     chi(E) = C * exp(-E/a) * sinh(sqrt(b * E))
 *
 *   with parameters a = 0.965 MeV, b = 2.29 MeV^-1.
 *
 *   The expectation value (average energy) is:
 *     <E> = integral_0^inf E * chi(E) dE = a + a^2 * b / 2
 *         = 0.965 + 0.965^2 * 2.29 / 2
 *         = 1.98 MeV
 *
 *   This spectrum peaks at approximately 0.75 MeV and extends
 *   up to ~10 MeV, with less than 1% of neutrons above 10 MeV.
 *
 * Reference: Watt, B.E. (1952), Phys. Rev. 87, 1037-1041
 * ================================================================ */

double watt_fission_spectrum(double energy_mev) {
    if (energy_mev <= 0.0) return 0.0;
    const double a = 0.965;   /* MeV, characteristic energy */
    const double b = 2.29;    /* MeV^-1, shape parameter */
    double sinh_arg = sqrt(b * energy_mev);
    if (sinh_arg > 100.0) sinh_arg = 100.0; /* prevent overflow */
    return 0.453 * exp(-energy_mev / a) * sinh(sinh_arg);
}

double average_prompt_neutron_energy(const char *isotope) {
    if (!isotope) return 1.98;
    if (strcmp(isotope, "U-235") == 0 || strcmp(isotope, "Pu-239") == 0)
        return 1.98;
    if (strcmp(isotope, "Pu-241") == 0) return 2.05;
    return 1.98;
}

/* ================================================================
 * L1: Cross Section Database Queries
 *
 * Provides O(1) lookup of microscopic nuclear data for
 * 13 nuclides commonly encountered in LWR analysis.
 * ================================================================ */

const NuclideMicroscopicCS *lookup_nuclide(const char *name) {
    if (!name) return NULL;
    size_t i;
    for (i = 0; i < NUCLIDE_COUNT; i++) {
        if (strcmp(nuclide_db[i].isotope, name) == 0)
            return &nuclide_db[i];
    }
    return NULL;
}

int nuclide_database_count(void) {
    return (int)NUCLIDE_COUNT;
}

const NuclideMicroscopicCS *nuclide_database_get(int index) {
    if (index < 0 || index >= (int)NUCLIDE_COUNT) return NULL;
    return &nuclide_db[index];
}

/**
 * Theorem (Macroscopic Cross Section):
 *   Sigma [cm^-1] = N [atoms/cm^3] * sigma [cm^2]
 *
 *   This converts the microscopic probability of interaction
 *   (per target nucleus) to the macroscopic probability per
 *   unit path length, which directly enters the neutron
 *   transport equation.
 */
double macroscopic_xs(double atom_density, double micro_cs_barn) {
    return atom_density * micro_cs_barn * 1.0e-24;
}

/**
 * Theorem (Atom Density from Mass Density):
 *   N = rho * N_A / M
 *
 *   where rho = mass density [g/cm^3],
 *         N_A = Avogadro constant [mol^-1],
 *         M   = molar mass [g/mol].
 *
 *   Example: UO2 at 95% theoretical density (10.97 g/cm^3),
 *   M_UO2 = 270.03 g/mol:
 *     N_U = 10.97 * 6.022e23 / 270.03 = 2.447e22 atoms/cm^3
 */
double atom_density_from_mass(double density_g_per_cm3,
                               double molar_mass_g_per_mol) {
    if (molar_mass_g_per_mol <= 0.0) return 0.0;
    return density_g_per_cm3 * NE_NAVOGADRO / molar_mass_g_per_mol;
}

/* ================================================================
 * L2: Fission Product Yields
 *
 * Theorem (Double-Humped Mass Distribution):
 *   Low-energy (thermal) fission of U-235 produces an asymmetric
 *   mass distribution with two peaks:
 *     - Light fragment peak at A ~ 95 (e.g., Sr-90, Zr-95)
 *     - Heavy fragment peak at A ~ 138 (e.g., Xe-138, Ba-140)
 *   Symmetric fission (A ~ 118) is suppressed by ~600x compared
 *   to the peak yields.
 *
 *   The distribution is approximated as a sum of two Gaussians.
 *   Total yield integrates to ~200% (2 fragments per fission).
 *
 * Reference: Wahl (1988), At. Data Nucl. Data Tables 39, 1
 * ================================================================ */

double fission_product_yield(int mass_number) {
    if (mass_number < 72 || mass_number > 160) return 0.0;
    double mu1 = 95.0, sigma1 = 6.0, amp1 = 6.5;
    double mu2 = 138.0, sigma2 = 6.5, amp2 = 6.5;
    double y1 = amp1 * exp(-0.5 * pow((mass_number - mu1) / sigma1, 2.0));
    double y2 = amp2 * exp(-0.5 * pow((mass_number - mu2) / sigma2, 2.0));
    return y1 + y2;
}

/* ================================================================
 * L4: Energy Partitioning in Fission
 *
 * Theorem (Fission Energy Balance):
 *   The ~200 MeV released per U-235 fission is distributed as:
 *
 *   Component                            Energy [MeV]  Recoverable?
 *   -----------------------------------  ------------  -----------
 *   [0] Fission fragment kinetic energy  168.2         Yes
 *   [1] Prompt neutron kinetic energy      4.8         Yes
 *   [2] Prompt gamma rays                  7.5         Yes
 *   [3] Beta decay of fission products     7.0         Yes (delayed)
 *   [4] Gamma decay of fission products    6.5         Yes (delayed)
 *   [5] Neutrinos from beta decay          9.6         No
 *   -----------------------------------  ------------  -----------
 *   Total                                203.6         193.0 recoverable
 *
 *   The neutrino energy (~4.7% of total) escapes the reactor
 *   and is lost. Recoverable energy = 193.0 MeV = 3.09e-11 J.
 *
 *   Decay heat after shutdown comes from components [3] and [4],
 *   which are released gradually according to fission product
 *   half-lives.
 *
 * Reference: James (1969), J. Nucl. Energy 23, 517-536
 * ================================================================ */

void fission_energy_partition(const char *isotope,
                               double energy_partition[6]) {
    if (!energy_partition) return;
    if (!isotope || strcmp(isotope, "U-235") == 0) {
        energy_partition[0] = 168.2; /* fragment kinetic */
        energy_partition[1] =   4.8; /* prompt neutrons */
        energy_partition[2] =   7.5; /* prompt gamma */
        energy_partition[3] =   7.0; /* delayed beta */
        energy_partition[4] =   6.5; /* delayed gamma */
        energy_partition[5] =   9.6; /* neutrinos */
    } else if (strcmp(isotope, "Pu-239") == 0) {
        energy_partition[0] = 175.0;
        energy_partition[1] =   5.8;
        energy_partition[2] =   7.0;
        energy_partition[3] =   6.5;
        energy_partition[4] =   6.0;
        energy_partition[5] =   9.7;
    } else if (strcmp(isotope, "U-233") == 0) {
        energy_partition[0] = 166.0;
        energy_partition[1] =   4.9;
        energy_partition[2] =   7.2;
        energy_partition[3] =   6.8;
        energy_partition[4] =   6.2;
        energy_partition[5] =   9.0;
    } else {
        /* Default: U-235 values */
        energy_partition[0] = 168.2;
        energy_partition[1] =   4.8;
        energy_partition[2] =   7.5;
        energy_partition[3] =   7.0;
        energy_partition[4] =   6.5;
        energy_partition[5] =   9.6;
    }
}

double fission_energy_recoverable(const char *isotope) {
    double ep[6];
    fission_energy_partition(isotope, ep);
    return ep[0] + ep[1] + ep[2] + ep[3] + ep[4];
}
