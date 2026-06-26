/**
 * fission.h — Fission Physics
 *
 * L2: Nuclear fission chain reaction fundamentals
 * L4: Energy release, neutron yield, fission product distribution
 *
 * Reference: MIT 22.101, Todreas & Kazimi Ch. 1-2
 */

#ifndef NUCLEAR_FISSION_H
#define NUCLEAR_FISSION_H

#include "nuclear_energy.h"

/* ---------- Fission energy ---------- */

/** Energy released per fission of a given isotope.
 *  Returns energy in MeV. For U-235 this is ~200 MeV.
 *  The exact value depends on the fission product distribution.
 *  @param isotope  isotope identifier string ("U-235","Pu-239", etc.)
 *  @return         energy per fission [MeV]                                  */
double fission_energy_per_fission_mev(const char *isotope);

/** Energy released per fission in Joules.
 *  E_fission = 200 MeV * 1.602e-13 J/MeV = 3.204e-11 J (U-235)
 *  @param isotope  isotope identifier
 *  @return         energy per fission [J]                                    */
double fission_energy_per_fission_joules(const char *isotope);

/** Number of fissions per second needed for a given thermal power.
 *  N_fissions = P / E_fission
 *  @param power_watts    reactor thermal power [W]
 *  @param isotope        fissile isotope
 *  @return               fissions per second [1/s]                           */
double fissions_per_second_from_power(double power_watts, const char *isotope);

/** Mass of fissile material consumed per second.
 *  dm/dt = N_fissions * M / N_A  where M is molar mass [g/mol].
 *  @param power_watts    reactor thermal power [W]
 *  @param isotope        fissile isotope
 *  @return               mass consumption rate [g/s]                         */
double fissile_consumption_rate(double power_watts, const char *isotope);

/** Total fissions to achieve given burnup.
 *  N_f = BU * m_HM / E_fission where BU is burnup [MWd/kgHM].
 *  @param burnup_MWd_per_kg  burnup [MWd/kgHM]
 *  @param heavy_metal_mass_kg heavy metal mass [kg]
 *  @return                   total fissions                               */
double total_fissions_from_burnup(double burnup_MWd_per_kg,
                                   double heavy_metal_mass_kg);

/* ---------- Neutron yield ---------- */

/** Average neutrons per fission (nu-bar) for a given isotope.
 *  @param isotope  isotope identifier
 *  @return         nu-bar (neutrons per fission)                             */
double nu_bar(const char *isotope);

/** Prompt neutron energy spectrum: Watt fission spectrum.
 *  chi(E) = 0.453 * exp(-1.036E) * sinh(sqrt(2.29E))
 *  where E is in MeV. This is the probability density for a prompt
 *  fission neutron to be born with energy E.
 *  @param energy_mev  neutron energy [MeV]
 *  @return            chi(E) [1/MeV]                                        */
double watt_fission_spectrum(double energy_mev);

/** Average prompt fission neutron energy (Watt spectrum mean).
 *  For U-235 the average is ~1.98 MeV.
 *  @param isotope  fissile isotope
 *  @return         average prompt neutron energy [MeV]                       */
double average_prompt_neutron_energy(const char *isotope);

/* ---------- Cross section database ---------- */

/** Look up microscopic cross sections for a given nuclide.
 *  Returns a pointer to static data; NULL if nuclide not found.
 *  Database includes: U-235, U-238, Pu-239, Pu-240, Pu-241,
 *  Xe-135, Sm-149, H-1, O-16, B-10, Zr-90, Fe-56.
 *  @param name  nuclide name e.g. "U-235"
 *  @return      pointer to cross section struct or NULL                     */
const NuclideMicroscopicCS *lookup_nuclide(const char *name);

/** Number of nuclides in the built-in database.
 *  @return  count of nuclides available                                      */
int nuclide_database_count(void);

/** Get nuclide from database by index (0-based).
 *  @param index  database index
 *  @return       pointer or NULL if out of range                             */
const NuclideMicroscopicCS *nuclide_database_get(int index);

/** Compute macroscopic cross section = N * sigma.
 *  @param atom_density  number density [atoms/cm^3]
 *  @param micro_cs       microscopic cross section [barn]
 *  @return               macroscopic cross section [cm^-1]                   */
double macroscopic_xs(double atom_density, double micro_cs_barn);

/** Compute atom density from mass density and molar mass.
 *  N = rho * N_A / M
 *  @param density_g_per_cm3  mass density [g/cm^3]
 *  @param molar_mass_g_per_mol molar mass [g/mol]
 *  @return                    atom density [atoms/cm^3]                      */
double atom_density_from_mass(double density_g_per_cm3,
                               double molar_mass_g_per_mol);

/* ---------- Fission product yields ---------- */

/** Cumulative fission yield for a given fission product mass chain.
 *  Uses Gaussian approximation to the double-humped yield curve.
 *  @param mass_number  fission product mass number A (72 <= A <= 160)
 *  @return             cumulative yield [%]                                   */
double fission_product_yield(int mass_number);

/** Energy partitioning in fission: kinetic energy of fragments,
 *  prompt neutron energy, prompt gamma energy, beta and gamma from
 *  decay of fission products, neutrino energy.
 *  Fills array energy_partition[6] with values in MeV:
 *    [0]=fragment kinetic, [1]=prompt neutrons, [2]=prompt gammas,
 *    [3]=decay betas, [4]=decay gammas, [5]=neutrinos (lost)
 *  @param isotope  fissile isotope
 *  @param energy_partition  output array of length >= 6                     */
void fission_energy_partition(const char *isotope,
                               double energy_partition[6]);

/** Recoverable energy per fission (total minus neutrinos).
 *  @param isotope  fissile isotope
 *  @return         recoverable energy [MeV]                                  */
double fission_energy_recoverable(const char *isotope);

#endif /* NUCLEAR_FISSION_H */
