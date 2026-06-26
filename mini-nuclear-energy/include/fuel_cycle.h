/**
 * fuel_cycle.h — Nuclear Fuel Cycle Analysis
 *
 * L2: Fuel burnup, depletion, conversion, breeding
 * L4: Bateman equations for isotope transmutation
 * L5: Matrix exponential method for depletion, burnup integration
 * L6: PWR fuel cycle, xenon equilibrium, samarium poisoning
 *
 * Reference: Todreas & Kazimi, Nuclear Systems I, Ch. 2, 9
 *            Cacuci (2010), Handbook of Nuclear Engineering, Vol. 3
 */

#ifndef FUEL_CYCLE_H
#define FUEL_CYCLE_H

#include "nuclear_energy.h"

/* ---------- Burnup ---------- */

/** Burnup: energy extracted per unit mass of heavy metal.
 *  BU = P * t / m_HM   [MWd/kgHM]
 *  @param power_MWth     reactor thermal power [MW]
 *  @param time_days      irradiation time [days]
 *  @param mass_HM_kg     initial heavy metal mass [kg]
 *  @return               burnup [MWd/kgHM]                                     */
double burnup_calculate(double power_MWth, double time_days,
                         double mass_HM_kg);

/** Fuel mass required for target burnup and energy production.
 *  m_HM = P * t / BU_target
 *  @param power_MWth     thermal power [MW]
 *  @param time_days      irradiation time [days]
 *  @param burnup_target  target burnup [MWd/kgHM]
 *  @return               required heavy metal mass [kg]                        */
double fuel_mass_from_burnup(double power_MWth, double time_days,
                              double burnup_target);

/** Fission fraction: fraction of heavy metal atoms fissioned.
 *  F = BU * 1e3 / (E_fission_per_g * N_A / M) roughly
 *  More precisely: atoms fissioned / initial HM atoms.
 *  @param burnup       burnup [MWd/kgHM]
 *  @param molar_mass   average molar mass of fuel [g/mol]
 *  @return             fraction of HM fissioned [0 to ~0.15]                   */
double fission_fraction(double burnup, double molar_mass);

/* ---------- Fuel depletion (Bateman equations) ---------- */

/** Initialize a fresh fuel composition.
 *  Computes atom densities from enrichment and fuel density.
 *  @param enrichment         U-235 weight fraction (0.00711 natural to 0.05)
 *  @param fuel_density_gcc   fuel density [g/cm^3] (UO2 ~10.97)
 *  @return                   initialized FuelComposition                       */
FuelComposition fuel_init(double enrichment, double fuel_density_gcc);

/** Single-step fuel depletion using simplified Bateman equations.
 *  Depletes U-235, builds up Pu-239, Pu-240, Pu-241, and fission products.
 *  Uses analytical matrix exponential for the burnup chain:
 *    dN_U235/dt = -sigma_a_U235 * phi * N_U235
 *    dN_U238/dt = -sigma_a_U238 * phi * N_U238
 *    dN_Pu239/dt = sigma_c_U238 * phi * N_U238 - sigma_a_Pu239 * phi * N_Pu239
 *    dN_fp/dt = sigma_f_U235 * phi * N_U235 + sigma_f_Pu239 * phi * N_Pu239
 *
 *  @param fuel          fuel composition (modified in place)
 *  @param flux          average neutron flux [n/(cm^2*s)]
 *  @param delta_t       time step [s]
 *  @param burnup_out    accumulated burnup (incremented) [MWd/kgHM]            */
void fuel_depletion_step(FuelComposition *fuel, double flux,
                          double delta_t, double *burnup_out);

/** Full fuel depletion simulation over multiple time steps.
 *  @param fuel          initial fuel composition (modified to final state)
 *  @param flux          neutron flux [n/(cm^2*s)]
 *  @param total_time_s  total irradiation time [s]
 *  @param n_steps       number of time steps
 *  @param times_out     output time array (length n_steps+1)
 *  @param burnup_out    output burnup array (length n_steps+1)
 *  @param enrichment_out output U-235 enrichment array (length n_steps+1)
 *  @return              final burnup [MWd/kgHM]                               */
double fuel_depletion_simulate(
    FuelComposition *fuel, double flux, double total_time_s,
    int n_steps, double *times_out, double *burnup_out,
    double *enrichment_out);

/* ---------- Four-factor formula ---------- */

/** Compute the reproduction factor eta for a fuel mixture.
 *  eta = nu * Sigma_f(fuel) / Sigma_a(fuel)
 *  @param material  fuel material cross sections
 *  @param nu        average neutrons per fission
 *  @return          eta [unitless]                                             */
double four_factor_eta(const MaterialCrossSection *material, double nu);

/** Resonance escape probability (approximate formula).
 *  p = exp(-(N_U238 * I_eff) / (xi * Sigma_s * Sigma_mod))
 *  Simplification: p = exp(- (Sigma_a_eff) / (Sigma_s_mod * xi))
 *  where I_eff is the effective resonance integral.
 *  @param N_U238          U-238 atom density [cm^-3]
 *  @param resonance_integral  effective resonance integral [barn]
 *  @param sigma_s_mod     moderator scattering cross section [barn]
 *  @param N_mod           moderator atom density [cm^-3]
 *  @param xi              average lethargy gain per collision
 *  @return                resonance escape probability p                       */
double resonance_escape_probability(
    double N_U238, double resonance_integral,
    double sigma_s_mod, double N_mod, double xi);

/** Thermal utilization factor for a homogeneous mixture.
 *  f = Sigma_a(fuel) / (Sigma_a(fuel) + Sigma_a(mod) + Sigma_a(struct))
 *  @param sigma_a_fuel     fuel absorption [cm^-1]
 *  @param sigma_a_mod      moderator absorption [cm^-1]
 *  @param sigma_a_struct   structural material absorption [cm^-1]
 *  @return                 thermal utilization factor f                        */
double thermal_utilization_factor(
    double sigma_a_fuel, double sigma_a_mod, double sigma_a_struct);

/** Fast non-leakage probability from one-group diffusion.
 *  P_FNL = 1 / (1 + L_f^2 * B_g^2)
 *  where L_f = sqrt(D_f / Sigma_r) is the fast neutron diffusion length.
 *  @param D_f           fast diffusion coefficient [cm]
 *  @param sigma_removal removal cross section [cm^-1]
 *  @param buckling      geometric buckling [cm^-2]
 *  @return              fast non-leakage probability                            */
double fast_nonleakage(double D_f, double sigma_removal, double buckling);

/** Thermal non-leakage probability.
 *  P_TNL = 1 / (1 + L_th^2 * B_g^2)
 *  where L_th = sqrt(D_th / Sigma_a_th) is the thermal diffusion length.
 *  @param D_th          thermal diffusion coefficient [cm]
 *  @param sigma_a_th    thermal absorption [cm^-1]
 *  @param buckling      geometric buckling [cm^-2]
 *  @return              thermal non-leakage probability                        */
double thermal_nonleakage(double D_th, double sigma_a_th, double buckling);

/** Evaluate the full four-factor formula.
 *  k_eff = eta * epsilon * p * f * P_FNL * P_TNL
 *  @param ff  FourFactorFormula with all six components filled
 *  @return    k_eff                                                            */
double four_factor_k_eff(const FourFactorFormula *ff);

/** Evaluate the six-factor formula including fast fission factor.
 *  k_inf = eta * epsilon * p * f
 *  @param ff  four-factor components
 *  @return    k_infinity (infinite medium multiplication factor)               */
double six_factor_k_inf(const FourFactorFormula *ff);

/* ---------- Conversion ratio ---------- */

/** Instantaneous conversion ratio.
 *  CR = (capture rate in fertile) / (absorption rate in fissile)
 *     = Sigma_c(fertile) / Sigma_a(fissile)
 *  @param sigma_c_fertile  capture cross section of fertile isotope [cm^-1]
 *  @param sigma_a_fissile  absorption cross section of fissile isotope [cm^-1]
 *  @return                 conversion ratio [-]
 */
double conversion_ratio(double sigma_c_fertile, double sigma_a_fissile);

/** Breeding ratio: net fissile production per fissile consumed.
 *  BR = CR / (1 + alpha) where alpha = sigma_capture / sigma_fission
 *  for the fissile isotope. BR > 1 means breeding.
 *  @param CR               conversion ratio
 *  @param sigma_capture    fissile capture cross section [cm^-1]
 *  @param sigma_fission    fissile fission cross section [cm^-1]
 *  @return                 breeding ratio                                      */
double breeding_ratio(double CR, double sigma_capture, double sigma_fission);

/* ---------- Heavy metal mass calculation ---------- */

/** Heavy metal mass in a fuel pellet.
 *  Mass of U (or U+Pu) in a cylindrical UO2 pellet.
 *  m_HM = pi * (D/2)^2 * H * rho_UO2 * (M_U / M_UO2)
 *  @param pellet_diameter_cm  pellet diameter [cm]
 *  @param pellet_height_cm    pellet height [cm]
 *  @param fuel_density_gcc    UO2 density [g/cm^3] (~10.97 for 95% TD)
 *  @return                    heavy metal mass per pellet [g]                  */
double heavy_metal_mass_per_pellet(double pellet_diameter_cm,
                                    double pellet_height_cm,
                                    double fuel_density_gcc);

/** Heavy metal mass in a full core.
 *  @param mass_per_pellet_g  HM mass per pellet [g]
 *  @param pellets_per_rod    pellets per fuel rod
 *  @param rods_per_assembly  rods per fuel assembly
 *  @param n_assemblies       number of fuel assemblies
 *  @return                   total HM mass [kg]                                */
double core_heavy_metal_mass(double mass_per_pellet_g,
                              int pellets_per_rod, int rods_per_assembly,
                              int n_assemblies);

#endif /* FUEL_CYCLE_H */
