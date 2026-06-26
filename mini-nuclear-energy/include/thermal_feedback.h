/**
 * thermal_feedback.h — Thermal-Hydraulic Reactivity Feedback
 *
 * L2: Temperature and void reactivity coefficients
 * L4: Doppler broadening, moderator density effects
 * L6: PWR/BWR coupled neutronic-thermal-hydraulic feedback
 *
 * Reference: Todreas & Kazimi, Nuclear Systems I, Ch. 5, 10
 *            Stacey (2007), Nuclear Reactor Physics, Ch. 13
 */

#ifndef THERMAL_FEEDBACK_H
#define THERMAL_FEEDBACK_H

#include "nuclear_energy.h"

/* ---------- Doppler coefficient ---------- */

/** Doppler broadening effect on resonance absorption.
 *  For U-238 resonances, the Doppler coefficient is negative:
 *    alpha_D = d(rho)/dT_f < 0
 *
 *  Simplified model: alpha_D(T) = alpha_D_ref * (T_ref / T)^n
 *  where n ~ 0.5-0.7 from the resonance integral temperature dependence.
 *
 *  @param T_fuel_K       fuel temperature [K]
 *  @param T_ref_K        reference temperature [K] (typically 300 K)
 *  @param alpha_D_ref    Doppler coefficient at T_ref [dk/k per K]
 *  @param exponent       temperature exponent (0.5 for UO2)
 *  @return               Doppler reactivity coefficient [dk/k per K]           */
double doppler_coefficient(double T_fuel_K, double T_ref_K,
                            double alpha_D_ref, double exponent);

/** Doppler reactivity feedback: change in reactivity due to fuel
 *  temperature change.
 *  delta_rho = alpha_D(T) * delta_T
 *  @param alpha_D     Doppler coefficient at current temperature [1/K]
 *  @param delta_T_K   temperature change [K]
 *  @return            reactivity change [dk/k]                                  */
double doppler_feedback_reactivity(double alpha_D, double delta_T_K);

/** Effective resonance integral with Doppler broadening.
 *  I_eff(T) = I_inf * (1 + C * (sqrt(T) - sqrt(T0)))
 *  Empirical correlation for U-238 resonance capture.
 *  @param T_K              fuel temperature [K]
 *  @param T0_K             reference temperature [K]
 *  @param I_inf            infinite-dilution resonance integral [barn]
 *  @param C                empirical constant (~0.006 for UO2)
 *  @return                 effective resonance integral [barn]                  */
double effective_resonance_integral(double T_K, double T0_K,
                                     double I_inf, double C);

/* ---------- Moderator temperature coefficient ---------- */

/** Moderator temperature coefficient for a PWR.
 *  alpha_M = d(rho)/dT_m. Usually negative at operating temperature
 *  due to water density decrease, but can be positive at low temperature
 *  (cold zero power condition).
 *
 *  Simplified model: alpha_M = alpha_M0 * (1 - (T - T0)/delta_T_ref)
 *  @param T_moderator_K  moderator temperature [K]
 *  @param T0_K           reference temperature [K]
 *  @param alpha_M0       moderator coefficient at T0 [1/K]
 *  @param delta_T_ref    characteristic scaling temperature [K]
 *  @return               moderator temperature coefficient [1/K]               */
double moderator_temperature_coefficient(
    double T_moderator_K, double T0_K,
    double alpha_M0, double delta_T_ref);

/** Water density as function of temperature at PWR pressure (15.5 MPa).
 *  Uses IAPWS simplified correlation for saturated liquid.
 *  rho(T) = rho_c * (1 + a*(1 - T/T_c)^b + c*(1 - T/T_c)^d)
 *  @param T_K   water temperature [K] (280-640 K range)
 *  @return      density [kg/m^3]                                              */
double water_density_pwr(double T_K);

/** Moderator density coefficient: reactivity change per unit
 *  density change of the moderator.
 *  alpha_rho = d(rho)/d(rho_mod) [dk/k per g/cm^3]
 *  @param void_fraction  void fraction in moderator
 *  @param base_coeff     base density coefficient at zero void
 *  @return               density coefficient [dk/k per kg/m^3]                 */
double moderator_density_coefficient(double void_fraction,
                                      double base_coeff);

/* ---------- Void coefficient ---------- */

/** Void reactivity coefficient for a BWR.
 *  alpha_V = d(rho)/d(alpha) where alpha is void fraction.
 *
 *  For BWRs, the void coefficient is strongly negative (~ -0.1 to -0.2 $ / %void)
 *  which provides inherent safety.
 *
 *  @param void_fraction       void fraction (0 to 1)
 *  @param base_coeff_dollars  base void coefficient [$/void fraction]
 *  @param beta_total          total delayed neutron fraction
 *  @param moderator_density   moderator density [kg/m^3]
 *  @param sat_density         saturated liquid density [kg/m^3]
 *  @return                    void coefficient [dk/k per void fraction]         */
double void_coefficient(double void_fraction,
                         double base_coeff_dollars, double beta_total,
                         double moderator_density, double sat_density);

/** Void-quality relationship for BWRs.
 *  Converts void fraction to coolant quality.
 *  x = alpha / (alpha + (1-alpha) * rho_g/rho_f)
 *  @param void_fraction  void fraction [0-1]
 *  @param rho_g          saturated vapor density [kg/m^3]
 *  @param rho_f          saturated liquid density [kg/m^3]
 *  @return               quality [-]                                          */
double void_to_quality(double void_fraction, double rho_g, double rho_f);

/** Quality to void fraction (inverse of above).
 *  @param quality     steam quality [0-1]
 *  @param rho_g       saturated vapor density [kg/m^3]
 *  @param rho_f       saturated liquid density [kg/m^3]
 *  @return            void fraction [-]                                       */
double quality_to_void(double quality, double rho_g, double rho_f);

/* ---------- Power coefficient ---------- */

/** Power reactivity coefficient: combined effect of fuel temperature
 *  (Doppler) and moderator temperature on reactivity per unit power change.
 *  alpha_P = d(rho)/dP = (d(rho)/dT_f)*(dT_f/dP) + (d(rho)/dT_m)*(dT_m/dP)
 *
 *  @param doppler_coeff     Doppler coefficient [1/K]
 *  @param mod_coeff         moderator coefficient [1/K]
 *  @param dTf_dP            fuel temperature sensitivity to power [K/MW]
 *  @param dTm_dP            moderator temperature sensitivity [K/MW]
 *  @return                  power coefficient [dk/k per MW]                    */
double power_coefficient(double doppler_coeff, double mod_coeff,
                          double dTf_dP, double dTm_dP);

/* ---------- Fuel temperature profile ---------- */

/** Fuel centerline temperature from surface temperature.
 *  Uses the simplified one-dimensional heat conduction in a cylinder:
 *  T_center = T_surface + q'/(4*pi*k_fuel)
 *  where q' is linear heat rate [W/cm], k_fuel is fuel thermal conductivity.
 *
 *  @param T_surface_K     fuel pellet surface temperature [K]
 *  @param linear_power    linear heat rate [W/cm]
 *  @param k_fuel          fuel thermal conductivity [W/(cm*K)]
 *  @return                centerline temperature [K]                           */
double fuel_centerline_temperature(double T_surface_K,
                                    double linear_power, double k_fuel);

/** UO2 thermal conductivity (simplified correlation).
 *  k(T) = 1.0 / (A + B*T + C*T^2) + D*exp(E/T^2)   [W/(m*K)]
 *  Converts to [W/(cm*K)] internally.
 *  @param T_K  fuel temperature [K] (300-3100 K valid range)
 *  @return     thermal conductivity [W/(cm*K)]                                 */
double uo2_thermal_conductivity(double T_K);

/** Cladding temperature drop.
 *  delta_T_clad = (q'/(2*pi*k_clad)) * ln(r_out/r_in)
 *  @param linear_power   linear heat rate [W/cm]
 *  @param k_clad         cladding thermal conductivity [W/(cm*K)]
 *  @param r_out          cladding outer radius [cm]
 *  @param r_in           cladding inner radius [cm]
 *  @return               temperature drop across cladding [K]                  */
double cladding_temperature_drop(double linear_power, double k_clad,
                                  double r_out, double r_in);

/** Gap conductance model: fuel-cladding gap temperature drop.
 *  Uses empirical gap conductance h_gap [W/(cm^2*K)].
 *  delta_T_gap = q' / (2*pi*r_gap * h_gap)
 *  @param linear_power  linear heat rate [W/cm]
 *  @param r_gap         gap radius [cm]
 *  @param h_gap         gap conductance [W/(cm^2*K)]
 *  @return              temperature drop across gap [K]                        */
double gap_temperature_drop(double linear_power, double r_gap,
                             double h_gap);

/* ---------- Integrated feedback simulation ---------- */

/** Update reactivity based on thermal-hydraulic feedback.
 *  Computes total reactivity change from all feedback mechanisms.
 *  rho_total = rho_external + rho_doppler + rho_moderator + rho_void
 *
 *  @param feedback    feedback coefficients
 *  @param T_fuel      current fuel temperature [K]
 *  @param T_fuel_ref  reference fuel temperature [K]
 *  @param T_mod       current moderator temperature [K]
 *  @param T_mod_ref   reference moderator temperature [K]
 *  @param void_frac   current void fraction
 *  @param void_ref    reference void fraction
 *  @param rho_ext     external reactivity insertion
 *  @return            total reactivity [dk/k]                                  */
double total_feedback_reactivity(
    const FeedbackCoefficients *feedback,
    double T_fuel, double T_fuel_ref,
    double T_mod,  double T_mod_ref,
    double void_frac, double void_ref,
    double rho_ext);

/** Compute equilibrium fuel and moderator temperatures for given power.
 *  Simple lumped-parameter thermal model.
 *  @param thermal_power_W  reactor thermal power [W]
 *  @param T_inlet_K        coolant inlet temperature [K]
 *  @param cp_coolant       coolant specific heat [J/(kg*K)]
 *  @param mass_flow        coolant mass flow rate [kg/s]
 *  @param T_fuel_out       output: average fuel temperature [K]
 *  @param T_mod_out        output: average moderator temperature [K]          */
void equilibrium_temperatures(double thermal_power_W,
                               double T_inlet_K, double cp_coolant,
                               double mass_flow,
                               double *T_fuel_out, double *T_mod_out);

#endif /* THERMAL_FEEDBACK_H */
