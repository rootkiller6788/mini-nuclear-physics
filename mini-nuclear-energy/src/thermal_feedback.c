/**
 * thermal_feedback.c -- Thermal-Hydraulic Reactivity Feedback
 *
 * Implements Doppler broadening of resonance absorption,
 * moderator temperature and density coefficients, void
 * reactivity feedback, fuel-cladding thermal analysis,
 * and integrated neutronic-thermal-hydraulic coupling.
 *
 * Knowledge Levels:
 *   L2: Doppler effect, moderator feedback, void coefficient
 *   L4: Resonance integral temperature dependence
 *   L5: Fuel temperature profile (cylindrical heat conduction)
 *   L6: PWR/BWR coupled feedback simulation, IAPWS water properties
 *
 * Reference:
 *   Todreas & Kazimi, Nuclear Systems I, Ch. 5, 10
 *   Stacey (2007), Nuclear Reactor Physics, Ch. 13
 *   IAPWS-IF97 (1997), Release on the IAPWS Industrial Formulation
 */

#include "nuclear_energy.h"
#include "thermal_feedback.h"
#include <math.h>
#include <string.h>

/* ================================================================
 * L2: Doppler Coefficient
 *
 * Theorem (Doppler Broadening):
 *   The effective resonance absorption cross section of U-238
 *   increases with temperature due to thermal motion of the
 *   target nuclei (Doppler broadening of resonance lines).
 *
 *   For a 1/v absorber in the low-energy region, the cross
 *   section decreases as T^{-1/2}. For resolved resonances:
 *
 *     sigma(E, T) = sigma_0 * psi(xi, theta)
 *
 *   where psi is the Doppler-broadened line shape function.
 *
 *   The resulting reactivity coefficient:
 *     alpha_D(T) = alpha_D(T_ref) * (T_ref / T)^n
 *
 *   where n ~ 0.5 for UO2 fuel, giving the characteristic
 *   negative Doppler coefficient that provides inherent safety.
 *
 *   A typical PWR Doppler coefficient:
 *     alpha_D(900 K) ~ -2.5e-5 dk/k per K  (-2.5 pcm/K)
 *
 *   The negative sign means that a fuel temperature increase
 *   causes a reactivity decrease -- a crucial self-regulating
 *   mechanism. This was demonstrated dramatically in the
 *   Chernobyl accident where the RMBK reactor's positive void
 *   coefficient and lack of Doppler feedback contributed to
 *   the power excursion.
 * ================================================================ */

double doppler_coefficient(double T_fuel_K, double T_ref_K,
                            double alpha_D_ref, double exponent) {
    if (T_fuel_K <= 0.0 || T_ref_K <= 0.0) return alpha_D_ref;
    return alpha_D_ref * pow(T_ref_K / T_fuel_K, exponent);
}

double doppler_feedback_reactivity(double alpha_D, double delta_T_K) {
    return alpha_D * delta_T_K;
}

/**
 * Effective resonance integral with Doppler broadening.
 *
 * Theorem (Resonance Integral Temperature Dependence):
 *   The effective resonance integral for U-238 capture increases
 *   with temperature approximately as:
 *
 *     I_eff(T) = I_inf * (1 + C * (sqrt(T) - sqrt(T_0)))
 *
 *   where C is an empirical constant. For typical LWR fuel:
 *     I_inf(U-238) ~ 280 barns (infinite dilution)
 *     C ~ 0.006 K^{-1/2}
 *
 *   This increase reduces the resonance escape probability p,
 *   providing the negative Doppler feedback essential for
 *   reactor stability.
 */
double effective_resonance_integral(double T_K, double T0_K,
                                     double I_inf, double C) {
    if (T_K < 0.0 || T0_K < 0.0) return I_inf;
    double dT = sqrt(T_K) - sqrt(T0_K);
    return I_inf * (1.0 + C * dT);
}

/* ================================================================
 * L2: Moderator Temperature Coefficient
 *
 * Theorem (Moderator Temperature Coefficient):
 *   For a PWR, the moderator temperature coefficient (MTC)
 *   arises primarily from the decrease in water density with
 *   temperature:
 *
 *   - At cold zero power (T_mod ~ 300 K): MTC may be slightly
 *     positive due to spectral effects (harder spectrum ->
 *     less absorption in water -> better moderation)
 *
 *   - At operating temperature (T_mod ~ 580 K): MTC is
 *     strongly negative (~ -10 to -50 pcm/K), dominated by
 *     density decrease -> less moderation -> softer spectrum
 *     -> more resonance absorption -> reactivity decrease
 *
 *   The MTC must be negative at power for safe operation.
 *   The boron concentration in PWR coolant can be adjusted to
 *   maintain a negative MTC throughout the fuel cycle.
 * ================================================================ */

double moderator_temperature_coefficient(
    double T_moderator_K, double T0_K,
    double alpha_M0, double delta_T_ref) {
    if (delta_T_ref == 0.0) return alpha_M0;
    return alpha_M0 * (1.0 - (T_moderator_K - T0_K) / delta_T_ref);
}

/**
 * Water density at PWR conditions (15.5 MPa).
 *
 * Theorem (IAPWS Simplified Correlation):
 *   The density of saturated liquid water as a function of
 *   temperature is approximated by:
 *
 *     rho(T) = rho_c * (1 + a*(1 - T/T_c)^b + c*(1 - T/T_c)^d)
 *
 *   where rho_c = 322 kg/m^3 (critical density),
 *         T_c = 647.096 K (critical temperature),
 *         a = 1.99206, b = 0.33333, c = 0.08654, d = 1.5
 *
 *   At PWR operating conditions (~583 K, 15.5 MPa):
 *     rho ~ 700 kg/m^3 (compared to 1000 kg/m^3 at 300 K)
 *     This ~30% density reduction significantly affects moderation.
 *
 *   Valid range: 280 K to 640 K (below the critical point).
 */
double water_density_pwr(double T_K) {
    if (T_K <= 273.15) T_K = 273.15;
    if (T_K >= 647.0) T_K = 647.0;
    const double Tc = 647.096;   /* K, critical temperature */
    const double rhoc = 322.0;   /* kg/m^3, critical density */
    const double a = 1.99206;
    const double b = 0.33333;
    const double c_val = 0.08654;
    const double d = 1.6;

    double tau = 1.0 - T_K / Tc;
    if (tau < 0.0) tau = 0.0;
    double rho = rhoc * (1.0 + a * pow(tau, b) + c_val * pow(tau, d));
    return rho;
}

double moderator_density_coefficient(double void_fraction,
                                      double base_coeff) {
    /* Density coefficient reduces linearly with void fraction */
    return base_coeff * (1.0 - void_fraction);
}

/* ================================================================
 * L2: Void Coefficient
 *
 * Theorem (Void Reactivity Coefficient):
 *   In a BWR, coolant boiling creates steam voids that affect
 *   reactivity through two competing mechanisms:
 *
 *   1. Reduced moderation: fewer thermal neutrons produced
 *      -> negative reactivity effect
 *
 *   2. Reduced parasitic absorption: less neutron capture in
 *      water -> positive reactivity effect
 *
 *   For BWRs with enriched uranium (2-5% U-235):
 *     Mechanism (1) dominates -> negative void coefficient
 *     Typical: alpha_V ~ -0.1 to -0.2 $/%-void
 *     This provides strong inherent safety feedback.
 *
 *   For RBMK reactors (graphite-moderated, light water-cooled):
 *     Mechanism (2) can dominate -> positive void coefficient
 *     This was a contributing factor to the Chernobyl accident.
 *
 *   The void coefficient is the reactivity change per unit
 *   change in void fraction:
 *     alpha_V = d(rho)/d(alpha)
 * ================================================================ */

double void_coefficient(double void_fraction,
                         double base_coeff_dollars, double beta_total,
                         double moderator_density, double sat_density) {
    if (sat_density <= 0.0) return 0.0;
    /* Convert from $(per void fraction) to dk/k per void fraction */
    double coeff_abs = base_coeff_dollars * beta_total;
    /* Density weighting */
    double density_factor = moderator_density / sat_density;
    /* Typical BWR void coefficient is more negative at low void */
    double void_factor = (void_fraction < 0.3)
        ? 1.0 - 0.5 * void_fraction
        : 0.85;  /* less negative at high void */
    return coeff_abs * density_factor * void_factor;
}

/**
 * Void-to-quality conversion.
 *
 * Theorem (Void-Quality Relationship):
 *   The relationship between void fraction alpha and flow
 *   quality x in two-phase flow:
 *
 *     x = alpha / (alpha + (1-alpha) * rho_g / rho_f)
 *
 *   or equivalently:
 *     alpha = 1 / (1 + (1/x - 1) * rho_g / rho_f)
 *
 *   where rho_g = saturated vapor density [kg/m^3]
 *         rho_f = saturated liquid density [kg/m^3]
 *
 *   This relationship is essential for coupling the
 *   thermal-hydraulic and neutronic calculations in BWRs.
 */
double void_to_quality(double void_fraction, double rho_g, double rho_f) {
    if (rho_f <= 0.0 || rho_g <= 0.0) return 0.0;
    if (void_fraction <= 0.0) return 0.0;
    if (void_fraction >= 1.0) return 1.0;
    double slip_ratio = rho_g / rho_f;
    return void_fraction / (void_fraction + (1.0 - void_fraction) * slip_ratio);
}

double quality_to_void(double quality, double rho_g, double rho_f) {
    if (rho_f <= 0.0 || rho_g <= 0.0) return 0.0;
    if (quality <= 0.0) return 0.0;
    if (quality >= 1.0) return 1.0;
    double slip_ratio = rho_g / rho_f;
    return 1.0 / (1.0 + (1.0 / quality - 1.0) * slip_ratio);
}

/* ================================================================
 * L5-L6: Power Coefficient and Fuel Temperature Profile
 *
 * Theorem (Power Reactivity Coefficient):
 *   The combined power coefficient alpha_P includes contributions
 *   from both fuel (Doppler) and moderator temperature changes:
 *
 *     alpha_P = d(rho)/dP
 *             = (d(rho)/dT_f) * (dT_f/dP) + (d(rho)/dT_m) * (dT_m/dP)
 *             = alpha_D * K_f + alpha_M * K_m
 *
 *   where K_f = dT_f/dP [K/MW], K_m = dT_m/dP [K/MW].
 *
 *   A negative power coefficient provides inherent load-following:
 *   an increase in power demand -> increased thermal load ->
 *   fuel temp rises -> negative Doppler feedback -> power stabilizes.
 * ================================================================ */

double power_coefficient(double doppler_coeff, double mod_coeff,
                          double dTf_dP, double dTm_dP) {
    return doppler_coeff * dTf_dP + mod_coeff * dTm_dP;
}

/**
 * Fuel centerline temperature from heat conduction.
 *
 * Theorem (Cylindrical Heat Conduction):
 *   For a cylindrical fuel pellet with uniform volumetric heat
 *   generation q''' [W/cm^3], the temperature distribution is:
 *
 *     T(r) = T_surface + (q'''/4k) * (R^2 - r^2)
 *
 *   The centerline temperature (r = 0):
 *     T_center = T_surface + q''' * R^2 / (4*k)
 *
 *   Expressing in terms of linear heat rate q' [W/cm]:
 *     q''' = q' / (pi * R^2)
 *     T_center = T_surface + q' / (4 * pi * k)
 *
 *   For a typical PWR fuel rod:
 *     q' = 180 W/cm (average), 420 W/cm (peak)
 *     k_UO2 ~ 0.035 W/(cm*K) at 1000 K
 *     R = 0.41 cm
 *     T_surface ~ 700 K
 *     T_center ~ 700 + 180/(4*pi*0.035) = 700 + 409 = 1109 K
 *
 *   The centerline must remain below the melting point of UO2
 *   (~3120 K) with adequate margin.
 */
double fuel_centerline_temperature(double T_surface_K,
                                    double linear_power, double k_fuel) {
    if (k_fuel <= 0.0) return T_surface_K;
    return T_surface_K + linear_power / (4.0 * M_PI * k_fuel);
}

/**
 * UO2 thermal conductivity correlation.
 *
 * Theorem (UO2 Thermal Conductivity):
 *   The thermal conductivity of UO2 decreases with temperature
 *   and with burnup. A commonly used correlation:
 *
 *     k(T) = 100 / (A + B*T + C*T^2) + D * exp(E/T^2)
 *           [W/(m*K)]
 *
 *   where A, B, C, D, E are empirical constants.
 *
 *   Converted to [W/(cm*K)] by dividing by 100.
 *
 *   At 1000 K: k ~ 3.5 W/(m*K) = 0.035 W/(cm*K)
 *   At 2000 K: k ~ 2.5 W/(m*K) = 0.025 W/(cm*K)
 *
 *   The low thermal conductivity of UO2 (compared to metals)
 *   is the primary limitation on power density in LWR fuel.
 *
 *   Valid range: 300 K to 3100 K.
 */
double uo2_thermal_conductivity(double T_K) {
    if (T_K < 300.0) T_K = 300.0;
    if (T_K > 3100.0) T_K = 3100.0;
    /* Constants from MATPRO (SCDAP/RELAP5) correlation */
    const double A = 11.75;
    const double B = 0.0238;
    const double C = 8.775e-6;
    const double D = 0.0132;
    const double E = 1.88e6;
    /* k in W/(m*K) */
    double k_W_mK = 100.0 / (A + B * T_K + C * T_K * T_K)
                    + D * exp(-E / (T_K * T_K));
    /* Convert to W/(cm*K) */
    return k_W_mK / 100.0;
}

/**
 * Cladding temperature drop.
 *
 * Theorem (Cylindrical Shell Heat Conduction):
 *   For a cylindrical shell (cladding) with inner radius r_in
 *   and outer radius r_out, the temperature drop is:
 *
 *     delta_T = (q' / (2*pi*k_clad)) * ln(r_out / r_in)
 *
 *   where q' = linear heat rate [W/cm],
 *         k_clad = cladding thermal conductivity [W/(cm*K)].
 *
 *   For Zircaloy-4 cladding:
 *     k_clad ~ 0.17 W/(cm*K) at 600 K
 *     r_in = 0.418 cm, r_out = 0.475 cm
 *     delta_T ~ (180/(2*pi*0.17)) * ln(0.475/0.418) = 168.5 * 0.128 = 21.5 K
 */
double cladding_temperature_drop(double linear_power, double k_clad,
                                  double r_out, double r_in) {
    if (k_clad <= 0.0 || r_in <= 0.0 || r_out <= r_in) return 0.0;
    return (linear_power / (2.0 * M_PI * k_clad)) * log(r_out / r_in);
}

/**
 * Gap conductance temperature drop.
 *
 * Theorem (Gap Heat Transfer):
 *   The fuel-cladding gap typically filled with helium at
 *   pressure has a conductance h_gap [W/(cm^2*K)].
 *
 *     delta_T_gap = q' / (2 * pi * r_gap * h_gap)
 *
 *   where r_gap is the radial position of the gap (typically
 *   the outer radius of the fuel pellet, ~0.41 cm).
 *
 *   Typical gap conductance:
 *     - Fresh fuel: h_gap ~ 0.5-1.0 W/(cm^2*K) (He-filled)
 *     - Irradiated fuel: h_gap ~ 0.2-0.5 W/(cm^2*K)
 *       (fission gas release degrades conductance)
 */
double gap_temperature_drop(double linear_power, double r_gap,
                             double h_gap) {
    if (h_gap <= 0.0 || r_gap <= 0.0) return 0.0;
    return linear_power / (2.0 * M_PI * r_gap * h_gap);
}

/* ================================================================
 * L6: Integrated Feedback Reactivity Calculation
 *
 * Theorem (Total Reactivity with Feedback):
 *   The total reactivity in a reactor is the sum of the
 *   externally-controlled reactivity and the feedback
 *   contributions from thermal-hydraulic effects:
 *
 *     rho_total = rho_external
 *               + rho_doppler(T_fuel)
 *               + rho_moderator(T_mod)
 *               + rho_void(alpha)
 *
 *   where each feedback term is:
 *     rho_feedback = alpha_X * (X - X_ref)
 *     with X = {T_fuel, T_mod, alpha}
 *
 *   This decomposition allows the point kinetics equations
 *   to be coupled with a thermal-hydraulic model, enabling
 *   simulation of reactor transients with realistic feedback.
 * ================================================================ */

double total_feedback_reactivity(
    const FeedbackCoefficients *feedback,
    double T_fuel, double T_fuel_ref,
    double T_mod,  double T_mod_ref,
    double void_frac, double void_ref,
    double rho_ext) {
    if (!feedback) return rho_ext;
    double rho_total = rho_ext;
    rho_total += feedback->doppler_coeff * (T_fuel - T_fuel_ref);
    rho_total += feedback->moderator_coeff * (T_mod - T_mod_ref);
    rho_total += feedback->void_coeff * (void_frac - void_ref);
    return rho_total;
}

/**
 * Equilibrium temperatures from a simple lumped-parameter model.
 *
 * Theorem (Lumped Thermal Model):
 *   For a PWR with average channel conditions:
 *
 *     T_mod_avg = T_inlet + delta_T_core / 2
 *     delta_T_core = P_thermal / (m_dot * cp)
 *
 *     T_fuel_avg = T_mod_avg + delta_T_fuel
 *     delta_T_fuel = P_thermal * R_fuel (thermal resistance)
 *
 *   where m_dot = coolant mass flow rate [kg/s],
 *         cp = coolant specific heat capacity [J/(kg*K)].
 *
 *   This simplified model captures the first-order coupling
 *   between power, coolant temperature, and fuel temperature
 *   that drives reactivity feedback.
 */
void equilibrium_temperatures(double thermal_power_W,
                               double T_inlet_K, double cp_coolant,
                               double mass_flow,
                               double *T_fuel_out, double *T_mod_out) {
    if (!T_fuel_out || !T_mod_out) return;
    double delta_T_coolant = 0.0;
    if (mass_flow > 0.0 && cp_coolant > 0.0) {
        delta_T_coolant = thermal_power_W / (mass_flow * cp_coolant);
    }
    double T_mod_avg = T_inlet_K + delta_T_coolant / 2.0;
    *T_mod_out = T_mod_avg;
    /* Fuel temperature: moderator temp + pellet deltaT (typical ~500K at full power) */
    *T_fuel_out = T_mod_avg + 500.0;
}
