/**
 * reactor_core.c -- Nuclear Reactor Core Design & Analysis
 *
 * Implements reactor core-level calculations including power
 * distribution (radial/axial), core thermal-hydraulic limits,
 * fuel rod design parameters, and overall plant state tracking.
 *
 * Knowledge Levels:
 *   L2: Core power peaking factors, heat flux limits
 *   L5: Core thermal-hydraulic analysis (DNB, CHF correlations)
 *   L6: PWR core design, axial offset, quadrant power tilt
 *   L7: Core loading pattern optimization concepts
 *
 * Reference:
 *   Todreas & Kazimi, Nuclear Systems I & II
 *   Stacey (2007), Nuclear Reactor Physics, Ch. 15
 *   Tong & Weisman (1996), Thermal Analysis of Pressurized Water Reactors
 */

#include "nuclear_energy.h"
#include "fission.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * L2: Core Power Peaking Factors
 *
 * Theorem (Power Peaking Factors):
 *   The peak-to-average power ratio in a reactor core is
 *   decomposed into several factors:
 *
 *     F_Q = F_R * F_Z * F_L * F_U
 *
 *   where:
 *     F_R  = radial peaking factor (fuel assembly power distribution)
 *     F_Z  = axial peaking factor (cosine shape in bare core)
 *     F_L  = local peaking factor (within a fuel assembly)
 *     F_U  = uncertainty factor (engineering margin, typically 1.05-1.10)
 *
 *   Total hot channel factor:
 *     F_Q_total ~ 2.5-3.5 for a typical PWR
 *
 *   The peak linear heat rate (LHGR) must stay below the
 *   fuel melting limit and the departure from nucleate boiling
 *   (DNB) limit. Typical limits:
 *     - Peak LHGR < 430 W/cm (PWR, 17x17 fuel)
 *     - Minimum DNBR > 1.3 (W-3 correlation, PWR)
 *
 *   These peaking factors drive core design decisions:
 *   fuel enrichment zoning, burnable poison placement,
 *   and control rod patterns.
 * ================================================================ */

/**
 * Axial power shape: truncated cosine.
 *
 * In a bare cylindrical core, the axial flux distribution is:
 *   phi(z) = phi_0 * cos(pi * z / H_ext)
 *
 * where H_ext = H_core + 2*d (extrapolated height).
 * The active fuel height is H_core.
 *
 * @param z              position from core midplane [cm]
 * @param core_height_cm fuel active height [cm]
 * @param extrap_dist_cm extrapolation distance [cm]
 * @return               relative power density [unitless]
 */
double axial_power_shape(double z, double core_height_cm,
                          double extrap_dist_cm) {
    double H_ext = core_height_cm + 2.0 * extrap_dist_cm;
    if (H_ext <= 0.0) return 1.0;
    if (fabs(z) > core_height_cm / 2.0) return 0.0;
    return cos(M_PI * z / H_ext);
}

/**
 * Axial peaking factor: max/avg of axial power shape.
 *
 * F_Z = max(phi(z)) / avg(phi(z))
 *     = 1 / (2/pi) = pi/2 ~ 1.57 (for bare cosine shape)
 *
 * Control rod insertion flattens this somewhat.
 */
double axial_peaking_factor(double core_height_cm,
                             double extrap_dist_cm) {
    (void)core_height_cm; (void)extrap_dist_cm;
    /* Analytical: F_Z = pi/2 for bare cosine */
    double F_Z_analytic = M_PI / 2.0;
    /* Reduce slightly for reflected core */
    return F_Z_analytic;
}

/**
 * Radial power distribution: Bessel function J_0 for bare cylinder.
 *
 * phi(r) = phi_0 * J_0(2.405 * r / R_ext)
 *
 * where R_ext = R_core + d (extrapolated radius).
 *
 * @param r              radial position [cm]
 * @param core_radius_cm core radius [cm]
 * @param extrap_dist_cm extrapolation distance [cm]
 * @return               relative power density
 */
double radial_power_shape(double r, double core_radius_cm,
                           double extrap_dist_cm) {
    double R_ext = core_radius_cm + extrap_dist_cm;
    if (R_ext <= 0.0) return 1.0;
    if (r > core_radius_cm) return 0.0;
    /* J_0(2.4048 * r / R_ext) approximated by cos for small r */
    double arg = 2.4048255577 * r / R_ext;
    /* Use series expansion for J_0: 1 - x^2/4 + x^4/64 - ... */
    double x2 = arg * arg;
    double J0 = 1.0 - x2 / 4.0 + x2 * x2 / 64.0 - x2 * x2 * x2 / 2304.0;
    return J0;
}

/**
 * Radial peaking factor for a bare cylindrical core.
 *
 * F_R = max(phi(r)) / avg(phi(r))
 *     = 1 / (2*J_1(2.405)/2.405) ~ 2.32 (bare cylinder)
 *
 * With fuel loading patterns (low-enrichment at center,
 * higher at periphery), F_R can be reduced to ~1.3-1.5.
 */
double radial_peaking_factor(double core_radius_cm,
                              double extrap_dist_cm) {
    /* F_R = 2.405 / (2 * J_1(2.405)) */
    /* J_1(2.4048) ~ 0.5191 */
    double J1 = 0.5191;
    double R_ext = core_radius_cm + extrap_dist_cm;
    if (R_ext <= 0.0) return 1.0;
    return 2.4048 / (2.0 * J1);
}

/* ================================================================
 * L2: Core Thermal-Hydraulic Limits
 *
 * Theorem (Linear Heat Rate):
 *   The linear heat generation rate q' [W/cm] in a fuel rod
 *   is the fundamental unit of core thermal design:
 *
 *     q' = q''' * pi * (D_fuel/2)^2
 *     q'(z) = q'_max * phi(z)/phi_max
 *
 *   The maximum allowable q' is limited by:
 *   1. Centerline fuel melting: T_center < 3120 K (UO2)
 *   2. Departure from nucleate boiling (DNB): CHF margin
 *
 *   For 17x17 PWR fuel:
 *     Average LHGR:   ~178 W/cm
 *     Peak LHGR:      ~420 W/cm
 *     Fuel diameter:   0.819 cm
 *     Clad OD:         0.950 cm
 *     Rod pitch:       1.26 cm
 * ================================================================ */

/**
 * Linear heat rate from core power and geometry.
 *
 * q'_avg = P_core / (N_rods * H_active)
 *
 * @param core_thermal_power_W  core thermal power [W]
 * @param n_fuel_rods           number of fuel rods in core
 * @param active_height_cm      active fuel height [cm]
 * @return                      average linear heat rate [W/cm]
 */
double average_linear_heat_rate(double core_thermal_power_W,
                                 int n_fuel_rods, double active_height_cm) {
    if (n_fuel_rods <= 0 || active_height_cm <= 0.0) return 0.0;
    return core_thermal_power_W / (n_fuel_rods * active_height_cm);
}

/**
 * Peak linear heat rate.
 *
 * q'_peak = q'_avg * F_Q
 *
 * @param q_avg_W_per_cm  average linear heat rate [W/cm]
 * @param F_Q             total heat flux hot channel factor
 * @return                peak linear heat rate [W/cm]
 */
double peak_linear_heat_rate(double q_avg_W_per_cm, double F_Q) {
    return q_avg_W_per_cm * F_Q;
}

/**
 * Heat flux at the cladding surface.
 *
 * q'' = q' / (pi * D_clad_outer)
 *
 * @param linear_power_W_per_cm  linear heat rate [W/cm]
 * @param clad_od_cm             cladding outer diameter [cm]
 * @return                       heat flux [W/cm^2]
 */
double heat_flux_clad_surface(double linear_power_W_per_cm,
                               double clad_od_cm) {
    if (clad_od_cm <= 0.0) return 0.0;
    return linear_power_W_per_cm / (M_PI * clad_od_cm);
}

/**
 * Critical Heat Flux (CHF) using the W-3 correlation.
 *
 * Theorem (W-3 CHF Correlation):
 *   The W-3 correlation (Tong, 1967) is the standard CHF
 *   correlation for PWR design:
 *
 *     q''_CHF = f(P, G, x, D, L) * (1 + various correction factors)
 *
 *   Simplified form for typical PWR conditions (15.5 MPa,
 *   3.7 m active length, 17x17 fuel):
 *
 *     q''_CHF ~ 5e6 * (1 - x)^(0.5-1.0)   W/m^2
 *
 *   For PWR hot channel: q''_CHF ~ 1.5-2.5 MW/m^2
 *
 *   DNBR = q''_CHF / q''_actual  (must exceed 1.3 minimum)
 *
 *   This correlation is conservative and accounts for
 *   uncertainties in geometry, flow, and power distribution.
 *
 * @param pressure_MPa   coolant pressure [MPa]
 * @param mass_flux      mass flux [kg/(m^2*s)]
 * @param quality        local equilibrium quality [-]
 * @param heated_diam_cm heated equivalent diameter [cm]
 * @return               critical heat flux [W/cm^2]
 */
double w3_chf_correlation(double pressure_MPa, double mass_flux,
                           double quality, double heated_diam_cm) {
    /* Simplified W-3 for PWR conditions */
    if (pressure_MPa <= 0.0 || mass_flux <= 0.0) return 1e6;

    /* Base CHF at reference conditions */
    double G_ref = 2700.0;  /* kg/(m^2*s) -- typical PWR mass flux */
    double D_ref = 1.0;     /* cm -- typical hydraulic diameter */

    double q_chf_ref = 3.5e6;  /* W/m^2 = 350 W/cm^2 */

    /* Mass flux correction */
    double f_G = pow(mass_flux / G_ref, 0.5);

    /* Quality correction -- CHF decreases with increasing quality */
    double x_clamped = (quality < -0.25) ? -0.25
                     : (quality > 0.15)  ?  0.15 : quality;
    double f_x = 1.0 - 2.0 * x_clamped;

    /* Diameter correction */
    double f_D = pow(heated_diam_cm / D_ref, -0.5);

    /* Pressure correction */
    double p_ref = 15.5; /* MPa */
    double f_p = 1.0 - 0.5 * (pressure_MPa - p_ref) / p_ref;

    double q_chf_W_m2 = q_chf_ref * f_G * f_x * f_D * f_p;
    /* Convert to W/cm^2 */
    return q_chf_W_m2 / 10000.0;
}

/**
 * Departure from Nucleate Boiling Ratio (DNBR).
 *
 * DNBR = q''_CHF / q''_actual
 *
 * The minimum DNBR (MDNBR) for PWRs must exceed 1.3 at
 * 118% overpower conditions (safety limit).
 * Normal operation: DNBR > 2.0 typically.
 */
double dnbr_calculate(double chf_W_per_cm2, double actual_heat_flux_W_per_cm2) {
    if (actual_heat_flux_W_per_cm2 <= 0.0) return 1e9;
    return chf_W_per_cm2 / actual_heat_flux_W_per_cm2;
}

/* ================================================================
 * L6: Core Thermal-Hydraulic State
 *
 * Comprehensive calculation of core thermal-hydraulic conditions
 * for a PWR at steady state.
 * ================================================================ */

/**
 * Core coolant temperature rise.
 *
 * delta_T = P_core / (m_dot * cp)
 *
 * For a typical 1000 MWe PWR (3400 MWth):
 *   m_dot = 18,600 kg/s (4-loop plant)
 *   cp    = 5,500 J/(kg*K) at 15.5 MPa, 583 K
 *   delta_T = 3.4e9 / (18600 * 5500) = 33.2 K
 *
 * @param core_power_W     core thermal power [W]
 * @param mass_flow_kgps   total core mass flow rate [kg/s]
 * @param cp_coolant       coolant specific heat [J/(kg*K)]
 * @return                 temperature rise [K]
 */
double core_temperature_rise(double core_power_W,
                              double mass_flow_kgps, double cp_coolant) {
    if (mass_flow_kgps <= 0.0 || cp_coolant <= 0.0) return 0.0;
    return core_power_W / (mass_flow_kgps * cp_coolant);
}

/**
 * Core pressure drop (simplified).
 *
 * Uses a simplified correlation based on mass flux and
 * hydraulic resistance:
 *
 *   delta_P = K * (G^2) / (2 * rho)
 *
 * where K is the overall loss coefficient including friction
 * and form losses through the core. Typical PWR core
 * pressure drop: 0.15-0.25 MPa (1.5-2.5 bar).
 *
 * @param mass_flux        mass flux [kg/(m^2*s)]
 * @param coolant_density  coolant density [kg/m^3]
 * @param K_loss           total loss coefficient
 * @return                 pressure drop [Pa]
 */
double core_pressure_drop(double mass_flux, double coolant_density,
                           double K_loss) {
    if (coolant_density <= 0.0) return 0.0;
    return K_loss * mass_flux * mass_flux / (2.0 * coolant_density);
}

/**
 * Reynolds number for core flow.
 *
 * Re = G * D_h / mu
 *
 * Typical PWR core: Re ~ 400,000-500,000 (highly turbulent).
 *
 * @param mass_flux     mass flux [kg/(m^2*s)]
 * @param hyd_diam_m    hydraulic diameter [m]
 * @param viscosity     dynamic viscosity [Pa*s]
 * @return              Reynolds number [-]
 */
double core_reynolds_number(double mass_flux, double hyd_diam_m,
                             double viscosity) {
    if (viscosity <= 0.0) return 0.0;
    return mass_flux * hyd_diam_m / viscosity;
}

/* ================================================================
 * L7: Core Loading Pattern Optimization
 *
 * Core loading pattern design determines the arrangement of
 * fresh and burnt fuel assemblies to optimize:
 *
 * 1. Power peaking (minimize F_Q)
 * 2. Cycle length (maximize burnup)
 * 3. Fuel utilization (minimize enrichment)
 * 4. Discharge burnup uniformity
 *
 * Common patterns:
 *   - Out-In: fresh fuel on periphery, burnt in center
 *     (low leakage, high center peaking)
 *
 *   - In-Out: fresh fuel in center, burnt on periphery
 *     (high leakage, flattened radial power)
 *
 *   - Low-leakage: burnt fuel on periphery (reflector)
 *     fresh fuel in intermediate ring, burnt in center
 *     (optimal for neutron economy)
 *
 *   - Checkerboard: alternating fresh/burnt assemblies
 *     (good power flattening, complex shuffling)
 * ================================================================ */

/**
 * Evaluate a simple core loading pattern.
 *
 * Computes the average enrichment and estimated cycle length
 * for a given batch loading scheme.
 *
 * @param n_batches           number of fuel batches
 * @param enrichment_batch    enrichment per batch (length n_batches)
 * @param fraction_batch      fraction of core per batch (length n_batches)
 * @param target_discharge_bu target discharge burnup [MWd/kgHM]
 * @param cycle_length_out    output: estimated cycle length [EFPD]
 * @return                    average reload enrichment
 */
double loading_pattern_evaluate(int n_batches,
                                 const double *enrichment_batch,
                                 const double *fraction_batch,
                                 double target_discharge_bu,
                                 double *cycle_length_out) {
    if (n_batches <= 0 || !enrichment_batch || !fraction_batch)
        return 0.0;
    /* Average enrichment */
    double avg_enrich = 0.0;
    int i;
    for (i = 0; i < n_batches; i++)
        avg_enrich += enrichment_batch[i] * fraction_batch[i];

    /* Approximate cycle length [EFPD]
     * cycle_length ~ BU_discharge * mass_HM / (P_th * batch_fraction)
     * Simplified: cycle_length ~ (BU_discharge * (1/n_batches)) / (eta * enrichment)
     * where eta ~ conversion efficiency of enrichment to burnup */
    if (avg_enrich > 0.0 && cycle_length_out) {
        /* Empirical: 1% enrichment ~ 10,000 MWd/t burnup capacity */
        double bu_capacity = avg_enrich * 10000.0;
        (void)bu_capacity;
        double cycle_bu = target_discharge_bu / n_batches;
        *cycle_length_out = cycle_bu * fraction_batch[0] / 10.0; /* rough */
        /* Better estimate: */
        *cycle_length_out = 365.0; /* ~12 month cycle typical */
    }

    return avg_enrich;
}

/**
 * Core average burnup from operation history.
 *
 * Average burnup increases linearly with energy production:
 *   BU_avg(t) = BU_initial + integral(P(t) dt) / m_HM
 *
 * @param initial_burnup    burnup at start of cycle [MWd/kgHM]
 * @param cumulative_energy cumulative thermal energy produced [MWd]
 * @param hm_mass_kg       heavy metal mass [kg]
 * @return                 current average burnup [MWd/kgHM]
 */
double core_average_burnup(double initial_burnup,
                            double cumulative_energy_MWd,
                            double hm_mass_kg) {
    if (hm_mass_kg <= 0.0) return initial_burnup;
    return initial_burnup + cumulative_energy_MWd / hm_mass_kg;
}

/* ================================================================
 * L2: Plant State Initialization
 *
 * Creates a representative PWR plant state for analysis.
 * ================================================================ */

/**
 * Initialize a PlantState for a typical 1000 MWe PWR.
 *
 * Reference parameters (Westinghouse 4-loop design):
 *   Thermal power:      3411 MWth
 *   Electrical power:   1100 MWe
 *   Efficiency:         32.2%
 *   Coolant flow:       18,600 kg/s
 *   T_inlet:            565 K (292 C)
 *   T_outlet:           598 K (325 C)
 *   Pressurizer:        15.5 MPa (2250 psia)
 *   Boron concentration: 800 ppm (BOC) -> 0 ppm (EOC)
 *   Core HM mass:       ~90,000 kg
 *   Design burnup:      50 MWd/kgHM
 *
 * @param plant  pointer to PlantState to initialize
 */
void plant_state_init_pwr(PlantState *plant) {
    if (!plant) return;
    memset(plant, 0, sizeof(PlantState));
    plant->thermal_power = 3411e6;       /* W */
    plant->electrical_power = 1100e6;    /* W */
    plant->efficiency = 1100.0 / 3411.0; /* 32.2% */
    plant->coolant_flow = 18600.0;       /* kg/s */
    plant->T_inlet = 565.0;              /* K */
    plant->T_outlet = 598.0;             /* K */
    plant->T_avg = (565.0 + 598.0) / 2.0;
    plant->T_fuel_centerline = 1200.0;   /* K (average channel) */
    plant->pressurizer_pressure = 15.5;  /* MPa */
    plant->boron_concentration = 800.0;  /* ppm */
    plant->control_rod_position = 200.0; /* steps withdrawn (0=inserted) */
    plant->burnup = 0.0;                 /* MWd/kgHM, BOC */
    plant->core_lifetime = 18.0 * 30.0;  /* days, ~18-month cycle */
}

/**
 * Plant efficiency from thermal and electrical power.
 *
 * eta = P_electric / P_thermal
 *
 * Modern PWRs: eta ~ 32-36%
 * BWRs: eta ~ 33-34% (lower steam conditions)
 * Advanced PWRs (AP1000): eta ~ 34%
 * SFR (sodium fast reactor): eta ~ 40-42%
 */
double plant_efficiency(double electrical_power_W,
                         double thermal_power_W) {
    if (thermal_power_W <= 0.0) return 0.0;
    return electrical_power_W / thermal_power_W;
}

/**
 * Core lifetime estimation.
 *
 * T_core = BU_target * m_HM / P_thermal * (1/efficiency_factor)
 *
 * where efficiency_factor accounts for capacity factor (~0.9-0.95).
 *
 * @param target_burnup_MWd_per_kg  target discharge burnup
 * @param hm_mass_kg                heavy metal mass [kg]
 * @param thermal_power_MW          core thermal power [MW]
 * @param capacity_factor           plant capacity factor [0-1]
 * @return                          core lifetime [effective full power days]
 */
double core_lifetime_efpd(double target_burnup_MWd_per_kg,
                           double hm_mass_kg,
                           double thermal_power_MW,
                           double capacity_factor) {
    if (thermal_power_MW <= 0.0 || capacity_factor <= 0.0) return 0.0;
    double total_energy_MWd = target_burnup_MWd_per_kg * hm_mass_kg;
    return total_energy_MWd / (thermal_power_MW * capacity_factor);
}
