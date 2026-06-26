/**
 * fuel_cycle.c -- Nuclear Fuel Cycle Analysis Implementation
 *
 * Implements fuel burnup calculations, Bateman equation depletion,
 * four-factor formula for criticality, conversion/breeding ratios,
 * and heavy metal mass accounting.
 *
 * Knowledge Levels:
 *   L2: Burnup definition, fuel depletion chain, conversion ratio
 *   L4: Bateman equations for isotope transmutation
 *   L5: Matrix exponential depletion, multi-step integration
 *   L6: PWR fuel cycle, xenon equilibrium, four-factor evaluation
 *
 * Reference:
 *   Todreas & Kazimi, Nuclear Systems I, Ch. 2, 9
 *   Cacuci (2010), Handbook of Nuclear Engineering, Vol. 3
 *   Bateman (1910), "Solution of a System of Differential Equations",
 *     Proc. Cambridge Phil. Soc. 15, 423
 */

#include "nuclear_energy.h"
#include "fuel_cycle.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>

/* ================================================================
 * L2: Burnup Calculations
 *
 * Theorem (Burnup):
 *   Burnup is the thermal energy extracted per unit mass of
 *   initial heavy metal (HM) in the fuel:
 *
 *     BU = P * t / m_HM   [MWd/kgHM]
 *
 *   where P = reactor thermal power [MW],
 *         t = irradiation time [days],
 *         m_HM = initial heavy metal mass [kg].
 *
 *   Typical PWR discharge burnup: 45-60 MWd/kgHM
 *   Research reactor fuel: 20-30 MWd/kgHM (lower enrichment)
 *
 *   1 MWd/kgHM corresponds to approximately:
 *     - 0.1% of initial HM atoms fissioned
 *     - 8.64e10 J per kg HM extracted
 *
 *   Burnup is the single most important metric in fuel cycle
 *   economics, determining fuel utilization efficiency.
 * ================================================================ */

double burnup_calculate(double power_MWth, double time_days,
                         double mass_HM_kg) {
    if (mass_HM_kg <= 0.0) return 0.0;
    return power_MWth * time_days / mass_HM_kg;
}

double fuel_mass_from_burnup(double power_MWth, double time_days,
                              double burnup_target) {
    if (burnup_target <= 0.0) return 0.0;
    return power_MWth * time_days / burnup_target;
}

/**
 * Fission fraction: fraction of heavy metal atoms fissioned.
 *
 * Theorem:
 *   F = (BU [MWd/kgHM] * 8.64e10 [J/(MWd*kg)]) /
 *       (N_A * E_fission / M) [J/kg]
 *
 *   where E_fission ~ 3.204e-11 J/fission, M = molar mass [kg/mol].
 *
 *   For UO2 fuel: F ~ 0.001 * BU [MWd/kgHM]
 *   At 50 MWd/kgHM: ~5% of HM atoms fissioned.
 */
double fission_fraction(double burnup, double molar_mass) {
    if (molar_mass <= 0.0) return 0.0;
    double energy_per_kg = burnup * 8.64e10;  /* J per kg HM */
    double energy_per_atom = 200.0 * NE_MEV_TO_J;  /* J per fission */
    double atoms_per_kg = 1000.0 * NE_NAVOGADRO / molar_mass;
    double fissions_per_kg = energy_per_kg / energy_per_atom;
    return fissions_per_kg / atoms_per_kg;
}

/* ================================================================
 * L4: Fuel Depletion -- Bateman Equations
 *
 * Theorem (Bateman Equations):
 *   The time evolution of isotope concentrations under neutron
 *   irradiation is governed by a system of coupled first-order
 *   linear ODEs:
 *
 *     dN_i/dt = sum_{j!=i} (gamma_{j->i} * sigma_j * phi) * N_j
 *               - (sigma_i * phi) * N_i
 *
 *   where gamma_{j->i} is the branching ratio from isotope j to i,
 *   sigma_j is the total removal cross section for isotope j,
 *   phi is the neutron flux.
 *
 *   For the simplified U-Pu chain:
 *     dN_U235/dt = -sigma_a_U235 * phi * N_U235
 *     dN_U238/dt = -sigma_a_U238 * phi * N_U238
 *     dN_Pu239/dt = sigma_c_U238 * phi * N_U238 - sigma_a_Pu239*phi*N_Pu239
 *     dN_Pu240/dt = sigma_c_Pu239 * phi * N_Pu239 - sigma_a_Pu240*phi*N_Pu240
 *     dN_Pu241/dt = sigma_c_Pu240 * phi * N_Pu240 - sigma_a_Pu241*phi*N_Pu241
 *     dN_fp/dt   = sigma_f_U235 * phi * N_U235 + sigma_f_Pu239*phi*N_Pu239
 *                  + sigma_f_Pu241 * phi * N_Pu241
 *
 *   Solution using matrix exponential: N(t) = exp(M * phi * t) * N(0)
 *
 * Reference: Bateman (1910), Proc. Cambridge Phil. Soc. 15, 423
 * ================================================================ */

/**
 * Simplified one-group cross sections for depletion [barn].
 * These are effective one-group cross sections averaged over
 * the PWR neutron spectrum.
 */
static const double sigma_a_U235_eff  = 40.0;   /* U-235 effective absorption */
static const double sigma_f_U235_eff  = 34.0;   /* U-235 effective fission */
static const double sigma_a_U238_eff  = 1.5;    /* U-238 effective absorption */
static const double sigma_c_U238_eff  = 1.2;    /* U-238 capture -> Pu-239 */
static const double sigma_a_Pu239_eff = 80.0;   /* Pu-239 effective absorption */
static const double sigma_f_Pu239_eff = 58.0;   /* Pu-239 effective fission */
static const double sigma_a_Pu240_eff = 60.0;   /* Pu-240 effective absorption */
static const double sigma_c_Pu239_eff = 22.0;   /* Pu-239 capture -> Pu-240 */
static const double sigma_c_Pu240_eff = 45.0;   /* Pu-240 capture -> Pu-241 */
static const double sigma_a_Pu241_eff = 110.0;  /* Pu-241 effective absorption */
static const double sigma_f_Pu241_eff = 85.0;   /* Pu-241 effective fission */

/* UO2 properties */
#define UO2_DENSITY    10.97   /* g/cm^3 at 95% TD */
#define UO2_MOLAR_MASS 270.03  /* g/mol */

FuelComposition fuel_init(double enrichment, double fuel_density_gcc) {
    FuelComposition fc;
    memset(&fc, 0, sizeof(FuelComposition));

    /* Number of UO2 molecules per cm^3 */
    double N_UO2 = fuel_density_gcc * NE_NAVOGADRO / UO2_MOLAR_MASS;

    /* U-235 and U-238 atom densities */
    fc.enrichment = enrichment;
    fc.N_U235 = N_UO2 * enrichment;
    fc.N_U238 = N_UO2 * (1.0 - enrichment);

    /* Initial Pu and FP are zero */
    fc.N_Pu239 = 0.0;
    fc.N_Pu240 = 0.0;
    fc.N_Pu241 = 0.0;
    fc.N_fp    = 0.0;
    fc.N_Xe135 = 0.0;
    fc.N_I135  = 0.0;
    fc.N_Sm149 = 0.0;
    fc.N_Pm149 = 0.0;
    fc.burnup  = 0.0;

    return fc;
}

void fuel_depletion_step(FuelComposition *fuel, double flux,
                          double delta_t, double *burnup_out) {
    if (!fuel || delta_t <= 0.0) return;

    /* Convert cross sections from barn to cm^2 */
    double s_a25 = sigma_a_U235_eff * 1e-24;
    double s_f25 = sigma_f_U235_eff * 1e-24;
    double s_a28 = sigma_a_U238_eff * 1e-24;
    double s_c28 = sigma_c_U238_eff * 1e-24;
    double s_a49 = sigma_a_Pu239_eff * 1e-24;
    double s_f49 = sigma_f_Pu239_eff * 1e-24;
    double s_a40 = sigma_a_Pu240_eff * 1e-24;
    double s_c49 = sigma_c_Pu239_eff * 1e-24;
    double s_c40 = sigma_c_Pu240_eff * 1e-24;
    double s_a41 = sigma_a_Pu241_eff * 1e-24;
    double s_f41 = sigma_f_Pu241_eff * 1e-24;

    double phi_dt = flux * delta_t;

    /* Decay factors (exponential depletion) */
    double decay_U235 = exp(-s_a25 * phi_dt);
    double decay_U238 = exp(-s_a28 * phi_dt);
    double decay_Pu239 = exp(-s_a49 * phi_dt);
    double decay_Pu240 = exp(-s_a40 * phi_dt);
    double decay_Pu241 = exp(-s_a41 * phi_dt);

    /* U-238 capture producing Pu-239 (simplified: Pu-239 from U-238) */
    double prod_Pu239_from_U238 = fuel->N_U238 * (1.0 - decay_U238)
                                  * (s_c28 / s_a28);

    /* Pu-239 capture producing Pu-240 */
    double prod_Pu240_from_Pu239 = fuel->N_Pu239 * (1.0 - decay_Pu239)
                                    * (s_c49 / s_a49);

    /* Pu-240 capture producing Pu-241 */
    double prod_Pu241_from_Pu240 = fuel->N_Pu240 * (1.0 - decay_Pu240)
                                    * (s_c40 / s_a40);

    /* Fission products from U-235 and Pu isotopes */
    double fp_from_U235 = fuel->N_U235 * (1.0 - decay_U235)
                          * (s_f25 / s_a25);
    double fp_from_Pu239 = fuel->N_Pu239 * (1.0 - decay_Pu239)
                           * (s_f49 / s_a49);
    double fp_from_Pu241 = fuel->N_Pu241 * (1.0 - decay_Pu241)
                           * (s_f41 / s_a41);

    /* Update atom densities */
    fuel->N_U235  *= decay_U235;
    fuel->N_U238  *= decay_U238;
    fuel->N_Pu239  = fuel->N_Pu239 * decay_Pu239 + prod_Pu239_from_U238;
    fuel->N_Pu240  = fuel->N_Pu240 * decay_Pu240 + prod_Pu240_from_Pu239;
    fuel->N_Pu241  = fuel->N_Pu241 * decay_Pu241 + prod_Pu241_from_Pu240;
    fuel->N_fp    += fp_from_U235 + fp_from_Pu239 + fp_from_Pu241;

    /* Update burnup [MWd/kgHM] */
    /* Fission energy from fissions in this step */
    double delta_fissions = fp_from_U235 + fp_from_Pu239 + fp_from_Pu241;
    double energy_J = delta_fissions * 200.0 * NE_MEV_TO_J;  /* J per cm^3 */

    /* Convert to burnup increment: BU [MWd/kgHM] = E [J/cm^3] / (rho [kg/cm^3]) / 8.64e10 */
    double delta_bu = energy_J / (UO2_DENSITY * 0.8815 * 1e-3)
                      / 8.64e10;
    /* 0.8815 = mass fraction of HM in UO2 */
    fuel->burnup += delta_bu;

    /* Update enrichment */
    double total_U = fuel->N_U235 + fuel->N_U238;
    fuel->enrichment = (total_U > 0.0) ? fuel->N_U235 / total_U : 0.0;

    if (burnup_out) *burnup_out = fuel->burnup;
}

double fuel_depletion_simulate(
    FuelComposition *fuel, double flux, double total_time_s,
    int n_steps, double *times_out, double *burnup_out,
    double *enrichment_out) {
    if (!fuel || n_steps <= 0) return 0.0;
    double dt = total_time_s / n_steps;
    int i;
    for (i = 0; i < n_steps; i++) {
        double t = i * dt;
        fuel_depletion_step(fuel, flux, dt, NULL);
        if (times_out) times_out[i] = t + dt;
        if (burnup_out) burnup_out[i] = fuel->burnup;
        if (enrichment_out) enrichment_out[i] = fuel->enrichment;
    }
    return fuel->burnup;
}

/* ================================================================
 * L2-L4: Four-Factor Formula
 *
 * Theorem (Four-Factor Formula):
 *   For a thermal reactor, the infinite multiplication factor is:
 *
 *     k_inf = eta * epsilon * p * f
 *
 *   where:
 *     eta    = nu * Sigma_f(fuel) / Sigma_a(fuel)
 *              -- neutrons produced per absorption in fuel
 *     epsilon = fast fission factor
 *              -- enhancement from U-238 fast fission (~1.02-1.08)
 *     p       = resonance escape probability
 *              -- fraction of neutrons that survive slowing down
 *     f       = thermal utilization factor
 *              -- fraction of thermal neutrons absorbed in fuel
 *
 *   The effective multiplication factor includes leakage:
 *     k_eff = k_inf * P_FNL * P_TNL
 *
 *   Criticality requires k_eff = 1, which for a given geometry
 *   and composition determines the critical size or enrichment.
 * ================================================================ */

double four_factor_eta(const MaterialCrossSection *material, double nu) {
    if (!material || material->sigma_a <= 0.0) return 0.0;
    return nu * material->sigma_f / material->sigma_a;
}

/**
 * Resonance escape probability.
 *
 * Theorem (Resonance Escape):
 *   During slowing down, neutrons pass through the epithermal
 *   energy range where U-238 has large absorption resonances.
 *   The probability of avoiding capture is:
 *
 *     p = exp(-(N_U238 * I_eff) / (xi * Sigma_s_mod * N_mod))
 *
 *   where I_eff = effective resonance integral for U-238 [barn]
 *         xi    = average lethargy gain per collision
 *         Sigma_s_mod = moderator scattering cross section [barn]
 *
 *   For hydrogen moderator: xi ~ 1.0 (maximum lethargy gain)
 *   For deuterium: xi ~ 0.726
 *   For carbon: xi ~ 0.158
 *
 *   I_eff for U-238 ranges from ~20 barns (pure metal) to
 *   ~280 barns (dilute in moderator), due to self-shielding.
 */
double resonance_escape_probability(
    double N_U238, double resonance_integral,
    double sigma_s_mod, double N_mod, double xi) {
    if (xi <= 0.0 || sigma_s_mod <= 0.0 || N_mod <= 0.0) return 1.0;
    double numerator = N_U238 * resonance_integral;
    double denominator = xi * sigma_s_mod * N_mod;
    if (denominator <= 0.0) return 0.0;
    return exp(-numerator / denominator);
}

/**
 * Thermal utilization factor.
 *
 * Theorem (Thermal Utilization):
 *   In a homogeneous reactor, the probability that a thermal
 *   neutron is absorbed in the fuel rather than elsewhere:
 *
 *     f = Sigma_a(fuel) / (Sigma_a(fuel) + Sigma_a(mod) + Sigma_a(struct))
 *
 *   where Sigma_a are macroscopic absorption cross sections.
 *
 *   A high thermal utilization factor (f ~ 0.9) is achieved by
 *   using low-absorption moderator (H2O, D2O, graphite) and
 *   structural materials (Zr alloys instead of stainless steel).
 */
double thermal_utilization_factor(
    double sigma_a_fuel, double sigma_a_mod, double sigma_a_struct) {
    double total = sigma_a_fuel + sigma_a_mod + sigma_a_struct;
    if (total <= 0.0) return 0.0;
    return sigma_a_fuel / total;
}

/**
 * Fast non-leakage probability.
 *
 * Theorem (Fermi Age Theory):
 *   P_FNL = 1 / (1 + L_f^2 * B_g^2)
 *   where L_f = sqrt(D_f / Sigma_r) is the fast neutron
 *         diffusion length (or sqrt(tau) in age theory).
 *
 *   For a large power reactor, P_FNL is typically > 0.97.
 */
double fast_nonleakage(double D_f, double sigma_removal, double buckling) {
    if (sigma_removal <= 0.0) return 1.0;
    double L_f2 = D_f / sigma_removal;
    return 1.0 / (1.0 + L_f2 * buckling);
}

/**
 * Thermal non-leakage probability.
 *
 * Theorem:
 *   P_TNL = 1 / (1 + L_th^2 * B_g^2)
 *   where L_th = sqrt(D_th / Sigma_a_th) is the thermal
 *         diffusion length.
 *
 *   For H2O-moderated reactors: L_th ~ 2.8 cm
 *   For D2O-moderated reactors: L_th ~ 170 cm
 *   For graphite-moderated: L_th ~ 50 cm
 */
double thermal_nonleakage(double D_th, double sigma_a_th, double buckling) {
    if (sigma_a_th <= 0.0) return 1.0;
    double L_th2 = D_th / sigma_a_th;
    return 1.0 / (1.0 + L_th2 * buckling);
}

double four_factor_k_eff(const FourFactorFormula *ff) {
    if (!ff) return 0.0;
    return ff->eta * ff->epsilon * ff->p_resonance
           * ff->f_utilization * ff->P_fnl * ff->P_tnl;
}

double six_factor_k_inf(const FourFactorFormula *ff) {
    if (!ff) return 0.0;
    return ff->eta * ff->epsilon * ff->p_resonance * ff->f_utilization;
}

/* ================================================================
 * L2: Conversion and Breeding Ratios
 *
 * Theorem (Conversion Ratio):
 *   CR = (capture rate in fertile isotope) /
 *        (absorption rate in fissile isotope)
 *      = Sigma_c(fertile) / Sigma_a(fissile)
 *
 *   For U-238 -> Pu-239 conversion in LWRs:
 *     CR ~ 0.5-0.6 (typical PWR)
 *     This means ~60% of fissile atoms consumed are replaced
 *     by new Pu-239 from U-238 capture.
 *
 * Theorem (Breeding Ratio):
 *   BR = CR / (1 + alpha)
 *   where alpha = sigma_capture(fissile) / sigma_fission(fissile)
 *
 *   BR > 1 means the reactor produces more fissile material
 *   than it consumes (breeding). Achieved in fast reactors
 *   with U-238/Pu-239 cycle (CR ~ 1.2-1.4, BR ~ 1.0-1.2).
 *   Thermal reactors cannot breed (BR < 1) because eta is
 *   too low after accounting for losses.
 * ================================================================ */

double conversion_ratio(double sigma_c_fertile, double sigma_a_fissile) {
    if (sigma_a_fissile <= 0.0) return 0.0;
    return sigma_c_fertile / sigma_a_fissile;
}

double breeding_ratio(double CR, double sigma_capture, double sigma_fission) {
    if (sigma_fission <= 0.0) return CR;
    double alpha = sigma_capture / sigma_fission;
    return CR / (1.0 + alpha);
}

/* ================================================================
 * L6: Heavy Metal Mass Accounting
 *
 * Theorem (Fuel Mass Accounting):
 *   The heavy metal mass in a fuel pellet:
 *     m_HM_pellet = pi * (D/2)^2 * H * rho_UO2 * f_HM
 *   where f_HM = M_U / M_UO2 = 238.03 / 270.03 = 0.8815
 *
 *   Core heavy metal mass = m_HM_pellet * N_pellets_per_rod
 *                           * N_rods_per_assembly * N_assemblies
 *
 *   For a typical 1000 MWe PWR:
 *     - 193 fuel assemblies
 *     - 264 rods per assembly
 *     - ~380 pellets per rod
 *     - Total HM mass ~ 80,000-100,000 kg
 * ================================================================ */

double heavy_metal_mass_per_pellet(double pellet_diameter_cm,
                                    double pellet_height_cm,
                                    double fuel_density_gcc) {
    if (pellet_diameter_cm <= 0.0 || pellet_height_cm <= 0.0) return 0.0;
    double volume = M_PI * (pellet_diameter_cm / 2.0)
                    * (pellet_diameter_cm / 2.0) * pellet_height_cm;
    double mass_UO2 = volume * fuel_density_gcc;  /* g */
    /* HM fraction in UO2 */
    double f_HM = 238.0289 / UO2_MOLAR_MASS;  /* M_U / M_UO2 = 238.03/270.03 */
    return mass_UO2 * f_HM;  /* g HM per pellet */
}

double core_heavy_metal_mass(double mass_per_pellet_g,
                              int pellets_per_rod, int rods_per_assembly,
                              int n_assemblies) {
    if (pellets_per_rod <= 0 || rods_per_assembly <= 0 || n_assemblies <= 0)
        return 0.0;
    return mass_per_pellet_g * pellets_per_rod
           * rods_per_assembly * n_assemblies / 1000.0;  /* kg */
}
