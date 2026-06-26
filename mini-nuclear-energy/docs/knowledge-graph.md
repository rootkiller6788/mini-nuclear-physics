# Knowledge Graph -- mini-nuclear-energy

## L1: Definitions (Complete)

| Item | Type | File |
|------|------|------|
| NeutronFlux | struct | nuclear_energy.h |
| MaterialCrossSection | struct | nuclear_energy.h |
| Reactivity | struct | nuclear_energy.h |
| FeedbackCoefficients | struct | nuclear_energy.h |
| FuelComposition | struct | nuclear_energy.h |
| PrecursorState | struct | nuclear_energy.h |
| ReactorState | struct | nuclear_energy.h |
| DecayHeatModel | struct | nuclear_energy.h |
| Diffusion1DSolution | struct | nuclear_energy.h |
| PlantState | struct | nuclear_energy.h |
| FourFactorFormula | struct | nuclear_energy.h |
| NuclideMicroscopicCS | struct | nuclear_energy.h |
| NuclideCS | structure (Lean) | nuclear_energy.lean |
| MaterialXS | structure (Lean) | nuclear_energy.lean |
| FuelComp | structure (Lean) | nuclear_energy.lean |
| ReactorKineticsState | structure (Lean) | nuclear_energy.lean |
| PrecursorGroup | structure (Lean) | nuclear_energy.lean |
| Physical constants (25+) | #define | nuclear_energy.h |
| 13-nuclide database | const array | fission.c |
| 11-group ANS-5.1 data | const array | decay_heat.c |

## L2: Core Concepts (Complete)

| Concept | Implementation | File |
|---------|---------------|------|
| Fission energy release | `fission_energy_per_fission_mev()` | fission.c |
| Fission rate from power | `fissions_per_second_from_power()` | fission.c |
| Neutron yield (nu_bar) | `nu_bar()` | fission.c |
| Fission product yield distribution | `fission_product_yield()` | fission.c |
| Burnup definition | `burnup_calculate()` | fuel_cycle.c |
| Fuel consumption rate | `fissile_consumption_rate()` | fission.c |
| Neutron cross section concept | `macroscopic_xs()` | fission.c |
| Four-factor formula | `four_factor_k_eff()` | fuel_cycle.c |
| Conversion ratio | `conversion_ratio()` | fuel_cycle.c |
| Breeding ratio | `breeding_ratio()` | fuel_cycle.c |
| Doppler feedback | `doppler_coefficient()` | thermal_feedback.c |
| Moderator temperature coefficient | `moderator_temperature_coefficient()` | thermal_feedback.c |
| Void coefficient | `void_coefficient()` | thermal_feedback.c |
| Power coefficient | `power_coefficient()` | thermal_feedback.c |
| Reactivity units (abs/dollar/pcm) | `reactivity_to_dollars/pcm()` | reactor_kinetics.c |
| Nuclide database | `lookup_nuclide()` | fission.c |
| Geometric buckling | `buckling_rect/cyl/sphere/slab()` | neutron_diffusion.c |

## L3: Mathematical Structures (Complete)

| Structure | Implementation | File |
|-----------|---------------|------|
| Watt fission spectrum | `watt_fission_spectrum()` | fission.c |
| Tridiagonal matrix (1D diffusion) | `diffusion_1d_setup_matrices()` | neutron_diffusion.c |
| Block 2x2 matrix (2-group) | `diffusion_2group_setup_matrices()` | neutron_diffusion.c |
| Thomas algorithm | `thomas_solve()` | neutron_diffusion.c |
| Vector infinity norm | `vec_norm_inf()` | neutron_diffusion.c |
| Matrix-vector multiplication | `mat_vec_mul()` | neutron_diffusion.c |
| Point kinetics ODE system (7D) | `point_kinetics_derivatives()` | reactor_kinetics.c |
| I-Xe decay chain (2x2 system) | `ixenon_step()` | xenon_transient.c |
| PrecursorGroup (Lean) | structure + list | nuclear_energy.lean |
| Fuel depletion chain (5x5) | `fuel_depletion_step()` | fuel_cycle.c |

## L4: Fundamental Laws (Complete)

| Law/Theorem | Implementation | File |
|-------------|---------------|------|
| Energy-fission relationship | `total_fissions_from_burnup()` | fission.c |
| Fick's law of neutron diffusion | diffusion matrix setup | neutron_diffusion.c |
| Helmholtz criticality equation | `material_buckling()` | neutron_diffusion.c |
| Point kinetics equations | `point_kinetics_derivatives()` | reactor_kinetics.c |
| Inhour equation | `inhour_equation_rho()` | reactor_kinetics.c |
| Bateman depletion equations | `fuel_depletion_step()` | fuel_cycle.c |
| Four-factor formula | `four_factor_k_eff()` | fuel_cycle.c |
| Resonance escape (Doppler) | `resonance_escape_probability()` | fuel_cycle.c |
| Doppler broadening law | `effective_resonance_integral()` | thermal_feedback.c |
| Energy partitioning theorem | `fission_energy_partition()` | fission.c |
| Reactor period relation | `power_from_period()` | reactor_kinetics.c |
| Prompt jump approximation | `prompt_jump_ratio()` | reactor_kinetics.c |
| Cylindrical heat conduction | `fuel_centerline_temperature()` | thermal_feedback.c |
| Burnup additivity (Lean) | `burnup_additive` | nuclear_energy.lean |
| k_eff decomposition (Lean) | `k_eff_decomposition` | nuclear_energy.lean |

## L5: Computational Methods (Complete)

| Method | Implementation | File |
|--------|---------------|------|
| Thomas tridiagonal solver (O(n)) | `thomas_solve()` | neutron_diffusion.c |
| Power iteration for eigenvalue | `diffusion_power_iteration()` | neutron_diffusion.c |
| Runge-Kutta 4 (RK4) | `point_kinetics_rk4_step()` | reactor_kinetics.c |
| Newton-Raphson (Inhour solver) | `inhour_solve_period()` | reactor_kinetics.c |
| Analytical matrix exponential (depletion) | `fuel_depletion_step()` | fuel_cycle.c |
| Golden-section search (xenon peak) | `xenon_peak_find()` | xenon_transient.c |
| 2-group block iteration | `diffusion_2group_power_iteration()` | neutron_diffusion.c |
| Simpson integration (decay energy) | `decay_energy_integrated()` | decay_heat.c |
| Iterative core uncover estimation | `fukushima_core_uncover_time()` | decay_heat.c |
| Recurrence solver (precursor equilibrium) | `reactor_state_init()` | reactor_kinetics.c |

## L6: Canonical Systems (Complete)

| System | Implementation | File |
|--------|---------------|------|
| Bare slab reactor criticality | `diffusion_1d_solve_bare_slab()` | neutron_diffusion.c |
| Reflected slab reactor | `reflected_slab_k_eff()` | neutron_diffusion.c |
| Point kinetics step transient | `point_kinetics_simulate()` | reactor_kinetics.c |
| Reactor scram analysis | `is_prompt_critical()` | reactor_kinetics.c |
| PWR fuel cycle (18-month) | `fuel_depletion_simulate()` | fuel_cycle.c |
| Xenon equilibrium | `xenon_equilibrium_conc()` | xenon_transient.c |
| Post-shutdown xenon transient | `xenon_post_shutdown()` | xenon_transient.c |
| Samarium poisoning | `samarium_equilibrium_conc()` | xenon_transient.c |
| PWR core thermal limits | `dnbr_calculate()` | reactor_core.c |
| Fuel rod temperature profile | `fuel_centerline_temperature()` | thermal_feedback.c |
| Axial/radial power distribution | `axial_power_shape()` | reactor_core.c |
| Void-quality relationship | `void_to_quality()` | thermal_feedback.c |
| Four-factor BOC evaluation | examples/example_fuel_cycle.c | examples |

## L7: Applications (Partial+)

| Application | Implementation | File |
|-------------|---------------|------|
| Fukushima scenario analysis | `fukushima_core_uncover_time()` | decay_heat.c |
| W-3 CHF correlation (PWR design) | `w3_chf_correlation()` | reactor_core.c |
| Core loading pattern optimization | `loading_pattern_evaluate()` | reactor_core.c |
| Plant state model (PWR) | `plant_state_init_pwr()` | reactor_core.c |
| Integrated decay energy calculation | `decay_energy_integrated()` | decay_heat.c |
| Cooling flow requirement | `cooling_flow_required()` | decay_heat.c |

## L8: Advanced Topics (Partial+)

| Topic | Status | File |
|-------|--------|------|
| 2-group diffusion theory | Implemented | neutron_diffusion.c |
| Stiff ODE handling (RK4) | Implemented | reactor_kinetics.c |
| Monte Carlo transport concepts | Documented | README.md |
| Stochastic kinetics concepts | Documented | README.md |

## L9: Research Frontiers (Partial)

| Frontier | Status |
|----------|--------|
| Gen-IV reactor concepts | Documented in README.md |
| Accident-tolerant fuel | Documented |
| Small modular reactors (SMR) | Documented |
| Molten salt reactor physics | Documented |
