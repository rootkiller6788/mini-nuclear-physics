# Course Alignment -- mini-nuclear-energy

## Nine-School Course Mapping

### MIT -- 22.101 Applied Nuclear Physics

| Topic | Ch. | Implementation |
|-------|-----|---------------|
| Fission physics & energy release | 1-2 | `fission.c` |
| Neutron cross sections | 3 | `fission.c` (nuclide database) |
| Neutron diffusion theory | 5 | `neutron_diffusion.c` |
| Point reactor kinetics | 6 | `reactor_kinetics.c` |
| Reactivity feedback | 7 | `thermal_feedback.c` |
| Fuel depletion & burnup | 9 | `fuel_cycle.c` |
| Xenon & Samarium poisoning | 10 | `xenon_transient.c` |

### Berkeley -- NE 150 Nuclear Reactor Theory

| Topic | Implementation |
|-------|---------------|
| One-group diffusion | `diffusion_1d_setup_matrices()` |
| Two-group theory | `diffusion_2group_setup_matrices()` |
| Reflected reactors | `reflected_slab_k_eff()` |
| Inhour equation | `inhour_equation_rho()` |
| Prompt jump | `prompt_jump_ratio()` |

### Princeton -- MAE 528 Nuclear Engineering

| Topic | Implementation |
|-------|---------------|
| Core thermal-hydraulics | `thermal_feedback.c` |
| CHF / DNBR | `w3_chf_correlation()`, `dnbr_calculate()` |
| Fuel temperature profile | `uel_centerline_temperature()` |
| Plant state model | `plant_state_init_pwr()` |

### Caltech -- Ph/APh 140 Nuclear Physics

| Topic | Implementation |
|-------|---------------|
| Nuclear fission theory | `fission_energy_partition()` |
| Fission product yields | `fission_product_yield()` |
| Watt spectrum | `watt_fission_spectrum()` |
| Delayed neutrons | `delayed_neutron_data()` |

### Cambridge -- Part II Nuclear Physics

| Topic | Implementation |
|-------|---------------|
| Decay chains | `fuel_depletion_step()` |
| Fission product poisoning | `xenon_transient.c` |
| Bateman equations | `fuel_depletion_step()` |

### Oxford -- Reactor Physics & Technology

| Topic | Implementation |
|-------|---------------|
| Four-factor formula | `four_factor_k_eff()` |
| Conversion & breeding | `conversion_ratio()`, `breeding_ratio()` |
| Fuel cycle analysis | `fuel_cycle.c` |

### ETH -- 151-0160 Nuclear Energy Systems

| Topic | Implementation |
|-------|---------------|
| PWR/BWR design parameters | `reactor_core.c` |
| Safety analysis | `is_prompt_critical()`, `reactivity_insertion_limit()` |
| Decay heat removal | `decay_heat.c` |
| Fukushima scenario | `fukushima_core_uncover_time()` |

### Stanford -- PHYSICS 370/450

| Topic | Implementation |
|-------|---------------|
| Advanced kinetics | `point_kinetics_rk4_step()` |
| Reactivity feedback coupling | `total_feedback_reactivity()` |
| Void-quality two-phase flow | `void_to_quality()` |

### 东京大学 -- 原子力工学

| Topic | Implementation |
|-------|---------------|
| Decay heat analysis | `decay_heat_ans_51_multigroup()` |
| Severe accident estimation | `fukushima_core_uncover_time()` |
| Reactor safety limits | `reactivity_insertion_limit()` |
