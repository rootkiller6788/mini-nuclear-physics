# Knowledge Graph — mini-nuclear-astrophysics

## L1: Definitions (Complete)

| Concept | Definition | Implementation |
|---------|-----------|---------------|
| Gamow Peak Energy E0 | Energy of max reaction probability: E0 = (b kT/2)^(2/3) | `gamow_peak_energy()` in `reaction_rate.c` |
| Gamow Window Width Δ | Δ = (4/√3) √(E0 kT) | `gamow_window_width()` in `reaction_rate.c` |
| Sommerfeld Parameter η(E) | η = Z1 Z2 e²/(ℏv) = 0.1575 Z1 Z2 √(A_red/E_cm) | `sommerfeld_parameter()` in `reaction_rate.c` |
| Astrophysical S-factor | S(E) = σ(E) E exp(2πη) | `s_factor_from_cross_section()` in `reaction_rate.c` |
| Thermonuclear Reaction Rate | <σv> = (8/πμ)^(1/2) (kT)^(-3/2) ∫ S(E) exp(-E/kT - 2πη) dE | `reaction_rate_gamow_approx()` in `reaction_rate.c` |
| Binding Energy B(A,Z) | Mass deficit: M(A,Z) = Zm_p + Nm_n - B/c² | `bethe_weizsaecker_binding_energy()` in `nuclear_mass.c` |
| Q-value | Q = ΣM_i - ΣM_f = ΣB_f - ΣB_i | `reaction_q_value()` in `nuclear_mass.c` |
| Neutrino Flux | Φ(ν) cm⁻² s⁻¹ at Earth | `solar_neutrino_fluxes()` in `neutrino_physics.c` |
| Beta Stability Line | Z_β = A/(2 + 0.0155 A^(2/3)) | `beta_stability_z()` in `nuclear_mass.c` |
| Neutron/Proton Separation Energy | S_n = B(A,Z) - B(A-1,Z) | `neutron_separation_energy()` in `nuclear_mass.c` |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Quantum Tunneling in Plasma | `gamow_peak_energy()`, `sommerfeld_parameter()` |
| PP Chain Branches (PP-I, PP-II, PP-III) | `pp_chain_energy_release()` in `nucleosynthesis.c` |
| CNO Cycle as Catalyst | `cno_cycle_energy_rate()` in `nucleosynthesis.c` |
| Triple-Alpha Process and Hoyle State | `triple_alpha_rate()`, `hoyle_state_energy()` in `nucleosynthesis.c` |
| Nuclear Statistical Equilibrium (NSE) | `nse_abundance()` in `stellar_burning.c` |
| Solar Neutrino Problem (MSW Effect) | `msw_resonance_density()` in `neutrino_physics.c` |
| r-Process vs s-Process | `r_process_neutron_separation_energy()`, `classical_s_process_abundance()` in `abundances.c` |
| Electron Screening in Plasma | `weak_screening_factor()`, `strong_screening_factor()` in `reaction_rate.c` |
| Onion Shell Structure in Pre-SN | `presupernova_onion_structure()` in `stellar_burning.c` |
| Urca Process in Neutron Stars | `direct_urca_threshold_density()`, `modified_urca_emissivity()` in `beta_stability.c` |

## L3: Mathematical Structures (Complete)

| Structure | Implementation |
|-----------|---------------|
| Maxwell-Boltzmann × Gamow Convolution | `reaction_rate_numerical()` (Simpson integration) |
| Bethe-Weizsäcker Liquid Drop Formula | 5-term polynomial in `bethe_weizsaecker_binding_energy()` |
| Nuclear Reaction Network (ODEs) | `ReactionNetwork` struct + `reaction_network_step_rk4()` |
| TOV Equations (GR) | `tov_dp_dr()`, `tov_rk4_step()` in `nuclear_eos.c` |
| NSE Chemical Equilibrium | `nse_abundance()`, `nse_chemical_potentials()` |
| Fermi Gas Model (degenerate e⁻, n) | `fermi_gas_pressure()`, `relativistic_fermi_pressure()` |
| Polytropic EOS | `polytropic_pressure()` in `nuclear_eos.c` |
| Strutinsky Shell Correction | `strutinsky_shell_correction()` in `nuclear_masses.h` |
| REACLIB 7-param Fit | `reaction_rate_reaclib()` in `reaction_rate.c` |

## L4: Fundamental Laws (Complete)

| Law/Theorem | Implementation |
|-------------|---------------|
| Gamow Tunneling Formula | `gamow_factor()` inline in `reaction_rates.h` |
| Bethe-Weizsäcker Mass Formula | `bethe_weizsaecker_binding_energy()` in `nuclear_mass.c` |
| Salpeter Electron Screening (1954) | `weak_screening_factor()` in `reaction_rate.c` |
| Bethe CNO Cycle Formula (1939) | `cno_cycle_energy_rate()` in `nucleosynthesis.c` |
| Salpeter Triple-Alpha Rate (1952) | `triple_alpha_rate()` in `nucleosynthesis.c` |
| TOV Equations (GR Hydrostatics) | `tov_dp_dr()` in `nuclear_eos.c` |
| Fermi's Golden Rule (β-decay) | `beta_decay_rate_fermi()` in `beta_stability.c` |
| Geiger-Nuttall Law (α-decay) | `geiger_nuttall_law()` in `beta_stability.c` |
| Ikeda Sum Rule (GT transitions) | `gamow_teller_sum_rule()` in `beta_stability.c` |
| Chandrasekhar Mass Limit | `chandrasekhar_mass()` in `stellar_burning.c` |

## L5: Computational Methods (Complete)

| Method | Implementation |
|--------|---------------|
| Simpson Numerical Integration | `reaction_rate_numerical()` in `reaction_rate.c` |
| RK4 ODE Solver (Reaction Network) | `reaction_network_step_rk4()` in `abundances.c` |
| TOV RK4 Integration | `tov_rk4_step()` in `nuclear_eos.c` |
| REACLIB Rate Parameterization | `reaction_rate_reaclib()` in `reaction_rate.c` |
| Gamow Peak Gaussian Approximation | `reaction_rate_gamow_approx()` in `reaction_rate.c` |
| Numerical Differentiation (EOS) | `sound_speed_squared()` in `nuclear_eos.c` |
| SEMF Optimization (stable isobar) | `most_stable_z_for_a()` in `nuclear_mass.c` |

## L6: Canonical Systems (Complete)

| System | Implementation |
|--------|---------------|
| Solar pp Chain | `pp_chain_energy_release()`, `build_pp_chain()` |
| CNO Cycle | `cno_cycle_energy_rate()`, `build_cno_chain()` |
| Triple-Alpha Process | `triple_alpha_rate()`, `build_triple_alpha_chain()` |
| Solar Neutrino Spectrum | `solar_neutrino_fluxes()`, `solar_neutrino_spectrum_*()` |
| 25 M_sun Pre-SN Evolution | `massive_star_burning_stages()`, `presupernova_onion_structure()` |
| Iron Peak Nucleosynthesis | `iron_peak_a()`, `iron_peak_z()`, `nse_abundance()` |
| Neutron star 1.4 M_sun structure | `canonical_neutron_star_radius()`, TOV integration |
| Beta Stability Valley | `beta_stability_z()`, `most_stable_z()` |
| r-Process Waiting Points | `is_r_process_waiting_point()`, `r_process_z_path()` |
| s-Process Abundance Distribution | `classical_s_process_abundance()` |

## L7: Applications (Partial+)

| Application | Implementation |
|-------------|---------------|
| Solar Neutrino Detection (Homestake, GALLEX) | `neutrino_cross_section_cl37()`, `neutrino_cross_section_ga71()` |
| Supernova Nucleosynthesis Yields | `explosive_si_burning_yields()` |
| r-Process in NS Mergers (GW170817) | `ns_merger_rprocess_ejecta_mass()`, `kilonova_peak_luminosity()` |
| Type Ia SN Light Curves | `radioactive_decay_heating_rate()`, `type_ia_peak_luminosity()` |
| Galactic Chemical Evolution | `closed_box_metallicity()`, `fe_h_to_metallicity()` |
| Neutrino Cooling in NS | `modified_urca_emissivity()`, `direct_urca_threshold_density()` |

## L8: Advanced Topics (Partial+)

| Topic | Implementation |
|-------|---------------|
| MSW Neutrino Oscillations in Matter | `msw_resonance_density()`, `neutrino_oscillation_probability()` |
| Nuclear Level Density (Fermi Gas) | `nuclear_level_density()` in `beta_stability.c` |
| p-Process (Photodisintegration) | `is_p_nucleus()`, `nu_p_process_neutron_production_rate()` |
| Skyrme EOS for Neutron Stars | `skyrme_energy_per_nucleon()`, `skyrme_pressure()` |
| Droplet Model (Myers-Swiatecki) | `droplet_model_binding_energy()` in `nuclear_mass.c` |
| Tidal Deformability | `tidal_deformability()` in `nuclear_eos.c` |
| Beta-Delayed Neutron Emission | `beta_delayed_neutron_probability()` in `beta_stability.c` |

## L9: Research Frontiers (Partial)

| Topic | Documentation |
|-------|---------------|
| r-Process Site Debate (NSM vs MHD Jets) | Documented in `abundances.c` comments |
| Lithium Problem in BBN | Documented in `nucleosynthesis.c` (`bbn_lithium_abundance()`) |
| Quark Matter Phase Transition | `quark_matter_pressure()` stub in `nuclear_eos.c` |
| Pair Instability Supernovae (Pop III) | `is_pair_instability_regime()` in `stellar_burning.c` |
| νp-Process in Proton-Rich Winds | `nu_p_process_neutron_production_rate()` placeholder |
