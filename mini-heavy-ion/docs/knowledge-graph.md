# Knowledge Graph — mini-heavy-ion

## L1: Definitions (Complete)

| ID | Entry | C Struct/Type | Location |
|----|-------|--------------|----------|
| L1.1 | Nuclear species definition | `HI_Nucleus` | heavy_ion_core.h |
| L1.2 | Reaction kinematics | `HI_ReactionKinematics` | heavy_ion_core.h |
| L1.3 | Impact parameter | `HI_ImpactParameter` | heavy_ion_core.h |
| L1.4 | Cross section data | `HI_CrossSection` | heavy_ion_core.h |
| L1.5 | Fission barrier | `HI_FissionBarrier` | heavy_ion_core.h |
| L1.6 | Time evolution trajectory | `HI_TimeEvolution` | heavy_ion_core.h |
| L1.7 | Reaction regime enum | `HI_ReactionRegime` | heavy_ion_core.h |
| L1.8 | Fusion regime enum | `HI_FusionRegime` | heavy_ion_core.h |
| L1.9 | Evaporation channel enum | `HI_EvapChannel` | heavy_ion_core.h |
| L1.10 | Nuclear potential type | `HI_PotentialType`, `HI_Potential` | heavy_ion_potential.h |
| L1.11 | Lean: Nucleus in formal logic | `Nucleus` (Lean 4) | heavy_ion_formalism.lean |
| L1.12 | Lean: ReactionKinematics | `ReactionKinematics` (Lean 4) | heavy_ion_formalism.lean |
| L1.13 | Lean: S-matrix elements | `PartialWave`, `SMatrix` (Lean 4) | heavy_ion_formalism.lean |

## L2: Core Concepts (Complete)

| ID | Entry | Implementation | Location |
|----|-------|---------------|----------|
| L2.1 | Nuclear radius scaling | `nuclear_radius()` | heavy_ion_core.c |
| L2.2 | Touching sphere distance | `touching_distance()` | heavy_ion_core.c |
| L2.3 | Coulomb barrier (point-sphere) | `coulomb_barrier_MeV()` | heavy_ion_core.c |
| L2.4 | Woods-Saxon form factor | `woods_saxon_form_factor()` | heavy_ion_potential.c |
| L2.5 | Proximity potential | `proximity_potential_77_MeV()` | heavy_ion_potential.c |
| L2.6 | Bass model (77, 80) | `bass_potential_77/80_MeV()` | heavy_ion_potential.c |
| L2.7 | Fusion mechanism | `wong_fusion_cross_section_mb()` | heavy_ion_cross_section.c |
| L2.8 | Deep inelastic collisions | `viola_systematics_TKEL_MeV()` | heavy_ion_reaction.c |
| L2.9 | Participant-spectator model | `participant_zone_mass()` | heavy_ion_reaction.c |
| L2.10 | Fusion-evaporation residues | `fusion_evaporation_cross_section_mb()` | heavy_ion_cross_section.c |
| L2.11 | Compound nucleus formation | `compound_nucleus_formation_prob()` | heavy_ion_reaction.c |
| L2.12 | Extra-push model | `extra_push_energy_MeV()` | heavy_ion_reaction.c |

## L3: Mathematical Structures (Complete)

| ID | Entry | Implementation | Location |
|----|-------|---------------|----------|
| L3.1 | Partial wave expansion | `fusion_cross_section_L_sum_mb()` | heavy_ion_cross_section.c |
| L3.2 | S-matrix absorption | `absorption_cross_section_S_matrix_mb()` | heavy_ion_cross_section.c |
| L3.3 | Hill-Wheeler transmission | `hill_wheeler_transmission()` | heavy_ion_potential.c |
| L3.4 | Double folding integral (M3Y) | `double_folding_m3y_MeV()` | heavy_ion_potential.c |
| L3.5 | Proximity force theorem | `proximity_function_phi()` | heavy_ion_potential.c |
| L3.6 | Barrier distribution (Gaussian) | `barrier_distribution_gaussian()` | heavy_ion_potential.c |
| L3.7 | Strutinsky shell correction | `shell_correction_Myers_Swiatecki_MeV()` | heavy_ion_structure.c |
| L3.8 | Fermi gas level density | `level_density_fermi_gas_per_MeV()` | heavy_ion_structure.c |
| L3.9 | S-matrix (Lean formalization) | `SMatrix`, `PartialWave` | heavy_ion_formalism.lean |

## L4: Fundamental Laws (Complete)

| ID | Entry | Theorem/Formula | Location |
|----|-------|-----------------|----------|
| L4.1 | Rutherford scattering | `rutherford_differential_mb_per_sr()` | heavy_ion_cross_section.c |
| L4.2 | Wong fusion formula | `wong_fusion_cross_section_mb()` | heavy_ion_cross_section.c |
| L4.3 | Bethe-Weizsäcker mass formula | `binding_energy_BW_MeV()` | heavy_ion_structure.c |
| L4.4 | Bohr-Wheeler fission theory | `fission_barrier_liquid_drop_MeV()` | heavy_ion_structure.c |
| L4.5 | Weisskopf evaporation | `neutron_evaporation_width_MeV()` | heavy_ion_cross_section.c |
| L4.6 | Glas-Mosel sharp cutoff | `glas_mosel_cross_section_mb()` | heavy_ion_cross_section.c |
| L4.7 | Lean: Hill-Wheeler at barrier | `hill_wheeler_barrier_top` | heavy_ion_formalism.lean |
| L4.8 | Lean: Rutherford angular ratio | `rutherford_angular_ratio` | heavy_ion_formalism.lean |
| L4.9 | Lean: Fission barrier scaling | `fission_barrier_scaling` | heavy_ion_formalism.lean |
| L4.10 | Lean: Coulomb barrier Z1Z2 scaling | `coulomb_barrier_scaling` | heavy_ion_formalism.lean |

## L5: Computational Methods (Complete)

| ID | Entry | Implementation | Location |
|----|-------|---------------|----------|
| L5.1 | RK4 ODE integration | `rk4_step()` | heavy_ion_integration.c |
| L5.2 | RKF45 adaptive integration | `rkf45_step()`, `ode_integrate_adaptive()` | heavy_ion_integration.c |
| L5.3 | Gauss-Legendre quadrature | `gauss_legendre_nodes_weights()`, `integrate_gauss_legendre()` | heavy_ion_integration.c |
| L5.4 | Simpson integration (adaptive) | `integrate_simpson()`, `integrate_simpson_adaptive()` | heavy_ion_integration.c |
| L5.5 | Newton-Raphson root finding | `newton_raphson_1d()` | heavy_ion_integration.c |
| L5.6 | Golden-section minimization | `golden_section_minimize()` | heavy_ion_integration.c |
| L5.7 | Cubic spline interpolation | `cubic_spline_natural()`, `cubic_spline_evaluate()` | heavy_ion_integration.c |
| L5.8 | Monte Carlo impact parameter sampling | `monte_carlo_sample_b_fm()`, `monte_carlo_fusion_cross_section_mb()` | heavy_ion_integration.c |
| L5.9 | Box-Muller Gaussian sampling | `box_muller_gaussian()` | heavy_ion_integration.c |
| L5.10 | Numerical derivatives (3pt, 5pt, 2nd) | `numerical_derivative_central/5pt`, `numerical_second_derivative` | heavy_ion_integration.c |

## L6: Canonical Systems (Complete)

| ID | Entry | Example/Implementation | Location |
|----|-------|----------------------|----------|
| L6.1 | Superheavy element fusion (Ca+Pu) | Example: hot fusion | example_fusion_superheavy.c |
| L6.2 | Cold fusion (Zn+Pb) | Example: cold fusion | example_fusion_superheavy.c |
| L6.3 | Coulomb barrier systematics (16 systems) | Example: barrier table | example_coulomb_barrier.c |
| L6.4 | Deep inelastic: Xe+Bi | Example: Wilczynski plot | example_deep_inelastic.c |
| L6.5 | Island of stability assessment | `island_of_stability_score()` | heavy_ion_structure.c |
| L6.6 | Fission barrier (liquid drop + shell) | `fission_barrier_shell_corrected_MeV()` | heavy_ion_structure.c |
| L6.7 | Neutron skin thickness | `neutron_skin_thickness_fm()` | heavy_ion_structure.c |
| L6.8 | Evaporation cascade | `evaporation_step()`, `evaporation_cascade()` | heavy_ion_reaction.c |
| L6.9 | Bass universal fusion prediction | `bass_fusion_cross_section_mb()` | heavy_ion_cross_section.c |

## L7: Applications (Partial+)

| ID | Entry | Implementation | Status |
|----|-------|---------------|--------|
| L7.1 | Superheavy element synthesis (hot fusion) | example_fusion_superheavy.c | Complete |
| L7.2 | Barrier distribution (coupled-channels) | `barrier_distribution_gaussian()` | Complete |
| L7.3 | Fusion hindrance for SHE | `compound_nucleus_formation_prob()`, extra-push | Complete |
| L7.4 | Nuclear astrophysics (r-process relevance) | `neutron_drip_line_estimate()`, separation energies | Partial |

## L8: Advanced Topics (Partial+)

| ID | Entry | Implementation | Status |
|----|-------|---------------|--------|
| L8.1 | Multi-nucleon transfer | `multinucleon_transfer_prob()` | Complete |
| L8.2 | Double folding with M3Y | `double_folding_m3y_MeV()` | Complete |
| L8.3 | Relativistic heavy-ion kinematics | `gamma_center_of_mass()`, `beam_rapidity()`, `bjorken_energy_density_GeV_per_fm3()` | Complete |
| L8.4 | Breakup and incomplete fusion | `incomplete_fusion_fraction()`, `breakup_probability_simple()` | Complete |
| L8.5 | Quasi-fission competition | `quasi_fission_probability()` | Complete |

## L9: Research Frontiers (Partial)

| ID | Entry | Documentation | Status |
|----|-------|--------------|--------|
| L9.1 | Island of stability (Z=114-126, N=184) | island_of_stability_score; superheavy magic numbers | documented + implemented |
| L9.2 | Tetra-neutron / neutron clusters | not implemented | documented |
| L9.3 | QGP signatures in heavy-ion collisions | bjorken_energy_density (connection point) | partial |
