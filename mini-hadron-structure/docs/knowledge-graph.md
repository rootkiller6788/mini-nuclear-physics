# Knowledge Graph — mini-hadron-structure

## L1: Definitions (Complete ✅)

| Entry | C Implementation | Lean Definition | Status |
|-------|-----------------|-----------------|--------|
| Quark flavors (u,d,s,c,b,t) | `QuarkFlavor` enum in `hadron.h` | `inductive QuarkFlavor` in `hadron.lean` | Complete |
| Hadron types (meson, baryon, exotic) | `HadronType` enum in `hadron.h` | `inductive HadronType` in `hadron.lean` | Complete |
| Quantum numbers (J^P, I, S, C, B, T) | `QuantumNumbers` struct in `hadron.h` | `structure QuantumNumbers` in `hadron.lean` | Complete |
| Constituent quark masses | `CQM_MASS_*` macros in `quark_model.h` | — | Complete |
| Current quark masses (MS-bar) | `CURRENT_MASS_*` macros in `quark_model.h` | — | Complete |
| QCD scale Λ_QCD | `QCD_LAMBDA_*` macros in `qcd_potentials.h` | — | Complete |
| Pion decay constant f_π | `CHIRAL_FPI_GEV` in `chiral_symmetry.h` | — | Complete |
| Chiral condensate B₀ | `CHIRAL_B0_GEV` in `chiral_symmetry.h` | — | Complete |
| Bag model parameters B, Z₀, α_s | `MITBagParams` struct in `bag_model.h` | — | Complete |
| Form factor definitions F₁, F₂, G_E, G_M | Functions in `hadron_structure.h` | — | Complete |
| DIS kinematic variables x, y, W, Q² | Functions in `hadron_structure.h` | — | Complete |

## L2: Core Concepts (Complete ✅)

| Concept | Implementation | Status |
|---------|---------------|--------|
| Gell-Mann–Nishijima formula | `gell_mann_nishijima_charge()` in `hadron.c` | Complete |
| Hypercharge | `hypercharge_olds()`, `hypercharge_generalized()` | Complete |
| Isospin from quark content | `isospin_from_quarks()` in `hadron.c` | Complete |
| G-parity of mesons | `g_parity_meson()` in `hadron.c` | Complete |
| C-parity eigenstates | `is_c_eigenstate()` in `hadron.c` | Complete |
| Pauli exclusion for baryons | `pauli_allowed_baryon()` in `hadron.c` | Complete |
| Color singlet condition (baryon) | `is_color_singlet_baryon()` in `quark_model.c` | Complete |
| Color singlet condition (meson) | `is_color_singlet_meson()` in `quark_model.c` | Complete |
| Confinement (bag model) | `bag_volume_energy()` in `bag_model.c` | Complete |
| Asymptotic freedom | `alpha_s_1loop()`, `qcd_beta_function_1loop()` in `qcd_potentials.c` | Complete |
| Spontaneous χSB | `chiral_condensate_*()` in `chiral_symmetry.c` | Complete |

## L3: Mathematical Structures (Complete ✅)

| Structure | Implementation | Status |
|-----------|---------------|--------|
| Gell-Mann matrices λ_a (a=1..8) | `gell_mann_matrix()` in `quark_model.c` | Complete |
| SU(3) structure constants f_{abc} | `su3_structure_constant_f()` in `quark_model.c` | Complete |
| SU(3) symmetric constants d_{abc} | `su3_symmetric_constant_d()` in `quark_model.c` | Complete |
| SU(3) quadratic Casimir | `su3_casimir()` in `quark_model.c` | Complete |
| SU(6) spin-flavor decomposition | `su6_baryon_multiplet_dim()` in `quark_model.c` | Complete |
| SU(N) group dimensions | `su_N_dimension()` in `chiral_symmetry.c` | Complete |
| Chiral group SU(N)_L × SU(N)_R | `chiral_n_goldstone_bosons()` in `chiral_symmetry.c` | Complete |
| Nonlinear sigma model U(x) | `chiral_field_u2()` in `chiral_symmetry.c` | Complete |
| Color SU(3): Levi-Civita ε_{ijk} | `leviCivitaColor` in `hadron.lean` | Complete |
| One-gluon exchange color factors | `color_factor_oge()` in `quark_model.c` | Complete |

## L4: Fundamental Laws (Complete ✅)

| Law/Theorem | C Implementation | Lean Proof | Status |
|-------------|-----------------|------------|--------|
| Gell-Mann–Okubo (baryon octet) | `gmo_baryon_octet_mass()` in `quark_model.c` | `gmo_equal_spacing` in `hadron.lean` | Complete |
| Gell-Mann–Okubo (baryon decuplet) | `gmo_baryon_decuplet_mass()` in `quark_model.c` | `gmo_decuplet_equal_spacing` in `hadron.lean` | Complete |
| Gell-Mann–Okubo (meson octet) | `gmo_meson_octet_mass_sq()` in `quark_model.c` | — | Complete |
| Coleman-Glashow (magnetic moments) | `coleman_glashow_moments()` in `quark_model.c` | — | Complete |
| GMOR relation | `gmor_pion_mass_GeV()` in `chiral_symmetry.c` | `gmor_m_pi_sq_positive` in `hadron.lean` | Complete |
| PCAC | `pcac_divergence_GeV3()` in `chiral_symmetry.c` | — | Complete |
| Goldberger-Treiman | `goldberger_treiman_g_piNN()` in `chiral_symmetry.c` | — | Complete |
| Callan-Gross | `callan_gross_ratio()` in `hadron_structure.c` | — | Complete |
| Gottfried sum rule | `gottfried_integrand()` in `hadron_structure.c` | — | Complete |
| Weinberg low-energy theorems | `pipi_scattering_amplitude_LO()` in `chiral_symmetry.c` | — | Complete |

## L5: Computational Methods (Complete ✅)

| Method | Implementation | Complexity | Status |
|--------|---------------|------------|--------|
| Numerov radial Schrödinger solver | `numerov_solve()` in `qcd_potentials.c` | O(N)/iter | Complete |
| Shooting method (bisection) | Inside `numerov_solve()` | O(log(1/ε)) | Complete |
| Simpson rule integration | `simpson_integrate()` in `hadron_structure.c` | O(N) | Complete |
| DGLAP convolution (Euler) | `dglap_evolve_step()` in `hadron_structure.c` | O(N²)/step | Complete |
| Bisection (equilibrium radius) | `bag_equilibrium_radius()` in `bag_model.c` | O(log(1/ε)) | Complete |
| QCD β-function evaluation | `qcd_beta_function_1loop()` in `qcd_potentials.c` | O(1) | Complete |

## L6: Canonical Systems (Complete ✅)

| System | Implementation | Status |
|--------|---------------|--------|
| Charmonium spectrum (cc̄) | `quarkonium_mass_GeV()` + `example_quarkonium.c` | Complete |
| Bottomonium spectrum (bb̄) | `quarkonium_mass_GeV()` + `example_quarkonium.c` | Complete |
| Baryon octet masses | `gmo_baryon_octet_mass()` | Complete |
| Baryon decuplet masses | `gmo_baryon_decuplet_mass()` | Complete |
| MIT bag model hadrons | `bag_model_baryon_spectrum()`, `bag_model_meson_spectrum()` | Complete |
| Proton EM form factors | `dipole_form_factor()`, `kelly_form_factor_ratio()` | Complete |
| ππ scattering at threshold | `pipi_scattering_amplitude_LO()` | Complete |
| DIS on proton | `structure_function_F2_proton()`, `dis_invariant_mass_GeV()` | Complete |

## L7: Applications (Complete ✅)

| Application | Implementation | Status |
|-------------|---------------|--------|
| Chiral perturbation theory (O(p²)) | `chiral_lagrangian_kinetic_O_p2()`, `chiral_lagrangian_mass_O_p2()` | Complete |
| Pion-pion scattering lengths (Weinberg) | `pipi_scattering_length_I0_LO()`, `pipi_scattering_length_I2_LO()` | Complete |
| Nucleon sigma term | `nucleon_sigma_term_GeV()` in `chiral_symmetry.c` | Complete |
| Strangeness content of nucleon | `strangeness_content_y()` in `chiral_symmetry.c` | Complete |
| GMO pseudoscalar check | `gmo_pseudoscalar_check()` in `chiral_symmetry.c` | Complete |
| πN coupling from GT relation | `goldberger_treiman_g_piNN()` in `chiral_symmetry.c` | Complete |

## L8: Advanced Topics (Complete ✅)

| Topic | Implementation | Status |
|-------|---------------|--------|
| DGLAP evolution (LO) | `dglap_evolve_step()` in `hadron_structure.c` | Complete |
| LO splitting functions P_qq, P_qg, P_gq, P_gg | `dglap_P_*_LO()` in `hadron_structure.c` | Complete |
| Momentum sum rule | `momentum_sum_rule()` in `hadron_structure.c` | Complete |
| QCD running coupling (2-loop) | `alpha_s_2loop()` in `qcd_potentials.c` | Complete |
| Screened potential (string breaking) | `screened_potential_GeV()` in `qcd_potentials.c` | Complete |
| Richardson potential (asymp. freedom → confinement) | `richardson_potential_GeV()` in `qcd_potentials.c` | Complete |

## L9: Research Frontiers (Partial 📋)

| Topic | Status | Notes |
|-------|--------|-------|
| Exotic hadrons (tetraquarks, pentaquarks) | Documented | Types defined, spectroscopy not implemented |
| Glueballs and hybrids | Documented | `HADRON_GLUEBALL`, `HADRON_HYBRID` types defined |
| Lattice QCD potentials | — | Requires lattice simulation infrastructure |
| Generalized Parton Distributions (GPDs) | — | Beyond scope of current implementation |
| AdS/QCD holographic models | — | Documented reference only |
| ChPT at O(p⁴) and O(p⁶) | — | Currently only O(p²) implemented |
| Spin structure functions g₁, g₂ | — | Definitions present, no full implementation |
