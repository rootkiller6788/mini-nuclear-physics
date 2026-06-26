# mini-nuclear-reactions — Nuclear Reaction Theory

> MIT 22.101 Applied Nuclear Physics · Krane Ch.11-14 · Wong Ch.7-10

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (10+ structs — Nuclide, CrossSection, ResonanceParams, OpticalPotential, etc.)
- **L2 Core Concepts**: Complete (10+ — conservation laws, Q-value, compound nucleus, S-factor, lethargy)
- **L3 Math Structures**: Complete (8+ — Mandelstam invariants, partial waves, phase shifts, Jacobians)
- **L4 Fundamental Laws**: Complete (13+ — Q-value eq, Rutherford, Mott, Gamow, Breit-Wigner, Hauser-Feshbach, DWBA, optical theorem, effective range, level density)
- **L5 Computational Methods**: Complete (7+ — Newton solver, Simpson/Gauss-Legendre integration, Doppler broadening)
- **L6 Canonical Systems**: Complete (9+ — DT fusion, Rutherford scattering, neutron 1/v, U-238 resonances, fission, Ramsauer)
- **L7 Applications**: Complete (11+ — pp-chain, CNO, triple-alpha, solar neutrinos, screening, BBN, fusion)
- **L8 Advanced Topics**: Partial (8/10 — multi-level BW, Reich-Moore, R-matrix, coupled-channels, Gilbert-Cameron, spin LD, strong screening)
- **L9 Research Frontiers**: Partial (4/10 — r-process path, NSE, explosive nucleosynthesis, anthropic Hoyle state)

**include/ + src/ total: 4902 lines** (threshold: 3000)

## API Reference

### Core (nuclear_reactions.h)
| Function | Description |
|----------|-------------|
| `nuclear_Q_value()` | Reaction Q-value from mass excesses |
| `threshold_energy_lab()` | Lab-frame threshold energy |
| `threshold_energy_coulomb()` | Threshold with Coulomb barrier |
| `reaction_kinematics_nr()` | Non-relativistic 2-body kinematics |
| `reaction_kinematics_relativistic()` | Relativistic 2-body kinematics |
| `cm_to_lab_transform()` | CM-to-lab frame transformation |
| `reduced_mass_amu()` | Two-body reduced mass |
| `sommerfeld_parameter()` | Sommerfeld parameter eta |
| `wave_number_cm()` | CM wave number |
| `rutherford_dsigma_domega()` | Rutherford differential cross section |
| `mott_dsigma_domega()` | Mott relativistic cross section |
| `geometric_cross_section()` | Black-disk geometric cross section |
| `coulomb_barrier()` | Coulomb barrier height |
| `gamow_penetration_factor()` | WKB Gamow penetrability |
| `s_factor()` | Astrophysical S-factor |
| `one_over_v_cross_section()` | Neutron 1/v absorption |
| `neutron_mean_free_path()` | Neutron mean free path |
| `neutron_xi_average()` | Neutron moderation xi |
| `breit_wigner_single()` | Single-level Breit-Wigner |
| `nuclide_create()` | Nuclide constructor |

### Kinematics (nr_kinematics.h)
| Function | Description |
|----------|-------------|
| `mandelstam_s/t()` | Mandelstam invariants |
| `ejectile_energy_max/min()` | Kinematic limits |
| `missing_mass()` | Missing-mass spectroscopy |
| `solve_ejectile_energy()` | Newton-Raphson solver |
| `four_momentum_set()` | 4-momentum construction |
| `lorentz_boost_z()` | Lorentz boost |
| `invariant_mass_squared()` | Lorentz invariant |
| `rapidity()`, `pseudorapidity()` | Rapidity variables |

### Cross Sections (nr_cross_section.h)
| Function | Description |
|----------|-------------|
| `scattering_amplitude_partial_wave()` | Partial wave expansion |
| `elastic_xs_from_phase_shifts()` | Elastic XS from phase shifts |
| `reaction_xs_from_smatrix()` | Reaction XS from S-matrix |
| `integrate_dsigma_simpson()` | Angular integration |
| `heavy_ion_reaction_xs()` | Kox systematics |
| `ramsauer_cross_section()` | Ramsauer-Townsend effect |
| `gauss_legendre_nodes_weights()` | Gauss-Legendre quadrature |

### Models (nr_models.h)
| Function | Description |
|----------|-------------|
| `optical_potential()` | Complex optical potential |
| `woods_saxon()` | Woods-Saxon form factor |
| `hauser_feshbach_cross_section()` | HF statistical model |
| `dwba_transition_amplitude()` | DWBA direct reaction |
| `optical_potential_bg()` | Becchetti-Greenlees global |

### Resonance (nr_resonance.h)
| Function | Description |
|----------|-------------|
| `breit_wigner_multilevel()` | Multi-level BW with interference |
| `breit_wigner_doppler()` | Doppler-broadened BW |
| `reich_moore_xs()` | Reich-Moore formalism |
| `r_matrix_single_channel()` | R-matrix element |
| `level_density_fermi_gas()` | Bethe level density |
| `level_density_spin()` | Spin-dependent level density |
| `u238_total_xs_resonance()` | U-238 resolved resonance XS |

### Astrophysics (nr_astrophysics.h)
| Function | Description |
|----------|-------------|
| `gamow_peak_energy()` | Gamow peak E0 |
| `nonresonant_reaction_rate()` | Non-resonant thermonuclear rate |
| `narrow_resonance_rate()` | Narrow resonance rate |
| `pp_chain_energy_rate()` | pp-chain epsilon |
| `cno_cycle_energy_rate()` | CNO cycle epsilon |
| `triple_alpha_rate()` | Triple-alpha rate |
| `solar_neutrino_fluxes()` | pp and B8 neutrino fluxes |
| `carbon_burning_rate()` | Carbon burning epsilon |
| `r_process_path()` | r-process path approximation |

## Core Theorems

1. **Q-value**: Q = ΔM_a + ΔM_A − ΔM_b − ΔM_B (energy conservation)
2. **Threshold**: E_th = −Q·(m_a+m_A)/m_A (momentum conservation)
3. **Rutherford**: dσ/dΩ = (Z₁Z₂e²/4E_cm)² · 1/sin⁴(θ/2)
4. **Breit-Wigner**: σ(E) = π·λ²·g·Γ_a·Γ_b / [(E−E_R)² + (Γ/2)²]
5. **Optical Theorem**: Im[f(0)] = (k/4π)·σ_tot
6. **Gamow Factor**: P ≈ exp(−2πη), η = Z₁Z₂e²/ħv
7. **Hauser-Feshbach**: σ_ab = (π/k²)·g·T_a·T_b/ΣT_c
8. **DWBA**: dσ/dΩ = (μ_iμ_f/4π²ħ⁴)·(k_f/k_i)·|T_fi|²

## Directory Structure

```
mini-nuclear-reactions/
├── Makefile                  # make test / make check
├── README.md                 # This file
├── include/                  # 6 header files
│   ├── nuclear_reactions.h   # Core definitions + kinematics + XS
│   ├── nr_kinematics.h       # Mandelstam invariants, 4-momentum
│   ├── nr_cross_section.h    # Partial waves, angular integration
│   ├── nr_models.h           # Optical, Hauser-Feshbach, DWBA
│   ├── nr_resonance.h        # Breit-Wigner, R-matrix, level density
│   └── nr_astrophysics.h     # Thermonuclear rates, screening, stellar
├── src/                      # 7 source files (6 C + 1 Lean)
│   ├── nuclear_reactions.c   # Core kinematics and cross sections
│   ├── nr_kinematics.c       # Specialized kinematics
│   ├── nr_cross_section.c    # Partial wave expansion
│   ├── nr_models.c           # Reaction models
│   ├── nr_resonance.c        # Resonance theory
│   ├── nr_astrophysics.c     # Nuclear astrophysics
│   └── nuclear_reactions.lean # Lean 4 formalization
├── tests/
│   └── test_all.c            # 113 assertions, all passing
├── examples/
│   └── dt_fusion_demo.c      # DT fusion complete analysis
├── docs/
│   ├── knowledge-graph.md    # L1-L9 knowledge map
│   ├── coverage-report.md    # Coverage assessment
│   ├── gap-report.md         # Missing items
│   ├── course-alignment.md   # 9-school mapping
│   └── course-tree.md        # Prerequisite tree
├── benches/                  # Benchmark directory
└── demos/                    # Visualization directory
```

## Quick Start

```bash
make          # compile all objects
make check    # compile + run tests (113 assertions)
make clean    # remove build artifacts
```

## Reference Textbooks

- Krane, "Introductory Nuclear Physics" (1988) Ch. 11-14
- Wong, "Introductory Nuclear Physics" (1998) Ch. 7-10
- Satchler, "Direct Nuclear Reactions" (1983)
- Feshbach, "Theoretical Nuclear Physics" (1992)
- Iliadis, "Nuclear Physics of Stars" (2007, 2nd ed 2015)
- Rolfs & Rodney, "Cauldrons in the Cosmos" (1988)


