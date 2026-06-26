# Knowledge Graph — mini-nuclear-structure

## L1: Definitions (Complete)

| # | Concept | C Definition | Source File |
|---|---------|-------------|-------------|
| 1 | Nuclear Radius (Hofstadter) | `NuclearRadius` struct | `include/nuclear_structure.h` |
| 2 | Binding Energy (Bethe-Weizsacker) | `BindingEnergy` struct, 5-term decomposition | `include/nuclear_structure.h` |
| 3 | Woods-Saxon Density (2pF) | `WoodsSaxon` struct | `include/nuclear_structure.h` |
| 4 | 3-Parameter Fermi Density | `Fermi3P` struct | `include/nuclear_structure.h` |
| 5 | Nuclear Matter Saturation | `NuclearMatter` struct | `include/nuclear_structure.h` |
| 6 | Form Factor | `FormFactor` struct | `include/nuclear_structure.h` |
| 7 | Radial Moments | `RadialMoments` struct | `include/nuclear_structure.h` |
| 8 | Shell Model State | `ShellState` struct | `include/shell_model.h` |
| 9 | Shell Level (Nilsson) | `ShellLevel` struct | `include/shell_model.h` |
| 10 | Magic Numbers | `MagicNumbers` struct | `include/shell_model.h` |
| 11 | Spin-Orbit Coupling | `SpinOrbit` struct | `include/shell_model.h` |
| 12 | Clebsch-Gordan Coefficient | `ClebschGordan` struct | `include/shell_model.h` |
| 13 | Moment of Inertia | `MomentOfInertia` struct | `include/collective_model.h` |
| 14 | Rotational Band | `RotationalBand` struct | `include/collective_model.h` |
| 15 | Vibrational Spectrum | `VibrationalSpectrum` struct | `include/collective_model.h` |
| 16 | BCS Pairing Gap | `BCSPairing` struct | `include/collective_model.h` |
| 17 | Deformation Parameters | `DeformationParams` struct | `include/nuclear_shapes.h` |
| 18 | Multipole Moment | `MultipoleMoment` struct | `include/nuclear_shapes.h` |
| 19 | Nuclear Shape Type | `ShapeType` enum, `NuclearShape` struct | `include/nuclear_shapes.h` |
| 20 | Reduced Transition Probability | `ReducedTransitionProb` struct | `include/nuclear_shapes.h` |
| 21 | Bohr Hamiltonian Parameters | `BohrHamiltonian` struct | `include/nuclear_shapes.h` |
| 22 | Fundamental Constants | 30+ #define constants | `include/nuclear_constants.h` |

## L2: Core Concepts (Complete)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Liquid Drop Model | `binding_energy_custom()` with volume/surface/Coulomb/asymmetry decomposition |
| 2 | Nuclear Saturation | `nuclear_matter_init()` — rho_sat=0.16/fm^3, E/A=-16 MeV |
| 3 | Woods-Saxon Density Profile | `woods_saxon_density()` — Fermi-Dirac distribution |
| 4 | Neutron Skin | `nuclear_radius_with_skin()` — PREX/PREX-II systematics |
| 5 | Shell Closure / Magic Numbers | `shell_spectrum_build()` — spin-orbit creates gaps |
| 6 | Spin-Orbit Splitting | `spin_orbit_splitting()` — Mayer-Jensen mechanism |
| 7 | jj-Coupling Scheme | `clebsch_gordan_half()` — spin-1/2 coupling to orbital l |
| 8 | Rigid vs Irrotational Rotation | `moment_of_inertia_compute()` — beta2 dependence |
| 9 | Pairing Correlations | `bcs_solve()` — gap equation, Cooper pairs |
| 10 | Prolate / Oblate / Triaxial Shapes | `shape_classify()` — Hill-Wheeler (beta2, gamma) |
| 11 | Shape Coexistence | `shape_from_deformation()` — ellipsoid axes |
| 12 | Giant Resonances (GMR/GQR) | `giant_monopole_energy()`, `giant_quadrupole_energy()` |
| 13 | Anharmonic Vibrator Model | `vib_spectrum_anharmonic()` |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Fermi-Dirac Distribution Family | `woods_saxon_density()`, `fermi_3p_density()` |
| 2 | Radial Moment Integrals | `radial_moments_woods_saxon()` — Simpson quadrature |
| 3 | Fourier Transform (Form Factor) | `form_factor_woods_saxon()` — numerical F(q) |
| 4 | Angular Momentum Algebra (CG) | `clebsch_gordan_half()` — analytical CG for spin-1/2 |
| 5 | Racah W / 6-j Symbols | `six_j_symbol()` — Racah sum formula |
| 6 | Spherical Harmonics | `spherical_harmonic()` — Condon-Shortley phase |
| 7 | Wigner D-matrices | `wigner_d_small()` — J=0.5,1,2 analytical formulas |
| 8 | Legendre Polynomials | `legendre_p()`, `legendre_p_assoc()` — recurrence |
| 9 | BCS Gap Equation (Nonlinear) | `bcs_solve()` — iterative Newton method |
| 10 | VMI Transcendental Equation | `vmi_energy()` — Newton-Raphson root finding |

## L4: Fundamental Laws (Complete)

| # | Law / Theorem | Implementation |
|---|---------------|---------------|
| 1 | Bethe-Weizsacker Mass Formula | `binding_energy_semi_empirical()` — B = a_v*A - a_s*A^(2/3) - a_c*Z(Z-1)/A^(1/3) - a_a*(A-2Z)^2/A + delta |
| 2 | Hofstadter A^(1/3) Radius Law | `nuclear_radius_compute()` — R = r0*A^(1/3) |
| 3 | Nuclear Matter EOS | `nuclear_matter_E_per_A()` — expansion around saturation |
| 4 | Nuclear Matter Pressure = 0 at Saturation | `nuclear_matter_pressure()` — P(rho_sat, 0) = 0 |
| 5 | I(I+1) Rotational Law | `rotational_energies_rigid()` — E(J) = A*J(J+1) |
| 6 | Alaga Rules for E2 Transitions | `rotational_e2_transitions()` — CG coefficient ratios |
| 7 | BCS Gap Equation | `bcs_solve()` — 1/G = sum 1/(2E_k) |
| 8 | Bohr Vibrational Energy | `bohr_vibrational_energy()` — E_n = (n+5/2)*hw |
| 9 | Giant Resonance A^(-1/3) Scaling | `giant_monopole_energy()`, `giant_quadrupole_energy()` |
| 10 | Nilsson Shell Model Hamiltonian | `shell_level_compute()` — HO + ls + l^2 terms |

## L5: Computational Methods (Complete)

| # | Method | Implementation |
|---|--------|---------------|
| 1 | Simpson Quadrature (Form Factor) | `form_factor_woods_saxon()` — 2000-point Simpson |
| 2 | Simpson Quadrature (Radial Moments) | `radial_moments_woods_saxon()` |
| 3 | Numerov Integration (Radial Schrodinger) | `numerov_radial()` — shooting method |
| 4 | BCS Iterative Solver | `bcs_solve()` — gap + number equations |
| 5 | Newton-Raphson (VMI Equation) | `vmi_energy()` — cubic root finding |
| 6 | Shell Filling (Aufbau) | `shell_fill()` — level-by-level occupation |
| 7 | qsort-based Level Ordering | `shell_spectrum_build()` — energy sorting |
| 8 | Three-Term Recurrence (Legendre) | `legendre_p()`, `legendre_p_assoc()` |

## L6: Canonical Systems (Complete)

| # | System | Implementation / Example |
|---|--------|------------------------|
| 1 | Magic Numbers: 2, 8, 20, 28, 50, 82, 126 | `magic_numbers_get()`, example_shell_closure |
| 2 | ^208Pb: Doubly Magic | Binding + radius + density + form factor |
| 3 | ^238U Rotational Band | `example_rotational_band.c` — rigid rotor + VMI |
| 4 | Harmonic Vibrator (Phonon Model) | `vib_spectrum_harmonic()` |
| 5 | Anharmonic Vibrator (U(5) limit) | `vib_spectrum_anharmonic()` |
| 6 | Woods-Saxon for ^16O through ^208Pb | `example_density_profile.c` |
| 7 | Isoscalar Giant Resonances | `giant_monopole_energy()`, `giant_quadrupole_energy()` |
| 8 | Nuclear Matter at Saturation | `nuclear_matter_init()` — canonical Skyrme parameters |

## L7: Applications (Partial+ — 3 items)

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Giant Monopole Resonance (incompressibility probe) | `giant_monopole_energy()` — E_GMR ~ 80/A^(1/3) |
| 2 | Giant Quadrupole Resonance (shape probe) | `giant_quadrupole_energy()` — E_GQR ~ 63/A^(1/3) |
| 3 | Neutron Skin from PREX Measurements | `nuclear_radius_with_skin()` — asymmetry-dependent skin |

## L8: Advanced Topics (Partial — 2 items)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Variable Moment of Inertia (VMI) Model | `vmi_energy()`, `vmi_band()` — beyond rigid rotor |
| 2 | Rotational Backbending Detection | `rotational_backbending_spin()` — band crossing |

## L9: Research Frontiers (Partial — documented)

| # | Topic | Documentation |
|---|-------|--------------|
| 1 | Nuclear Equation of State constraints | `NuclearMatter` struct with full Skyrme parametrization |
| 2 | Neutron star matter (symmetry energy L, K_sym) | `nuclear_matter_E_per_A()` with isospin dependence |

