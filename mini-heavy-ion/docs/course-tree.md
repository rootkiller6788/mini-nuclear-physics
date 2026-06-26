# Course Tree — mini-heavy-ion

## Prerequisites

```
Classical Mechanics (Newton, Kepler problem)
  └── Non-relativistic scattering theory
        └── Rutherford scattering ✓

Quantum Mechanics (Schrödinger, scattering)
  ├── Partial wave expansion ✓
  ├── Barrier penetration (WKB) ✓
  └── S-matrix formalism ✓

Nuclear Physics (Bethe-Weizsäcker, shell model)
  ├── Liquid drop model ✓
  ├── Nuclear masses and separation energies ✓
  ├── Shell corrections (Strutinsky) ✓
  └── Fission barriers (Bohr-Wheeler) ✓

Statistical Physics (Fermi gas, level density)
  ├── Nuclear level density ✓
  ├── Weisskopf evaporation ✓
  └── Hauser-Feshbach theory (partial)

Electromagnetism (Coulomb potential)
  ├── Point-charge potential ✓
  └── Uniform sphere potential ✓
```

## Module Dependency Graph

```
mini-heavy-ion
├── depends on: mini-nuclear-structure (masses, shell model, fission)
│     └── uses: binding_energy_BW, shell_correction, fission_barrier
├── depends on: mini-nuclear-reactions (cross sections, kinematics)
│     └── uses: Rutherford, partial waves, S-matrix concepts
├── depends on: mini-radioactivity (evaporation, decay)
│     └── uses: Weisskopf widths, level densities
├── depends on: mini-classical-mechanics (trajectories)
│     └── uses: RK4 integration, deflection functions
└── depends on: mini-electromagnetism (Coulomb)
      └── uses: Coulomb potential, electromagnetic transitions
```

## Knowledge Tree Within Module

```
heavy_ion_core (L1-L2: kinematics, definitions)
  ├── heavy_ion_potential (L2-L4: nuclear potentials)
  │     ├── Woods-Saxon, Proximity, Bass → barrier finding
  │     └── Double folding (M3Y) → microscopic potential
  ├── heavy_ion_cross_section (L4-L6: cross sections)
  │     ├── Rutherford → Wong formula → partial-wave sums
  │     ├── Elastic/Fresnel → quarter-point angle
  │     └── Fusion-evaporation → survival probability
  ├── heavy_ion_reaction (L2-L6: reaction mechanisms)
  │     ├── Capture → CN formation → quasi-fission
  │     ├── Deep inelastic → Viola TKEL → Wilczynski plots
  │     ├── Participant-spectator → fragmentation
  │     └── Evaporation cascade → final residue
  ├── heavy_ion_structure (L1-L6: nuclear structure)
  │     ├── Liquid drop → fission barriers → shell corrections
  │     ├── Superheavy → island of stability
  │     └── Level densities → neutron drip line
  ├── heavy_ion_integration (L5: numerical methods)
  │     ├── ODE: RK4, RKF45 adaptive
  │     ├── Quadrature: Gauss-Legendre, Simpson
  │     ├── Root finding: Newton-Raphson, bisection, golden-section
  │     ├── Interpolation: cubic spline
  │     └── Monte Carlo: LCG, Box-Muller
  └── heavy_ion_formalism (L3-L4: Lean 4 proofs)
        ├── Structures: Nucleus, ReactionKinematics, SMatrix, Potential
        └── Theorems: 10 formal statements (T1-T10)
```

## Research Frontiers (L9) Connections

```
Island of Stability (Z=114-126, N=184)
  └── Implemented: island_of_stability_score, superheavy_magic
  └── Future: microscopic-macroscopic global mass models

Quark-Gluon Plasma
  └── Connection: bjorken_energy_density (relativistic HI)
  └── Future: hydrodynamics + lattice EoS interface

Multinucleon Transfer for SHE
  └── Implemented: multinucleon_transfer_prob, optimum_Q_value
  └── Future: time-dependent microscopic models (TDHF, TDRPA)
```
