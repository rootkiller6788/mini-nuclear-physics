# Course Tree -- mini-nuclear-energy

## Prerequisite Knowledge Dependencies

```
mini-nuclear-energy
├── Pre-calculus: Nuclear Physics Basics
│   ├── Atomic structure (Z, A, isotopes)
│   ├── Radioactive decay (alpha, beta, gamma)
│   └── Nuclear binding energy
│
├── Required: Calculus & Differential Equations
│   ├── ODE systems (point kinetics)
│   ├── Eigenvalue problems (criticality)
│   ├── PDE: diffusion equation
│   └── Numerical methods (RK4, Newton-Raphson)
│
├── Required: Thermal Sciences
│   ├── Heat conduction (Fourier's law) --> fuel temperature profile
│   ├── Convection heat transfer --> CHF, DNBR
│   └── Two-phase flow --> void-quality relationship
│
├── Required: Neutron Physics
│   ├── Cross sections (microscopic/macroscopic)
│   ├── Neutron moderation (lethargy, xi)
│   ├── Fick's law of diffusion
│   └── Delayed neutron physics
│
└── This module provides:
    ├── Fission energy & neutron yield
    ├── Neutron diffusion & criticality
    ├── Point reactor kinetics
    ├── Fuel cycle & depletion
    ├── Thermal-hydraulic feedback
    ├── Fission product poisoning (Xe, Sm)
    ├── Decay heat & accident analysis
    └── Reactor core design parameters
```

## Internal File Dependency Graph

```
nuclear_energy.h (constants + types)
├── fission.h ─────────────> fission.c
│   └── nuclide DB, energy, spectrum
│
├── neutron_diffusion.h ───> neutron_diffusion.c
│   └── uses: fission.c (nuclide lookup for cross sections)
│
├── reactor_kinetics.h ────> reactor_kinetics.c
│   └── uses: nuclear_energy.h (constants)
│
├── fuel_cycle.h ──────────> fuel_cycle.c
│   └── uses: fission.c (nuclide cross sections)
│
├── thermal_feedback.h ────> thermal_feedback.c
│   └── uses: nuclear_energy.h (constants)
│
├── (decay_heat.c) ────────> uses: fission.c (recoverable energy)
│
├── (xenon_transient.c) ───> standalone (I-Xe kinetics)
│
└── (reactor_core.c) ──────> uses: fission.c (energy constants)
```

## Learning Pathway

1. **Start**: `fission.c` -- Understand fission energy, cross sections
2. **Then**: `neutron_diffusion.c` -- How neutrons move and multiply
3. **Then**: `reactor_kinetics.c` -- How power changes over time
4. **Advanced**: `fuel_cycle.c` -- Long-term fuel evolution
5. **Advanced**: `thermal_feedback.c` -- Temperature effects on reactivity
6. **Application**: `decay_heat.c` -- Safety implications after shutdown
7. **Application**: `xenon_transient.c` -- Fission product poisoning dynamics
8. **Integration**: `reactor_core.c` -- Full core design synthesis
