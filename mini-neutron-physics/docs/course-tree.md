# Course Tree — mini-neutron-physics

## Prerequisite Dependency Tree

```
mini-neutron-physics
├── mini-classical-mechanics (elastic scattering kinematics)
├── mini-quantum-mechanics (nuclear reactions, resonance theory)
├── mini-thermodynamics-statphys (Maxwell-Boltzmann, Doppler broadening)
└── mini-computational-physics (numerical methods)
```

## Internal Dependency Tree (This Module)

```
L1: Definitions
├── L2: Core Concepts (depends on L1)
│   ├── L3: Math Structures (depends on L1-L2)
│   │   ├── L4: Fundamental Laws (depends on L1-L3)
│   │   │   ├── L5: Computational Methods (depends on L1-L4)
│   │   │   │   ├── L6: Canonical Systems (depends on L1-L5)
│   │   │   │   │   ├── L7: Applications (depends on L1-L6)
│   │   │   │   │   │   ├── L8: Advanced Topics (depends on L1-L7)
│   │   │   │   │   │   │   └── L9: Research Frontiers (depends on L1-L8)
```

## File Dependency Map

```
neutron_physics.h (L1 types)
├── neutron_cross_section.h (L1-L3)
├── neutron_diffusion.h (L1-L5)
│   └── neutron_criticality.h (L1-L6, L8)
├── neutron_slowing_down.h (L1-L5)
├── neutron_kinetics.h (L1-L7)
└── neutron_transport.h (L1-L8)

neutron_constants.c (L1, L6)
├── neutron_cross_section.c (L1-L3, L5-L6)
├── neutron_diffusion.c (L1-L5)
├── neutron_criticality.c (L1-L6, L8)
├── neutron_slowing_down.c (L1-L5, L7)
├── neutron_kinetics.c (L1-L7)
├── neutron_transport.c (L1-L8)
└── reactor_core.c (L1-L7) ← depends on all above

neutron_physics.lean (L1-L6 formalization)
```

## Knowledge Flow

1. **Cross Sections** → neutron_constants.c, neutron_cross_section.c
   - Physical constants → thermal data → 1/v law → resonance → Doppler

2. **Diffusion** → neutron_diffusion.c, neutron_criticality.c
   - Fick's law → 1-group equation → FD solver → k-eigenvalue → criticality

3. **Moderation** → neutron_slowing_down.c
   - Scattering kinematics → lethargy → age theory → resonance escape

4. **Kinetics** → neutron_kinetics.c
   - Delayed neutrons → point kinetics → inhour → transients → feedback

5. **Transport** → neutron_transport.c
   - P1 approximation → S_N → collision probability → Monte Carlo

6. **Applications** → reactor_core.c
   - PWR fuel → four-factor → burnup → Fukushima scenario
