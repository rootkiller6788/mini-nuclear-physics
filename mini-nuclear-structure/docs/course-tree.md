# Course Tree — mini-nuclear-structure

## Prerequisites

```
mini-nuclear-structure
├── quantum-mechanics (operators, angular momentum, Schrodinger eq)
├── classical-mechanics (rotational dynamics, moment of inertia)
├── electromagnetism (multipole expansion, form factors)
└── mathematical-methods (special functions, numerical integration)
```

## Internal Dependency Graph

```
nuclear_constants.h  (fundamental constants)
    │
    ├── nuclear_structure.h  (radius, binding, density, form factor)
    │   │
    │   └── nuclear_structure.c
    │
    ├── shell_model.h  (magic numbers, spin-orbit, Nilsson, Numerov)
    │   │
    │   ├── depends on: nuclear_constants.h
    │   └── shell_model.c
    │
    ├── collective_model.h  (rotation, vibration, BCS, VMI)
    │   │
    │   ├── depends on: nuclear_constants.h
    │   └── collective_model.c
    │
    └── nuclear_shapes.h  (deformation, moments, Y_lm, Wigner D)
        │
        ├── depends on: nuclear_constants.h
        └── nuclear_shapes.c
```

## Learning Path

1. **Start**: `nuclear_constants.h` — understand fundamental scales (fm, MeV, hbar)
2. **L1-L2**: `nuclear_structure.c` — radius, binding energy, liquid drop model
3. **L3-L4**: `nuclear_structure.c` — Woods-Saxon density, nuclear matter EOS
4. **L1-L4**: `shell_model.c` — magic numbers, spin-orbit coupling
5. **L5**: `shell_model.c` — Numerov integration, shell filling
6. **L1-L4**: `collective_model.c` — rotational I(I+1) rule, BCS theory
7. **L6-L7**: `collective_model.c` — VMI model, giant resonances
8. **L2-L3**: `nuclear_shapes.c` — shapes, spherical harmonics, multipole moments

