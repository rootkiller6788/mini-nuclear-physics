# Course Tree — mini-nuclear-astrophysics

## Prerequisites

```
Nuclear Physics (basic)
  ├── Nuclear binding energy, mass formula
  ├── Radioactive decay (α, β, γ)
  ├── Nuclear reactions (cross sections, Q-values)
  └── Nuclear structure (shell model basics)

Quantum Mechanics
  ├── Tunneling (WKB approximation)
  ├── Scattering theory (partial wave expansion)
  └── Fermi's Golden Rule

Thermodynamics & Statistical Mechanics
  ├── Maxwell-Boltzmann distribution
  ├── Fermi-Dirac (degenerate electrons/neutrons)
  ├── Chemical equilibrium (Saha equation)
  └── Equation of state

Stellar Astrophysics
  ├── Stellar structure equations
  ├── Energy transport
  ├── Hydrostatic equilibrium
  └── Stellar evolution overview

General Relativity
  ├── TOV equations (for compact objects)
  └── Spacetime metric (Schwarzschild)
```

## Module Internal Dependencies

```
nuclear_astro.h (core types, constants)
  ├── reaction_rate.c + reaction_rates.h
  │     └── (Gamow peak, S-factor, <σv>)
  ├── nuclear_mass.c + nuclear_masses.h
  │     └── (Bethe-Weizsäcker, stability, Q-values)
  ├── nucleosynthesis.c + nucleosynthesis.h
  │     └── (pp chain, CNO, 3α, BBN) [depends on reaction_rate, nuclear_mass]
  ├── neutrino_physics.c + neutrino_physics.h
  │     └── (solar neutrinos, MSW) [depends on nucleosynthesis]
  ├── stellar_burning.c
  │     └── (advanced burning, NSE, SN) [depends on nucleosynthesis, neutrino_physics]
  ├── beta_stability.c
  │     └── (beta decay, EC, Urca) [depends on nuclear_mass]
  ├── nuclear_eos.c
  │     └── (TOV, Skyrme, polytropes) [depends on nuclear_mass]
  └── abundances.c
        └── (r/s/p-process, reaction networks) [depends on all above]
```

## Topological Order (Build Order)

1. `include/nuclear_astro.h` — Foundation types
2. `include/reaction_rates.h` — Inline utilities
3. `include/nuclear_masses.h` — Mass model structures
4. `include/nucleosynthesis.h` — Chain definitions
5. `include/neutrino_physics.h` — Neutrino structures
6. `src/reaction_rate.c` — Core rate calculations (standalone)
7. `src/nuclear_mass.c` — Mass models (standalone)
8. `src/nucleosynthesis.c` — Chains (uses 6, 7)
9. `src/neutrino_physics.c` — Neutrinos (uses 8)
10. `src/stellar_burning.c` — Burning stages (uses 8, 9)
11. `src/beta_stability.c` — Beta decay (uses 7)
12. `src/nuclear_eos.c` — EOS / TOV (uses 7)
13. `src/abundances.c` — Abundances (uses 6-12)

## Research Frontier Path (L9)

```
Current Module (L1-L8)
  ↓
  FRDM Mass Model (L9: improved accuracy)
  ↓
  Full r-process Network (~3000 nuclides, L9)
  ↓
  Multi-D Neutrino Transport (L9: CCSNe)
  ↓
  Quark-Hadron Phase Transition EOS (L9: hybrid stars)
  ↓
  Pop III Nucleosynthesis (L9: first stars)
```
