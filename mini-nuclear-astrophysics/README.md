# mini-nuclear-astrophysics — Nuclear Astrophysics

> Reference: MIT 22.101 / Iliadis (2015) / Rolfs & Rodney (1988) / B2FH (1957)

## Module Status: COMPLETE ✅

| Level | Status |
|-------|--------|
| L1 Definitions | Complete (10 core definitions) |
| L2 Core Concepts | Complete (10 concepts) |
| L3 Mathematical Structures | Complete (9 structures) |
| L4 Fundamental Laws | Complete (10 laws/theorems) |
| L5 Computational Methods | Complete (7 methods) |
| L6 Canonical Systems | Complete (10 systems) |
| L7 Applications | Complete (6 applications) |
| L8 Advanced Topics | Partial+ (7 topics) |
| L9 Research Frontiers | Partial (5 documented) |
| **Code** | **include/ + src/ = 3985 lines ≥ 3000** |
| **Tests** | **110 assertions, 0 failures** |

## Directory Structure

```
mini-nuclear-astrophysics/
├── README.md                    ← This file
├── Makefile                     ← make test / make check
├── include/
│   ├── nuclear_astro.h          ← Core types, constants, 80+ API declarations
│   ├── reaction_rates.h         ← Specialized rate structures, inline utilities
│   ├── nucleosynthesis.h        ← Chain definitions, abundance patterns
│   ├── nuclear_masses.h         ← FRDM, chart grid, shell corrections
│   └── neutrino_physics.h       ← PMNS mixing, spectra, detection
├── src/
│   ├── reaction_rate.c          ← Gamow peak, S-factor, <σv>, REACLIB, screening
│   ├── nucleosynthesis.c        ← pp chain, CNO cycle, 3α, BBN, Hoyle state
│   ├── nuclear_mass.c           ← Bethe-Weizsäcker, SEMF, Q-values, drip lines
│   ├── neutrino_physics.c       ← Solar ν fluxes, cross sections, MSW, oscillations
│   ├── stellar_burning.c        ← C/Ne/O/Si burning, NSE, SN nucleosynthesis
│   ├── beta_stability.c         ← β-decay, electron capture, Urca, Geiger-Nuttall
│   ├── nuclear_eos.c            ← TOV equations, Skyrme EOS, NS structure
│   └── abundances.c             ← r/s/p-process, reaction networks, GW170817
│   └── NuclearAstrophysics.lean  ← Formal verification: 30+ theorems on
│                                    nuclide parity, pairing sign, magic numbers,
│                                    beta stability, baryon conservation
├── tests/
│   └── test_core.c              ← 110 assertions across 15 test suites
├── examples/
│   ├── solar_pp_chain.c         ← Solar pp chain energy generation demo
│   ├── nucleosynthesis_yields.c ← Site comparison: BBN→AGB→SN→NS merger
│   └── neutron_star_eos.c       ← TOV integration, mass-radius, EOS table
├── docs/
│   ├── knowledge-graph.md       ← L1-L9 knowledge coverage map
│   ├── coverage-report.md       ← Per-level status + self-check
│   ├── gap-report.md            ← Priority gaps + limitations
│   ├── course-alignment.md      ← 9-school course mapping
│   └── course-tree.md           ← Prerequisite dependency tree
└── notebooks/                   ← Reserved for Jupyter notebooks
```

## Core API Reference

### Thermonuclear Reaction Rates

| Function | Description |
|----------|-------------|
| `gamow_peak_energy(Z1,Z2,A_red,T9)` | Gamow peak E0 = (b kT/2)^(2/3) [MeV] |
| `gamow_window_width(Z1,Z2,A_red,T9)` | Δ = 4/√3 √(E0 kT) [MeV] |
| `sommerfeld_parameter(Z1,Z2,A_red,E)` | η = 0.1575 Z1 Z2 √(A_red/E) |
| `s_factor_from_cross_section(σ,E,Z1,Z2,A)` | S(E) = σ E exp(2πη) |
| `reaction_rate_gamow_approx(Z1,Z2,mu,T9,S)` | <σv> via Gaussian Gamow peak |
| `reaction_rate_numerical(Z1,Z2,mu,T9,S,E,Sgrid,N)` | <σv> via Simpson integration |
| `reaction_rate_reaclib(T9,coef[7])` | REACLIB 7-param fit |

### Nucleosynthesis

| Function | Description |
|----------|-------------|
| `pp_chain_energy_release(T9,ρ,X_H,X_He)` | PP chain ε [erg g⁻¹ s⁻¹] |
| `cno_cycle_energy_rate(T9,ρ,X_H,X_CNO)` | CNO cycle ε (Bethe 1939) |
| `triple_alpha_rate(T9,ρ,Y_α)` | ³α → ¹²C rate (Salpeter 1952) |
| `build_pp_chain(chain)` / `build_cno_chain(chain)` | Chain structure builders |

### Nuclear Masses

| Function | Description |
|----------|-------------|
| `bethe_weizsaecker_binding_energy(coeff,A,Z)` | SEMF: B = aᵥA - aₛA²/³ - ... + δ |
| `beta_stability_z(A)` | Z_β = A/(2 + 0.0155 A²/³) |
| `neutron_separation_energy(coeff,A,Z)` | Sₙ = B(A,Z) - B(A-1,Z) |
| `reaction_q_value(coeff,...)` | Q = ΣB_f - ΣB_i |

### Solar Neutrinos

| Function | Description |
|----------|-------------|
| `solar_neutrino_fluxes(fluxes[9])` | BS05/GS98 SSM fluxes |
| `neutrino_cross_section_cl37(E_ν)` | ³⁷Cl(ν,e⁻)³⁷Ar |
| `msw_resonance_density(Δm²,θ,E_ν)` | MSW resonance ρ |
| `neutrino_oscillation_probability(Δm²,θ,L,E)` | Vacuum oscillation P |

### Stellar Burning & Supernovae

| Function | Description |
|----------|-------------|
| `explosive_si_burning_yields(T9,Ye,yields[6])` | SN nucleosynthesis products |
| `presupernova_onion_structure(M[8])` | Pre-SN shell masses |
| `radioactive_decay_heating_rate(t,Ni_mass)` | ⁵⁶Ni→⁵⁶Co→⁵⁶Fe decay heat |

### Nuclear EOS & Neutron Stars

| Function | Description |
|----------|-------------|
| `skyrme_energy_per_nucleon(n)` | Skyrme-type EOS E/A(n) |
| `tov_rk4_step(r,M,P,dr,eos_eps)` | TOV RK4 integration |
| `tidal_deformability(M,R,k₂)` | Λ for GW170817 |
| `neutron_star_binding_energy(M,R)` | |Ω| ≈ 3GM²/5R |

## Core Theorems

1. **Gamow Tunneling Formula**: P(E) ∝ exp(-2πη), η = Z₁Z₂e²/(ℏv)
2. **Bethe-Weizsäcker Mass Formula** (1936): 5-term liquid drop model
3. **Bethe CNO Formula** (1939): ε_CNO ∝ ρ X_H X_CNO T₆^(-2/3) exp(-15.231/T₆^(1/3))
4. **Salpeter Triple-Alpha Rate** (1952): r₃α ∝ ρ² Y_α³ T₉^(-3) exp(-4.4027/T₉)
5. **TOV Equations** (1939): dP/dr = -G(ρ+P/c²)(M+4πr³P/c²)/[r(r-2GM/c²)]
6. **MSW Effect** (1985): ν_e → ν_μ conversion in solar matter
7. **Pairing Sign Trichotomy** (Lean 4): δ > 0 for e-e, δ < 0 for o-o, δ = 0 for odd-A
8. **Baryon Number Conservation** (Lean 4): Σ A_i Y_i = const in closed networks
9. **Iron Peak Endpoint** (Lean 4): Exothermic fusion ends at A=56

## Core Algorithms

1. Simpson integration for thermonuclear reaction rate
2. RK4 ODE solver for nuclear reaction networks
3. RK4 TOV integration for neutron star structure
4. REACLIB 7-parameter fitting formula
5. Gaussian Gamow peak approximation
6. Lean 4 formal verification of nuclide parity and pairing sign

## Reference Textbooks

| Text | Chapters Covered |
|------|-----------------|
| Iliadis "Nuclear Physics of Stars" (2015) | §3-5: Rates, Burning, Nucleosynthesis |
| Rolfs & Rodney "Cauldrons in the Cosmos" (1988) | §3-4: Reactions in Stars |
| Arnett "Supernovae and Nucleosynthesis" (1996) | §4-7: Stellar Evolution, SN |
| Shapiro & Teukolsky (1983) | §8-9: Compact Objects, TOV |
| Bahcall "Neutrino Astrophysics" (1989) | §3-6: Solar Neutrinos |
| B2FH, Rev. Mod. Phys. 29, 547 (1957) | Synthesis of Elements in Stars |

## Build & Test

```bash
make check        # Compile all sources (no linking)
make lib          # Build static library libnuclearastro.a
make test         # Compile and run test suite (110 assertions)
make examples     # Build and run all examples
make clean        # Remove build artifacts
```

