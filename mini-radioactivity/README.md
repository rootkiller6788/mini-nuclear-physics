# mini-radioactivity — Radioactive Decay Physics

> Reference: MIT 22.101 / Krane Ch.6-8 / Knoll Ch.3 / Cherry-Sorenson-Phelps

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (7 structs/enums, 13 decay modes, Nuclide type)
- **L2 Core Concepts**: Complete (decay law, activity, half-life, mean lifetime, units)
- **L3 Math Structures**: Complete (Poisson/Binomial statistics, Q-value, mixture)
- **L4 Fundamental Laws**: Complete (Gamow, Fermi, Weisskopf, Bateman, MIRD)
- **L5 Algorithms/Methods**: Complete (Simpson, Euler, Newton, linear regression)
- **L6 Canonical Systems**: Complete (4 natural chains, 14C, U-Pb, K-Ar, Rb-Sr)
- **L7 Applications**: Complete (20 medical isotopes, PET, brachytherapy, dosimetry)
- **L8 Advanced Topics**: Partial (hindrance, massive neutrino, K-isomers)
- **L9 Research Frontiers**: Partial (TAT, 0nu-bb, nuclear chronometers — documented)

**Score: 16/18** (L1-L7 Complete = 14, L8 Partial = 1, L9 Partial = 1)

## Line Count

- `include/`: 1913 lines (7 headers)
- `src/`: 1596 lines (7 implementations)
- **Total: 3509 lines** (exceeds 3000 minimum)

## Core Definitions (L1)

| Type | Description |
|------|-------------|
| `Nuclide` | Nuclear species: Z, A, mass excess, half-life, decay mode |
| `DecayMode` | 13 decay modes: alpha, beta+/-, EC, gamma, fission, cluster, etc. |
| `DecayChain` | Bateman chain: nuclides array, decay constants, branching fractions |
| `MedicalIsotope` | Clinical isotope: half-life, energies, yield, typical dose |
| `MultipoleType` | E (electric) or M (magnetic) multipole radiation |
| `EquilibriumType` | Secular, transient, identical, none |
| `NuclideClass` | Classification by N/Z stability |

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|----------------|
| Exponential Decay Law | `N(t) = N0 * exp(-lambda*t)` | `decay_law_N()` |
| Activity | `A(t) = lambda * N(t)` | `decay_law_activity()` |
| Bateman Equations | `N_n = N1(0)*prod(lambda_j)*sum(e^{-lambda_i*t}/prod(lambda_j-lambda_i))` | `bateman_solve()` |
| Gamow Theory | `P = exp(-2G)`, `G = (2*Z*alpha/beta)*[arccos(sqrt(x)) - sqrt(x*(1-x))]` | `gamow_factor_full()` |
| Geiger-Nuttall Law | `log10(t1/2) = a*Z/sqrt(Q) + b` | `geiger_nuttall_log10_t12()` |
| Fermi Beta Theory | `f(Z,w0) = int_1^w0 F(Z,w)*w*sqrt(w^2-1)*(w0-w)^2 dw` | `fermi_integral_f()` |
| Weisskopf Estimates | `lambda(EL), lambda(ML)` | `weisskopf_lambda()` |
| MIRD Dosimetry | `D = A_tilde * S` | `mird_absorbed_dose_Gy()` |

## Core Algorithms (L5)

| Algorithm | Description |
|-----------|-------------|
| Simpson Rule Integration | Fermi integral `f(Z,w0)` with n-point adaptive quadrature |
| Bateman Analytic Solver | Symbolic evaluation with degenerate-lambda limiting forms |
| Euler Integration | General decay network `dN/dt = Lambda*N` |
| Newton Iteration | Pb-Pb isochron age from slope ratio |
| Linear Regression | Kurie plot endpoint, Rb-Sr isochron |
| Stirling Approximation | `ln(k!)` for large-k Poisson probabilities |

## Canonical Systems (L6)

| System | Description |
|--------|-------------|
| U-238 Series (4n+2) | 15 members, ending at Pb-206 |
| U-235 Series (4n+3) | 12 members, ending at Pb-207 |
| Th-232 Series (4n) | 11 members, ending at Pb-208 |
| Np-237 Series (4n+1) | 12 members, ending at Bi-209 (extinct) |
| Radiocarbon Dating | 14C half-life 5730 yr, IntCal calibration |
| U-Th-Pb Concordia | Pb-Pb isochron, concordia ages |
| K-Ar Geochronology | 40K branching (10.72% EC to Ar) |
| Rb-Sr Isochron | 87Rb -> 87Sr, mantle evolution |

## 9-Course Alignment

| University | Course | Coverage |
|------------|--------|----------|
| MIT | 22.101 Applied Nuclear Physics | Decay law, Bateman, nuclear medicine |
| Stanford | PHYSICS 251 Nuclear Physics | Gamow, Geiger-Nuttall, Weisskopf |
| Berkeley | PHYS 229 Nuclear Physics | Fermi theory, ft values, Kurie plot |
| Caltech | Ph 205 Nuclear Physics | Alpha spectroscopy, selection rules |
| Princeton | PHY 521 Nuclear Physics | Internal conversion, angular correlations |
| Cambridge | Part III Nuclear Physics | Decay chains, equilibrium, dating |
| Oxford | Nuclear & Particle Physics | MIRD dosimetry, radiation protection |
| ETH | 402-0883 Nuclear Physics | Bateman equations, natural radioactivity |
| Tokyo | Quantum/Nuclear Physics | Nuclear structure, decay systematics |

## Directory Structure

```
mini-radioactivity/
├── Makefile              # make test builds & runs 38 tests
├── README.md             # This file
├── include/              # 7 headers (1913 lines)
│   ├── radioactivity.h       # Core types, decay law, statistics, Q-value
│   ├── alpha_decay.h         # Gamow theory, Geiger-Nuttall, spectroscopy
│   ├── beta_decay.h          # Fermi function, Kurie plot, selection rules
│   ├── gamma_decay.h         # Weisskopf, internal conversion, attenuation
│   ├── decay_chain.h         # Bateman, equilibrium, natural chains
│   ├── nuclear_medicine.h    # Medical isotopes, dosimetry, PET
│   └── radioactive_dating.h  # C-14, U-Pb, K-Ar, Rb-Sr, fission track
├── src/                  # 7 implementations (1596 lines)
│   ├── radioactivity.c
│   ├── alpha_decay.c
│   ├── beta_decay.c
│   ├── gamma_decay.c
│   ├── decay_chain.c
│   ├── nuclear_medicine.c
│   └── radioactive_dating.c
├── tests/                # test_core.c: 38 assertions, all pass
├── examples/             # 3 end-to-end examples
│   ├── chain_simulation.c
│   ├── radiocarbon_dating.c
│   └── tc99m_generator.c
├── demos/                # 2 demonstrations
│   ├── alpha_spectroscopy.c
│   └── gamma_demo.c
├── benches/              # bench_core.c: Bateman, Fermi, Poisson perf
└── docs/                 # 5 knowledge documents
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```

## Reference Textbooks

| Textbook | Author(s) | Chapters |
|----------|-----------|----------|
| Introductory Nuclear Physics | Krane | Ch.6-10 |
| Radiation Detection and Measurement | Knoll | Ch.3 |
| Physics in Nuclear Medicine | Cherry, Sorenson, Phelps | Ch.1-8 |
| Isotopes: Principles and Applications | Faure & Mensing | Ch.1-9 |
| Theoretical Nuclear Physics | Blatt & Weisskopf | Ch.8,12 |
| Radiogenic Isotope Geology | Dickin | Ch.1-10 |

