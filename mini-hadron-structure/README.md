# mini-hadron-structure — Hadron Structure and QCD

> Reference: MIT 22.101 · Griffiths "Intro to Elementary Particles" (2008) · Thomas & Weise "The Structure of the Nucleon" · PDG 2024

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (ππ scattering, chiral Lagrangian, GMOR, sigma term, Goldberger-Treiman)
- **L8**: Complete (DGLAP evolution, PDF parameterization, DIS structure functions, momentum sum rule)
- **L9**: Partial (documented in knowledge-graph, not implemented)

**Line count**: include/ (1906) + src/ (3149) = **5055 lines** ≥ 3000 ✅
**Tests**: 46 tests, all passing ✅
**Build**: `make` → `make test` → all pass ✅

---

## Nine-Layer Knowledge Coverage

| Level | Name | Coverage | Key Files |
|-------|------|----------|-----------|
| **L1** | Definitions | ✅ Complete | `hadron.h`, `quark_model.h` — quark flavors, hadron types, quantum numbers, mass scales |
| **L2** | Core Concepts | ✅ Complete | G-parity, C-parity, Pauli principle, isospin, hypercharge, Gell-Mann–Nishijima |
| **L3** | Mathematical Structures | ✅ Complete | Gell-Mann matrices, SU(3) structure constants, color wavefunctions, chiral group SU(N) |
| **L4** | Fundamental Laws | ✅ Complete | Gell-Mann–Okubo mass formulas, Coleman-Glashow relations, GMOR, PCAC |
| **L5** | Computational Methods | ✅ Complete | Numerov Schrödinger solver, DGLAP convolution, Simpson integration, bisection |
| **L6** | Canonical Systems | ✅ Complete | Charmonium/bottomonium spectrum, baryon octet/decuplet, bag model hadrons, ππ scattering |
| **L7** | Applications | ✅ Complete | Chiral perturbation theory, ππ scattering lengths, nucleon sigma term, Goldberger-Treiman |
| **L8** | Advanced Topics | ✅ Complete | DGLAP evolution (LO), DIS kinematics, running coupling, momentum sum rule |
| **L9** | Research Frontiers | 📋 Partial | Documented: exotic hadrons, lattice QCD, GPDs, AdS/QCD |

---

## Core Definitions (L1)

- **Quark Flavors**: u, d, s, c, b, t with charges (±1/3, ±2/3) and constituent masses
- **Hadron Types**: Meson (qq̄), Baryon (qqq), Antibaryon, Tetraquark, Pentaquark, Glueball, Hybrid
- **Quantum Numbers**: J^P, C, G, I, I3, S, Cq, Bq, Tq
- **Fundamental Constants**: ħc = 0.1973 GeV·fm, m_p = 0.938 GeV, f_π = 92.2 MeV

## Core Theorems (L4)

| Theorem | Formula | Status |
|---------|---------|--------|
| Gell-Mann–Nishijima | Q = I₃ + Y/2 | ✅ Impl + Lean proof |
| Gell-Mann–Okubo (octet) | M = M₀ + aY + b[I(I+1) − Y²/4] | ✅ Impl + Lean proof |
| Gell-Mann–Okubo (decuplet) | M = M_Δ + n_s·δM | ✅ Impl |
| Coleman-Glashow | μ_Σ⁺ = μ_p, μ_Ξ⁰ = μ_n, etc. | ✅ Impl |
| GMOR | m_π² f_π² = −(m_u+m_d)⟨q̄q⟩ | ✅ Impl + Lean proof |
| Goldberger-Treiman | g_A M_N = g_πNN f_π | ✅ Impl |
| Callan-Gross | F₂ = 2x F₁ | ✅ Impl |
| Weinberg low-energy | a₀⁰ = 7m_π²/(32πf_π²) | ✅ Impl |
| Pauli exclusion | ψ_color antisymmetric → ψ_SF symmetric | ✅ Impl + Lean proof |
| Gottfried sum rule | S_G = ∫(F₂^p − F₂^n)/x dx | ✅ Impl |

## Core Algorithms (L5)

| Algorithm | File | Complexity |
|-----------|------|------------|
| Numerov radial Schrödinger solver | `qcd_potentials.c` | O(N) per iteration |
| DGLAP convolution (Euler step) | `hadron_structure.c` | O(N²) per step |
| Simpson rule integration | `hadron_structure.c` | O(N) |
| Bisection equilibrium radius | `bag_model.c` | O(log(1/ε)) |
| Shooting method (energy eigenvalue) | `qcd_potentials.c` | O(N·iters) |

## Canonical Systems (L6)

- **Charmonium** (cc̄): η_c, J/ψ, χ_c, ψ(2S) — Cornell potential model
- **Bottomonium** (bb̄): η_b, Υ(nS), χ_b — QCD potential model
- **Baryon Octet**: N, Λ, Σ, Ξ — Gell-Mann–Okubo mass formula
- **Baryon Decuplet**: Δ, Σ*, Ξ*, Ω — equal spacing rule
- **Bag Model Hadrons**: MIT bag model masses, N-Δ splitting
- **Pion-pion scattering**: Weinberg low-energy theorems at O(p²)
- **Proton form factors**: Dipole, Kelly parameterizations

## Nine-School Course Mapping

| School | Course | Covered Topics |
|--------|--------|---------------|
| **MIT** | 8.013/22.101 | Quark model, hadron spectroscopy, DIS, PDFs |
| **Stanford** | PHYSICS 330 | QCD, chiral symmetry, form factors |
| **Berkeley** | PHYS 221 | Hadron structure, constituent quark model |
| **Caltech** | Ph 230 | SU(3) flavor, Gell-Mann matrices |
| **Princeton** | PHY 545 | DGLAP evolution, DIS, structure functions |
| **Cambridge** | Part III QFT | Chiral perturbation theory, GMOR |
| **Oxford** | CMT | Bag model, chiral solitons |
| **ETH** | 402-0831 | Quarkonium, QCD potentials |
| **Tokyo** | Hadron Physics | Exotic hadrons, lattice QCD |

## Building & Testing

```bash
make          # build library + examples
make test     # build and run all 46 tests
make clean    # remove build artifacts
make count    # line count report
```

## File Structure

```
mini-hadron-structure/
├── Makefile
├── README.md                          ← this file (COMPLETE ✅)
├── include/
│   ├── hadron.h                       # Hadron classification, quantum numbers
│   ├── quark_model.h                  # Constituent quark model, SU(3) flavor
│   ├── qcd_potentials.h               # QCD potentials, running coupling, quarkonium
│   ├── hadron_structure.h             # Form factors, PDFs, DIS, DGLAP
│   ├── bag_model.h                    # MIT bag model, chiral bag
│   └── chiral_symmetry.h              # Chiral symmetry, PCAC, ChPT
├── src/
│   ├── hadron.c                       # Hadron DB (40 particles), Pauli, isospin
│   ├── quark_model.c                  # Gell-Mann matrices, GMO masses, magnetic moments
│   ├── qcd_potentials.c               # Numerov solver, α_s running, Cornell/Yukawa/Richardson
│   ├── hadron_structure.c             # Form factors, DIS kinematics, DGLAP evolution
│   ├── bag_model.c                    # Bag energy, equilibrium radius, spectrum
│   ├── chiral_symmetry.c              # GMOR, ππ scattering, PCAC, sigma term
│   └── hadron.lean                    # Lean 4 formalization (20+ theorems)
├── tests/
│   └── test_hadron.c                  # 46 assert-based tests, L1-L8 coverage
├── examples/
│   ├── example_quarkonium.c           # Charmonium and bottomonium spectroscopy
│   ├── example_bag_model.c            # Bag model hadron mass spectrum
│   └── example_chiral.c               # Chiral symmetry, GMOR, ππ scattering
├── docs/
│   └── cheatsheet.md                  # Quick-reference formulas
└── notebooks/                         # (reserved for Jupyter notebooks)
```

## Key Physics Constants Used

| Constant | Value | Description |
|----------|-------|-------------|
| ħc | 0.1973269804 GeV·fm | Conversion factor |
| m_proton | 0.93827208816 GeV | Proton mass |
| m_pion | 0.13957039 GeV | Charged pion mass |
| f_π | 0.0922 GeV | Pion decay constant |
| Λ_QCD (n_f=3) | 0.332 GeV | QCD scale parameter |
| σ (string tension) | 0.18 GeV² | QCD string tension |
| α_s(M_Z) | ~0.118 | Strong coupling at Z pole |
| B (bag constant) | ~(145 MeV)⁴ | MIT bag constant |
| B₀ | 2.6 GeV | Chiral condensate parameter |
| ⟨q̄q⟩ | -(250 MeV)³ | Quark condensate |


