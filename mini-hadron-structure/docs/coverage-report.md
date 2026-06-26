# Coverage Report — mini-hadron-structure

## Assessment Summary

| Level | Assessment | Score | Evidence |
|-------|-----------|-------|----------|
| L1 Definitions | **Complete** | 2 | 11 independent struct/enum/typedef definitions, 40-particle PDG lookup |
| L2 Core Concepts | **Complete** | 2 | 11 core concepts implemented: G-parity, C-parity, Pauli, color singlet, asymptotic freedom, χSB |
| L3 Math Structures | **Complete** | 2 | 10 mathematical structures: Gell-Mann matrices, f_{abc}, d_{abc}, Casimir, SU(6), SU(N), nonlinear sigma model |
| L4 Fundamental Laws | **Complete** | 2 | 10 theorems: 3 GMO formulas, Coleman-Glashow, GMOR, PCAC, GT, Callan-Gross, Gottfried, Weinberg |
| L5 Algorithms | **Complete** | 2 | 6 algorithms: Numerov, shooting/bisection, Simpson, DGLAP convolution, β-function |
| L6 Canonical Systems | **Complete** | 2 | 8 canonical systems: charmonium, bottomonium, baryon octet/decuplet, bag model, form factors, ππ, DIS |
| L7 Applications | **Complete** | 2 | 6 applications: ChPT O(p²), ππ scattering lengths, sigma term, GT πN coupling, GMO check |
| L8 Advanced Topics | **Complete** | 2 | 6 advanced topics: DGLAP LO, splitting functions, momentum sum rule, 2-loop α_s, screened potential |
| L9 Research Frontiers | **Partial** | 1 | 4 topics documented, exotic hadron types defined |

**Total Score: 17/18 — COMPLETE ✅**

## Detailed Coverage by File

### include/hadron.h (L1, L2)
- [x] QuarkFlavor enum (6 flavors)
- [x] HadronType enum (7 types)
- [x] QuantumNumbers struct (11 fields)
- [x] HadronParticle struct (PDG-style entry)
- [x] IsospinMultiplet struct
- [x] Gell-Mann–Nishijima formula
- [x] Hypercharge computation
- [x] Isospin from quark content
- [x] G-parity and C-parity
- [x] Pauli exclusion for baryons

### include/quark_model.h (L1-L4)
- [x] Constituent and current quark masses
- [x] Quark charge, mass, baryon number, strangeness
- [x] Gell-Mann matrices λ₁..λ₈
- [x] SU(3) structure constants
- [x] SU(3) Casimir
- [x] Gell-Mann–Okubo mass formulas (octet, decuplet, meson)
- [x] Magnetic moment predictions
- [x] Coleman-Glashow relations
- [x] Color singlet verification
- [x] One-gluon-exchange color factors

### include/qcd_potentials.h (L2, L4, L5, L6)
- [x] QCD scale parameters (Λ_QCD for n_f=3,4,5)
- [x] String tension
- [x] Running coupling α_s (1-loop, 2-loop)
- [x] Potential models: Cornell, Yukawa, Richardson, Screened
- [x] Numerov Schrödinger solver
- [x] Quarkonium mass formula

### include/hadron_structure.h (L1-L4, L8)
- [x] Dirac, Pauli, Sachs form factors
- [x] Dipole and Kelly form factor parameterizations
- [x] DIS kinematics (x, y, W)
- [x] Structure functions F₂, Callan-Gross
- [x] PDF parameterizations (valence, sea, gluon)
- [x] DGLAP splitting functions
- [x] Momentum sum rule

### include/bag_model.h (L1-L6)
- [x] MIT bag parameters
- [x] Bag energy components
- [x] Pressure balance and equilibrium radius
- [x] Hadron mass spectrum

### include/chiral_symmetry.h (L1-L4, L7)
- [x] Chiral symmetry parameters
- [x] Chiral group counting
- [x] Chiral condensate
- [x] GMOR relations
- [x] Chiral Lagrangian at O(p²)
- [x] PCAC
- [x] ππ scattering amplitudes
- [x] Nucleon sigma term

### src/hadron.lean (L1-L4)
- [x] Quark flavor inductive type
- [x] Hadron type inductive type
- [x] Quantum numbers structure
- [x] Gell-Mann–Nishijima theorem
- [x] Baryon number theorem
- [x] Color singlet Levi-Civita
- [x] GMO equal spacing theorem
- [x] GMOR positivity theorem
- [x] SU(N) dimension theorems
- [x] Goldstone boson counting

## Test Coverage

| Layer | Tests | Pass |
|-------|-------|------|
| L1 | 5 | 5 ✅ |
| L2 | 6 | 6 ✅ |
| L3 | 7 | 7 ✅ |
| L4 | 3 | 3 ✅ |
| L5 | 6 | 6 ✅ |
| L6 | 9 | 9 ✅ |
| L7 | 6 | 6 ✅ |
| L8 | 4 | 4 ✅ |
| **Total** | **46** | **46** ✅ |
