# Course Tree — mini-hadron-structure

## Prerequisite Dependency Graph

```
                ┌──────────────────────────────┐
                │  mini-quantum-mechanics       │
                │  (QM bound states, spin,      │
                │   angular momentum, SU(2))    │
                └──────────────┬───────────────┘
                               │
                ┌──────────────┴───────────────┐
                │  mini-particle-physics        │
                │  (Standard Model, gauge       │
                │   theory, Feynman diagrams)   │
                └──────────────┬───────────────┘
                               │
         ┌─────────────────────┼─────────────────────┐
         │                     │                     │
  ┌──────┴──────┐      ┌──────┴──────┐      ┌──────┴──────┐
  │ L1: Hadron  │      │ L3: SU(3)   │      │ L5: QCD     │
  │ Definitions │      │ Structures  │      │ Potentials  │
  │ quark types │      │ λ matrices  │      │ α_s, Cornell│
  │ hadron types│      │ f_abc/d_abc │      │ Richardson  │
  │ quantum nos │      │ Casimir     │      │ Numerov     │
  └──────┬──────┘      └──────┬──────┘      └──────┬──────┘
         │                    │                    │
         └────────────────────┼────────────────────┘
                              │
                     ┌────────┴────────┐
                     │  L4: Mass       │
                     │  Formulas       │
                     │  GMO, GMOR     │
                     │  Colem-Glashow │
                     └────────┬────────┘
                              │
              ┌───────────────┼───────────────┐
              │               │               │
       ┌──────┴──────┐ ┌─────┴─────┐ ┌──────┴──────┐
       │ L6: Spectra │ │ L7: ChPT  │ │ L8: DIS/PDFs│
       │ quarkonium  │ │ O(p²)     │ │ DGLAP       │
       │ bag model   │ │ ππ scatt  │ │ structure F │
       │ form fact.  │ │ sigma term│ │ sum rules   │
       └─────────────┘ └───────────┘ └─────────────┘
```

## Internal Module Dependencies

```
hadron.h ──────────────────────────────────────────────────
  │  (QuarkFlavor, HadronType, QuantumNumbers, HadronParticle)
  │
  ├── quark_model.h ───────────────────────────────────────
  │     │  (Gell-Mann matrices, mass formulas, magnetic moments)
  │     │
  │     └── qcd_potentials.h ──────────────────────────────
  │           │  (α_s, potentials, Numerov, quarkonium)
  │           │
  │           └── (independent: used by quarkonium examples)
  │
  ├── hadron_structure.h ─────────────────────────────────
  │     │  (Form factors, DIS, PDFs, DGLAP)
  │     │
  │     └── (independent: uses only standard math)
  │
  ├── bag_model.h ────────────────────────────────────────
  │     │  (MIT bag, pressure balance, spectrum)
  │     │
  │     └── hadron.h (uses HADRON_HBAR_C_GEV_FM)
  │
  └── chiral_symmetry.h ──────────────────────────────────
        │  (Chiral group, GMOR, ChPT, ππ scattering)
        │
        └── (independent: uses only standard math)
```

## Knowledge Progression (Pedagogical Order)

1. **Week 1-2 (L1)**: Quark flavors, hadron classification, quantum numbers
   - File: `hadron.h`, `hadron.c`
   - Concepts: Mesons vs baryons, isospin, strangeness

2. **Week 3-4 (L2-L3)**: SU(3) flavor symmetry, Gell-Mann matrices
   - File: `quark_model.h`, `quark_model.c`
   - Concepts: λ matrices, f and d constants, Casimir operators

3. **Week 5-6 (L4)**: Mass formulas and magnetic moments
   - File: `quark_model.c` (GMO functions), `chiral_symmetry.c` (GMOR)
   - Concepts: Gell-Mann–Okubo, Coleman-Glashow, chiral symmetry breaking

4. **Week 7-8 (L5-L6)**: QCD potentials and bound states
   - File: `qcd_potentials.h`, `qcd_potentials.c`
   - Concepts: Running coupling, Cornell potential, quarkonium

5. **Week 9-10 (L6)**: Bag model and hadron structure
   - File: `bag_model.h`, `bag_model.c`
   - Concepts: Confinement, pressure balance, N-Δ splitting

6. **Week 11-12 (L7)**: Chiral perturbation theory
   - File: `chiral_symmetry.h`, `chiral_symmetry.c`
   - Concepts: GMOR, ππ scattering, sigma term, Goldberger-Treiman

7. **Week 13-14 (L8)**: Deep inelastic scattering and parton distributions
   - File: `hadron_structure.h`, `hadron_structure.c`
   - Concepts: Bjorken scaling, Callan-Gross, DGLAP, sum rules

8. **Week 15 (L9)**: Research frontiers (documented only)
   - Topics: Exotic hadrons, lattice QCD, GPDs, AdS/QCD

## Cross-Module Dependencies

| Requires | For |
|----------|-----|
| mini-quantum-mechanics | Spin algebra, angular momentum, Schrödinger equation |
| mini-particle-physics | Standard Model context, gauge theory basics |
| mini-classical-mechanics | Hamiltonian formalism for bound states |
| mini-general-relativity | — (no direct dependency) |
| mini-quantum-field-theory | Path integral for ChPT, renormalization group for α_s |
