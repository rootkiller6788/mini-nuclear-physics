# mini-nuclear-physics

**From-scratch, zero-dependency C implementations** of nuclear physics — covering hadron structure (QCD), nuclear structure and reactions, neutron physics, heavy-ion collisions, nuclear astrophysics, nuclear energy engineering, and radioactivity.

> ⚛️ All implementations are self-contained in pure C (C99/C11), with zero external dependencies beyond the standard library. Each sub-module is independently compilable via its own `Makefile`.

---

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-hadron-structure](mini-hadron-structure/) | Quark model, MIT bag model, chiral symmetry (PCAC, ChPT), QCD potentials, hadron form factors, deep inelastic scattering (DIS) | MIT 8.701/8.811, Stanford PHYSICS 262 |
| [mini-heavy-ion](mini-heavy-ion/) | Internuclear potentials (proximity, folding, Bass), fusion/fragmentation cross sections, participant-spectator model, superheavy elements | MIT 22.101, Stanford PHYSICS 363 |
| [mini-neutron-physics](mini-neutron-physics/) | Neutron cross sections (ENDF/B-VIII), diffusion & transport theory (P_N, S_N), criticality (k_eff), slowing-down, point kinetics | MIT 22.05/22.106, Stanford ME 464 |
| [mini-nuclear-astrophysics](mini-nuclear-astrophysics/) | Thermonuclear reaction rates, S-factor, Gamow peak, nucleosynthesis chains (pp, CNO, r/s-process), solar neutrinos, nuclear mass models | MIT 22.101, Stanford PHYSICS 362 |
| [mini-nuclear-energy](mini-nuclear-energy/) | Fission physics, neutron diffusion & criticality, reactor kinetics (delayed neutrons), fuel cycle (Bateman depletion), thermal-hydraulic feedback | MIT 22.05/22.06, Stanford ME 464 |
| [mini-nuclear-reactions](mini-nuclear-reactions/) | Cross section theory (partial-wave expansion), optical model, Hauser-Feshbach, DWBA, coupled-channels, Breit-Wigner & R-matrix resonance theory | MIT 22.101, Stanford PHYSICS 363 |
| [mini-nuclear-structure](mini-nuclear-structure/) | Liquid drop & Bethe–Weizsäcker formula, shell model (spin-orbit, magic numbers), collective models (rotation, vibration, pairing), nuclear shapes & deformation | MIT 22.101, Stanford PHYSICS 362 |
| [mini-radioactivity](mini-radioactivity/) | α/β/γ decay theory (Gamow, Fermi, Weisskopf), Bateman decay chains, radioactive dating (¹⁴C, U-Pb, K-Ar), nuclear medicine (PET, SPECT, therapy) | MIT 22.01, Stanford PHYSICS 261 |

---

## Design Philosophy

1. **Zero dependencies** — Every sub-module compiles with a C99/C11 compiler and the standard library. No external numerics / physics libraries required.
2. **From-scratch fundamentals** — Each implementation traces the original physics literature (e.g., Gamow 1928 for α-decay, Chodos et al. 1974 for the MIT bag model, B²FH 1957 for nucleosynthesis).
3. **Layered knowledge design** — Code is annotated with L1–L8 knowledge layers: L1 definitions → L4 fundamental laws → L6 canonical systems, supporting progressive learning from undergraduate to graduate depth.
4. **Self-contained & hackable** — Every sub-module includes its own `Makefile`, `include/`, `src/`, `tests/`, and `docs/`. Copy a single folder anywhere and it compiles.

---

## Building

Each sub-module is independently buildable. To build the first sub-module:

```bash
cd mini-hadron-structure
make all        # build library + tests + examples
make test       # run test suite
```

Additional targets available in most sub-modules:

---

## Project Structure

```
mini-nuclear-physics/
├── .gitignore                    # Build artifacts, IDE files, OS files
├── README.md                     # This file (English)
├── README-CN.md                  # Chinese version
├── mini-hadron-structure/        # QCD hadron physics: quark model, bag model, chiral symmetry
├── mini-heavy-ion/               # Heavy-ion collision physics & superheavy elements
├── mini-neutron-physics/         # Neutron transport, diffusion, criticality, kinetics
├── mini-nuclear-astrophysics/    # Stellar nucleosynthesis & thermonuclear rates
├── mini-nuclear-energy/          # Reactor physics: fission, fuel cycle, kinetics
├── mini-nuclear-reactions/       # Nuclear reaction theory & models
├── mini-nuclear-structure/       # Nuclear structure: shell model, collective models, shapes
└── mini-radioactivity/           # Radioactive decay: α/β/γ, chains, dating, medicine

```

---

## License

MIT © nano-everything
