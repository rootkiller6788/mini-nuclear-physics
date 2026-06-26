# Course Alignment — mini-nuclear-structure

## MIT 22.101 (Applied Nuclear Physics)

| Section | Topic | Implementation |
|---------|-------|---------------|
| S2-4 | Nuclear sizes, binding energies, liquid drop | `nuclear_structure.c` — radius, SEMF, density |
| S5-7 | Shell model, single-particle states | `shell_model.c` — magic numbers, spin-orbit, Nilsson |
| S8-9 | Collective model, deformation, pairing | `collective_model.c` — rotation, vibration, BCS |

## Krane, "Introductory Nuclear Physics" (1988)

| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Ch.3 | Nuclear properties (radius, mass, moments) | `nuclear_structure.c`, `nuclear_shapes.c` |
| Ch.4 | Nuclear forces and two-nucleon system | Constants: scattering lengths, pion mass |
| Ch.5 | Nuclear models (shell, collective) | `shell_model.c`, `collective_model.c` |

## Wong, "Introductory Nuclear Physics" (1998)

| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Ch.2-3 | Bulk nuclear properties | `nuclear_structure.c` |
| Ch.4 | Electromagnetic moments and transitions | `nuclear_shapes.c` — quadrupole, E2, Weisskopf |
| Ch.6-7 | Shell model, deformed nuclei | `shell_model.c` |
| Ch.8-9 | Collective motion, pairing | `collective_model.c` |

## Cross-Cutting References

| School | Course | Covered Topics |
|--------|--------|---------------|
| **MIT** | 22.101, 22.02 | Nuclear sizes, binding, shell model, collective model |
| **Stanford** | PHYSICS 370 (CM) | Collective rotation (I(I+1) rule), VMI model |
| **Berkeley** | PHYS 221 (QM) | Shell model, spin-orbit coupling |
| **Caltech** | Ph 205 (GR applications) | Nuclear matter EOS for compact stars |
| **Cambridge** | Part III Nuclear Physics | BCS pairing, Nilsson model |
| **Oxford** | CMT Nuclear | Deformation, shape transitions |
| **ETH** | 402-0891 (GR) | Nuclear EOS parametrization |
| **Tokyo** | Nuclear Physics | Shell model, magic numbers, giant resonances |

