# Course Alignment — mini-hadron-structure

## Nine-School Curriculum Mapping

### MIT
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 8.013 Physics II | Quark model, hadron classification | `hadron.h`, `hadron.c` — full PDG-style database |
| 8.04/8.05 Quantum Physics | Bound states, Schrödinger equation | `qcd_potentials.c` — Numerov solver |
| 8.07 Electromagnetism II | Form factors, scattering | `hadron_structure.h` — Dirac/Pauli/Sachs FFs |
| 8.323 QFT I | Symmetries, Goldstone theorem, PCAC | `chiral_symmetry.c` — chiral Lagrangian, GMOR |
| 22.101 Nuclear Physics | Hadron structure, DIS, PDFs | `hadron_structure.c` — F₂, DGLAP, Callan-Gross |

### Stanford
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| PHYSICS 230 GR | — | (not directly mapped) |
| PHYSICS 330 QFT | Chiral symmetry, spontaneous breaking | `chiral_symmetry.c` — condensate, GMOR |
| PHYSICS 370 CM | — | (prerequisite only) |
| PHYSICS 450 Adv QM | Bound states, potential models | `qcd_potentials.c` — quarkonium |

### Berkeley
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| PHYS 221 QM | Bound state methods | `qcd_potentials.c` — Numerov |
| PHYS 231 GR | — | — |
| PHYS 232 QFT | QCD, asymptotic freedom | `qcd_potentials.c` — α_s running, β function |
| PHYS 242 CM | — | — |

### Caltech
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| Ph 106 CM | — | — |
| Ph 125 QM | Spin, angular momentum | `quark_model.c` — SU(2) spin × SU(3) flavor |
| Ph 135 EM | Form factors | `hadron_structure.c` — dipole, Kelly FFs |
| Ph 205 GR | — | — |
| Ph 230 QFT | QCD, confinement | `bag_model.c`, `qcd_potentials.c` |

### Princeton
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| PHY 505 CM | — | — |
| PHY 515 EM | — | — |
| PHY 525 QM | SU(N) groups | `quark_model.c` — SU(3) Gell-Mann matrices |
| PHY 535 GR | — | — |
| PHY 545 QFT | DIS, PDFs, DGLAP | `hadron_structure.c` — full DGLAP LO implementation |

### Cambridge
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| Part II Theo Phys | Quark model, hadrons | `hadron.c`, `quark_model.c` |
| Part III QFT | Chiral perturbation theory | `chiral_symmetry.c` — ChPT at O(p²) |
| Part III GR | — | — |
| Part III CM | — | — |

### Oxford
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| CMT | Bag models, chiral solitons | `bag_model.c` — MIT bag, g_A, charge radius |
| QFT | Spontaneous symmetry breaking | `chiral_symmetry.c` — χSB, Goldstone bosons |
| GR | — | — |
| CM | — | — |

### ETH
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 402-0800 CM | — | — |
| 402-0841 QM | Bound states | `qcd_potentials.c` |
| 402-0831 QFT | Renormalization, running coupling | `qcd_potentials.c` — β function, α_s |
| 402-0891 GR | — | — |

### Tokyo
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| Quantum Mechanics | Angular momentum, SU(N) | `quark_model.c` |
| Statistical Mechanics | — | — |
| Field Theory | QCD, chiral symmetry | `chiral_symmetry.c`, `qcd_potentials.c` |
| Cosmology | — | — |

## Topic Coverage Heatmap

```
                MIT  STAN  BERK  CALT  PRIN  CAMB  OXFD  ETH   TOKYO
Quark Model      ██   ██   ██   ██   ██   ██   ██   ██   ██
Hadron Classif.  ██   █░   █░   ██   █░   ██   █░   █░   ██
SU(3) Flavor     ██   ██   ██   ██   ██   ██   █░   ██   ██
QCD Potentials   █░   ░░   ░░   ░░   ░░   ░░   ░░   ██   ░░
Quarkonium       ██   ░░   ░░   ██   █░   █░   ░░   ██   ██
DIS & PDFs       ██   ░░   █░   ░░   ██   █░   ░░   ░░   ░░
DGLAP Evolution  █░   ░░   ░░   ░░   ██   ░░   ░░   ░░   ░░
Bag Model        ██   ░░   ░░   ░░   ░░   ░░   ██   ░░   ░░
Chiral Symmetry  ██   ██   █░   ██   ██   ██   ██   ██   ██
ππ Scattering    █░   █░   ░░   █░   █░   ██   █░   ░░   ░░
Form Factors     ██   ░░   ░░   ██   ░░   █░   ░░   ░░   ░░
GMOR/PCAC        █░   █░   ░░   █░   █░   ██   █░   ░░   ░░
```

██ = Strong coverage (implementation + examples)
█░ = Adequate coverage (implementation)
░░ = Not covered / out of scope
