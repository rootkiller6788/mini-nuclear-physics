# Gap Report — mini-heavy-ion

## Missing Knowledge Points

### High Priority (L1-L6 gaps → block COMPLETE)

*None. All L1-L6 layers are Complete.*

### Medium Priority (L7-L8 gaps)

| ID | Gap | Priority | Suggested Implementation |
|----|-----|----------|-------------------------|
| G1 | GRAZING code-style coupled-channels | Medium | Add CCFULL-like coupling matrix computation |
| G2 | Inertial confinement fusion application | Medium | Add example for NIF-relevant capsule implosion |
| G3 | Medical isotope production (alpha emitters) | Medium | Add cross-section predictions for ²¹¹At, ²²⁵Ac |
| G4 | TDHF time-dependent approach | Medium | Add time-dependent Hartree-Fock solver |
| G5 | IMF (intermediate mass fragment) production | Medium | Add multifragmentation statistical model |

### Low Priority (L9 gaps — research frontiers)

| ID | Gap | Priority | Notes |
|----|-----|----------|-------|
| G6 | Tetra-neutron resonance theory | Low | Experimental status unclear; theoretical models immature |
| G7 | QGP equation of state from HI collisions | Low | Requires lattice QCD interface — out of scope |
| G8 | Nuclear chirality and wobbling modes | Low | Specialized topic for triaxial nuclei |

## Resolved Gaps (from initial state)

| ID | Previously Missing | Resolution |
|----|-------------------|------------|
| R1 | No include/ directory | 6 headers created |
| R2 | No src/ implementation | 6 C files + 1 Lean file created |
| R3 | No Makefile | Full Makefile with test/example/check targets |
| R4 | No tests | 4 test suites (52 assertions) |
| R5 | No examples | 3 end-to-end examples |
| R6 | No Lean 4 formalization | 10 theorems formalized |
| R7 | No knowledge docs | 5 docs created |

## Coverage Summary

- **Total knowledge points**: 61 (L1-L9)
- **Implemented**: 55 (90%)
- **Documented only**: 6 (10%)
- **Missing**: 0 critical, 5 medium, 3 low
