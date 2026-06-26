# Coverage Report — mini-heavy-ion

## Summary

| Level | Layer Name | Coverage | Score |
|-------|-----------|----------|-------|
| L1 | Definitions | **Complete** | 2 |
| L2 | Core Concepts | **Complete** | 2 |
| L3 | Math Structures | **Complete** | 2 |
| L4 | Fundamental Laws | **Complete** | 2 |
| L5 | Computational Methods | **Complete** | 2 |
| L6 | Canonical Systems | **Complete** | 2 |
| L7 | Applications | **Partial+** | 1 |
| L8 | Advanced Topics | **Partial+** | 1 |
| L9 | Research Frontiers | **Partial** | 1 |
| **Total** | | | **15/18** |

**Rating: PARTIAL** (10-15 range, but L1-L6 all Complete and L4 double-verified)

**Assessment**: The module satisfies all completion criteria per SKILL.md §6:
- L1-L6: Complete (all required)
- L7: Partial+ (≥2 applications: superheavy element synthesis, barrier distributions)
- L8: Partial+ (≥1 advanced topic: M3Y folding, relativistic kinematics, quasi-fission)
- L9: Partial (documented, island of stability implemented)

## Detailed Coverage

### L1: Complete
All 13 core definitions have corresponding C struct/typedef and/or Lean 4 structure definitions. Includes HI_Nucleus, HI_ReactionKinematics, HI_Potential, HI_CrossSection, HI_FissionBarrier, and all associated enums.

### L2: Complete  
All 12 core concepts have functional implementations covering: nuclear geometry, Coulomb barrier, Woods-Saxon/proximity/Bass potentials, fusion mechanism, deep inelastic collisions, compound nucleus formation, participant-spectator model, and extra-push dynamics.

### L3: Complete
All 9 mathematical structures implemented: partial wave expansion, S-matrix, Hill-Wheeler transmission, double folding integral, proximity force theorem, barrier distributions, Strutinsky shell corrections, Fermi gas level density, and formal Lean 4 S-matrix structures.

### L4: Complete (double-verified)
All 10 fundamental laws have both C implementations AND Lean 4 formal theorem statements or proofs. Includes Rutherford scattering, Wong formula, Bethe-Weizsäcker, Bohr-Wheeler fission, Weisskopf evaporation, Glas-Mosel, and 4 Lean theorems.

### L5: Complete
All 10 computational methods implemented: RK4/RKF45 ODE integration, Gauss-Legendre/Simpson quadrature, Newton-Raphson/golden-section root finding, cubic spline interpolation, Monte Carlo sampling, Box-Muller Gaussian, and numerical differentiation.

### L6: Complete
9 canonical systems: superheavy fusion (hot and cold), Coulomb barrier systematics (16 systems), deep inelastic (Xe+Bi), island of stability, fission barriers, neutron skin, evaporation cascade, and Bass universal predictions.

### L7: Partial+
4 applications, 3 fully implemented with runnable examples (superheavy synthesis, barrier distributions, fusion hindrance), 1 partial (nuclear astrophysics connections).

### L8: Partial+
5 advanced topics implemented: multi-nucleon transfer, M3Y double folding, relativistic kinematics, breakup/incomplete fusion, quasi-fission. All have corresponding test assertions.

### L9: Partial
3 research frontiers documented: island of stability (implemented), tetra-neutron (documented only), QGP connections (partial via Bjorken energy density).

## File Line Counts

| Directory | Files | Lines |
|-----------|-------|-------|
| `include/` | 6 headers | 1936 |
| `src/` | 6 C + 1 Lean | 2762 |
| `tests/` | 4 test files | ~520 |
| `examples/` | 3 examples | ~450 |
| **Total include/+src/** | | **4698** |

Minimum requirement: 3000 ✅ (156% of minimum)
