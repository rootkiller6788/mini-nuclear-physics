# Gap Report — mini-neutron-physics

## Current Gaps (Prioritized)

### Priority 1: L8 — Complete Advanced Topics (2 items)
1. **Discrete Ordinates (S_N)** — Full source iteration with anisotropic scattering
   - Current: Simplified slab S_N without proper inner iteration
   - Needed: Full S_8 solver with scattering source convergence
   - Effort: Medium (~200 lines)
2. **Multigroup Cross Section Generation** — ENDF processing workflow
   - Current: Simplified group-to-group matrix from age theory
   - Needed: Full resonance self-shielding (Bondarenko method)
   - Effort: High (~500 lines)

### Priority 2: L9 — Research Frontiers Implementation (3 items)
1. **Gen IV Fast Reactor Neutronics** — Sodium void effect analysis
2. **Fusion Blanket Neutronics** — Tritium breeding ratio (TBR) calculation
3. **Time-Dependent Transport** — Quasi-static kinetics with space-time factorization

### No Critical Gaps in L1-L7
All core, canonical, and application-level knowledge is complete. No missing definitions, theorems, algorithms, or problems in levels L1 through L7.

## Gap Closure Plan
1. L8 gap #1: Add S_N inner iteration (1-2 weeks)
2. L8 gap #2: Bondarenko self-shielding (2-4 weeks)
3. L9 gaps: Document only (per SKILL.md §6.1 L9 allowance)

## Note
Per SKILL.md §六.1: "L9 Research Frontiers: Partial — 允许仅文档，不做强制实现要求"
All L9 items are documented in knowledge-graph.md and course-tree.md.
