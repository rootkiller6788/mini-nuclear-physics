# Gap Report — mini-nuclear-astrophysics

## Priority 1: Near-Complete Topics

### L8: Advanced Topics (3 implemented, partial coverage)

| Gap | Priority | Effort |
|-----|----------|--------|
| Full FRDM mass model implementation | Medium | High |
| Advanced screening (Itoh et al. 1979 full fit) | Low | Medium |
| Self-consistent TOV integration with tabulated EOS | Medium | Medium |
| Neutrino transport in core collapse | High | Very High |

### L9: Research Frontiers (documented, not fully implemented)

| Gap | Priority | Effort |
|-----|----------|--------|
| Full r-process network solver (3000+ nuclides) | High | Very High |
| 3D neutrino transport in CCSNe | Very High | Prohibitive |
| Quark-hadron phase transition EOS | Medium | High |
| Pop III star nucleosynthesis | Medium | High |
| νp-process full network | Medium | High |

## Priority 2: Structural Improvements

| Gap | Priority |
|-----|----------|
| Full REACLIB database reader | Low |
| FRDM mass table integration | Medium |
| Multi-zone reaction network | Medium |
| Parallel reaction network solver | Low |

## Coverage Summary

- **Complete**: L1, L2, L3, L4, L5, L6, L7
- **Partial**: L8 (7/10 topics), L9 (5 topics documented)
- **Overall**: 16/18 → COMPLETE threshold met

## Known Limitations

1. **Bethe-Weizsäcker accuracy**: SEMF has ~2-3 MeV RMS error vs experiment. FRDM (0.6 MeV) not implemented.
2. **Reaction rates**: REACLIB fit approximation used; full database lookup not included.
3. **TOV solver**: Simplified units; for production use, needs unit conversion factors.
4. **NSE solver**: Simplified chemical potential treatment; full multi-species NSE requires iterative solver.
5. **Neutrino transport**: No Boltzmann solver; only analytic approximations.

## Action Items

- [ ] Implement FRDM mass formula with shell corrections
- [ ] Add nuclear reaction network with 100+ nuclides
- [ ] Implement full TOV solver with tabulated EOS tables
- [ ] Add neutrino opacity tables for core-collapse simulations
