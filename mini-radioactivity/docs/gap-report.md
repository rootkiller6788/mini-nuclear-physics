# Gap Report: mini-radioactivity

## Current Gaps (Priority-Ordered)

### Priority 1 (Should address)
1. **L8: Gamma-gamma angular correlation** — Only simplest case (0->1->0) implemented.
   General Racah algebra needed.
2. **L8: Beta forbiddenness** — Classification implemented but no nuclear matrix elements.

### Priority 2 (Nice to have)
3. **L6: U-235, Th-232, Np-237 chains** — Placeholder only. Need full isotopic data.
4. **L8: Internal conversion** — Rough Butterworth formula. Hager-Seltzer tables better.
5. **L9: Targeted alpha therapy** — Documented, no dose calculation for in-vivo generators.

### Priority 3 (Future)
6. **L9: Neutrinoless double beta decay matrix elements**
7. **L9: Nuclear chronometers for astrophysical r-process ages**

## Addressed (Previously Missing, Now Present)
- All L1-L7 items implemented in src/
- Medical isotope database filled with 20 real clinical isotopes
- Bateman solver handles degenerate (equal lambda) cases
- Pb-Pb isochron uses Newton iteration
