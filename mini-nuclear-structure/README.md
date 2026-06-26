# mini-nuclear-structure — Nuclear Structure Theory

> Course reference: MIT 22.101 / Krane / Wong / Bohr & Mottelson

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (22 definitions, 13 concepts, 10 math structures, 10 laws, 8 methods, 8 canonical systems)
- **L7 Applications**: Partial+ (3 applications: GMR, GQR, neutron skin)
- **L8 Advanced Topics**: Partial (VMI model, backbending detection)
- **L9 Research Frontiers**: Partial (nuclear EOS for neutron stars)

## Quick Start

```bash
make        # build static library libnuclear.a
make test   # compile and run 47 tests (all pass)
make examples  # build all examples
```

## API Reference

### Nuclear Structure (nuclear_structure.h)
| Function | Description |
|----------|------------|
| `nuclear_radius_compute(A, r0)` | Nuclear radius R = r0 * A^(1/3) |
| `nuclear_radius_with_skin(A, Z)` | Radius with neutron skin correction |
| `binding_energy_semi_empirical(A, Z)` | Bethe-Weizsacker SEMF binding energy |
| `binding_energy_custom(A, Z, av, as, ac, aa, ap)` | SEMF with custom coefficients |
| `binding_to_mass_excess(BindingEnergy*)` | Convert binding energy to mass excess |
| `valley_of_stability_Z(A)` | Most stable Z for mass number A |
| `woods_saxon_init(A, r0, a)` | Initialize Woods-Saxon density |
| `woods_saxon_density(ws, r)` | Evaluate 2pF density at radius r |
| `woods_saxon_density_array(ws, r, n, rho)` | Evaluate density at multiple radii |
| `woods_saxon_surface_thickness(ws)` | Surface skin thickness t_10-90 |
| `fermi_3p_init(A, r0, a, w)` | Initialize 3-parameter Fermi density |
| `fermi_3p_density(f3p, r)` | Evaluate 3pF density at r |
| `nuclear_matter_init()` | Init saturation properties (rho=0.16, E/A=-16) |
| `nuclear_matter_E_per_A(nm, rho, delta)` | Energy per nucleon in infinite matter |
| `nuclear_matter_pressure(nm, rho, delta)` | Nuclear matter pressure |
| `form_factor_alloc(n_points)` | Allocate form factor arrays |
| `form_factor_free(FormFactor*)` | Free form factor memory |
| `form_factor_woods_saxon(ws, ff)` | Compute F(q) from Woods-Saxon density |
| `radial_moments_alloc(order)` | Allocate radial moments |
| `radial_moments_free(RadialMoments*)` | Free radial moments memory |
| `radial_moments_woods_saxon(ws, rm)` | Compute <r^k> moments |

### Shell Model (shell_model.h)
| Function | Description |
|----------|------------|
| `magic_numbers_get()` | Get canonical magic numbers: 2,8,20,28,50,82,126 |
| `is_magic_number(N)` | Check if N is a magic number |
| `is_semi_magic(N)` | Check if N is semi-magic |
| `spin_orbit_compute(l, j, s)` | Compute <l·s> expectation value |
| `spin_orbit_splitting(l, hw0, kappa)` | Spin-orbit energy splitting |
| `harmonic_oscillator_energy(N, hw0)` | HO shell energy (N+3/2)*hw0 |
| `ho_shell_degeneracy(N)` | Shell degeneracy (N+1)(N+2) |
| `shell_level_compute(n, l, j, hw0, kappa, mu)` | Nilsson single-particle energy |
| `shell_spectrum_build(hw0, kappa, mu, max_N)` | Full shell model spectrum |
| `shell_spectrum_free(ShellSpectrum*)` | Free spectrum memory |
| `shell_gaps(spec, gaps)` | Compute inter-level gaps |
| `shell_fill(spec, n_nucleons, occupancy)` | Fill shells per Aufbau principle |
| `valence_j(spec, occupancy)` | Angular momentum of valence orbital |
| `numerov_radial(V, r, n, l, E_guess, u, E_out)` | Numerov integration for radial SE |
| `clebsch_gordan_half(j1, m1, j2, m2, J, M)` | CG coefficient for spin-1/2 coupling |
| `six_j_symbol(j1, j2, j3, J12, J23)` | Racah 6-j symbol |

### Collective Model (collective_model.h)
| Function | Description |
|----------|------------|
| `moment_of_inertia_compute(A, r0, beta2)` | Rigid + irrotational moment of inertia |
| `moment_of_inertia_pairing_reduced(moi, Delta, hw0)` | Pairing-reduced effective moment |
| `rotational_band_alloc(n, K, parity)` | Allocate rotational band |
| `rotational_band_free(RotationalBand*)` | Free band memory |
| `rotational_energies_rigid(band)` | E(J) = A*J(J+1) |
| `rotational_energies_stretching(band, A, B)` | E(J) with centrifugal stretching |
| `rotational_e2_transitions(band, Q0)` | B(E2) Alaga rule values |
| `rotational_backbending_spin(band)` | Detect backbending crossing spin |
| `vib_spectrum_alloc(n_phonon_max)` | Allocate vibrational spectrum |
| `vib_spectrum_free(VibrationalSpectrum*)` | Free spectrum memory |
| `vib_spectrum_harmonic(spec, hw)` | Harmonic phonon spectrum |
| `vib_spectrum_anharmonic(spec, hw, eps)` | Anharmonic vibrator |
| `pairing_gap_average(A)` | Delta = 12/sqrt(A) |
| `pairing_gap_five_point(m2, m1, m0, p1, p2)` | 5-point pairing gap formula |
| `bcs_pairing_alloc(n, G)` | Allocate BCS calculation |
| `bcs_pairing_free(BCSPairing*)` | Free BCS memory |
| `bcs_solve(bcs, win, max_iter, tol)` | Solve BCS gap equation |
| `bcs_condensation_energy(bcs)` | Pairing condensation energy |
| `bcs_cranking_moment(bcs, j2)` | Inglis cranking moment with BCS |
| `vmi_energy(J, I0, C)` | VMI model energy for spin J |
| `vmi_band(J_arr, n, I0, C, E_out)` | VMI full band |
| `giant_monopole_energy(A)` | GMR = 80/A^(1/3) MeV |
| `giant_quadrupole_energy(A)` | GQR = 63/A^(1/3) MeV |

### Nuclear Shapes (nuclear_shapes.h)
| Function | Description |
|----------|------------|
| `shape_classify(beta2, gamma)` | Classify as spherical/prolate/oblate/triaxial |
| `shape_from_deformation(A, r0, beta2, gamma)` | Compute ellipsoid semi-axes |
| `beta2_to_delta(beta2)` | Convert beta2 to delta convention |
| `delta_to_beta2(delta)` | Convert delta to beta2 |
| `quadrupole_moment_intrinsic(Z, A, r0, beta2)` | Intrinsic Q0 from deformation |
| `quadrupole_lab_frame(Q0, K, J)` | Project Q0 to lab frame |
| `hexadecapole_moment(Z, R, beta2, beta4)` | E4 moment |
| `weisskopf_unit_electric(lambda, A)` | Weisskopf single-particle unit |
| `b_e2_rotational(Ji, Ki, Jf, Kf, Q0)` | Reduced E2 transition probability |
| `bohr_vibrational_energy(bh, n, lambda)` | Bohr collective vibrational energy |
| `reduced_Y_matrix_element(l, lp, lambda)` | Reduced <l||Y_lambda||l'> |
| `legendre_p(l, x)` | Legendre polynomial P_l(x) |
| `legendre_p_assoc(l, m, x)` | Associated Legendre P_l^m(x) |
| `spherical_harmonic(l, m, theta, phi, yr, yi)` | Y_lm(theta, phi) |
| `wigner_d_small(J, M, K, beta)` | Wigner small d-function |

## Core Theorems (with formulas)

| Theorem | Formula |
|---------|---------|
| Hofstadter radius | R = r0 * A^(1/3) |
| Bethe-Weizsacker SEMF | B = a_v*A - a_s*A^(2/3) - a_c*Z(Z-1)/A^(1/3) - a_a*(A-2Z)^2/A + delta |
| Nuclear saturation | P(rho_sat, delta=0) = 0, E/A = -16 MeV |
| Spin-orbit expectation | <l*s> = [j(j+1) - l(l+1) - 3/4] / 2 |
| Harmonic oscillator | E_N = (N+3/2)*hw0, degeneracy = (N+1)(N+2) |
| Rotational I(I+1) rule | E(J) = hbar^2*J(J+1)/(2*I) |
| BCS gap equation | 1/G = sum_k 1/[2*sqrt((eps_k - lambda)^2 + Delta^2)] |
| Pairing gap scaling | Delta ~ 12/sqrt(A) MeV |
| Giant resonance scaling | E_GMR = 80/A^(1/3) MeV |
| Quadrupole moment | Q0 = (3/sqrt(5*pi))*Z*R0^2*beta2*(1+0.16*beta2) |
| Alaga rule (E2) | B(E2; J->J-2) = (5/16*pi)*Q0^2 * <J 2 0|J-2 0>^2 |
| VMI model | E(J) = J(J+1)/(2*I_J) + C*(I_J - I_0)^2/2 |

## Core Algorithms

| Algorithm | Complexity | Location |
|-----------|-----------|----------|
| Simpson quadrature (form factor) | O(n_q * n_pts) | nuclear_structure.c |
| Numerov radial integration | O(n_pts * n_iter) | shell_model.c |
| BCS iterative solver | O(n_levels * n_iter) | collective_model.c |
| Newton-Raphson (VMI) | O(1) per spin | collective_model.c |
| Aufbau shell filling | O(n_levels) | shell_model.c |
| Shell spectrum builder | O(N^3 log N) | shell_model.c |
| Three-term recurrence (P_l) | O(l) | nuclear_shapes.c |

## Canonical Problems

1. **Magic Numbers**: 2, 8, 20, 28, 50, 82, 126 — from spin-orbit splitting
2. **^208Pb**: Doubly-magic nucleus, binding ~1636 MeV, R ~ 7.1 fm
3. **^238U Rotational Band**: E(2+) ~ 45 keV, R_42 = 10/3, B(E2) systematics
4. **Nuclear Matter Saturation**: rho_sat = 0.16/fm^3, E/A = -16 MeV, K = 230 MeV
5. **Giant Resonances**: GMR ~ 13.5 MeV (^208Pb), measures incompressibility

## Course Alignment

| School | Course | Key Topics Covered |
|--------|--------|-------------------|
| MIT | 22.101 Applied Nuclear Physics | Radius, binding, shell model, collective model |
| Stanford | PHYSICS 370 CM | Collective rotation, VMI model |
| Berkeley | PHYS 221 QM | Shell model, spin-orbit coupling |
| Caltech | Ph 205 GR | Nuclear matter EOS |
| Cambridge | Part III Nuclear | BCS pairing, Nilsson model |
| Oxford | CMT Nuclear | Deformation, shape transitions |
| ETH | 402-0891 GR | Nuclear EOS parametrization |
| Tokyo | Nuclear Physics | Shell model, giant resonances |

## File Structure

```
mini-nuclear-structure/
├── Makefile
├── README.md                           ← this file (COMPLETE status)
├── include/
│   ├── nuclear_constants.h             (191 lines) Fundamental constants
│   ├── nuclear_structure.h             (488 lines) Radius, binding, density, form factor
│   ├── shell_model.h                   (456 lines) Magic numbers, spin-orbit, Nilsson
│   ├── collective_model.h              (521 lines) Rotation, vibration, BCS, VMI
│   └── nuclear_shapes.h                (420 lines) Shapes, moments, spherical harmonics
├── src/
│   ├── nuclear_structure.c             (369 lines) L1-L6: radius → radial moments
│   ├── shell_model.c                   (568 lines) L1-L5: magic numbers → Numerov
│   ├── collective_model.c              (508 lines) L1-L7: rotation → giant resonances
│   └── nuclear_shapes.c                (472 lines) L1-L3: shapes → Wigner D
├── tests/
│   └── test_all.c                      (47 tests, all pass)
├── examples/
│   ├── example_shell_closure.c         Magic numbers from Nilsson spectrum
│   ├── example_rotational_band.c       ^238U band with VMI model
│   └── example_density_profile.c       Woods-Saxon profiles + form factors
└── docs/
    ├── knowledge-graph.md              L1-L9 coverage table
    ├── coverage-report.md              Detailed per-layer assessment
    ├── gap-report.md                   Missing items and gaps
    ├── course-alignment.md             Nine-school curriculum mapping
    ├── course-tree.md                  Prerequisites and learning path
    └── cheatsheet.md                   Python cheat sheet (reference)
```

## References

- Bethe & Bacher, Rev. Mod. Phys. 8, 82 (1936) — SEMF
- Mayer, Phys. Rev. 75, 1969 (1949) — Shell model
- Haxel, Jensen & Suess, Phys. Rev. 75, 1766 (1949) — Magic numbers
- Hill & Wheeler, Phys. Rev. 89, 1102 (1953) — Nuclear shapes
- Hofstadter, Rev. Mod. Phys. 28, 214 (1956) — Electron scattering
- Nilsson, Mat. Fys. Medd. Dan. Vid. Selsk. 29 (1955) — Deformed shell model
- Bohr & Mottelson, Nuclear Structure Vol. I (1969), Vol. II (1975)
- Ring & Schuck, The Nuclear Many-Body Problem (1980)
- Blaizot, Phys. Rep. 64, 171 (1980) — Giant resonances
- Lattimer & Prakash, Phys. Rep. 333, 121 (2000) — Nuclear EOS


