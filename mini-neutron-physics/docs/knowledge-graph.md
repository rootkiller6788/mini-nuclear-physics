# Knowledge Graph — mini-neutron-physics

## Nine-Level Knowledge Coverage

### L1: Definitions (Complete ✅)
- Microscopic cross section σ(E), macroscopic cross section Σ
- Neutron flux φ (scalar, angular), current J
- Mean free path λ, number density N
- Diffusion coefficient D, diffusion length L
- Lethargy u, average lethargy gain ξ
- Infinite multiplication factor k_∞
- Effective multiplication factor k_eff
- Reactivity ρ = (k-1)/k [dk/k, pcm, dollars]
- Delayed neutron fraction β, β_i
- Neutron lifetime l, generation time Λ
- Buckling B² (geometric, material)
- Fission neutron yield ν(E)
- Watt fission spectrum χ(E)
- Resonance integral I_eff

### L2: Core Concepts (Complete ✅)
- Fick's law of neutron diffusion
- 1/v cross section behavior
- Criticality condition: production = absorption + leakage
- Four-factor formula: k_∞ = η·ε·p·f
- Six-factor formula: k_eff = η·ε·p·f·P_fnl·P_tnl
- Neutron life cycle (100 → ε·100 → p·ε·100 → ...)
- Prompt vs delayed critical (β threshold)
- Reactor period T = 1/ω (stable, asymptotic)
- Slowing-down cascade (elastic collisions)
- Moderator quality: slowing-down power, ratio
- Equilibrium delayed neutron precursors
- Reactivity feedback mechanisms

### L3: Mathematical Structures (Complete ✅)
- Helmholtz eigenvalue problem ∇²φ + B²φ = 0
- Single-level Breit-Wigner resonance formula
- Doppler-broadened line shape (Psi-Chi functions)
- Fermi age equation ∂q/∂τ = ∇²q
- P1 spherical harmonics approximation
- Collision probability matrix P_ij
- Integral transport equation
- Gauss quadrature (Hermite, Legendre)
- Tridiagonal matrix structure (Thomas algorithm)

### L4: Fundamental Laws (Complete ✅)
- One-group diffusion: -D∇²φ + Σ_aφ = νΣ_fφ/k
- Two-group diffusion equations
- Critical equation (1-group): k_eff = k_∞/(1+L²B²)
- Critical equation (2-group): k_eff = k_∞/((1+L²B²)(1+τB²))
- Point kinetics: dn/dt = (ρ-β)/Λ·n + Σλ_i C_i
- Inhour equation: ρ = ωΛ + Σ(ωβ_i/(ω+λ_i))
- Non-leakage: P_fnl = 1/(1+τB²), P_tnl = 1/(1+L²B²)
- Material buckling: B_m² = (k_∞-1)/L²
- Prompt jump: n(0+)/n(0-) = β/(β-ρ)
- Fick's law: J = -D·∇φ

### L5: Computational Methods (Complete ✅)
- Thomas algorithm (tridiagonal solve, O(N))
- Finite difference discretization (central differences)
- Power iteration for k-eigenvalue
- Implicit Euler for stiff ODEs (point kinetics)
- Newton-Raphson root finding (inhour equation)
- Gauss-Hermite quadrature (20-point, Doppler)
- Gauss-Legendre quadrature (S_N angles)
- Collision probability matrix construction
- Bisection search (critical enrichment)
- Monte Carlo analog simulation

### L6: Canonical Systems (Complete ✅)
- Critical bare infinite slab
- Critical bare sphere (U-235 metal)
- Critical bare finite cylinder
- Critical mass (U-235, Pu-239, with/without reflector)
- Milne problem (transport benchmark, d=0.7104λ_tr)
- Canonical moderator Fermi ages (H₂O, D₂O, C, Be, BeO)
- Delayed neutron data (U-235 thermal, Pu-239 thermal, U-238 fast)
- PWR fuel composition (UO₂, 3-5% enrichment)
- Four-factor PWR analysis
- Point kinetics transient (step insertion)

### L7: Applications (Complete ✅)
1. **PWR fuel composition and analysis** (keyword: nuclear)
   - UO₂ fuel with specified enrichment
   - Four-factor computation for H₂O moderator
2. **Nuclear fuel burnup** (keyword: nuclear)
   - Bateman depletion equations
   - Multi-cycle irradiation
   - Pu-239 breeding
3. **Fukushima SCRAM simulation** (keyword: Fukushima, nuclear)
   - BWR reactor shutdown transient
   - Control rod insertion dynamics
   - Power decay to decay heat levels
4. **Reactor safety analysis** (keyword: nuclear, Fukushima)
   - Reactivity insertion accident (REA)
   - Shutdown margin verification
   - Moderator/Doppler feedback coefficients

### L8: Advanced Topics (Partial — 3/5)
1. ✅ Monte Carlo neutron transport
   - Analog simulation in 1-D slab
   - Leakage/absorption statistics
2. ✅ Reflector savings theory
   - Slab and spherical reflector savings
   - Finite and infinite reflector limits
3. ✅ Sensitivity analysis (perturbation theory)
   - First-order k_eff sensitivity coefficients
4. Partial: Discrete ordinates (S_N)
   - Simplified S_N slab solver without full source iteration
5. Partial: Multigroup cross section generation
   - Group-to-group scattering matrix from continuous slowing-down

### L9: Research Frontiers (Partial — documented)
1. Gen IV fast reactor neutronics (sodium-cooled, lead-cooled)
2. Fusion neutronics (DT blanket, tritium breeding ratio)
3. Accelerator-driven subcritical systems (ADS)
