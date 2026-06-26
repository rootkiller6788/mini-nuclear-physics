# Knowledge Graph: mini-radioactivity

## L1: Definitions (Complete)
- `Nuclide` struct: nuclear species with Z, A, mass excess, half-life, decay mode
- `DecayMode` enum: 13 decay modes including alpha, beta+/-, EC, gamma, fission
- `DecayChain` struct: Bateman chain with nuclides, lambdas, branching fractions
- `MedicalIsotope` struct: isotope for nuclear medicine with clinical parameters
- `MultipoleType` enum: Electric (E) and Magnetic (M) multipole radiation
- `EquilibriumType` enum: secular, transient, identical, none
- `NuclideClass` enum: classification by N/Z ratio stability

## L2: Core Concepts (Complete)
- Exponential decay law: N(t) = N0*exp(-lambda*t)
- Decay constant: lambda = ln(2)/t1/2
- Activity: A(t) = lambda*N(t) [Bq]
- Mean lifetime: tau = 1/lambda = t1/2/ln(2)
- Specific activity: A_s = lambda*N_A/M [Bq/g]
- Half-life concept and unit conversions (s, min, h, d, ka, Ma, Ga)
- Activity units: Bq, Ci; Dose units: Gy, rad, Sv, rem
- Branching ratio and partial half-life
- Mixture of independent radioisotopes

## L3: Mathematical Structures (Complete)
- Poisson statistics for radioactive counting (Knoll Ch.3)
- Binomial decay probability with normal approximation (CLT)
- Logarithmic Poisson computation (avoids overflow for large k)
- Stirling approximation for factorial
- Mixture effective decay constant (activity-weighted, time-dependent)
- Q-value as mass-energy difference (mass excess formalism)

## L4: Fundamental Laws (Complete)
- Exponential decay law: dN/dt = -lambda*N
- Bateman equations: general solution for sequential decay chains
- Gamow theory of alpha decay: barrier penetration, Coulomb barrier
- Geiger-Nuttall law: log10(t1/2) = a*Z/sqrt(Q) + b
- Fermi theory of beta decay: Fermi function F(Z,w), phase-space integral
- Weisskopf single-particle estimates for EM transitions
- Multipole selection rules: angular momentum and parity
- Radioactive equilibrium (secular, transient)
- MIRD dosimetry formalism: D = A_tilde * S

## L5: Computational Methods (Complete)
- Simpson rule integration for Fermi integral f(Z,w0)
- Bateman analytic solution (symbolic evaluation)
- Euler integration for general decay networks
- Newton iteration for Pb-Pb isochron age
- Linear regression: Kurie plot endpoint extraction
- Linear regression: Rb-Sr and Pb-Pb isochron fitting
- Stirling approximation for large-k Poisson probability

## L6: Canonical Systems (Complete)
- U-238 decay chain (4n+2 series, 15 members)
- U-235 decay chain placeholder (4n+3 series)
- Th-232 decay chain placeholder (4n series)
- Np-237 decay chain placeholder (4n+1 series)
- Secular equilibrium: 238U -> 234Th (t1/2 ratio >> 1)
- Transient equilibrium: 99Mo -> 99mTc generator
- 14C dating: atmospheric production, radioactive decay
- Pb-Pb isochron dating: Concordia diagram
- K-Ar dating: branching ratio correction
- Rb-Sr isochron: mantle evolution

## L7: Applications (Complete)
- Nuclear medicine isotope database (20 isotopes)
- Tc-99m generator physics (Fukushima-relevant medical isotope production)
- PET physics: positron range, random coincidences, NECR
- Brachytherapy dose rate (inverse-square law)
- Radiation protection: ALI, shielding thickness
- Radiocarbon dating with IntCal calibration
- U-Th-Pb concordia dating
- K-Ar geochronology
- Rb-Sr isochron dating
- Fission track dating

## L8: Advanced Topics (Partial)
- Hindrance factor for alpha decay (structure effects)
- Non-zero neutrino mass effects on beta spectrum
- K-forbiddenness in isomeric transitions
- Gamma-gamma angular correlations
- Sargent rule: lambda ~ Q^5 for allowed beta transitions
- Beta decay forbiddenness classification (log ft values)

## L9: Research Frontiers (Partial)
- Targeted alpha therapy (Ac-225, Ra-223): in vivo alpha generators
- Neutrinoless double beta decay: search for Majorana mass (documented)
- Isomeric states as nuclear batteries (energy storage)
- Nuclear chronometers for astrophysical ages
- Radioisotope thermoelectric generators (RTG) for space missions
