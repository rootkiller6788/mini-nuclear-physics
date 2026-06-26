/-
  hadron.lean — Formal Definitions and Theorems for Hadron Structure

  Formalizes the core concepts of the quark model and hadron classification
  using Lean 4. Covers:
    - Quark flavors as an inductive type
    - Hadron types as an inductive type
    - Quantum numbers (spin, parity, isospin, strangeness, etc.)
    - Gell-Mann–Nishijima formula
    - Pauli exclusion for baryon color singlet
    - Gell-Mann–Okubo mass formula (as a theorem statement)
    - Chiral symmetry group structure

  Reference: Griffiths (2008), PDG (2024), Gell-Mann (1964)
-/

namespace HadronStructure

-- ─── L1: Quark Flavor Types ────────────────────────────────────────

/-- Quark flavors in the Standard Model: up, down, strange, charm, bottom, top -/
inductive QuarkFlavor : Type where
  | up      : QuarkFlavor
  | down    : QuarkFlavor
  | strange : QuarkFlavor
  | charm   : QuarkFlavor
  | bottom  : QuarkFlavor
  | top     : QuarkFlavor
deriving BEq, Repr, Inhabited

/-- Electric charge of a quark in units of |e| -/
def quarkCharge : QuarkFlavor → Rat
  | .up      => 2/3
  | .down    => (-1)/3
  | .strange => (-1)/3
  | .charm   => 2/3
  | .bottom  => (-1)/3
  | .top     => 2/3

theorem quark_charge_up_positive : quarkCharge QuarkFlavor.up > 0 := by
  native_decide

theorem quark_charge_down_negative : quarkCharge QuarkFlavor.down < 0 := by
  native_decide

theorem quark_charge_sum_proton : quarkCharge .up + quarkCharge .up + quarkCharge .down = 1 := by
  native_decide

theorem quark_charge_sum_neutron : quarkCharge .up + quarkCharge .down + quarkCharge .down = 0 := by
  native_decide

-- ─── L1: Hadron Type Enumeration ────────────────────────────────────

/-- Classification of hadrons by valence quark content -/
inductive HadronType : Type where
  | meson     : HadronType  -- qq̄: integer spin
  | baryon    : HadronType  -- qqq: half-integer spin
  | antibaryon : HadronType -- q̄q̄q̄
  | tetraquark : HadronType -- qq q̄q̄
  | pentaquark : HadronType -- qqqq q̄
  | glueball   : HadronType -- bound gluons
  | hybrid     : HadronType -- qq̄ + excited gluon
deriving BEq, Repr

-- ─── L1: Parity as a Sign ──────────────────────────────────────────

/-- Parity: +1 or -1, encoded as an Int to enable sign arithmetic -/
def Parity := { p : Int // p = 1 ∨ p = -1 }

def parityPlus : Parity := ⟨1, Or.inl rfl⟩
def parityMinus : Parity := ⟨-1, Or.inr rfl⟩

def parityToString (p : Parity) : String :=
  if p.val = 1 then "+" else "-"

theorem parity_square_eq_one (p : Parity) : p.val * p.val = 1 := by
  rcases p with ⟨p, h⟩
  rcases h with (h | h)
  · simp [h]
  · simp [h]

-- ─── L2: Quantum Numbers ───────────────────────────────────────────

/-- Quantum numbers for a hadron. Total angular momentum J is stored
    as Nat (2*J for half-integer support), parity as Parity type -/
structure QuantumNumbers where
  J_times_2    : Nat    -- 2*J (1 for spin-1/2, 2 for spin-1, etc.)
  parity       : Parity
  C_parity     : Int    -- C-parity: +1, -1, or 0 (not eigenstate)
  G_parity     : Int    -- G-parity: +1, -1, or 0
  I_times_2    : Nat    -- 2*I: isospin
  I3_times_2   : Int    -- 2*I3
  strangeness  : Int
  charm_qn     : Int
  bottomness   : Int
  topness      : Int
deriving Repr

/-- A hadron particle entry (simplified PDG-style record) -/
structure HadronParticle where
  name          : String
  hadronType    : HadronType
  mass_MeV      : Nat       -- mass in MeV (Nat for Lean arithmetic)
  n_quarks      : Nat       -- number of valence quarks
  quarks        : List QuarkFlavor
  quantumNumbers : QuantumNumbers
deriving Repr

-- ─── L2: Gell-Mann–Nishijima Formula ───────────────────────────────

/-- Electric charge from isospin and hypercharge:
    Q = I3 + Y/2, where Y is the hypercharge.
    All values are rational numbers (in units of e). -/
def gellMannNishijimaCharge (I3 : Rat) (hypercharge : Rat) : Rat :=
  I3 + hypercharge / 2

theorem gell_mann_nishijima_proton : gellMannNishijimaCharge (1/2) 1 = 1 := by
  native_decide

theorem gell_mann_nishijima_neutron : gellMannNishijimaCharge (-(1/2)) 1 = 0 := by
  native_decide

theorem gell_mann_nishijima_pi_plus : gellMannNishijimaCharge 1 0 = 1 := by
  native_decide

theorem gell_mann_nishijima_K_plus : gellMannNishijimaCharge (1/2) 1 = 1 := by
  native_decide

-- ─── L2: Baryon Number ─────────────────────────────────────────────

/-- Baryon number: B = (n_q - n_qbar) / 3 -/
def baryonNumber (nQuarks : Nat) (nAntiquarks : Nat) : Rat :=
  ((nQuarks : Rat) - (nAntiquarks : Rat)) / 3

theorem baryon_number_meson_zero : baryonNumber 1 1 = 0 := by
  native_decide

theorem baryon_number_baryon_one : baryonNumber 3 0 = 1 := by
  native_decide

theorem baryon_number_antibaryon_neg_one : baryonNumber 0 3 = (-1) := by
  native_decide

-- ─── L3: Color Singlet for Baryons ─────────────────────────────────

/-- Three-color state indices for quarks: red, green, blue -/
inductive Color : Type where
  | red   : Color
  | green : Color
  | blue  : Color
deriving BEq, Repr

/-- Levi-Civita tensor for SU(3) color:
    ε_{ijk} = +1 for even permutations of (r,g,b),
            = -1 for odd permutations,
            = 0 if any indices repeat -/
def leviCivitaColor (c1 c2 c3 : Color) : Int :=
  match c1, c2, c3 with
  | .red, .green, .blue   => 1
  | .green, .blue, .red   => 1
  | .blue, .red, .green   => 1
  | .red, .blue, .green   => -1
  | .blue, .green, .red   => -1
  | .green, .red, .blue   => -1
  | _, _, _               => 0

theorem levi_civita_antisymm_12 (c1 c2 c3 : Color) :
    leviCivitaColor c1 c2 c3 = -leviCivitaColor c2 c1 c3 := by
  cases c1 <;> cases c2 <;> cases c3 <;> native_decide

theorem levi_civita_all_diff_nonzero (c1 c2 c3 : Color)
    (h1 : c1 ≠ c2) (h2 : c2 ≠ c3) (h3 : c1 ≠ c3) :
    leviCivitaColor c1 c2 c3 ≠ 0 := by
  cases c1 <;> cases c2 <;> cases c3 <;>
    try (exact h1 rfl)
    try (exact h2 rfl)
    try (exact h3 rfl)
    <;> native_decide

/-- A three-quark state is a color singlet iff all three color
    indices are different (the ε_{ijk} combination) -/
def isColorSingletBaryon (c1 c2 c3 : Color) : Bool :=
  leviCivitaColor c1 c2 c3 ≠ 0

theorem color_singlet_requires_all_different (c1 c2 c3 : Color)
    (h : isColorSingletBaryon c1 c2 c3) : c1 ≠ c2 ∧ c2 ≠ c3 ∧ c1 ≠ c3 := by
  unfold isColorSingletBaryon at h
  have h_nonzero : leviCivitaColor c1 c2 c3 ≠ 0 := h
  cases c1 <;> cases c2 <;> cases c3 <;>
    simp at h_nonzero <;>
    first | exact ⟨λ h => h, λ h => h, λ h => h⟩
          | simp at h_nonzero ⊢

-- ─── L4: Gell-Mann–Okubo Mass Formula (Statement) ─────────────────

/-- Gell-Mann–Okubo mass formula for the baryon octet:
    M(I, Y) = M₀ + a·Y + b·[I(I+1) - Y²/4]
    This is the first-order SU(3) breaking formula. -/
def gellMannOkuboMass (M0 a b I Y : Rat) : Rat :=
  M0 + a * Y + b * (I * (I + 1) - Y * Y / 4)

/-- The equal-spacing rule for baryon octet:
    (M_N + M_Ξ)/2 = (3 M_Λ + M_Σ)/4 -/
theorem gmo_equal_spacing (Mn Mxi Mlambda Msigma M0 a b : Rat)
    (hMn : Mn = gellMannOkuboMass M0 a b (1/2) 1)
    (hMsigma : Msigma = gellMannOkuboMass M0 a b 1 0)
    (hMlambda : Mlambda = gellMannOkuboMass M0 a b 0 0)
    (hMxi : Mxi = gellMannOkuboMass M0 a b (1/2) (-1)) :
    (Mn + Mxi) / 2 = (3 * Mlambda + Msigma) / 4 := by
  subst hMn hMsigma hMlambda hMxi
  unfold gellMannOkuboMass
  ring

/-- The equal-spacing rule for baryon decuplet:
    M(Ω) - M(Ξ*) = M(Ξ*) - M(Σ*) = M(Σ*) - M(Δ) = δM -/
theorem gmo_decuplet_equal_spacing (Mdelta Msigma_star Mxi_star Momega dM : Rat)
    (h1 : Msigma_star = Mdelta + dM)
    (h2 : Mxi_star = Mdelta + 2 * dM)
    (h3 : Momega = Mdelta + 3 * dM) :
    Msigma_star - Mdelta = Mxi_star - Msigma_star ∧
    Mxi_star - Msigma_star = Momega - Mxi_star := by
  subst h1 h2 h3
  constructor <;> ring

-- ─── L3: Chiral Group Structure ────────────────────────────────────

/-- Dimension of the SU(N) Lie group: dim(SU(N)) = N² - 1 -/
def suDim (N : Nat) : Nat := N * N - 1

theorem suDim_SU2 : suDim 2 = 3 := by
  unfold suDim; native_decide

theorem suDim_SU3 : suDim 3 = 8 := by
  unfold suDim; native_decide

theorem suDim_SU4 : suDim 4 = 15 := by
  unfold suDim; native_decide

/-- Number of Goldstone bosons from spontaneous chiral symmetry breaking:
    N_GB = N_f² - 1 = suDim(N_f) -/
def nGoldstoneBosons (nFlavors : Nat) : Nat := nFlavors * nFlavors - 1

theorem nGoldstoneBosons_SU2 : nGoldstoneBosons 2 = 3 := by
  unfold nGoldstoneBosons; native_decide

theorem nGoldstoneBosons_SU3 : nGoldstoneBosons 3 = 8 := by
  unfold nGoldstoneBosons; native_decide

theorem nGoldstoneBosons_eq_suDim (n : Nat) (h : n ≥ 1) : nGoldstoneBosons n = suDim n := by
  unfold nGoldstoneBosons suDim
  omega

-- ─── L4: GMOR Relation (Statement) ─────────────────────────────────

/-- Gell-Mann–Oakes–Renner relation:
    m_π² f_π² = -(m_u + m_d) ⟨q̄q⟩ + O(m_q²)
    This theorem states the leading-order relationship. -/
def gmorPionMassSquared (mu md B0 : Rat) : Rat :=
  B0 * (mu + md)

theorem gmor_m_pi_sq_positive (mu md B0 : Rat)
    (hmu : mu > 0) (hmd : md > 0) (hB0 : B0 > 0) :
    gmorPionMassSquared mu md B0 > 0 := by
  unfold gmorPionMassSquared
  have hsum : mu + md > 0 := by linarith
  have hprod : B0 * (mu + md) > 0 := by
    exact mul_pos hB0 hsum
  exact hprod

/-- The GMOR relation predicts m_K² = B₀ (m_s + m_l) -/
def gmorKaonMassSquared (ms ml B0 : Rat) : Rat :=
  B0 * (ms + ml)

theorem gmor_kaon_heavier_than_pion (mu md ms B0 : Rat)
    (hms : ms > mu) (hms' : ms > md) (hB0 : B0 > 0) :
    gmorKaonMassSquared ms ((mu + md) / 2) B0 >
    gmorPionMassSquared mu md B0 := by
  unfold gmorKaonMassSquared gmorPionMassSquared
  have hml : (mu + md) / 2 < ms := by
    have : mu + md < ms + ms := by
      have h1 : mu < ms := hms
      have h2 : md < ms := hms'
      linarith
    linarith
  nlinarith

end HadronStructure
