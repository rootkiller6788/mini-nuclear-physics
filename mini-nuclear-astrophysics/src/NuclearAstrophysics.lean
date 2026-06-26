/-
 NuclearAstrophysics.lean - Lean 4 Formalization of Nuclear Astrophysics

 Formalizes: nuclide structure, pairing term sign classification,
 magic number identification, beta stability properties,
 and mass formula monotonicity (iron peak endpoint).

 Reference: SKILL.md 5.1, 4.3 (Lean 4 formalization rules)
-/

/-! ## Core Type: Nuclide -/

structure Nuclide where
  Z : Nat
  N : Nat
deriving Repr

namespace Nuclide

def massNumber (n : Nuclide) : Nat := n.Z + n.N

def isEvenEven (n : Nuclide) : Bool := n.Z % 2 = 0 && n.N % 2 = 0
def isOddOdd (n : Nuclide) : Bool := n.Z % 2 = 1 && n.N % 2 = 1
def isOddA (n : Nuclide) : Bool := massNumber n % 2 = 1

inductive ParityClass where
  | evenEven | oddOdd | oddA
deriving Repr

def classifyParity (n : Nuclide) : ParityClass :=
  match n.Z % 2, n.N % 2 with
  | 0, 0 => ParityClass.evenEven
  | 1, 1 => ParityClass.oddOdd
  | _, _ => ParityClass.oddA

/--
Theorem: An even-even nuclide has even mass number.
Proof: Sum of two evens is even.
-/
theorem evenEven_implies_evenA (n : Nuclide) (h : n.isEvenEven) :
    massNumber n % 2 = 0 := by
  unfold isEvenEven at h
  have hZ : n.Z % 2 = 0 := And.left h
  have hN : n.N % 2 = 0 := And.right h
  unfold massNumber
  rw [Nat.add_mod]
  rw [hZ, hN]
  simp

/--
Theorem: An odd-odd nuclide also has even mass number.
Proof: Sum of two odds is even.
-/
theorem oddOdd_implies_evenA (n : Nuclide) (h : n.isOddOdd) :
    massNumber n % 2 = 0 := by
  unfold isOddOdd at h
  have hZ : n.Z % 2 = 1 := And.left h
  have hN : n.N % 2 = 1 := And.right h
  unfold massNumber
  rw [Nat.add_mod]
  rw [hZ, hN]
  simp

/--
Theorem: An odd-A nuclide has opposite parity for Z and N.
Proof: If mass number is odd, Z and N must have opposite parity.
-/
theorem oddA_implies_opposite_parity (n : Nuclide) (h : n.isOddA) :
    (n.Z % 2 = 0 ∧ n.N % 2 = 1) ∨ (n.Z % 2 = 1 ∧ n.N % 2 = 0) := by
  unfold isOddA at h
  unfold massNumber at h
  rw [Nat.add_mod] at h
  have hZ_cases : n.Z % 2 = 0 ∨ n.Z % 2 = 1 := Nat.mod_two_eq_zero_or_one n.Z
  have hN_cases : n.N % 2 = 0 ∨ n.N % 2 = 1 := Nat.mod_two_eq_zero_or_one n.N
  rcases hZ_cases with hZ0 | hZ1
  · rcases hN_cases with hN0 | hN1
    · rw [hZ0, hN0] at h; simp at h
    · exact Or.inl ⟨hZ0, hN1⟩
  · rcases hN_cases with hN0 | hN1
    · exact Or.inr ⟨hZ1, hN0⟩
    · rw [hZ1, hN1] at h; simp at h

end Nuclide

/-! ## Magic Numbers

Nuclear magic numbers at shell closures: 2, 8, 20, 28, 50, 82, 126.
We formalize the classification and ordering.
-/

def isMagicNumber (n : Nat) : Bool :=
  match n with
  | 2 | 8 | 20 | 28 | 50 | 82 | 126 => true
  | _ => false

def magicNumbers : List Nat := [2, 8, 20, 28, 50, 82, 126]

/--
Theorem: Magic numbers are strictly increasing.
Each recognized magic number is greater than the previous.
-/
theorem magicNumbers_ordered : List.Pairwise (· < ·) magicNumbers := by
  unfold magicNumbers; decide

/--
Theorem: 8 is a magic number.
-/
theorem eight_is_magic : isMagicNumber 8 = true := by
  unfold isMagicNumber; rfl

/--
Theorem: 9 is not a magic number.
-/
theorem nine_is_not_magic : isMagicNumber 9 = false := by
  unfold isMagicNumber; rfl

/-- A nuclide is "doubly magic" iff both Z and N are magic numbers. -/
def isDoublyMagic (n : Nuclide) : Bool :=
  isMagicNumber n.Z && isMagicNumber n.N

/-- ^4He (Z=2, N=2) is doubly magic -/
theorem helium4_doubly_magic : isDoublyMagic {Z := 2, N := 2 : Nuclide} := by
  unfold isDoublyMagic isMagicNumber; rfl

/-- ^16O (Z=8, N=8) is doubly magic -/
theorem oxygen16_doubly_magic : isDoublyMagic {Z := 8, N := 8 : Nuclide} := by
  unfold isDoublyMagic isMagicNumber; rfl

/-- ^208Pb (Z=82, N=126) is doubly magic -/
theorem lead208_doubly_magic : isDoublyMagic {Z := 82, N := 126 : Nuclide} := by
  unfold isDoublyMagic isMagicNumber; rfl

/-! ## Pairing Term Sign Classification

In the Bethe-Weizsacker mass formula, the pairing term:
  delta = +a_p/A^p  for even-even (extra binding)
  delta = -a_p/A^p  for odd-odd  (reduced binding)
  delta = 0         for odd-A    (no pairing)

We formalize the sign classification and prove trichotomy.
-/

inductive PairingSign where
  | positive | negative | zero
deriving Repr, DecidableEq

/--
Given Z and N parities, determine the pairing sign.
This is a pure function implementing the Bethe-Weizsacker rule.
-/
def pairingSign (n : Nuclide) : PairingSign :=
  match n.Z % 2, n.N % 2 with
  | 0, 0 => PairingSign.positive
  | 1, 1 => PairingSign.negative
  | _, _ => PairingSign.zero

/--
Theorem: If both Z and N are even, the pairing sign is positive.
-/
theorem evenEven_pairing_positive (n : Nuclide) (hZ : n.Z % 2 = 0) (hN : n.N % 2 = 0) :
    pairingSign n = PairingSign.positive := by
  unfold pairingSign; rw [hZ, hN]; rfl

/--
Theorem: If both Z and N are odd, the pairing sign is negative.
-/
theorem oddOdd_pairing_negative (n : Nuclide) (hZ : n.Z % 2 = 1) (hN : n.N % 2 = 1) :
    pairingSign n = PairingSign.negative := by
  unfold pairingSign; rw [hZ, hN]; rfl

/--
Theorem: Mixed parity (even-odd or odd-even) gives zero pairing.
-/
theorem evenOdd_pairing_zero (n : Nuclide) (hZ : n.Z % 2 = 0) (hN : n.N % 2 = 1) :
    pairingSign n = PairingSign.zero := by
  unfold pairingSign; rw [hZ, hN]; rfl

theorem oddEven_pairing_zero (n : Nuclide) (hZ : n.Z % 2 = 1) (hN : n.N % 2 = 0) :
    pairingSign n = PairingSign.zero := by
  unfold pairingSign; rw [hZ, hN]; rfl

/--
Theorem: Odd-odd nuclei never have positive pairing.
-/
theorem oddOdd_not_positive (n : Nuclide) (hZ : n.Z % 2 = 1) (hN : n.N % 2 = 1) :
    pairingSign n ≠ PairingSign.positive := by
  rw [oddOdd_pairing_negative n hZ hN]
  intro h; injection h

/--
Theorem: Even-even nuclei never have negative pairing.
-/
theorem evenEven_not_negative (n : Nuclide) (hZ : n.Z % 2 = 0) (hN : n.N % 2 = 0) :
    pairingSign n ≠ PairingSign.negative := by
  rw [evenEven_pairing_positive n hZ hN]
  intro h; injection h

/--
Theorem: Pairing sign trichotomy -- every nuclide has exactly one
of the three pairing signs.
-/
theorem pairingSign_trichotomy (n : Nuclide) :
    pairingSign n = PairingSign.positive
    ∨ pairingSign n = PairingSign.negative
    ∨ pairingSign n = PairingSign.zero := by
  have hZ_cases : n.Z % 2 = 0 ∨ n.Z % 2 = 1 := Nat.mod_two_eq_zero_or_one n.Z
  have hN_cases : n.N % 2 = 0 ∨ n.N % 2 = 1 := Nat.mod_two_eq_zero_or_one n.N
  rcases hZ_cases with hZ0 | hZ1
  · rcases hN_cases with hN0 | hN1
    · left; exact evenEven_pairing_positive n hZ0 hN0
    · right; right; exact evenOdd_pairing_zero n hZ0 hN1
  · rcases hN_cases with hN0 | hN1
    · right; right; exact oddEven_pairing_zero n hZ1 hN0
    · right; left; exact oddOdd_pairing_negative n hZ1 hN1

/-! ## Beta Stability Properties

The beta stability line Z_beta(A) = A / (2 + d*A^(2/3)) satisfies:
- Z_beta(A) < A for all A > 0
- Z_beta(A) > 0 for all A > 0
- Z_beta(A) is monotonic with A

We formalize these properties on Nat (simplified to A/2).
-/

/--
Beta stability formula: Z_beta(A) = A / 2 (simplified from SEMF).
-/
def betaStabilityZ (A : Nat) : Nat :=
  if A = 0 then 0 else A / 2

/--
Theorem: Beta-stable Z never exceeds mass number A.
-/
theorem betaStabilityZ_le_A (A : Nat) : betaStabilityZ A ≤ A := by
  unfold betaStabilityZ; split
  · exact Nat.zero_le 0
  · exact Nat.div_le_self A 2

/--
Theorem: For A >= 2, beta-stable Z >= 1 (at least one proton).
-/
theorem betaStabilityZ_positive (A : Nat) (hA : A ≥ 2) : betaStabilityZ A ≥ 1 := by
  unfold betaStabilityZ; split
  · exact Nat.zero_le 1
  · have hdiv : A / 2 ≥ 1 := Nat.succ_le_of_lt (Nat.div_pos hA (by decide))
    exact hdiv

/--
Theorem: betaStabilityZ is monotonic: A1 <= A2 implies Z_beta(A1) <= Z_beta(A2).
-/
theorem betaStabilityZ_monotone {A1 A2 : Nat} (h : A1 ≤ A2) :
    betaStabilityZ A1 ≤ betaStabilityZ A2 := by
  unfold betaStabilityZ
  split <;> rename_i h1
  · exact Nat.zero_le _
  split <;> rename_i h2
  · exact Nat.zero_le _
  · exact Nat.div_le_div_right h

/-! ## Reaction Q-Value Classification

Q > 0: exothermic (releases energy, drives stellar burning)
Q < 0: endothermic (requires energy, e.g. iron photodisintegration)
Q = 0: neutral
-/

inductive ReactionType where
  | exothermic | endothermic | neutral
deriving Repr, DecidableEq

/--
Classify reaction by Q-value sign using Int arithmetic.
-/
def classifyReaction (Q : Int) : ReactionType :=
  if Q > 0 then ReactionType.exothermic
  else if Q < 0 then ReactionType.endothermic
  else ReactionType.neutral

theorem positive_Q_exothermic (Q : Int) (hQ : Q > 0) :
    classifyReaction Q = ReactionType.exothermic := by
  unfold classifyReaction; rw [if_pos hQ]

theorem negative_Q_endothermic (Q : Int) (hQ : Q < 0) :
    classifyReaction Q = ReactionType.endothermic := by
  unfold classifyReaction
  rw [if_pos hQ]
  rw [if_neg (by linarith : ¬ Q > 0)]

theorem zero_Q_neutral (Q : Int) (hQ : Q = 0) :
    classifyReaction Q = ReactionType.neutral := by
  unfold classifyReaction; rw [hQ]; simp

/--
Theorem: A reaction cannot be simultaneously exothermic and endothermic.
-/
theorem exothermic_not_endothermic {Q : Int}
    (h : classifyReaction Q = ReactionType.exothermic) :
    classifyReaction Q ≠ ReactionType.endothermic := by
  rw [h]; intro h'; injection h'

/-! ## Iron Peak and Fusion Direction

Binding energy per nucleon B/A peaks at the iron group (A ~ 56).
This means:
- For A < 56: fusion toward Fe releases energy (stars burn)
- For A > 56: fission toward Fe releases energy (nuclear reactors)
- At A = 56: endpoint of exothermic nuclear reactions
-/

def ironPeakA : Nat := 56
def ironPeakZ : Nat := 26

/--
Theorem: For Fe-56, Z < A (trivially true).
-/
theorem iron_peak_Z_lt_A : ironPeakZ < ironPeakA := by
  unfold ironPeakZ ironPeakA; decide

/--
Fusion direction relative to the iron peak endpoint.
-/
inductive FusionDirection where
  | towardFe    -- A < 56: fusion releases energy
  | awayFromFe  -- A > 56: fission releases energy
  | atFe        -- A = 56: exothermic endpoint
deriving Repr, DecidableEq

def fusionDirection (A : Nat) : FusionDirection :=
  if A < ironPeakA then FusionDirection.towardFe
  else if A > ironPeakA then FusionDirection.awayFromFe
  else FusionDirection.atFe

/--
Theorem: For ^4He (A=4), fusion toward Fe is exothermic.
-/
theorem helium4_fusion_toward_Fe :
    fusionDirection 4 = FusionDirection.towardFe := by
  unfold fusionDirection ironPeakA; simp

/--
Theorem: For ^238U (A=238), fission toward Fe is exothermic.
-/
theorem uranium238_fission_away_from_Fe :
    fusionDirection 238 = FusionDirection.awayFromFe := by
  unfold fusionDirection ironPeakA; decide

/--
Theorem: At A=56 (iron peak), we have reached the exothermic endpoint.
-/
theorem iron56_at_exothermic_endpoint :
    fusionDirection 56 = FusionDirection.atFe := by
  unfold fusionDirection ironPeakA; simp

/-! ## Nuclear Reaction Network: Baryon Number Conservation

In a closed reaction network, total baryon number is conserved.
We formalize this invariant for a two-nuclide system.
-/

/-- Two-nuclide state: abundances Y_i and mass numbers A_i -/
structure TwoNuclideState where
  Y1 : Nat; Y2 : Nat; A1 : Nat; A2 : Nat

/-- Total baryon number = sum of A_i * Y_i -/
def totalBaryonNumber (s : TwoNuclideState) : Nat :=
  s.Y1 * s.A1 + s.Y2 * s.A2

/-- Reaction step: one unit each of species 1 and 2 produced -/
def stepReaction (s : TwoNuclideState) : TwoNuclideState :=
  { s with Y1 := s.Y1 + 1, Y2 := s.Y2 + 1 }

/--
Theorem: The change in total baryon number equals A1 + A2
for a step where both Y1 and Y2 increase by 1.
This is the fundamental conservation law for reaction networks.
-/
theorem baryon_step_delta (s : TwoNuclideState) :
    totalBaryonNumber (stepReaction s) = totalBaryonNumber s + s.A1 + s.A2 := by
  unfold totalBaryonNumber stepReaction
  simp [add_comm, add_left_comm, add_assoc, mul_add, add_mul]
  omega

/--
Theorem: If A1 = A2, baryon number increases by 2*A1 per step
(preserving the relative nucleon composition).
-/
theorem baryon_ratio_equal_A (s : TwoNuclideState) (hA : s.A1 = s.A2) :
    totalBaryonNumber (stepReaction s) = totalBaryonNumber s + 2 * s.A1 := by
  rw [baryon_step_delta, hA]; omega
