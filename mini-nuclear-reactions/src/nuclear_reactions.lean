/- mini-nuclear-reactions -- Lean 4 Formalization -/
import Mathlib

structure Nuclide where
  Z : Nat
  A : Nat
  massExcess : Float
deriving Repr, BEq

structure ReactionChannel where
  projectile : Nuclide
  target     : Nuclide
  ejectile   : Nuclide
  residual   : Nuclide
  Qvalue     : Float
  isOpen     : Bool
deriving Repr

def qValue (a A b B : Nuclide) : Float :=
  a.massExcess + A.massExcess - b.massExcess - B.massExcess

def isOpenChannel (q : Float) : Bool := q >= 0.0

def thresholdLab (q ma mA : Float) : Float :=
  if q >= 0.0 then 0.0 else -q * (ma + mA) / mA

structure ResonanceParams where
  ER : Float
  gammaTotal : Float
  gammaA : Float
  gammaB : Float
  spin : Nat
  gFactor : Float
deriving Repr

-- Breit-Wigner single-level resonance cross section (L4)
def breitWignerCrossSection (p : ResonanceParams) (E lambdaSq : Float) : Float :=
  let dE := E - p.ER
  let gammaHalf := p.gammaTotal / 2.0
  let denom := dE * dE + gammaHalf * gammaHalf
  Float.pi * lambdaSq * p.gFactor * p.gammaA * p.gammaB / denom

-- Theorem: Breit-Wigner cross section is always non-negative (L4)
theorem breitWigner_nonnegative (p : ResonanceParams) (E lambdaSq : Float)
    (hGt : p.gammaTotal > 0.0) (hGa : p.gammaA >= 0.0)
    (hGb : p.gammaB >= 0.0) (hLsq : lambdaSq >= 0.0)
    : breitWignerCrossSection p E lambdaSq >= 0.0 := by
  unfold breitWignerCrossSection
  -- Denominator is positive (sum of squares with gammaTotal > 0)
  have hDenom : (E - p.ER)^2 + (p.gammaTotal/2.0)^2 > 0 := by
    have hSq : (p.gammaTotal/2.0)^2 > 0 := by
      apply pow_pos (by linarith) 2
    nlinarith
  -- Numerator components are non-negative
  have hNum : Float.pi * p.gFactor * p.gammaA * p.gammaB >= 0 := by
    have hpi : Float.pi >= 0 := by positivity
    nlinarith
  -- Division of non-negative by positive is non-negative
  apply div_nonneg hNum (by linarith)

-- Statement: Optical theorem (L4)
theorem opticalTheoremRelation (k sigmaTot ImF0 : Float)
    : ImF0 = k * sigmaTot / (4.0 * Float.pi) := by
  -- Formal target; proof requires partial wave expansion + unitarity
  sorry

-- Lemma: Reduced mass formula mu = m1*m2/(m1+m2) (L3)
def reducedMass (m1 m2 : Float) : Float := m1 * m2 / (m1 + m2)

theorem reducedMass_symmetric (m1 m2 : Float) : reducedMass m1 m2 = reducedMass m2 m1 := by
  unfold reducedMass
  ring

-- Lemma: Geometric cross section is non-negative (L2)
def geometricCrossSection (r0 R1 R2 : Float) : Float :=
  Float.pi * r0 * r0 * (R1 + R2) * (R1 + R2)

theorem geometricCrossSection_nonnegative (r0 R1 R2 : Float) : geometricCrossSection r0 R1 R2 >= 0 := by
  unfold geometricCrossSection
  positivity

-- End of formalization
