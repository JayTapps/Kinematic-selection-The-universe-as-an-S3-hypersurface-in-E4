import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Lem73`: MA Lemma 7.3, the Möbius chart flow

Canon, MA §7.3, Lemma 7.3: "With `E = (|z - (u₁ + i u₂)|² + u₃²) / (2 u₃)`,
`n̂ = ((p - u₁)/E, (q - u₂)/E, 1 - u₃/E)`, and `W = (u₁', u₂', u₃') / u₃`:
`E'/E = -W · n̂` exactly."

Plan for the prover:
- Positivity & unit norm: since `u₃ > 0`, `E = ((p - u₁)² + (q - u₂)² + u₃²)/(2 u₃) > 0`;
  `dotProduct n̂ n̂ = ((p - u₁)² + (q - u₂)² + (E - u₃)²) / E² = 1` by `field_simp; ring`.
- Flow identity: compute `HasDerivAt (fun s => mobiusE (u₁ s) (u₂ s) (u₃ s) p q) _ r` from
  `HasDerivAt` for `u₁, u₂, u₃` via `HasDerivAt.div`, `HasDerivAt.add`, `HasDerivAt.pow`, then
  divide by `E` and compare with `-dotProduct (chartW u₁ u₂ u₃ r) (mobiusN (u₁ r) (u₂ r) (u₃ r) p q)`
  using `field_simp; ring`.
-/

namespace KS.Challenge

open KS.Defs

/-- Lemma 7.3 (preliminary): for `u₃ > 0`, `E > 0` and `n̂` lies on the unit 2-sphere `S²`. -/
theorem ma_lemma73_unit_normal (u₁ u₂ u₃ p q : ℝ) (hu₃ : 0 < u₃) :
    0 < mobiusE u₁ u₂ u₃ p q ∧
    dotProduct (mobiusN u₁ u₂ u₃ p q) (mobiusN u₁ u₂ u₃ p q) = 1 := by
  sorry

/-- Lemma 7.3 (the chart flow): `E'(r) / E(r) = -W(r) · n̂(r)` identically. -/
theorem ma_lemma73_chart_flow (u₁ u₂ u₃ : ℝ → ℝ) (p q r : ℝ)
    (hu₁ : DifferentiableAt ℝ u₁ r) (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r)
    (hu₃ : 0 < u₃ r) :
    deriv (fun s => mobiusE (u₁ s) (u₂ s) (u₃ s) p q) r / mobiusE (u₁ r) (u₂ r) (u₃ r) p q =
      -dotProduct (chartW u₁ u₂ u₃ r) (mobiusN (u₁ r) (u₂ r) (u₃ r) p q) := by
  sorry

/-- Vacuity: constant `(0, 0, 1)` has `u₃ > 0` and is differentiable everywhere. -/
example : (0 : ℝ) < 1 ∧ DifferentiableAt ℝ (fun _ : ℝ => (1 : ℝ)) 0 :=
  ⟨zero_lt_one, differentiableAt_const 1⟩

end KS.Challenge
