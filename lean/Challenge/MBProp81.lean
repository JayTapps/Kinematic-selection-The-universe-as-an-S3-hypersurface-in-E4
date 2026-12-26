import KS.Defs.MB
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Tactic.NormNum

/-!
# Challenge `T1-MB-Prop81`: MB Proposition 8.1, Steiner identities for parallel hypersurfaces

Canon, MB §8, Proposition 8.1: "The parallel hypersurface has principal curvatures
`k_i / (1 + a k_i)`, so its mean curvature `H(a) = ∑ k_i / (1 + a k_i)` has
`H(0) = p₁`, `H'(0) = -p₂` and `H''(0) = 2 p₃`, with `p_j = ∑ k_i^j`. These are constant,
so by Newton's identities `σ₁, σ₂, σ₃` are constant."

Pointwise calculus & polynomial form:
1. `H(0) = p₁`, `H'(0) = -p₂`, and `H''(0) = 2 p₃` (via `HasDerivAt` at `a = 0`).
2. Newton's identities expressing `σ₁, σ₂, σ₃` uniquely as polynomials in `(p₁, p₂, p₃)`:
   `σ₁ = p₁`, `2 σ₂ = p₁² - p₂`, `6 σ₃ = p₁³ - 3 p₁ p₂ + 2 p₃`.
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 8.1(1): Steiner derivatives `H(0) = p₁`, `H'(0) = -p₂`, `H''(0) = 2 p₃`
for `H(a) = ∑_{i=1}^3 k_i / (1 + a k_i)`. -/
theorem mb_prop81_steiner_derivs (k₁ k₂ k₃ : ℝ) :
    parallelMeanCurv k₁ k₂ k₃ 0 = powerSum k₁ k₂ k₃ 1 ∧
    HasDerivAt (parallelMeanCurv k₁ k₂ k₃) (-powerSum k₁ k₂ k₃ 2) 0 ∧
    HasDerivAt
      (fun a =>
        -(k₁ ^ 2 / (1 + a * k₁) ^ 2) - k₂ ^ 2 / (1 + a * k₂) ^ 2 - k₃ ^ 2 / (1 + a * k₃) ^ 2)
      (2 * powerSum k₁ k₂ k₃ 3) 0 ∧
    (∀ a : ℝ, 1 + a * k₁ ≠ 0 → 1 + a * k₂ ≠ 0 → 1 + a * k₃ ≠ 0 →
      HasDerivAt (parallelMeanCurv k₁ k₂ k₃)
        (-(k₁ ^ 2 / (1 + a * k₁) ^ 2) - k₂ ^ 2 / (1 + a * k₂) ^ 2 - k₃ ^ 2 / (1 + a * k₃) ^ 2) a) := by
  sorry

/-- Proposition 8.1(2): Newton's identities expressing `σ₁, σ₂, σ₃` from `(p₁, p₂, p₃)`. -/
theorem mb_prop81_newton_identities (k₁ k₂ k₃ : ℝ) :
    k₁ + k₂ + k₃ = powerSum k₁ k₂ k₃ 1 ∧
    2 * (k₁ * k₂ + k₁ * k₃ + k₂ * k₃) = powerSum k₁ k₂ k₃ 1 ^ 2 - powerSum k₁ k₂ k₃ 2 ∧
    6 * (k₁ * k₂ * k₃) =
      powerSum k₁ k₂ k₃ 1 ^ 3 - 3 * powerSum k₁ k₂ k₃ 1 * powerSum k₁ k₂ k₃ 2 +
        2 * powerSum k₁ k₂ k₃ 3 := by
  sorry

/-- Vacuity: at `(k₁, k₂, k₃) = (1, 2, 3)` and `a = 0`, all three denominators equal `1 ≠ 0`. -/
example : (1 : ℝ) + 0 * 1 ≠ 0 ∧ (1 : ℝ) + 0 * 2 ≠ 0 ∧ (1 : ℝ) + 0 * 3 ≠ 0 := by
  norm_num

end KS.Challenge
