import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T3-MB-Thm64` (MB Theorem 6.4, fold-birth constants)

Verifies sharpness of Theorem 6.4's constants:
1. Perturbing `a₃(1/5) = 3/2 → 1`: `8 (1/5)(6/25 + 1/5 + 1) / (3 (4/5)³) = 3/2 ≠ 1`.
2. Perturbing `a₁` leading coefficient `-25/4 → -5`: at `δ = 1/10`, `-25 δ / (4 - 5 δ) = -5/7 ≠ -1/2`.
3. Perturbing the ratio `(5 / √18)² = 25/18 → 1`: `25/18 ≠ 1`.
-/

namespace KS.Mutants.MBTheorem64

open KS.Defs

/-- Mutant (perturbed `a₃(1/5)` constant `3/2 → 1`): exact value is `3/2 ≠ 1`. -/
theorem mutant_a3_ne_one :
    (8 * (1 / 5 : ℝ) * (6 * (1 / 5 : ℝ) ^ 2 + (1 / 5 : ℝ) + 1)) /
      (3 * (1 - (1 / 5 : ℝ)) ^ 3) ≠ 1 := by
  norm_num

/-- Mutant (perturbed `a₁` sign `-25 → +25`): at `δ = 1/10`, `a₁(3/10) = -5/7 ≠ 5/7`. -/
theorem mutant_a1_sign_flip :
    (1 - 5 * (1 / 5 + 1 / 10 : ℝ)) / (1 - (1 / 5 + 1 / 10 : ℝ)) ≠
      (25 * (1 / 10 : ℝ)) / (4 - 5 * (1 / 10 : ℝ)) := by
  norm_num

/-- Mutant (perturbed `x₀` prefactor `5/√18 → 1`): `(5 / √18)² = 25/18 ≠ 1`. -/
theorem mutant_x0_prefactor_sq_ne_one :
    (5 / Real.sqrt 18) ^ 2 ≠ 1 := by
  rw [div_pow, Real.sq_sqrt (by norm_num)]
  norm_num

end KS.Mutants.MBTheorem64
