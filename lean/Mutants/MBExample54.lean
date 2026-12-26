import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
# Mutants for `T2-MB-Ex54` (MB Example 5.4, Berger total absolute curvature `J`)

Verifies sharpness of Example 5.4:
1. Reversing `J ≤ 2 π²` to `J ≥ 2 π²`: fails at `r = 1/2` (`J(1/2) < 2 π²`).
2. Dropping `r < 2/√3` (`r = 2`): `4 - 3 r² = -8 < 0` (radicand becomes negative, outside `𝒰`).
3. Perturbing the critical point `r = 1 → r = 1/2`: `96 π⁴ r⁵ (1 - r²) ≠ 0` at `r = 1/2`.
-/

namespace KS.Mutants.MBExample54

open KS.Defs

/-- Mutant (reverse `J ≤ 2 π²`): at `r = 1/2`, `bergerJ (1/2) < 2 π²`. -/
theorem mutant_berger_J_strict_at_half :
    bergerJ (1 / 2) < 2 * Real.pi ^ 2 := by
  unfold bergerJ
  have hpi : 0 < 2 * Real.pi ^ 2 := by positivity
  have hlt : (1 / 2 : ℝ) ^ 3 * Real.sqrt (4 - 3 * (1 / 2 : ℝ) ^ 2) < 1 := by
    have hsq : Real.sqrt (4 - 3 * (1 / 2 : ℝ) ^ 2) < 8 := by
      rw [Real.sqrt_lt' (by norm_num)]
      norm_num
    linarith
  nlinarith

/-- Mutant (drop `r < 2/√3`): at `r = 2`, `4 - 3 r² = -8 < 0`. -/
theorem mutant_berger_r_two_radicand_neg : (4 : ℝ) - 3 * (2 : ℝ) ^ 2 < 0 := by
  norm_num

/-- Mutant (perturbed critical point `r = 1/2 ≠ 1`): derivative of `J²` is strictly positive. -/
theorem mutant_berger_deriv_nonzero_at_half :
    0 < 96 * Real.pi ^ 4 * (1 / 2 : ℝ) ^ 5 * (1 - (1 / 2 : ℝ) ^ 2) := by
  positivity

end KS.Mutants.MBExample54
