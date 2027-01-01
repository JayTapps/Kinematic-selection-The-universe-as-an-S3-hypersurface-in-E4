import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import KS.Constants.FisherLadder

/-!
# Mutation suite for `T2-FisherLadder` (`Challenge/ConformalFisherLadder.lean`)

Confirms `0 < d` is necessary (`d = 0` is a spurious root of all three equations over `ℝ`)
and refutes `d = 2` and `d = 4`.
-/

namespace KS.Mutants.ConformalFisherLadder

/-- Mutant 1 (drop `0 < d` in M5 Theorem 3.2(1)): fails at `d = 0`. -/
theorem mutant_drop_pos_sq : ¬ (∀ d : ℝ, d ^ 2 / (d + 1) = (d / 2) ^ 2 ↔ d = 3) := by
  intro h
  have h0 : (0 : ℝ) = 3 := (h 0).mp (by norm_num)
  norm_num at h0

/-- Mutant 2 (drop `0 < d` in M5 Theorem 3.2(2)): fails at `d = 0` (Lean's `0 / 0 = 0`). -/
theorem mutant_drop_pos_product :
    ¬ (∀ d : ℝ, ((d - 1) ^ 2 / d) * (d ^ 2 / (d + 1)) = d ↔ d = 3) := by
  intro h
  have h0 : (0 : ℝ) = 3 := (h 0).mp (by norm_num)
  norm_num at h0

/-- Mutant 3 (drop `0 < d` in M5 Theorem 3.2(3)): fails at `d = 0`. -/
theorem mutant_drop_pos_pullback :
    ¬ (∀ d : ℝ, 2 * (d ^ 2 / (d + 1)) = d ^ 2 / 2 ↔ d = 3) := by
  intro h
  have h0 : (0 : ℝ) = 3 := (h 0).mp (by norm_num)
  norm_num at h0

/-- Mutant 4 (`d = 2` fails the square characterisation). -/
theorem mutant_d2_not_solution : ¬ ((2 : ℝ) ^ 2 / (2 + 1) = (2 / 2) ^ 2) := by
  norm_num

/-- Mutant 5 (`d = 4` fails the product characterisation). -/
theorem mutant_d4_not_solution :
    ¬ (((4 - 1 : ℝ) ^ 2 / 4) * ((4 : ℝ) ^ 2 / (4 + 1)) = 4) := by
  norm_num

end KS.Mutants.ConformalFisherLadder
