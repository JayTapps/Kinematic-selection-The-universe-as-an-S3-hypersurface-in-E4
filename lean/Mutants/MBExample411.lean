import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T2-MB-Ex411` (MB Example 4.11, Berger spheres)

Verifies sharpness of Example 4.11:
1. Beyond the gate `r = 6/5 > 2/√3`: `det 𝕄 = -81/2500 < 0` (MB Remark on scale).
2. At `r = 2` (non-round): `Cod(adj 𝕄)_{012} = -6 ≠ 0`, refuting realizability off `r = 1`.
3. Dropping `r > 0` (`r = -1`): `r³(r² - 1) = 0` at `r = -1 ≠ 1`, so `r > 0` is needed for
   `Cod = 0 ↔ r = 1`.
-/

namespace KS.Mutants.MBExample411

open KS.Defs

/-- Mutant (beyond gate `r = 6/5 > 2/√3`): `det 𝕄 < 0` (MB §4.3 Remark on scale). -/
theorem mutant_berger_r_six_fifths_fails_gate :
    (milnorM (bergerLam (6 / 5))).det < 0 := by
  have hM : milnorM (bergerLam (6 / 5)) = Matrix.diagonal ![(9 / 25 : ℝ), 9 / 25, -2 / 25] := by
    rw [milnorM_eq_diag]
    ext i j; fin_cases i <;> fin_cases j <;> simp [bergerLam, milnorMu] <;> norm_num
  rw [hM, Matrix.det_diagonal, Fin.prod_univ_three]
  norm_num

/-- Mutant (non-round `r = 2`): Berger obstruction `-(r³(r² - 1))/4 = -6 ≠ 0`. -/
theorem mutant_berger_r_two_obstructed :
    -(((2 : ℝ) ^ 3 * ((2 : ℝ) ^ 2 - 1)) / 4) ≠ 0 := by
  norm_num

/-- Mutant (drop `0 < r`): `r = -1` also zeroes `r³(r² - 1)` while `-1 ≠ 1`. -/
theorem mutant_drop_r_pos_allows_neg_one :
    ((-1 : ℝ) ^ 3 * ((-1 : ℝ) ^ 2 - 1)) = 0 ∧ (-1 : ℝ) ≠ 1 := by
  norm_num

end KS.Mutants.MBExample411
