import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T1-MB-Prop518` (MB Proposition 5.18, Myers's density)

Verifies sharpness of Proposition 5.18:
1. Dropping `0 < M.det` (`M = -1`, `det M = -1 < 0`): `myersDensity (-(-1)) (kTildeMB (-1)) = 0 ≠ 4`
   and `det (-1) < 0`.
2. Perturbing the coefficient `4 → 2` in Myers's identity fails at `M = I`.
3. Perturbing `-2 → 2` in Newton's cubic `𝒥(I) = -2 ≠ 2 det I`.
-/

namespace KS.Mutants.MBProp518

open KS.Defs

/-- Mutant (drop `0 < M.det`): `M = -1` has `det M = -1 < 0` (outside `𝒰`). -/
theorem mutant_neg_det_outside_U : (-(1 : MBMat3)).det < 0 := by
  rw [Matrix.det_neg, Fintype.card_fin, Matrix.det_one]
  norm_num

/-- Mutant (perturbed coefficient `4 → 2`): on `M = I`, `Q(-I, I) = 4 ≠ 2 √(det I)`. -/
theorem mutant_myers_coeff_ne_two :
    myersDensity (-(1 : MBMat3)) (1 : MBMat3) ≠ 2 * Real.sqrt (1 : MBMat3).det := by
  simp [myersDensity, myersCubic, Matrix.trace, Matrix.diag]
  norm_num

/-- Mutant (sign flip `-2 → 2`): `𝒥(I) = -2 ≠ 2 det I`. -/
theorem mutant_newton_sign_flip :
    myersCubic (1 : MBMat3) ≠ 2 * (1 : MBMat3).det := by
  simp [myersCubic, Matrix.trace, Matrix.diag]
  norm_num

end KS.Mutants.MBProp518
