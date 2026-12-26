import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
# Mutants for `T2-MB-Thm520` (MB Theorem 5.20, left-invariant metrics on `S³`)

Verifies sharpness of Theorem 5.20:
1. Dropping the ordering `A ≥ B ≥ C` in part (1): at `(A, B, C) = (1, 1, 5)`, `P₃ = -55 < 0`
   (refuting `0 < P₃` without `C ≤ B ≤ A`).
2. Reversing `J ≤ 2 π²` to `J ≥ 2 π²`: at `(A, B, C) = (1, 1, 4/5)` in `𝒰`,
   `(J / (2 π²))² = 4096/4225 < 1`, so `J < 2 π²`.
3. Dropping `0 < det 𝕄`: `(1, 1, 5)` has `det 𝕄 < 0` and fails `P₃ > 0`.
-/

namespace KS.Mutants.MBTheorem520

open KS.Defs

/-- Mutant (drop ordering `C ≤ B ≤ A` / drop `0 < det 𝕄`): `(1, 1, 5)` has `P₃ = -55 < 0`
and `det 𝕄 < 0`. -/
theorem mutant_unordered_outside_U :
    su2P3 1 1 5 < 0 ∧ (su2M 1 1 5).det < 0 := by
  refine ⟨by norm_num [su2P3], ?_⟩
  norm_num [su2M, su2P1, su2P2, su2P3, Matrix.det_diagonal, Fin.prod_univ_three]

/-- Mutant (reverse `J ≤ 2 π²`): at non-round `(1, 1, 4/5)` in `𝒰`, `su2J 1 1 (4/5) < 2 π²`. -/
theorem mutant_nonround_J_strictly_below_2pi2 :
    su2J 1 1 (4 / 5) < 2 * Real.pi ^ 2 := by
  unfold su2J
  have hpi : 0 < 2 * Real.pi ^ 2 := by positivity
  have hdet : (su2M 1 1 (4 / 5)).det = 128 / 125 := by
    norm_num [su2M, su2P1, su2P2, su2P3, Matrix.det_diagonal, Fin.prod_univ_three]
  rw [hdet]
  have hprod : Real.sqrt ((1 : ℝ) * 1 * (4 / 5)) * Real.sqrt (128 / 125) < 1 := by
    rw [← Real.sqrt_mul (by norm_num)]
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  nlinarith

end KS.Mutants.MBTheorem520
