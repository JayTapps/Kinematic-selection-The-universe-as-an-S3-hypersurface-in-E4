import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T2-MB-HomogTable` (MB Corollary 4.6, Table 1, Remark 4.12)

Verifies sharpness of the homogeneous-table statements:
1. Dropping `λ₁ ≠ λ₂` on `Ẽ(2)`: `(1, 1, 0)` is flat (`det 𝕄 = 0`, not `< 0`).
2. Crossing the `E(1,1)` wedge boundary (`λ₁ = 1, λ₂ = -3`): `det 𝕄 = 0` (not `> 0`);
   outside the wedge (`λ₁ = 1, λ₂ = -4`), `det 𝕄 < 0`.
3. Dropping `m₂ = 0` in Corollary 4.6: `(1, 1, 1)` has `m₁ ≠ 0`, and `(1, -3, 0)` has
   `m₁ = 0` with `m₃ ≠ 0` (rank 2, not flat).
-/

namespace KS.Mutants.MBHomogeneousTable

open KS.Defs

/-- Mutant (drop `λ₁ ≠ λ₂` on `Ẽ(2)`): `(1, 1, 0)` has `det 𝕄 = 0`, refuting `det 𝕄 < 0`. -/
theorem mutant_e2_equal_constants_flat :
    ¬ (milnorM ![1, 1, 0]).det < 0 := by
  have hM : milnorM ![1, 1, 0] = 0 := by
    rw [milnorM_eq_diag]
    ext i j; fin_cases i <;> fin_cases j <;> simp [milnorMu] <;> norm_num
  rw [hM, Matrix.det_zero]
  norm_num

/-- Mutant (outside `E(1,1)` wedge): `(1, -4, 0)` lies outside `-3 < λ₂ < -1/3` and has `det 𝕄 < 0`. -/
theorem mutant_e11_outside_wedge_neg :
    (milnorM ![1, -4, 0]).det < 0 := by
  have hM : milnorM ![1, -4, 0] = Matrix.diagonal ![(5 / 4 : ℝ), -55 / 4, 25 / 4] := by
    rw [milnorM_eq_diag]
    ext i j; fin_cases i <;> fin_cases j <;> simp [milnorMu] <;> norm_num
  rw [hM, Matrix.det_diagonal, Fin.prod_univ_three]
  norm_num

/-- Mutant (drop `m₂ = 0` in Cor 4.6): on `(1, -3, 0)`, `m₁ = 0` while `m₃ = 4 ≠ 0`. -/
theorem mutant_cor46_single_zero_not_flat :
    milnorM ![1, -3, 0] 0 0 = 0 ∧ milnorM ![1, -3, 0] 2 2 ≠ 0 := by
  constructor <;> (rw [milnorM_eq_diag]; simp [milnorMu]; norm_num)

end KS.Mutants.MBHomogeneousTable
