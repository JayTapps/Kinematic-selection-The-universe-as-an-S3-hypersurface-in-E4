import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T1-MB-Cor520a` (MB Corollary 5.20a, Alexandrov–Fenchel deficit)

Verifies sharpness of Corollary 5.20a:
1. Dropping `P₃ > 0` (`(A, B, C) = (1, 1, 5)` lies outside `𝒰`): `P₃ = -55 < 0` and `det 𝕄 < 0`.
2. Non-round metric `(1, 1, 4/5)` in `𝒰` has strictly positive deficit `64/125 > 0`
   (refuting reversed inequality `≤ 0` and showing `= 0` fails off the round metric).
3. Perturbing the prefactor `3/2 → 1` fails at `(1, 1, 4/5)`.
-/

namespace KS.Mutants.MBCor520a

open KS.Defs

/-- Mutant (drop `𝒰`): `(1, 1, 5)` has `su2P3 1 1 5 = -55 < 0`. -/
theorem mutant_outside_U_P3_neg : su2P3 1 1 5 < 0 := by
  norm_num [su2P3]

/-- Mutant (reverse inequality / non-round strict positivity): at `(1, 1, 4/5)`, the deficit
`A B C ((tr 𝕄)² - 3 σ₂(𝕄))` equals `64/125 > 0`, not `≤ 0`. -/
theorem mutant_nonround_deficit_pos :
    0 < (1 : ℝ) * 1 * (4 / 5) * ((su2M 1 1 (4 / 5)).trace ^ 2 - 3 * sigma2 (su2M 1 1 (4 / 5))) := by
  simp only [su2M, sigma2, diag_adjugate_fin3, su2P1, su2P2, su2P3, Matrix.trace, Matrix.diag,
    Fin.sum_univ_three, Matrix.diagonal_apply_eq, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two, Matrix.head_cons]
  norm_num

/-- Mutant (perturbed prefactor `3/2 → 1`): at `(1, 1, 4/5)`, `A B C ((tr 𝕄)² - 3 σ₂(𝕄)) ≠ A B C ‖𝕄^tf‖²`. -/
theorem mutant_prefactor_ne_one :
    (1 : ℝ) * 1 * (4 / 5) * ((su2M 1 1 (4 / 5)).trace ^ 2 - 3 * sigma2 (su2M 1 1 (4 / 5))) ≠
      (1 : ℝ) * 1 * (4 / 5) * frobNormSq (traceFree (su2M 1 1 (4 / 5))) := by
  have hM : su2M 1 1 (4 / 5) = Matrix.diagonal ![(4 / 5 : ℝ), 4 / 5, 8 / 5] := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [su2M, su2P1, su2P2, su2P3] <;> norm_num
  have hsig : sigma2 (su2M 1 1 (4 / 5)) = 16 / 5 := by
    unfold sigma2
    rw [hM, diag_adjugate_fin3]
    simp [Matrix.trace, Matrix.diag, Fin.sum_univ_three]
    norm_num
  rw [hsig, hM]
  simp [frobNormSq, traceFree, Matrix.trace, Matrix.diag, Fin.sum_univ_three]
  norm_num

end KS.Mutants.MBCor520a
