import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T1-MB-Thm32` (MB Theorem 3.2 pointwise core & Corollary 3.3(2))

Verifies sharpness of Theorem 3.2 and Corollary 3.3(2):
1. Dropping `K ≥ (1/R) I` (cylinder `K = diag(1, 1, 0)`): `det(adj K) = 0 < R⁻⁶` at `R = 1`.
2. Reversing `det(adj K) ≥ R⁻⁶` to `≤ R⁻⁶`: fails at `K = 2 I, R = 1` (`det(adj K) = 64 > 1`).
3. Perturbing Jung's constant `125/8 → 16` fails at equality `R = d √(2/5)` (`125/8 = 15.625 < 16`).
-/

namespace KS.Mutants.MBTheorem32

open KS.Defs

/-- Mutant (drop `K ≥ (1/R) I`): the round cylinder `K = diag(1, 1, 0)` has `det(adj K) = 0 < 1⁻⁶`. -/
theorem mutant_cylinder_fails_lower_bound :
    (Matrix.diagonal ![(1 : ℝ), 1, 0]).adjugate.det < ((1 : ℝ) ^ 6)⁻¹ := by
  rw [Matrix.det_adjugate, Fintype.card_fin, Matrix.det_diagonal, Fin.prod_univ_three]
  norm_num

/-- Mutant (reverse inequality): `K = 2 I` at `R = 1` has `det(adj K) = 64 > 1⁻⁶`. -/
theorem mutant_reversed_bound_fails :
    ¬ ((2 : ℝ) • (1 : MBMat3)).adjugate.det ≤ ((1 : ℝ) ^ 6)⁻¹ := by
  rw [Matrix.det_adjugate, Fintype.card_fin, Matrix.det_smul, Fintype.card_fin, Matrix.det_one]
  norm_num

/-- Mutant (perturbed Jung constant `125/8 → 16`): `125 / 8 < 16`. -/
theorem mutant_jung_constant_sharp : (125 / 8 : ℝ) < 16 := by
  norm_num

end KS.Mutants.MBTheorem32
