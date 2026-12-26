import KS.Defs.MB
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T2-MB-Ex49` (MB Example 4.9, `Sol`)

Verifies sharpness of Example 4.9:
1. Perturbing the Codazzi norm `16 → 0` (claiming `Sol` is realizable) is false:
   `|Cod(diag(-1,-1,1))|² = 16 ≠ 0`.
2. Perturbing `16 → 8` (forgetting the `i > j` antisymmetric sum) fails: `16 ≠ 8`.
3. Perturbing `Sol` constants `(1, -1, 0) → (1, 1, 0)` (flat `Ẽ(2)`): `|Cod|² = 0 ≠ 16`.
-/

namespace KS.Mutants.MBExample49

open KS.Defs

/-- Mutant (Codazzi vanishes on `Sol`? False): `milnorCodNormSq ![1, -1, 0] (diag(-1,-1,1)) = 16 ≠ 0`. -/
theorem mutant_sol_codazzi_nonzero :
    milnorCodNormSq ![1, -1, 0] (Matrix.diagonal ![-1, -1, 1]) ≠ 0 := by
  rw [milnorCodNormSq_diagonal]
  simp [milnorMu]
  norm_num

/-- Mutant (perturbed norm `16 → 8`): `milnorCodNormSq ![1, -1, 0] (diag(-1,-1,1)) ≠ 8`. -/
theorem mutant_sol_codazzi_ne_eight :
    milnorCodNormSq ![1, -1, 0] (Matrix.diagonal ![-1, -1, 1]) ≠ 8 := by
  rw [milnorCodNormSq_diagonal]
  simp [milnorMu]
  norm_num

/-- Mutant (change `Sol` `(1,-1,0)` to round `S³` `(1,1,1)` with `K = (1/2) I`): Codazzi vanishes. -/
theorem mutant_round_s3_codazzi_zero :
    milnorCodNormSq ![1, 1, 1] (((1 / 2 : ℝ)) • (1 : MBMat3)) = 0 := by
  have hdiag : ((1 / 2 : ℝ)) • (1 : MBMat3) = Matrix.diagonal ![(1 / 2 : ℝ), 1 / 2, 1 / 2] := by
    ext i j; fin_cases i <;> fin_cases j <;> simp
  rw [hdiag, milnorCodNormSq_diagonal]
  simp [milnorMu]

end KS.Mutants.MBExample49
