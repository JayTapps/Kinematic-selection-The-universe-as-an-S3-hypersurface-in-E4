import KS.Defs.MB
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-Prop521`: MB Proposition 5.21, Chern–Simons invariant in `(-2, -1)`

Canon, MB §5.7, Proposition 5.21: "On `𝒰`, where `X, Y, Z > 0`, a left-invariant metric has
Chern–Simons invariant `CS_Pont = -4 + 2 X Y Z / (A B C) ∈ (-4, -2]`, with `-2` only at the
round metric. So `(1/2) CS_Pont` lies strictly between `-2` and `-1` for a non-round one."
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 5.21: on `𝒰` (`A, B, C > 0`, `0 < det 𝕄`), `X, Y, Z > 0`,
`CS_Pont ∈ (-4, -2]` with equality `-2` iff `A = B = C`, and the normalized invariant
`(1/2) CS_Pont` lies strictly in `(-2, -1)` whenever the metric is non-round. -/
theorem mb_prop521_chern_simons_range (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hdet : 0 < (su2M A B C).det) :
    0 < su2X A B C ∧ 0 < su2Y A B C ∧ 0 < su2Z A B C ∧
    -4 < su2CSPont A B C ∧ su2CSPont A B C ≤ -2 ∧
    (su2CSPont A B C = -2 ↔ A = B ∧ B = C) ∧
    (¬ (A = B ∧ B = C) → -2 < su2CSNorm A B C ∧ su2CSNorm A B C < -1) := by
  sorry

/-- Vacuity: the non-round triple `(A, B, C) = (1, 1, 4/5)` satisfies `0 < det 𝕄` and `¬(A = B ∧ B = C)`. -/
example :
    0 < (1 : ℝ) ∧ 0 < (1 : ℝ) ∧ 0 < (4 / 5 : ℝ) ∧
    0 < (su2M 1 1 (4 / 5)).det ∧ ¬ ((1 : ℝ) = 1 ∧ (1 : ℝ) = 4 / 5) := by
  refine ⟨by norm_num, by norm_num, by norm_num, ?_, by norm_num⟩
  simp [su2M, su2P1, su2P2, su2P3, Matrix.det_diagonal, Fin.prod_univ_three]
  norm_num

end KS.Challenge
