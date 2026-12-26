import KS.Defs.MB
import Mathlib.Tactic.NormNum

/-!
# Challenge `T1-MB-Cor520a`: MB Corollary 5.20a, Alexandrov–Fenchel deficit is a square

Canon, MB §5.7, Corollary 5.20a: "On `𝒰` for left-invariant metrics
`g = A θ₁² + B θ₂² + C θ₃²` on `S³`, the normalized quermassintegrals `w_k = W_k / (2 π²)` built
from `K̃ = √(det 𝕄) 𝕄⁻¹` have constant integrands in the Milnor frame, and
`w₂² - 3 w₁ w₃ = A B C [(tr 𝕄)² - 3 σ₂(𝕄)] = (3/2) A B C ‖𝕄^tf‖² ≥ 0`,
with equality if and only if `A = B = C` (the round metric)."
-/

namespace KS.Challenge

open KS.Defs

/-- Corollary 5.20a: on `𝒰` (`A, B, C > 0` and `P₁, P₂, P₃ > 0`), the Alexandrov–Fenchel deficit
equals `A B C ((tr 𝕄)² - 3 σ₂(𝕄)) = (3/2) A B C ‖𝕄^tf‖² ≥ 0`, vanishing iff `A = B = C`. -/
theorem mb_cor520a_af_deficit (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hP1 : 0 < su2P1 A B C) (hP2 : 0 < su2P2 A B C) (hP3 : 0 < su2P3 A B C) :
    su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C =
      A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) ∧
    A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) =
      (3 / 2 : ℝ) * A * B * C * frobNormSq (traceFree (su2M A B C)) ∧
    0 ≤ su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C ∧
    (su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C = 0 ↔ A = B ∧ B = C) := by
  sorry

/-- Vacuity: the non-round Berger triple `(A, B, C) = (1, 1, 4/5)` lies strictly in `𝒰`. -/
example :
    0 < (1 : ℝ) ∧ 0 < (1 : ℝ) ∧ 0 < (4 / 5 : ℝ) ∧
    0 < su2P1 1 1 (4 / 5) ∧ 0 < su2P2 1 1 (4 / 5) ∧ 0 < su2P3 1 1 (4 / 5) := by
  norm_num [su2P1, su2P2, su2P3]

end KS.Challenge
