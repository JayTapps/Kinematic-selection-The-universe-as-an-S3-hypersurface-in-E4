import KS.Defs.MB
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-Thm520`: MB Theorem 5.20, left-invariant metrics on `S³` (`J ≤ 2 π²`)

Canon, MB §5.7, Theorem 5.20:
"1. No left-invariant metric lies on the indefinite branch: for `A ≥ B ≥ C`,
    `P₂ = (A - B + C)² + 4(A - B)(B - C) > 0` and `P₃ = C(2A + 2B - 3C) + (A - B)² > 0`.
 2. On `𝒰`,
    `(J / (2 π²))² = 512 P₁ P₂ P₃ (P₁ + P₂)(P₂ + P₃)(P₃ + P₁) / ((S + P₁)² (S + P₂)² (S + P₃)²) ≤ 1`,
    with equality only at the round metric (`A = B = C`)."
-/

namespace KS.Challenge

open KS.Defs

/-- Theorem 5.20(1): no indefinite branch for left-invariant metrics on `SU(2)`.
For `A ≥ B ≥ C > 0`, `P₂ > 0` and `P₃ > 0`; hence for ANY positive triple `(A, B, C)` with
`0 < det 𝕄`, all three `P₁, P₂, P₃` are strictly positive. -/
theorem mb_theorem520_no_indefinite_branch (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) :
    (C ≤ B → B ≤ A → 0 < su2P2 A B C ∧ 0 < su2P3 A B C) ∧
    (0 < (su2M A B C).det → 0 < su2P1 A B C ∧ 0 < su2P2 A B C ∧ 0 < su2P3 A B C) := by
  sorry

/-- Theorem 5.20(2): on `𝒰` (`A, B, C > 0` and `0 < det 𝕄`), the closed-form rational identity for
`(J / (2 π²))²` holds, and `J ≤ 2 π²` with equality if and only if `A = B = C`. -/
theorem mb_theorem520_J_le_two_pi_sq (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hdet : 0 < (su2M A B C).det) :
    let P1 := su2P1 A B C
    let P2 := su2P2 A B C
    let P3 := su2P3 A B C
    let S := su2S A B C
    (su2J A B C / (2 * Real.pi ^ 2)) ^ 2 =
      512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) /
        ((S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2) ∧
    su2J A B C ≤ 2 * Real.pi ^ 2 ∧
    (su2J A B C = 2 * Real.pi ^ 2 ↔ A = B ∧ B = C) := by
  sorry

/-- Vacuity: `(A, B, C) = (6/5, 1, 9/10)` is a non-round ordered triple strictly in `𝒰`. -/
example :
    (0 : ℝ) < 9 / 10 ∧ (9 / 10 : ℝ) ≤ 1 ∧ (1 : ℝ) ≤ 6 / 5 ∧
    0 < (su2M (6 / 5) 1 (9 / 10)).det := by
  refine ⟨by norm_num, by norm_num, by norm_num, ?_⟩
  simp [su2M, su2P1, su2P2, su2P3, Matrix.det_diagonal, Fin.prod_univ_three]
  norm_num

end KS.Challenge
