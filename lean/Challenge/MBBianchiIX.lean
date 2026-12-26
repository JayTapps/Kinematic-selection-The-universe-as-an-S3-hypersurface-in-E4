import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-BianchiIX`: MB §5.7 bridge & §7 Remark 7.3 (Bianchi IX convexity threshold)

Canon, MB §5.7 & §7 (Remark 7.3):
- For a left-invariant metric `g = A θ₁² + B θ₂² + C θ₃²` (`A, B, C > 0`) in the unit-`S³`
  Milnor coframe (`λ_i = 2 √(A_i / (A_j A_k))`), `milnorM (su2Lam A B C) = su2M A B C`,
  i.e. `𝕄 = diag(P₁, P₂, P₃) / (A B C)`.
- Remark 7.3: "On the Bianchi IX metrics `diag(1 + e, 1, 1 - e)`, in the frame of the unit
  sphere (`|e| < 1`), positivity of the sectional curvature, `𝕄 > 0`, holds exactly for
  `|e| < (√2 - 1) / 2 = 0.2071...`."
-/

namespace KS.Challenge

open KS.Defs

/-- Bridge (§5.7): for every positive triple `(A, B, C)`, the Koszul Milnor-frame tensor
`milnorM (su2Lam A B C)` equals the closed-form rational matrix `su2M A B C`. -/
theorem mb_su2_milnor_bridge (A B C : ℝ) (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) :
    milnorM (su2Lam A B C) = su2M A B C := by
  sorry

/-- Remark 7.3 (Bianchi IX convexity threshold): for `|e| < 1` (`1 + e > 0`, `1 - e > 0`),
all three eigenvalues of `𝕄` on `diag(1 + e, 1, 1 - e)` are strictly positive if and only if
`|e| < (√2 - 1) / 2`. -/
theorem mb_bianchi_ix_convexity_threshold (e : ℝ) (he : |e| < 1) :
    (0 < su2M (1 + e) 1 (1 - e) 0 0 ∧
     0 < su2M (1 + e) 1 (1 - e) 1 1 ∧
     0 < su2M (1 + e) 1 (1 - e) 2 2) ↔
      |e| < (Real.sqrt 2 - 1) / 2 := by
  sorry

/-- Vacuity: `e = 1/5` satisfies `|e| < 1` and `|e| < (√2 - 1) / 2` (since `(7/5)² = 49/25 < 2`). -/
example : |(1 / 5 : ℝ)| < 1 ∧ |(1 / 5 : ℝ)| < (Real.sqrt 2 - 1) / 2 := by
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs2pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hsq : (7 / 5 : ℝ) < Real.sqrt 2 := by nlinarith
  rw [abs_of_pos (by norm_num)]
  constructor <;> linarith

end KS.Challenge
