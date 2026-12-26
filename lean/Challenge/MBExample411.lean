import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-Ex411`: MB Example 4.11 (Berger spheres and the obstruction `r³(r² - 1)`)

Canon, MB §4.4, Example 4.11: "On `SU(2)` take the Milnor constants `(1/r, 1/r, r)`: the metric
`diag(1, 1, r²)` in the frame of the round `(1, 1, 1)`. Then
`𝕄 = diag(r²/4, r²/4, 1 - 3 r²/4)`, `det 𝕄 = r⁴ (4 - 3 r²) / 64`.
For `0 < r < 2/√3`, `𝕄 > 0` and the gate passes. The nonzero components of `Cod(adj 𝕄)` are
`C_{123} = -r³(r² - 1)/4`, `C_{132} = -r³(r² - 1)/8`, `C_{231} = r³(r² - 1)/8`
(in 0-based `Fin 3`: `(0,1,2)`, `(0,2,1)`, `(1,2,0)`). So `Cod(adj 𝕄) = 0` iff `r = 1`."
-/

namespace KS.Challenge

open KS.Defs

/-- Example 4.11(1): Berger sphere `𝕄` and `det 𝕄` for `r > 0`, and gate condition
`0 < det 𝕄 ↔ r < 2 / √3`. -/
theorem mb_example411_berger_M (r : ℝ) (hr : 0 < r) :
    milnorM (bergerLam r) = Matrix.diagonal ![r ^ 2 / 4, r ^ 2 / 4, 1 - 3 * r ^ 2 / 4] ∧
    (milnorM (bergerLam r)).det = r ^ 4 * (4 - 3 * r ^ 2) / 64 ∧
    (0 < (milnorM (bergerLam r)).det ↔ r < 2 / Real.sqrt 3) := by
  sorry

/-- Example 4.11(2): exact Berger Codazzi obstruction `Cod(adj 𝕄)` carries the universal factor
`r³(r² - 1)` and vanishes for `r > 0` if and only if `r = 1`. -/
theorem mb_example411_berger_codazzi (r : ℝ) (hr : 0 < r) :
    let M := milnorM (bergerLam r)
    milnorCod (bergerLam r) M.adjugate 0 1 2 = -(r ^ 3 * (r ^ 2 - 1)) / 4 ∧
    milnorCod (bergerLam r) M.adjugate 0 2 1 = -(r ^ 3 * (r ^ 2 - 1)) / 8 ∧
    milnorCod (bergerLam r) M.adjugate 1 2 0 = (r ^ 3 * (r ^ 2 - 1)) / 8 ∧
    (milnorCodNormSq (bergerLam r) M.adjugate = 0 ↔ r = 1) := by
  sorry

/-- Vacuity: `r = 1` satisfies `0 < r` and lies strictly inside `(0, 2/√3)`. -/
example : (0 : ℝ) < 1 ∧ (1 : ℝ) < 2 / Real.sqrt 3 := by
  refine ⟨by norm_num, ?_⟩
  rw [lt_div_iff₀ (Real.sqrt_pos.mpr (by norm_num))]
  have h : Real.sqrt 3 < 2 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  linarith

end KS.Challenge
