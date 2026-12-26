import KS.Defs.MB
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-Ex54`: MB Example 5.4, total absolute curvature `J` on the Berger spheres

Canon, MB §5.1, Example 5.4: "With the normalisation of Example 4.11, the round `(1, 1, 1)`
metric has radius `2` and volume `16 π²`, and the Berger metric has volume `16 π² r`. So
`J = 2 π² r³ √(4 - 3 r²)`, `0 < r ≤ 2/√3`, whose only critical point is the maximum `r = 1`."

Pointwise & calculus statements:
1. Volume-times-integrand identity: for `0 < r < 2/√3`,
   `16 π² r √(det 𝕄_Berger(r)) = bergerJ r = 2 π² r³ √(4 - 3 r²)`.
2. Global strict maximum on `0 < r < 2/√3`: `bergerJ r ≤ 2 π²`, with equality if and only if
   `r = 1`.
3. Unique critical point on `0 < r < 2/√3`: `(bergerJ²)'(r) = 96 π⁴ r⁵ (1 - r²)`, which vanishes
   on `(0, 2/√3)` if and only if `r = 1`.
-/

namespace KS.Challenge

open KS.Defs

/-- Example 5.4(1): `J(r) = 16 π² r √(det 𝕄_Berger(r)) = 2 π² r³ √(4 - 3 r²)` for `0 < r < 2/√3`. -/
theorem mb_example54_berger_J_formula (r : ℝ) (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    16 * Real.pi ^ 2 * r * Real.sqrt (milnorM (bergerLam r)).det = bergerJ r := by
  sorry

/-- Example 5.4(2): `J(r) ≤ 2 π²` on `0 < r < 2/√3`, attaining equality if and only if `r = 1`. -/
theorem mb_example54_berger_J_max (r : ℝ) (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    bergerJ r ≤ 2 * Real.pi ^ 2 ∧ (bergerJ r = 2 * Real.pi ^ 2 ↔ r = 1) := by
  sorry

/-- Example 5.4(3): `r = 1` is the unique critical point of `J²` (hence of `J > 0`) on `(0, 2/√3)`. -/
theorem mb_example54_berger_J_critical (r : ℝ) (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    HasDerivAt (fun x => bergerJ x ^ 2) (96 * Real.pi ^ 4 * r ^ 5 * (1 - r ^ 2)) r ∧
    (96 * Real.pi ^ 4 * r ^ 5 * (1 - r ^ 2) = 0 ↔ r = 1) := by
  sorry

/-- Vacuity: `r = 1/2` lies strictly in `(0, 2/√3)`. -/
example : (0 : ℝ) < 1 / 2 ∧ (1 / 2 : ℝ) < 2 / Real.sqrt 3 := by
  refine ⟨by norm_num, ?_⟩
  rw [lt_div_iff₀ (Real.sqrt_pos.mpr (by norm_num))]
  have h : Real.sqrt 3 < 4 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  linarith

end KS.Challenge
