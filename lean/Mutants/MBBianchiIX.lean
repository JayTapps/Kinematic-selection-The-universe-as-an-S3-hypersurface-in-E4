import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T2-MB-BianchiIX` (MB §7 Remark 7.3, Bianchi IX convexity threshold)

Verifies sharpness of the threshold `|e| < (√2 - 1)/2 = 0.2071...`:
1. Above the threshold at `e = 21/100` (`|e| < 1` still holds): `𝕄₀₀ < 0` (`P₁ = -41/2500 < 0`),
   and `21/100 > (√2 - 1)/2`.
2. Symmetric negative side `e = -21/100`: `𝕄₂₂ < 0` (`P₃ = -41/2500 < 0`).
3. Perturbing the threshold `(√2 - 1)/2 → 1/4`: fails because `e = 21/100 < 1/4` has `𝕄₀₀ < 0`.
-/

namespace KS.Mutants.MBBianchiIX

open KS.Defs

/-- Mutant (just past threshold `e = 21/100`): `𝕄₀₀ < 0` while `(√2 - 1)/2 < 21/100 < 1`. -/
theorem mutant_e_021_not_convex :
    su2M (1 + 21 / 100) 1 (1 - 21 / 100) 0 0 < 0 ∧
    (Real.sqrt 2 - 1) / 2 < (21 / 100 : ℝ) := by
  constructor
  · norm_num [su2M, su2P1]
  · have h : Real.sqrt 2 < 142 / 100 := by
      rw [Real.sqrt_lt' (by norm_num)]
      norm_num
    linarith

/-- Mutant (negative side `e = -21/100`): `𝕄₂₂ < 0`. -/
theorem mutant_neg_e_021_not_convex :
    su2M (1 + (-21 / 100)) 1 (1 - (-21 / 100)) 2 2 < 0 := by
  norm_num [su2M, su2P3]

/-- Mutant (drop `|e| < 1`): at `e = 2`, `1 - e = -1 < 0` (metric loses Riemannian positivity). -/
theorem mutant_e_two_not_riemannian : (1 : ℝ) - 2 < 0 := by
  norm_num

end KS.Mutants.MBBianchiIX
