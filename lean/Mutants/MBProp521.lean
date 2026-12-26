import KS.Defs.MB
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T2-MB-Prop521` (MB Proposition 5.21, Chern–Simons invariant in `(-2, -1)`)

Verifies sharpness of Proposition 5.21:
1. Dropping `0 < det 𝕄` (`(A, B, C) = (1, 1, 5)` outside `𝒰`): `Z = -3 < 0`, `CS_Pont = -34 < -4`,
   and `CS_Norm = -17 ∉ (-2, -1)`.
2. Dropping non-roundness (`A = B = C = 1`): `su2CSNorm 1 1 1 = -1` (an integer, NOT `< -1`).
3. Perturbing the upper bound `-1 → -3/2`: at `(1, 1, 4/5)` in `𝒰`, `su2CSNorm 1 1 (4/5) = -26/25 > -3/2`.
-/

namespace KS.Mutants.MBProp521

open KS.Defs

/-- Mutant (drop `0 < det 𝕄`): `(1, 1, 5)` outside `𝒰` has `Z = -3 < 0` and `CS_Pont = -34 < -4`. -/
theorem mutant_outside_U_CS_below_minus4 :
    su2Z 1 1 5 < 0 ∧ su2CSPont 1 1 5 < -4 := by
  norm_num [su2Z, su2X, su2Y, su2CSPont]

/-- Mutant (drop non-roundness): at `(1, 1, 1)`, `(1/2) CS_Pont = -1`, failing `< -1`. -/
theorem mutant_round_CSNorm_eq_minus_one :
    su2CSNorm 1 1 1 = -1 := by
  norm_num [su2CSNorm, su2CSPont, su2X, su2Y, su2Z]

/-- Mutant (tighten upper bound `-1 → -3/2`): at `(1, 1, 4/5)`, `su2CSNorm = -26/25 > -3/2`. -/
theorem mutant_upper_bound_not_minus_three_halves :
    (-3 / 2 : ℝ) < su2CSNorm 1 1 (4 / 5) := by
  norm_num [su2CSNorm, su2CSPont, su2X, su2Y, su2Z]

end KS.Mutants.MBProp521
