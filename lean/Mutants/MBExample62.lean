import KS.Defs.MB
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
# Mutants for `T2-MB-Ex62` (MB Example 6.2, radial graphs `r = 1 + ε cos(2χ)`)

Verifies sharpness of Example 6.2:
1. Perturbing the threshold `1/5 → 1/4`: at `ε = 1/4` (still `< 1`), `N(1/4, 0) = -3/16 < 0`,
   so `ε = 1/4` is already indefinite (refuting convexity up to `1/4`).
2. Perturbing the threshold downward `1/5 → 1/10`: at `ε = 1/10`, `N(1/10, 0) = 9/20 > 0`.
3. Dropping `ε < 1` (`ε = 1`): `radGraphR 1 (π/2) = 0`, so the radial graph hits the origin
   and is no longer an embedding.
-/

namespace KS.Mutants.MBExample62

open KS.Defs

/-- Mutant (perturbed threshold `1/5 → 1/4`): `ε = 1/4` has `N(1/4, 0) = -3/16 < 0` and
`k_mer(1/4, π/2) < 0`. -/
theorem mutant_eps_quarter_already_indefinite :
    radGraphN (1 / 4) 0 < 0 ∧ radGraphKMer (1 / 4) (Real.pi / 2) < 0 := by
  refine ⟨by norm_num [radGraphN], ?_⟩
  unfold radGraphKMer radGraphA radGraphR radGraphR' radGraphR''
  have hc : Real.cos (2 * (Real.pi / 2)) = -1 := by
    rw [show 2 * (Real.pi / 2) = Real.pi by ring, Real.cos_pi]
  have hs : Real.sin (2 * (Real.pi / 2)) = 0 := by
    rw [show 2 * (Real.pi / 2) = Real.pi by ring, Real.sin_pi]
  rw [hc, hs]
  have hnum :
      (1 + (1 / 4 : ℝ) * (-1)) ^ 2 + 2 * (-2 * (1 / 4 : ℝ) * 0) ^ 2 -
        (1 + (1 / 4 : ℝ) * (-1)) * (-4 * (1 / 4 : ℝ) * (-1)) < 0 := by norm_num
  have hden :
      0 < Real.sqrt ((1 + (1 / 4 : ℝ) * (-1)) ^ 2 + (-2 * (1 / 4 : ℝ) * 0) ^ 2) ^ 3 :=
    pow_pos (Real.sqrt_pos.mpr (by norm_num)) 3
  exact div_neg_of_neg_of_pos hnum hden

/-- Mutant (perturbed threshold `1/5 → 1/10`): `ε = 1/10` still has `N(1/10, 0) = 9/20 > 0`. -/
theorem mutant_eps_tenth_positive : 0 < radGraphN (1 / 10) 0 := by
  norm_num [radGraphN]

/-- Mutant (drop `ε < 1`): at `ε = 1`, `r(π/2) = 0`, destroying embedding positivity `r > 0`. -/
theorem mutant_eps_one_hits_origin : radGraphR 1 (Real.pi / 2) = 0 := by
  unfold radGraphR
  rw [show 2 * (Real.pi / 2) = Real.pi by ring, Real.cos_pi]
  norm_num

end KS.Mutants.MBExample62
