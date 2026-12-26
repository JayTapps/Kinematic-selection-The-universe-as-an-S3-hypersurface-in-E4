import KS.Defs.MB
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-Ex62`: MB Example 6.2, radial graphs `r = 1 + ε cos(2χ)` and the `ε = 1/5` threshold

Canon, MB §6.1, Example 6.2: "For `r = 1 + ε cos 2χ` (`0 ≤ ε < 1`), put `z = cos² χ`:
1. `r ≥ 1 - ε > 0`, so `x` is an embedding for `0 ≤ ε < 1`.
2. `r - r' cot χ = 1 - ε + 6 ε z > 0`, so `k_sph > 0`.
3. `r² + 2 r'² - r r'' = N(z) := 1 - 6ε + 5ε² + 12ε(1+ε)z - 12ε²z²`, with
   `N(0) = (1 - ε)(1 - 5ε)` and `N(1) = (1 + ε)(1 + 5ε)`.
4. For `0 ≤ ε < 1/5`, `N > 0` on `[0, 1]` (strictly convex); at `ε = 1/5`,
   `N = (12/25) z (6 - z)` (degenerate only on the equator `z = 0`); for `1/5 < ε < 1`,
   `N` has a unique root `z* ∈ (0, 1)`, negative on `[0, z*)` and positive on `(z*, 1]`.
   Hence the radial graph has an indefinite region (`k_mer < 0`) if and only if `ε > 1/5`."
-/

namespace KS.Challenge

open KS.Defs

/-- Example 6.2(1)–(3): embedding positivity, `k_sph > 0`, and exact trigonometric reduction
`r² + 2 r'² - r r'' = N(ε, cos² χ)` with endpoint values `N(0) = (1-ε)(1-5ε)` and `N(1) = (1+ε)(1+5ε)`. -/
theorem mb_example62_curvatures (ε χ : ℝ) (hε0 : 0 ≤ ε) (hε1 : ε < 1) :
    1 - ε ≤ radGraphR ε χ ∧
    0 < radGraphR ε χ ∧
    0 < radGraphKSph ε χ ∧
    (Real.sin χ ≠ 0 →
      radGraphR ε χ - radGraphR' ε χ * (Real.cos χ / Real.sin χ) =
        1 - ε + 6 * ε * Real.cos χ ^ 2) ∧
    radGraphR ε χ ^ 2 + 2 * radGraphR' ε χ ^ 2 - radGraphR ε χ * radGraphR'' ε χ =
      radGraphN ε (Real.cos χ ^ 2) ∧
    radGraphN ε 0 = (1 - ε) * (1 - 5 * ε) ∧
    radGraphN ε 1 = (1 + ε) * (1 + 5 * ε) := by
  sorry

/-- Example 6.2(4): exact convexity / degeneracy / unique-root classification across `0 ≤ ε < 1`,
showing the radial graph is indefinite somewhere (`∃ χ, k_mer < 0`) if and only if `ε > 1/5`. -/
theorem mb_example62_indefinite_iff (ε : ℝ) (hε0 : 0 ≤ ε) (hε1 : ε < 1) :
    (ε < 1 / 5 → ∀ z ∈ Set.Icc (0 : ℝ) 1, 0 < radGraphN ε z) ∧
    (∀ z : ℝ, radGraphN (1 / 5) z = (12 / 25 : ℝ) * z * (6 - z)) ∧
    (1 / 5 < ε →
      0 < radGraphZStar ε ∧ radGraphZStar ε < 1 ∧
      radGraphN ε (radGraphZStar ε) = 0 ∧
      (∀ z ∈ Set.Icc (0 : ℝ) 1,
        (radGraphN ε z < 0 ↔ z < radGraphZStar ε) ∧
        (radGraphN ε z = 0 ↔ z = radGraphZStar ε) ∧
        (0 < radGraphN ε z ↔ radGraphZStar ε < z))) ∧
    ((∃ χ : ℝ, radGraphKMer ε χ < 0) ↔ 1 / 5 < ε) := by
  sorry

/-- Vacuity: `ε = 3/10` lies in `[0, 1)` past `1/5`, and `χ = π/4` has `sin χ ≠ 0`. -/
example : (0 : ℝ) ≤ 3 / 10 ∧ (3 / 10 : ℝ) < 1 ∧ (1 / 5 : ℝ) < 3 / 10 := by
  norm_num

end KS.Challenge
