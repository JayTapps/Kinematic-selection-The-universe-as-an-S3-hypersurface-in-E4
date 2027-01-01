import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Challenge `T2-FisherLadder`: the conformal Fisher ladder and three characterisations of `d = 3`

Canon:
- Derivation §71.3 (`test_312` P3, `test_314`) and M5 Theorem 2.1 & Theorem 3.2 (`test_651`, `test_688`,
  `test_3046`):
  "Set `rung(d) := d²/(d+1)` for `d > 0`. Among all positive real numbers `d > 0`, `d = 3` is the unique
  solution of each of the following three identities:
  1. `rung(d) = (d/2)²` (square / half-mean-curvature and tensor-ladder crossing law);
  2. `rung(d - 1) · rung(d) = d` (consecutive-rung product law; at `d = 3`: `(4/3)(9/4) = 3`);
  3. `2 rung(d) = d²/2` (ambient Dirichlet–Neumann pullback prefactor coincidence, both `9/2` at `d = 3`)."
- M5 Theorem 2.1(1): at the origin of the Poincaré ball (`g_{ℍ^{d+1}}(0) = 4 δ`), the spherical Cauchy
  Fisher metric is `g_F(0) = (4 d²/(d+1)) δ`, giving the ladder `1/2, 4/3, 9/4, 16/5, 25/6` for
  `d = 1, 2, 3, 4, 5`.

Plan for the prover:
- Clear positive denominators `d > 0`, `d + 1 > 0` with `field_simp` and close with `nlinarith` / `ring`.
-/

namespace KS.Challenge

/-- Canon §71.3 & M5 Theorem 3.2(1): among positive reals `d > 0`, `d²/(d+1) = (d/2)² ↔ d = 3`. -/
theorem ks_fisher_ladder_sq_iff (d : ℝ) (hd : 0 < d) :
    d ^ 2 / (d + 1) = (d / 2) ^ 2 ↔ d = 3 := by
  sorry

/-- Canon M5 Theorem 3.2(2): among positive reals `d > 0`, `rung(d - 1) · rung(d) = d ↔ d = 3`. -/
theorem ks_fisher_ladder_product_iff (d : ℝ) (hd : 0 < d) :
    ((d - 1) ^ 2 / d) * (d ^ 2 / (d + 1)) = d ↔ d = 3 := by
  sorry

/-- Canon M5 Theorem 3.2(3) & Theorem 2.1(2): among positive reals `d > 0`,
`2 d²/(d+1) = d²/2 ↔ d = 3`. -/
theorem ks_fisher_ladder_pullback_iff (d : ℝ) (hd : 0 < d) :
    2 * (d ^ 2 / (d + 1)) = d ^ 2 / 2 ↔ d = 3 := by
  sorry

/-- Canon §71 & M5 Theorem 2.1: at `d = 3`, `rung(3) = 9/4`, origin Fisher coefficient
`4 rung(3) = 9`, pullback prefactor `2 rung(3) = 9/2`, and `rung(2) · rung(3) = 3`. -/
theorem ks_fisher_metric_origin_values :
    (3 : ℝ) ^ 2 / (3 + 1) = 9 / 4 ∧
      4 * ((3 : ℝ) ^ 2 / (3 + 1)) = 9 ∧
      2 * ((3 : ℝ) ^ 2 / (3 + 1)) = 9 / 2 ∧
      ((3 - 1 : ℝ) ^ 2 / 3) * ((3 : ℝ) ^ 2 / (3 + 1)) = 3 := by
  sorry

/-- Canon M5 Theorem 2.1(1): the first five rungs `d = 1, 2, 3, 4, 5` of `d²/(d+1)` are
`1/2, 4/3, 9/4, 16/5, 25/6`. -/
theorem ks_fisher_ladder_first_five :
    (1 : ℝ) ^ 2 / (1 + 1) = 1 / 2 ∧
      (2 : ℝ) ^ 2 / (2 + 1) = 4 / 3 ∧
      (3 : ℝ) ^ 2 / (3 + 1) = 9 / 4 ∧
      (4 : ℝ) ^ 2 / (4 + 1) = 16 / 5 ∧
      (5 : ℝ) ^ 2 / (5 + 1) = 25 / 6 := by
  sorry

/-- Vacuity: `d = 3` is positive. -/
example : (0 : ℝ) < 3 := by norm_num

end KS.Challenge
