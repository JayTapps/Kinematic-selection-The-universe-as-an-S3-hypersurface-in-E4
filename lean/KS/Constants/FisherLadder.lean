import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved `T2-FisherLadder`: the conformal Fisher ladder (`KS.Constants.FisherLadder`)

Targets: `Challenge/ConformalFisherLadder.lean` (G-44, Backlog Item 1).
-/

namespace KS.Challenge

/-- Canon §71.3 & M5 Theorem 3.2(1): among positive reals `d > 0`, `d²/(d+1) = (d/2)² ↔ d = 3`. -/
theorem ks_fisher_ladder_sq_iff (d : ℝ) (hd : 0 < d) :
    d ^ 2 / (d + 1) = (d / 2) ^ 2 ↔ d = 3 := by
  have hd1 : d + 1 ≠ 0 := by linarith
  constructor
  · intro h
    have h1 : d ^ 2 * 4 = d ^ 2 * (d + 1) := by
      have hmul := congrArg (fun x => x * (4 * (d + 1))) h
      have hL : d ^ 2 / (d + 1) * (4 * (d + 1)) = d ^ 2 * 4 := by field_simp [hd1]
      have hR : (d / 2) ^ 2 * (4 * (d + 1)) = d ^ 2 * (d + 1) := by ring
      linarith
    have hfac : d ^ 2 * (d - 3) = 0 := by
      have hexp : d ^ 2 * (d - 3) = d ^ 2 * (d + 1) - d ^ 2 * 4 := by ring
      linarith
    rcases mul_eq_zero.mp hfac with h0 | h0
    · have hpos : 0 < d ^ 2 := by positivity
      linarith
    · linarith
  · rintro rfl
    norm_num

/-- Canon M5 Theorem 3.2(2): among positive reals `d > 0`, `rung(d - 1) · rung(d) = d ↔ d = 3`. -/
theorem ks_fisher_ladder_product_iff (d : ℝ) (hd : 0 < d) :
    ((d - 1) ^ 2 / d) * (d ^ 2 / (d + 1)) = d ↔ d = 3 := by
  have hd0 : d ≠ 0 := hd.ne'
  have hd1 : d + 1 ≠ 0 := by linarith
  constructor
  · intro h
    have h1 : (d - 1) ^ 2 * d ^ 2 = d * (d * (d + 1)) := by
      have hmul : (((d - 1) ^ 2 / d) * (d ^ 2 / (d + 1))) * (d * (d + 1)) =
          d * (d * (d + 1)) := congrArg (fun x => x * (d * (d + 1))) h
      have hsimp : (((d - 1) ^ 2 / d) * (d ^ 2 / (d + 1))) * (d * (d + 1)) =
          (d - 1) ^ 2 * d ^ 2 := by field_simp [hd0, hd1]
      linarith
    have hfac : d ^ 3 * (d - 3) = 0 := by
      have hexp : (d - 1) ^ 2 * d ^ 2 - d * (d * (d + 1)) = d ^ 3 * (d - 3) := by ring
      linarith
    rcases mul_eq_zero.mp hfac with h0 | h0
    · have hpos : 0 < d ^ 3 := by positivity
      linarith
    · linarith
  · rintro rfl
    norm_num

/-- Canon M5 Theorem 3.2(3) & Theorem 2.1(2): among positive reals `d > 0`,
`2 d²/(d+1) = d²/2 ↔ d = 3`. -/
theorem ks_fisher_ladder_pullback_iff (d : ℝ) (hd : 0 < d) :
    2 * (d ^ 2 / (d + 1)) = d ^ 2 / 2 ↔ d = 3 := by
  have hd1 : d + 1 ≠ 0 := by linarith
  constructor
  · intro h
    have h1 : d ^ 2 * 4 = d ^ 2 * (d + 1) := by
      have hmul := congrArg (fun x => x * (2 * (d + 1))) h
      have hL : 2 * (d ^ 2 / (d + 1)) * (2 * (d + 1)) = d ^ 2 * 4 := by
        field_simp [hd1]; ring
      have hR : d ^ 2 / 2 * (2 * (d + 1)) = d ^ 2 * (d + 1) := by ring
      linarith
    have hfac : d ^ 2 * (d - 3) = 0 := by
      have hexp : d ^ 2 * (d - 3) = d ^ 2 * (d + 1) - d ^ 2 * 4 := by ring
      linarith
    rcases mul_eq_zero.mp hfac with h0 | h0
    · have hpos : 0 < d ^ 2 := by positivity
      linarith
    · linarith
  · rintro rfl
    norm_num

/-- Canon §71 & M5 Theorem 2.1: at `d = 3`, `rung(3) = 9/4`, origin Fisher coefficient
`4 rung(3) = 9`, pullback prefactor `2 rung(3) = 9/2`, and `rung(2) · rung(3) = 3`. -/
theorem ks_fisher_metric_origin_values :
    (3 : ℝ) ^ 2 / (3 + 1) = 9 / 4 ∧
      4 * ((3 : ℝ) ^ 2 / (3 + 1)) = 9 ∧
      2 * ((3 : ℝ) ^ 2 / (3 + 1)) = 9 / 2 ∧
      ((3 - 1 : ℝ) ^ 2 / 3) * ((3 : ℝ) ^ 2 / (3 + 1)) = 3 := by
  norm_num

/-- Canon M5 Theorem 2.1(1): the first five rungs `d = 1, 2, 3, 4, 5` of `d²/(d+1)` are
`1/2, 4/3, 9/4, 16/5, 25/6`. -/
theorem ks_fisher_ladder_first_five :
    (1 : ℝ) ^ 2 / (1 + 1) = 1 / 2 ∧
      (2 : ℝ) ^ 2 / (2 + 1) = 4 / 3 ∧
      (3 : ℝ) ^ 2 / (3 + 1) = 9 / 4 ∧
      (4 : ℝ) ^ 2 / (4 + 1) = 16 / 5 ∧
      (5 : ℝ) ^ 2 / (5 + 1) = 25 / 6 := by
  norm_num

end KS.Challenge
