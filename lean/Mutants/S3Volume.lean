import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import KS.Constants.S3Volume

/-!
# Mutation suite for `T3-S3Vol` (`Challenge/S3Volume.lean`)

Refutes perturbed sphere volume constants (`4π²`, `π²`) and confirms `0 ≤ r` is sharp
for `ks_b4_volume_toReal` (`r = -1` gives volume `0 ≠ π²/2`).
-/

namespace KS.Mutants.S3Volume

/-- Mutant 1 (perturbed constant `4π²` instead of `2π²`): false. -/
theorem mutant_s3_vol_4pi2 :
    ¬ (deriv (fun ρ : ℝ => (MeasureTheory.volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) ρ)).toReal) 1
      = 4 * Real.pi ^ 2) := by
  rw [KS.Challenge.ks_s3_volume_unit]
  have hpi : 0 < Real.pi ^ 2 := by positivity
  linarith

/-- Mutant 2 (perturbed constant `π²` instead of `2π²`): false. -/
theorem mutant_s3_vol_pi2 :
    ¬ (deriv (fun ρ : ℝ => (MeasureTheory.volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) ρ)).toReal) 1
      = Real.pi ^ 2) := by
  rw [KS.Challenge.ks_s3_volume_unit]
  have hpi : 0 < Real.pi ^ 2 := by positivity
  linarith

/-- Mutant 3 (drop `0 ≤ r` in `ks_b4_volume_toReal`): fails at `r = -1` (`ball 0 (-1) = ∅` has volume `0`,
while `π²/2 * (-1)⁴ = π²/2 > 0`). -/
theorem mutant_drop_nonneg_r :
    ¬ (∀ r : ℝ,
      (MeasureTheory.volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) r)).toReal =
        Real.pi ^ 2 / 2 * r ^ 4) := by
  intro h
  have hneg := h (-1)
  have hempty : Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) (-1) = ∅ :=
    Metric.ball_eq_empty.mpr (by norm_num)
  rw [hempty, MeasureTheory.measure_empty, ENNReal.toReal_zero] at hneg
  have hpi : 0 < Real.pi ^ 2 := by positivity
  nlinarith

end KS.Mutants.S3Volume
