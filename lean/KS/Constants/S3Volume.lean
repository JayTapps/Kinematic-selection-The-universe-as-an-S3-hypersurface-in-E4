import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved `T3-S3Vol`: `Vol(S³) = 2π²` (`KS.Constants.S3Volume`)

Targets: `Challenge/S3Volume.lean` (G-44, Backlog Item 1).
-/

namespace KS.Challenge

/-- Volume of the 4-ball of radius `r` in `EuclideanSpace ℝ (Fin 4)` as an `ENNReal`. -/
theorem ks_b4_volume (x : EuclideanSpace ℝ (Fin 4)) (r : ℝ) :
    MeasureTheory.volume (Metric.ball x r) =
      ENNReal.ofReal r ^ 4 * ENNReal.ofReal (Real.pi ^ 2 / 2) := by
  have h := InnerProductSpace.volume_ball_of_dim_even (E := EuclideanSpace ℝ (Fin 4)) (k := 2)
    (by simp) x r
  simpa [Nat.factorial_two] using h

/-- Real-valued volume of the 4-ball of radius `r ≥ 0` in `EuclideanSpace ℝ (Fin 4)`: `Vol(B⁴(r)) = (π² / 2) r⁴`. -/
theorem ks_b4_volume_toReal (x : EuclideanSpace ℝ (Fin 4)) (r : ℝ) (hr : 0 ≤ r) :
    (MeasureTheory.volume (Metric.ball x r)).toReal = Real.pi ^ 2 / 2 * r ^ 4 := by
  rw [ks_b4_volume x r, ENNReal.toReal_mul, ENNReal.toReal_pow,
    ENNReal.toReal_ofReal hr, ENNReal.toReal_ofReal (by positivity)]
  ring

/-- The 3-volume of the sphere `S³(r) ⊂ E⁴` obtained as the radial derivative `d/dr Vol(B⁴(r)) = 2π² r³`
for every `r > 0`. -/
theorem ks_s3_volume_hasDerivAt (r : ℝ) (hr : 0 < r) :
    HasDerivAt
      (fun ρ : ℝ => (MeasureTheory.volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) ρ)).toReal)
      (2 * Real.pi ^ 2 * r ^ 3) r := by
  have hpow : HasDerivAt (fun ρ : ℝ => Real.pi ^ 2 / 2 * ρ ^ 4)
      (Real.pi ^ 2 / 2 * ((4 : ℕ) * r ^ (4 - 1))) r :=
    (hasDerivAt_pow 4 r).const_mul (Real.pi ^ 2 / 2)
  have hpow' : HasDerivAt (fun ρ : ℝ => Real.pi ^ 2 / 2 * ρ ^ 4)
      (2 * Real.pi ^ 2 * r ^ 3) r := by
    refine hpow.congr_deriv ?_
    norm_num
    ring
  have heq : Filter.EventuallyEq (nhds r)
      (fun ρ : ℝ => (MeasureTheory.volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) ρ)).toReal)
      (fun ρ : ℝ => Real.pi ^ 2 / 2 * ρ ^ 4) := by
    filter_upwards [Ioi_mem_nhds hr] with ρ hρ
    exact ks_b4_volume_toReal 0 ρ (le_of_lt hρ)
  exact hpow'.congr_of_eventuallyEq heq

/-- Canon W7 / §35a: the unit 3-sphere `S³(1) ⊂ E⁴` has 3-volume `Vol(S³) = 2π²`, obtained from
the radial derivative of `Vol(B⁴(r))` at `r = 1`. -/
theorem ks_s3_volume_unit :
    deriv
      (fun ρ : ℝ => (MeasureTheory.volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 4)) ρ)).toReal)
      1 = 2 * Real.pi ^ 2 := by
  have h := (ks_s3_volume_hasDerivAt 1 (by norm_num)).deriv
  simpa using h

end KS.Challenge
