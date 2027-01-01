import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved `T2-LastBit`: the last bit (`KS.Constants.LastBit`)

Targets: `Challenge/LastBit.lean` (G-44, Backlog Item 1).
-/

namespace KS.Challenge

/-- Canon Proposition 41.5 & W3 Proposition 2.2: when a Schwarzschild black hole satisfies
`M = T_H = 1 / (8π G M)`, its entropy is `S = 4π G M² = 1/2` nat and `M = 1 / √(8π G)`. -/
theorem ks_last_bit_entropy (G M : ℝ) (hG : 0 < G) (hM : 0 < M)
    (hMT : M = 1 / (8 * Real.pi * G * M)) :
    4 * Real.pi * G * M ^ 2 = 1 / 2 ∧ M = 1 / Real.sqrt (8 * Real.pi * G) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hden : (8 * Real.pi * G * M : ℝ) ≠ 0 := by positivity
  have hsq : 8 * Real.pi * G * M ^ 2 = 1 := by
    have h1 := (eq_div_iff hden).mp hMT
    nlinarith
  refine ⟨by linarith, ?_⟩
  have hsqrt : 0 < Real.sqrt (8 * Real.pi * G) := Real.sqrt_pos.mpr (by positivity)
  have hMsq : M ^ 2 = (1 / Real.sqrt (8 * Real.pi * G)) ^ 2 := by
    rw [div_pow, one_pow, Real.sq_sqrt (by positivity)]
    have h8 : (8 * Real.pi * G : ℝ) ≠ 0 := by positivity
    field_simp [h8]
    linarith
  have hdiff : (M - 1 / Real.sqrt (8 * Real.pi * G)) * (M + 1 / Real.sqrt (8 * Real.pi * G)) = 0 := by
    nlinarith
  rcases mul_eq_zero.mp hdiff with h0 | h0
  · linarith
  · have hpos : 0 < M + 1 / Real.sqrt (8 * Real.pi * G) := by positivity
    linarith

/-- Canon W3 Proposition 2.2: under `G Λ² = 6π`, the `M = T_H` mass equals `2√3 M_end` where
`M_end = 1 / (4 G Λ)`. -/
theorem ks_last_bit_mass_ratio (G Λ M : ℝ) (hG : 0 < G) (hΛ : 0 < Λ) (hM : 0 < M)
    (hGL : G * Λ ^ 2 = 6 * Real.pi)
    (hMT : M = 1 / (8 * Real.pi * G * M)) :
    M = 2 * Real.sqrt 3 * (1 / (4 * G * Λ)) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hS : 4 * Real.pi * G * M ^ 2 = 1 / 2 := (ks_last_bit_entropy G M hG hM hMT).1
  have hrhs_pos : 0 < 2 * Real.sqrt 3 * (1 / (4 * G * Λ)) := by positivity
  have hsq : M ^ 2 = (2 * Real.sqrt 3 * (1 / (4 * G * Λ))) ^ 2 := by
    have h3 : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    have hM2 : M ^ 2 = 1 / (8 * Real.pi * G) := by
      have hden : (8 * Real.pi * G : ℝ) ≠ 0 := by positivity
      exact (eq_div_iff hden).mpr (by linarith)
    calc M ^ 2 = 1 / (8 * Real.pi * G) := hM2
      _ = 12 / (16 * G * (6 * Real.pi)) := by field_simp [hG.ne', hpi.ne']; ring
      _ = 12 / (16 * G * (G * Λ ^ 2)) := by rw [← hGL]
      _ = 4 * (Real.sqrt 3) ^ 2 * (1 / (4 * G * Λ)) ^ 2 := by
          rw [h3]; field_simp [hG.ne', hΛ.ne']; ring
      _ = (2 * Real.sqrt 3 * (1 / (4 * G * Λ))) ^ 2 := by ring
  have hdiff : (M - 2 * Real.sqrt 3 * (1 / (4 * G * Λ))) *
      (M + 2 * Real.sqrt 3 * (1 / (4 * G * Λ))) = 0 := by nlinarith
  rcases mul_eq_zero.mp hdiff with h0 | h0
  · linarith
  · linarith

/-- Canon Proposition 41.5: `1/2` nat in bits is `1 / (2 ln 2)` and lies strictly in `(0.72, 0.73)`. -/
theorem ks_last_bit_bits_bounds :
    (1 / 2 : ℝ) / Real.log 2 = 1 / (2 * Real.log 2) ∧
      (0.72 : ℝ) < 1 / (2 * Real.log 2) ∧
      1 / (2 * Real.log 2) < (0.73 : ℝ) := by
  have hgt : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hlt : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
  have hlog : 0 < Real.log 2 := by linarith
  refine ⟨by ring, ?_, ?_⟩
  · rw [lt_div_iff₀ (by linarith)]
    linarith
  · rw [div_lt_iff₀ (by linarith)]
    linarith

end KS.Challenge
