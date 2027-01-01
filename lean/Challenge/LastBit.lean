import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Challenge `T2-LastBit`: the last bit (`S = 1/2` nat `= 1/(2 ln 2)` bits, `0.72 < 1/(2 ln 2) < 0.73`)

Canon:
- Derivation Proposition 41.5 & W3 Proposition 2.2 (`test_617` P2): "`M = T` at
  `M = 1/√(8π G) = 2√3 M_end`, where `S = 1/2` nat; and `S = 1` nat at `2√6 M_end`."
- Backlog Item 1 / `AUDIT.md` row `T2-LastBit`: "`S = 1/2` nat `= 1/(2 ln 2)` bits,
  `0.72 < 1/(2 ln 2) < 0.73`."

Plan for the prover:
- From `M = 1 / (8π G M)` (`M > 0, G > 0`), `8π G M² = 1`, hence `S = 4π G M² = 1/2` and
  `M = 1 / √(8π G)`. With `G Λ² = 6π`, `M = 2√3 · (1/(4 G Λ))`.
- From `Real.log_two_gt_d9` (`0.6931471803 < log 2`) and `Real.log_two_lt_d9` (`log 2 < 0.6931471808`),
  `0.72 < 1 / (2 * Real.log 2) < 0.73` by `div_lt_iff₀` / `lt_div_iff₀` and `nlinarith`.
-/

namespace KS.Challenge

/-- Canon Proposition 41.5 & W3 Proposition 2.2: when a Schwarzschild black hole satisfies
`M = T_H = 1 / (8π G M)`, its entropy is `S = 4π G M² = 1/2` nat and `M = 1 / √(8π G)`. -/
theorem ks_last_bit_entropy (G M : ℝ) (hG : 0 < G) (hM : 0 < M)
    (hMT : M = 1 / (8 * Real.pi * G * M)) :
    4 * Real.pi * G * M ^ 2 = 1 / 2 ∧ M = 1 / Real.sqrt (8 * Real.pi * G) := by
  sorry

/-- Canon W3 Proposition 2.2: under `G Λ² = 6π`, the `M = T_H` mass equals `2√3 M_end` where
`M_end = 1 / (4 G Λ)`. -/
theorem ks_last_bit_mass_ratio (G Λ M : ℝ) (hG : 0 < G) (hΛ : 0 < Λ) (hM : 0 < M)
    (hGL : G * Λ ^ 2 = 6 * Real.pi)
    (hMT : M = 1 / (8 * Real.pi * G * M)) :
    M = 2 * Real.sqrt 3 * (1 / (4 * G * Λ)) := by
  sorry

/-- Canon Proposition 41.5: `1/2` nat in bits is `1 / (2 ln 2)` and lies strictly in `(0.72, 0.73)`. -/
theorem ks_last_bit_bits_bounds :
    (1 / 2 : ℝ) / Real.log 2 = 1 / (2 * Real.log 2) ∧
      (0.72 : ℝ) < 1 / (2 * Real.log 2) ∧
      1 / (2 * Real.log 2) < (0.73 : ℝ) := by
  sorry

/-- Vacuity: `G = 1/(8π)`, `Λ = 4π√3`, `M = 1` satisfy every hypothesis. -/
example :
    let G : ℝ := 1 / (8 * Real.pi)
    let Λ : ℝ := 4 * Real.pi * Real.sqrt 3
    let M : ℝ := 1
    0 < G ∧ 0 < Λ ∧ 0 < M ∧
      G * Λ ^ 2 = 6 * Real.pi ∧ M = 1 / (8 * Real.pi * G * M) := by
  dsimp only
  have hpi : 0 < Real.pi := Real.pi_pos
  have h3pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have h3sq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  refine ⟨by positivity, by positivity, by norm_num, ?_, ?_⟩
  · calc (1 / (8 * Real.pi)) * (4 * Real.pi * Real.sqrt 3) ^ 2
        = (1 / (8 * Real.pi)) * (16 * Real.pi ^ 2 * Real.sqrt 3 ^ 2) := by ring
      _ = (1 / (8 * Real.pi)) * (16 * Real.pi ^ 2 * 3) := by rw [h3sq]
      _ = 6 * Real.pi := by field_simp [hpi.ne']; ring
  · field_simp [hpi.ne']

end KS.Challenge
