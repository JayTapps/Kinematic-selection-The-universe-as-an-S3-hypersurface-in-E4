import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import KS.Constants.LastBit

/-!
# Mutation suite for `T2-LastBit` (`Challenge/LastBit.lean`)

Refutes reversed bit bounds, perturbed entropy, and wrong mass ratio.
-/

namespace KS.Mutants.LastBit

/-- Mutant 1 (reversed lower bound): `1/(2 ln 2) ≤ 0.72` is false. -/
theorem mutant_bits_le_072 : ¬ (1 / (2 * Real.log 2) ≤ (0.72 : ℝ)) := by
  linarith [KS.Challenge.ks_last_bit_bits_bounds.2.1]

/-- Mutant 2 (reversed upper bound): `0.73 ≤ 1/(2 ln 2)` is false. -/
theorem mutant_bits_ge_073 : ¬ ((0.73 : ℝ) ≤ 1 / (2 * Real.log 2)) := by
  linarith [KS.Challenge.ks_last_bit_bits_bounds.2.2]

/-- Mutant 3 (perturbed entropy `S = 1` instead of `1/2` at `M = T_H`): false. -/
theorem mutant_entropy_one_nat :
    ¬ (∀ G M : ℝ, 0 < G → 0 < M → M = 1 / (8 * Real.pi * G * M) →
      4 * Real.pi * G * M ^ 2 = 1) := by
  intro h
  have hpi : 0 < Real.pi := Real.pi_pos
  have hMT : (1 : ℝ) = 1 / (8 * Real.pi * (1 / (8 * Real.pi)) * 1) := by
    field_simp [hpi.ne']
  have hbad := h (1 / (8 * Real.pi)) 1 (by positivity) (by norm_num) hMT
  have hgood := (KS.Challenge.ks_last_bit_entropy (1 / (8 * Real.pi)) 1
    (by positivity) (by norm_num) hMT).1
  linarith

/-- Mutant 4 (wrong ratio `2√2` instead of `2√3`): false. -/
theorem mutant_wrong_ratio_sqrt2 :
    ¬ (∀ G Λ M : ℝ, 0 < G → 0 < Λ → 0 < M →
      G * Λ ^ 2 = 6 * Real.pi → M = 1 / (8 * Real.pi * G * M) →
      M = 2 * Real.sqrt 2 * (1 / (4 * G * Λ))) := by
  intro h
  have hpi : 0 < Real.pi := Real.pi_pos
  have h3pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have h3sq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hGL : (1 / (8 * Real.pi)) * (4 * Real.pi * Real.sqrt 3) ^ 2 = 6 * Real.pi := by
    calc (1 / (8 * Real.pi)) * (4 * Real.pi * Real.sqrt 3) ^ 2
        = (1 / (8 * Real.pi)) * (16 * Real.pi ^ 2 * Real.sqrt 3 ^ 2) := by ring
      _ = (1 / (8 * Real.pi)) * (16 * Real.pi ^ 2 * 3) := by rw [h3sq]
      _ = 6 * Real.pi := by field_simp [hpi.ne']; ring
  have hMT : (1 : ℝ) = 1 / (8 * Real.pi * (1 / (8 * Real.pi)) * 1) := by
    field_simp [hpi.ne']
  have hbad := h (1 / (8 * Real.pi)) (4 * Real.pi * Real.sqrt 3) 1
    (by positivity) (by positivity) (by norm_num) hGL hMT
  have hgood := KS.Challenge.ks_last_bit_mass_ratio (1 / (8 * Real.pi)) (4 * Real.pi * Real.sqrt 3) 1
    (by positivity) (by positivity) (by norm_num) hGL hMT
  have heq : 2 * Real.sqrt 3 * (1 / (4 * (1 / (8 * Real.pi)) * (4 * Real.pi * Real.sqrt 3))) =
      2 * Real.sqrt 2 * (1 / (4 * (1 / (8 * Real.pi)) * (4 * Real.pi * Real.sqrt 3))) :=
    hgood.symm.trans hbad
  have hfac : (1 / (4 * (1 / (8 * Real.pi)) * (4 * Real.pi * Real.sqrt 3)) : ℝ) ≠ 0 := by
    positivity
  have hs : Real.sqrt 3 = Real.sqrt 2 := by
    have h1 := mul_right_cancel₀ hfac heq
    linarith
  have h32 : (Real.sqrt 3) ^ 2 = (Real.sqrt 2) ^ 2 := congrArg (fun x => x ^ 2) hs
  rw [Real.sq_sqrt (by norm_num), Real.sq_sqrt (by norm_num)] at h32
  norm_num at h32

end KS.Mutants.LastBit
