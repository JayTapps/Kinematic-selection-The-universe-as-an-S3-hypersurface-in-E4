import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.NumberTheory.Bernoulli
import Mathlib.NumberTheory.LSeries.HurwitzZetaValues
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import KS.Constants.Zeta

/-!
# Mutation suite for `T2-Zeta` (`Challenge/ZetaCeiling.lean`)

Proves perturbed-constant, flipped-sign, and wrong-cutoff mutants false.
-/

namespace KS.Mutants.ZetaCeiling

/-- Mutant 1 (sign flip): `ζ(-1) = +1/12` is false. -/
theorem mutant_zeta_pos_sign : ¬ (riemannZeta (-1) = (1 / 12 : ℂ)) := by
  rw [KS.Challenge.ks_riemannZeta_neg_one]
  norm_num

/-- Mutant 2 (perturbed entropy coefficient): `δ²/12 = -ζ(-1) δ²/2` fails at `δ = 1`. -/
theorem mutant_ceiling_factor_12 :
    ¬ (∀ δ : ℝ, δ ^ 2 / 12 = -(riemannZeta (-1)).re * δ ^ 2 / 2) := by
  intro h
  have h1 := h 1
  rw [KS.Challenge.ks_riemannZeta_neg_one_re] at h1
  norm_num at h1

/-- Mutant 3 (wrong Newton cutoff `G Λ² = 4π` instead of `6π`): `M_end / T_end = 1/12` fails. -/
theorem mutant_wrong_cutoff_4pi :
    ¬ (∀ G Λ : ℝ, 0 < G → 0 < Λ → G * Λ ^ 2 = 4 * Real.pi →
      (1 / (4 * G * Λ)) / (Λ / (2 * Real.pi)) = 1 / 12) := by
  intro h
  have hpi : 0 < Real.pi := Real.pi_pos
  have h1 := h (4 * Real.pi) 1 (by positivity) (by norm_num) (by ring)
  have hval : (1 / (4 * (4 * Real.pi) * 1)) / ((1 : ℝ) / (2 * Real.pi)) = 1 / 8 := by
    field_simp [hpi.ne']
    ring
  linarith

/-- Mutant 4 (wrong end entropy `1/12` instead of `1/24`): fails at `G = 6π, Λ = 1`. -/
theorem mutant_end_entropy_12 :
    ¬ (∀ G Λ : ℝ, 0 < G → 0 < Λ → G * Λ ^ 2 = 6 * Real.pi →
      4 * Real.pi * G * (1 / (4 * G * Λ)) ^ 2 = 1 / 12) := by
  intro h
  have hpi : 0 < Real.pi := Real.pi_pos
  have h1 := h (6 * Real.pi) 1 (by positivity) (by norm_num) (by ring)
  have h2 := (KS.Challenge.ks_evaporation_end_ratio (6 * Real.pi) 1
    (by positivity) (by norm_num) (by ring)).2.2
  linarith

end KS.Mutants.ZetaCeiling
