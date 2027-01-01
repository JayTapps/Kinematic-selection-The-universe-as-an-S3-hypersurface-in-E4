import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import KS.Constants.Tension

/-!
# Mutation suite for `T2-Tension` (`Challenge/TensionAlgebra.lean`)

Refutes perturbed tension `σ = 2`, Gaussian wall giving `9/4`, and perturbed `G Λ² = 4π`.
-/

namespace KS.Mutants.TensionAlgebra

/-- Mutant 1 (perturbed tension `σ = 2` instead of `9/4`): fails Theorem 34j.3. -/
theorem mutant_sigma_two :
    ¬ ((16 * Real.pi ^ 2 * (2 : ℝ)) ^ ((1 : ℝ) / 4) = Real.sqrt (6 * Real.pi)) := by
  intro h
  have h1 := KS.Challenge.ks_tension_planck_units 2 (by norm_num) h
  norm_num at h1

/-- Mutant 2 (Gaussian wall `M₀ = 1, M₁ = 1` does NOT give `σ G² = 9/4`; it gives `9/2`): -/
theorem mutant_gaussian_wall_not_nine_fourths :
    ¬ (∀ G Λ σ : ℝ, 0 < G → 0 < Λ → 0 < σ →
      σ = (1 / (8 * Real.pi ^ 2)) * Λ ^ 4 →
      1 / (4 * Real.pi * G) = (1 / (24 * Real.pi ^ 2)) * Λ ^ 2 →
      σ * G ^ 2 = 9 / 4) := by
  intro h
  have hpi : 0 < Real.pi := Real.pi_pos
  have hbad := h (6 * Real.pi) 1 (1 / (8 * Real.pi ^ 2))
    (by positivity) (by norm_num) (by positivity)
    (by ring)
    (by field_simp [hpi.ne']; ring)
  have hval : (1 / (8 * Real.pi ^ 2)) * (6 * Real.pi) ^ 2 = 9 / 2 := by
    field_simp [hpi.ne']
    ring
  linarith

/-- Mutant 3 (perturbed Newton relation `G = 4π / Λ²`): `σ G² = 9/4` fails (gives `1`). -/
theorem mutant_wrong_newton_4pi :
    ¬ (∀ G Λ σ : ℝ, 0 < G → 0 < Λ → 0 < σ →
      G = 4 * Real.pi / Λ ^ 2 → Λ ^ 4 / (16 * Real.pi ^ 2 * σ) = 1 →
      σ * G ^ 2 = 9 / 4) := by
  intro h
  have hpi : 0 < Real.pi := Real.pi_pos
  have hbad := h (4 * Real.pi) 1 (1 / (16 * Real.pi ^ 2))
    (by positivity) (by norm_num) (by positivity)
    (by ring)
    (by field_simp [hpi.ne'])
  have hval : (1 / (16 * Real.pi ^ 2)) * (4 * Real.pi) ^ 2 = 1 := by
    field_simp [hpi.ne']
    ring
  linarith

end KS.Mutants.TensionAlgebra
