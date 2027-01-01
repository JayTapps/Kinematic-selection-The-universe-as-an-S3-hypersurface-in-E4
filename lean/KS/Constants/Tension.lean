import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved `T2-Tension`: the tension algebra (`KS.Constants.Tension`)

Targets: `Challenge/TensionAlgebra.lean` (G-44, Backlog Item 1).
-/

namespace KS.Challenge

/-- Canon Theorem 34j.3 (in Planck units `G = 1`): equating the ceiling scale `(16π² σ)^(1/4)`
to the heat-kernel cutoff `√(6π)` uniquely forces `σ = 9/4`. -/
theorem ks_tension_planck_units (σ : ℝ) (hσ : 0 < σ)
    (hmatch : (16 * Real.pi ^ 2 * σ) ^ ((1 : ℝ) / 4) = Real.sqrt (6 * Real.pi)) :
    σ = 9 / 4 := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hpos : 0 ≤ 16 * Real.pi ^ 2 * σ := by positivity
  have h4 : ((16 * Real.pi ^ 2 * σ) ^ ((1 : ℝ) / 4)) ^ (4 : ℕ) =
      (Real.sqrt (6 * Real.pi)) ^ (4 : ℕ) :=
    congrArg (fun x => x ^ (4 : ℕ)) hmatch
  rw [← Real.rpow_natCast, ← Real.rpow_mul hpos] at h4
  have hexp : ((1 : ℝ) / 4) * (4 : ℕ) = 1 := by norm_num
  rw [hexp, Real.rpow_one] at h4
  have hrhs : (Real.sqrt (6 * Real.pi)) ^ (4 : ℕ) = 36 * Real.pi ^ 2 := by
    have : (Real.sqrt (6 * Real.pi)) ^ (4 : ℕ) = ((Real.sqrt (6 * Real.pi)) ^ 2) ^ 2 := by ring
    rw [this, Real.sq_sqrt (by positivity)]
    ring
  rw [hrhs] at h4
  have hcancel : (16 * Real.pi ^ 2) * σ = (16 * Real.pi ^ 2) * (9 / 4) := by linarith
  exact mul_left_cancel₀ (by positivity) hcancel

/-- Canon Theorem 34j.3 & Route 2 (dimensionful): given the heat-kernel Newton constant
`G = 6π / Λ²` and ceiling saturation `Λ⁴ / (16π² σ) = 1`, we have `σ G² = 9/4` and `G Λ² = 6π`. -/
theorem ks_tension_general_units (G Λ σ : ℝ) (hG : 0 < G) (hΛ : 0 < Λ) (hσ : 0 < σ)
    (hHK : G = 6 * Real.pi / Λ ^ 2)
    (hCeil : Λ ^ 4 / (16 * Real.pi ^ 2 * σ) = 1) :
    σ * G ^ 2 = 9 / 4 ∧ G * Λ ^ 2 = 6 * Real.pi := by
  have _ := hG
  have hpi : 0 < Real.pi := Real.pi_pos
  have hGL : G * Λ ^ 2 = 6 * Real.pi := (eq_div_iff (by positivity)).mp hHK
  have hL4 : Λ ^ 4 = 16 * Real.pi ^ 2 * σ := by
    have h1 := (div_eq_iff (by positivity)).mp hCeil
    linarith
  refine ⟨?_, hGL⟩
  have hcancel : (16 * Real.pi ^ 2) * (σ * G ^ 2) = (16 * Real.pi ^ 2) * (9 / 4) := by
    calc (16 * Real.pi ^ 2) * (σ * G ^ 2)
        = (16 * Real.pi ^ 2 * σ) * G ^ 2 := by ring
      _ = Λ ^ 4 * G ^ 2 := by rw [← hL4]
      _ = (G * Λ ^ 2) ^ 2 := by ring
      _ = (6 * Real.pi) ^ 2 := by rw [hGL]
      _ = (16 * Real.pi ^ 2) * (9 / 4) := by ring
  exact mul_left_cancel₀ (by positivity) hcancel

/-- Canon §71.5 (converse route): given ceiling saturation `Λ⁴ / (16π² σ) = 1` and the conformal
Fisher tension `σ G² = 9/4`, the induced Newton constant satisfies `G Λ² = 6π`. -/
theorem ks_tension_forces_G_Lambda_sq (G Λ σ : ℝ) (hG : 0 < G) (hΛ : 0 < Λ) (hσ : 0 < σ)
    (hCeil : Λ ^ 4 / (16 * Real.pi ^ 2 * σ) = 1)
    (hSig : σ * G ^ 2 = 9 / 4) :
    G * Λ ^ 2 = 6 * Real.pi := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hL4 : Λ ^ 4 = 16 * Real.pi ^ 2 * σ := by
    have h1 := (div_eq_iff (by positivity)).mp hCeil
    linarith
  have hsq : (G * Λ ^ 2) ^ 2 = (6 * Real.pi) ^ 2 := by
    calc (G * Λ ^ 2) ^ 2 = G ^ 2 * Λ ^ 4 := by ring
      _ = G ^ 2 * (16 * Real.pi ^ 2 * σ) := by rw [hL4]
      _ = 16 * Real.pi ^ 2 * (σ * G ^ 2) := by ring
      _ = 16 * Real.pi ^ 2 * (9 / 4) := by rw [hSig]
      _ = (6 * Real.pi) ^ 2 := by ring
  have hdiff : (G * Λ ^ 2 - 6 * Real.pi) * (G * Λ ^ 2 + 6 * Real.pi) = 0 := by nlinarith
  rcases mul_eq_zero.mp hdiff with h0 | h0
  · linarith
  · have hpos : 0 < G * Λ ^ 2 + 6 * Real.pi := by positivity
    linarith

/-- Canon §71.1–§71.2 (`test_312` P2): for a general wall in `E⁴` with positive moments `M₀, M₁`,
`c₀ = M₁ / (8π²)`, `c₂ = M₀ / (24π²)`, `σ = c₀ Λ⁴`, and `1 / (4π G) = c₂ Λ²` give
`σ G² = (9/2) (M₁ / M₀²)`; under the bathtub inequality `M₀² / 2 ≤ M₁`, `9/4 ≤ σ G²` with equality
iff `M₁ = M₀² / 2`. -/
theorem ks_tension_wall_moments (G Λ σ M₀ M₁ : ℝ)
    (hG : 0 < G) (hΛ : 0 < Λ) (hσ : 0 < σ) (hM₀ : 0 < M₀) (hM₁ : 0 < M₁)
    (hc0 : σ = (M₁ / (8 * Real.pi ^ 2)) * Λ ^ 4)
    (hc2 : 1 / (4 * Real.pi * G) = (M₀ / (24 * Real.pi ^ 2)) * Λ ^ 2)
    (hbat : M₀ ^ 2 / 2 ≤ M₁) :
    σ * G ^ 2 = (9 / 2) * (M₁ / M₀ ^ 2) ∧
      9 / 4 ≤ σ * G ^ 2 ∧
      (σ * G ^ 2 = 9 / 4 ↔ M₁ = M₀ ^ 2 / 2) := by
  have _ := hσ
  have _ := hM₁
  have hpi : 0 < Real.pi := Real.pi_pos
  have hGL : G * M₀ * Λ ^ 2 = 6 * Real.pi := by
    have hmul : (4 * Real.pi) * (G * M₀ * Λ ^ 2) = (4 * Real.pi) * (6 * Real.pi) := by
      have h1 : 1 * (24 * Real.pi ^ 2) = (M₀ * Λ ^ 2) * (4 * Real.pi * G) := by
        have hden1 : (4 * Real.pi * G : ℝ) ≠ 0 := by positivity
        have hden2 : (24 * Real.pi ^ 2 : ℝ) ≠ 0 := by positivity
        have hc2' : 1 / (4 * Real.pi * G) = (M₀ * Λ ^ 2) / (24 * Real.pi ^ 2) := by
          rw [hc2]; ring
        exact (div_eq_div_iff hden1 hden2).mp hc2'
      linarith
    exact mul_left_cancel₀ (by positivity) hmul
  have hform : σ * G ^ 2 = (9 / 2) * (M₁ / M₀ ^ 2) := by
    have hM02 : M₀ ^ 2 ≠ 0 := by positivity
    apply mul_right_cancel₀ hM02
    calc (σ * G ^ 2) * M₀ ^ 2
        = ((M₁ / (8 * Real.pi ^ 2)) * Λ ^ 4 * G ^ 2) * M₀ ^ 2 := by rw [hc0]
      _ = M₁ * (G * M₀ * Λ ^ 2) ^ 2 / (8 * Real.pi ^ 2) := by ring
      _ = M₁ * (6 * Real.pi) ^ 2 / (8 * Real.pi ^ 2) := by rw [hGL]
      _ = (9 / 2) * M₁ := by
          have hpi2 : (8 * Real.pi ^ 2 : ℝ) ≠ 0 := by positivity
          field_simp [hpi.ne']
          ring
      _ = (9 / 2) * (M₁ / M₀ ^ 2) * M₀ ^ 2 := by field_simp [hM02]
  refine ⟨hform, ?_, ?_⟩
  · rw [hform]
    have hM02 : 0 < M₀ ^ 2 := by positivity
    rw [show (9 / 2 : ℝ) * (M₁ / M₀ ^ 2) = (9 * M₁) / (2 * M₀ ^ 2) by ring]
    rw [le_div_iff₀ (by positivity)]
    linarith
  · rw [hform]
    have hM02 : M₀ ^ 2 ≠ 0 := by positivity
    constructor
    · intro h
      have hmul : (9 / 2) * (M₁ / M₀ ^ 2) * M₀ ^ 2 = (9 / 4) * M₀ ^ 2 :=
        congrArg (fun x => x * M₀ ^ 2) h
      have hsimp : (9 / 2) * (M₁ / M₀ ^ 2) * M₀ ^ 2 = (9 / 2) * M₁ := by
        field_simp [hM02]
      linarith
    · intro h
      rw [h]
      field_simp [hM02]
      ring

end KS.Challenge
