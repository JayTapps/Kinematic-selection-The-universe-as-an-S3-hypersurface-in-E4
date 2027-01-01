import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.NumberTheory.Bernoulli
import Mathlib.NumberTheory.LSeries.HurwitzZetaValues
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved `T2-Zeta`: `ζ(-1) = -1/12` and the ceiling-family entropy identity (`KS.Constants.Zeta`)

Targets: `Challenge/ZetaCeiling.lean` (G-44, Backlog Item 1).
-/

namespace KS.Challenge

/-- Analytic continuation value `ζ(-1) = -1/12` in `ℂ`. -/
theorem ks_riemannZeta_neg_one : riemannZeta (-1) = (-1 / 12 : ℂ) := by
  have h := riemannZeta_neg_nat_eq_bernoulli 1
  simp only [Nat.cast_one, pow_one, Nat.reduceAdd, bernoulli_two] at h
  rw [h]
  norm_num

/-- Real part `(ζ(-1)).re = -1/12`. -/
theorem ks_riemannZeta_neg_one_re : (riemannZeta (-1)).re = (-1 / 12 : ℝ) := by
  rw [ks_riemannZeta_neg_one]
  norm_num

/-- Canon §65 (30.8): algebraic identity `δ²/24 = -ζ(-1) δ²/2` on the ceiling family. -/
theorem ks_ceiling_family_entropy_zeta (δ : ℝ) :
    δ ^ 2 / 24 = -(riemannZeta (-1)).re * δ ^ 2 / 2 := by
  rw [ks_riemannZeta_neg_one_re]
  ring

/-- Canon §65 (30.8): along the charged ceiling family `κ = (r_+ - r_-)/(2 r_+²) = Λ` with
`G Λ² = 6π`, the horizon entropy `S = π r_+² / G` equals `δ²/24 = -ζ(-1) δ²/2` where `δ = (r_+ - r_-)/r_+`. -/
theorem ks_charged_ceiling_entropy (G Λ r_p r_m : ℝ)
    (hG : 0 < G) (hΛ : 0 < Λ) (hrp : 0 < r_p) (hrm : 0 ≤ r_m) (hlt : r_m < r_p)
    (hGL : G * Λ ^ 2 = 6 * Real.pi)
    (hceil : (r_p - r_m) / (2 * r_p ^ 2) = Λ) :
    let δ := (r_p - r_m) / r_p
    Real.pi * r_p ^ 2 / G = δ ^ 2 / 24 ∧
      Real.pi * r_p ^ 2 / G = -(riemannZeta (-1)).re * δ ^ 2 / 2 := by
  dsimp only
  have _ := hrm
  have _ := hlt
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  have h1 : Real.pi * r_p ^ 2 / G = ((r_p - r_m) / r_p) ^ 2 / 24 := by
    have hdiff : r_p - r_m = Λ * (2 * r_p ^ 2) := by
      have hrp2 : (2 * r_p ^ 2 : ℝ) ≠ 0 := by positivity
      exact (div_eq_iff hrp2).mp hceil
    have hsimp : ((r_p - r_m) / r_p) ^ 2 / 24 = r_p ^ 2 * Λ ^ 2 / 6 := by
      rw [hdiff]
      field_simp [hrp.ne']
      ring
    rw [hsimp]
    rw [div_eq_div_iff hG.ne' (by norm_num)]
    calc Real.pi * r_p ^ 2 * 6 = 6 * Real.pi * r_p ^ 2 := by ring
      _ = (G * Λ ^ 2) * r_p ^ 2 := by rw [← hGL]
      _ = r_p ^ 2 * Λ ^ 2 * G := by ring
  refine ⟨h1, ?_⟩
  rw [h1]
  exact ks_ceiling_family_entropy_zeta ((r_p - r_m) / r_p)

/-- Canon W3 Proposition 2.1 & Proposition 41.5: at the Schwarzschild ceiling `M_end = 1/(4 G Λ)`,
`T_end = Λ/(2π)` with `G Λ² = 6π`, both `M_end / T_end = 1/12 = -ζ(-1)` and `S_end = 1/24` hold,
independent of `Λ`. -/
theorem ks_evaporation_end_ratio (G Λ : ℝ) (hG : 0 < G) (hΛ : 0 < Λ)
    (hGL : G * Λ ^ 2 = 6 * Real.pi) :
    let M_end := 1 / (4 * G * Λ)
    let T_end := Λ / (2 * Real.pi)
    M_end / T_end = 1 / 12 ∧
      M_end / T_end = -(riemannZeta (-1)).re ∧
      4 * Real.pi * G * M_end ^ 2 = 1 / 24 := by
  dsimp only
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  have hratio : 1 / (4 * G * Λ) / (Λ / (2 * Real.pi)) = 1 / 12 := by
    calc 1 / (4 * G * Λ) / (Λ / (2 * Real.pi))
        = (2 * Real.pi) / (4 * (G * Λ ^ 2)) := by field_simp [hG.ne', hΛ.ne', hpi]
      _ = (2 * Real.pi) / (4 * (6 * Real.pi)) := by rw [hGL]
      _ = 1 / 12 := by field_simp [hpi]; norm_num
  refine ⟨hratio, ?_, ?_⟩
  · rw [hratio, ks_riemannZeta_neg_one_re]
    norm_num
  · calc 4 * Real.pi * G * (1 / (4 * G * Λ)) ^ 2
        = Real.pi / (4 * (G * Λ ^ 2)) := by field_simp [hG.ne', hΛ.ne']
      _ = Real.pi / (4 * (6 * Real.pi)) := by rw [hGL]
      _ = 1 / 24 := by field_simp [hpi]; norm_num

end KS.Challenge
