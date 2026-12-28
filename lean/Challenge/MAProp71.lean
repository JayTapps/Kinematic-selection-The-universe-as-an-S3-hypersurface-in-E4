import KS.Defs.MA
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Challenge `T3-MA-Prop71`: MA Proposition 7.1, the prefactor `𝒟` as a curvature invariant

Canon, MA §7.2, Proposition 7.1: "On the positive branch,
`𝒟 = (1 / κ_mer) ∂_r ln(κ_mer / κ_sph)`.
So `𝒟(r₀) = 0` iff the ratio of principal curvatures is stationary at `r₀`. And `𝒟 ≡ 0` iff that ratio is
a constant `c`, which is the two-parameter family `Φ'² = A² (1 - C₀² Φ^{2c})`, with the round base at
`C₀ = c = 1`."

Plan for the prover:
- Identity: `√Q / P = 1 / κ_mer`. Differentiate `Q = (A² - Φ'²) / (A² Φ²)` to get the Codazzi identity
  `deriv (kappaSph A Φ) r = (deriv Φ r / Φ r) * (kappaMer A Φ r - kappaSph A Φ r)`; then expand
  `deriv (fun s => Real.log (kappaMer A Φ s / kappaSph A Φ s)) r` using `deriv_log`, `deriv_div`,
  and `deriv_sqrt`, and collapse the three terms of `shellPrefactorD`.
- Stationary point: immediate because `kappaMer A Φ r₀ > 0` on the positive branch (`Q > 0, P > 0`).
- Constant-ratio family: `𝒟 ≡ 0` on `Ioo a b` iff `κ_mer / κ_sph = c` (constant `c > 0`, by
  `is_const_of_deriv_eq_zero`), then `κ_sph' / κ_sph = (c - 1) Φ' / Φ` integrates to
  `κ_sph = C₀ Φ^{c-1}` (`C₀ > 0`), i.e. `Q = C₀² Φ^{2c-2}`, which rearranges to `Φ'² = A² (1 - C₀² Φ^{2c})`.
  No `Φ' ≠ 0` hypothesis is needed: where `Φ' = 0`, `P > 0` gives `Φ'' = -A² Φ P < 0`, so zeros of `Φ'`
  are isolated, and the backward direction extends across them by continuity of `𝒟`.
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 7.1(1): on the positive branch (`A, Φ, Q, P > 0`),
`𝒟(r) = (1 / κ_mer(r)) * ∂_r ln(κ_mer(r) / κ_sph(r))`. -/
theorem ma_prop71_prefactor_identity (A Φ : ℝ → ℝ) (a b r : ℝ) (hr : r ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : ∀ s ∈ Set.Ioo a b, 0 < A s ∧ 0 < Φ s ∧ 0 < shellQ A Φ s ∧ 0 < shellP A Φ s) :
    shellPrefactorD A Φ r =
      (1 / kappaMer A Φ r) * deriv (fun s => Real.log (kappaMer A Φ s / kappaSph A Φ s)) r := by
  sorry

/-- Proposition 7.1(2): `𝒟(r₀) = 0` iff the ratio `κ_mer / κ_sph` is stationary at `r₀`. -/
theorem ma_prop71_stationary_iff (A Φ : ℝ → ℝ) (a b r₀ : ℝ) (hr₀ : r₀ ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : ∀ s ∈ Set.Ioo a b, 0 < A s ∧ 0 < Φ s ∧ 0 < shellQ A Φ s ∧ 0 < shellP A Φ s) :
    shellPrefactorD A Φ r₀ = 0 ↔
      deriv (fun s => kappaMer A Φ s / kappaSph A Φ s) r₀ = 0 := by
  sorry

/-- Proposition 7.1(3): on an open interval `Ioo a b` of the positive branch,
`𝒟 ≡ 0` iff `Φ'² = A² (1 - C₀² Φ^{2c})` for constants `c > 0, C₀ > 0`. -/
theorem ma_prop71_constant_ratio_family (A Φ : ℝ → ℝ) (a b : ℝ) (hab : a < b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : ∀ s ∈ Set.Ioo a b, 0 < A s ∧ 0 < Φ s ∧ 0 < shellQ A Φ s ∧ 0 < shellP A Φ s) :
    (∀ s ∈ Set.Ioo a b, shellPrefactorD A Φ s = 0) ↔
      ∃ c C₀ : ℝ, 0 < c ∧ 0 < C₀ ∧
        ∀ s ∈ Set.Ioo a b, deriv Φ s ^ 2 = A s ^ 2 * (1 - C₀ ^ 2 * (Φ s) ^ (2 * c)) := by
  sorry

/-- Vacuity (round base `A = 1, Φ = sin` on `Ioo 0 π`): meets `hab`, `hA`, `hΦ`, and `hpos`,
with `shellQ = 1` and `shellP = 1`, and `C₀ = c = 1` satisfies `cos² s = 1 - sin² s`. -/
example :
    (0 : ℝ) < Real.pi ∧
    ContDiffOn ℝ 2 (fun _ : ℝ => (1 : ℝ)) (Set.Ioo 0 Real.pi) ∧
    ContDiffOn ℝ 3 Real.sin (Set.Ioo 0 Real.pi) ∧
    (∀ s ∈ Set.Ioo 0 Real.pi,
      0 < (1 : ℝ) ∧ 0 < Real.sin s ∧
      0 < shellQ (fun _ => 1) Real.sin s ∧
      0 < shellP (fun _ => 1) Real.sin s) := by
  refine ⟨Real.pi_pos, contDiffOn_const, Real.contDiff_sin.contDiffOn, ?_⟩
  intro s hs
  have hsin : 0 < Real.sin s := Real.sin_pos_of_pos_of_lt_pi hs.1 hs.2
  have hsq : Real.sin s ^ 2 + Real.cos s ^ 2 = 1 := Real.sin_sq_add_cos_sq s
  have hdsin : deriv Real.sin = Real.cos := Real.deriv_sin
  have hdcos : deriv Real.cos s = -Real.sin s := Real.deriv_cos
  refine ⟨by norm_num, hsin, ?_, ?_⟩
  · unfold shellQ
    rw [hdsin]
    have hnum : (1 : ℝ) ^ 2 - Real.cos s ^ 2 = Real.sin s ^ 2 := by linarith
    rw [hnum]
    have hne : Real.sin s ^ 2 ≠ 0 := pow_ne_zero 2 hsin.ne'
    have hval : Real.sin s ^ 2 / ((1 : ℝ) ^ 2 * Real.sin s ^ 2) = 1 := by
      field_simp [hne]
    rw [hval]
    norm_num
  · unfold shellP
    rw [hdsin, hdcos, deriv_const]
    have hval : ((0 : ℝ) * Real.cos s - 1 * -Real.sin s) / ((1 : ℝ) ^ 3 * Real.sin s) = 1 := by
      field_simp [hsin.ne']
      ring
    rw [hval]
    norm_num

end KS.Challenge
