import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Thm78`: MA Theorem 7.8(1)–(2), intrinsically round shells that are not round spheres

Canon, MA §7.5, Theorem 7.8: "Let `(f(u), g(u))` be a plane curve with `f'² + g'² = 1`, and put
`X(r, u, φ) = (r √(1 - u²) cos φ, r √(1 - u²) sin φ, r f(u), √(1 - r²) + r g(u))`.
1. Each shell `r = const` is intrinsically a round 2-sphere of radius `r`, with `u = cos θ`:
   its induced metric is `r² [du² / (1 - u²) + (1 - u²) dφ²]`.
2. If the curve is not a straight line, no shell lies in an affine 3-plane, so no shell is a
   round sphere of `E⁴`."

Also stated here from Part 3's explicit curve (`ω = 1/2`, `r = 3/5`, `u = 3/5`):
the unit-speed check `f'² + g'² = 1` and the exact non-orthogonality `g_{ru} = ∂_r X · ∂_u X = -306 / 2725 ≠ 0`
(`MA §7.5` & `test_3012`). The remaining part of Theorem 7.8(3) (`𝕄 > 0` for the 3D induced metric and
Bonnet uniqueness via Theorem A(3)) needs 3D Riemannian Einstein curvature and is category (c) in `HANDOFF.md`.

Plan for the prover:
- (1) Differentiate `u ↦ embed78 f g r u φ` and `φ ↦ embed78 f g r u φ` componentwise (`HasDerivAt`,
  `Real.hasDerivAt_sqrt`, `Real.hasDerivAt_cos`, `Real.hasDerivAt_sin`); compute the three inner products
  `⟨∂_u X, ∂_u X⟩ = r² (u²/(1 - u²) + f'² + g'²) = r² / (1 - u²)`, `⟨∂_u X, ∂_φ X⟩ = 0`, and
  `⟨∂_φ X, ∂_φ X⟩ = r² (1 - u²)`.
- (2) Suppose `∑ i, a i * embed78 f g r u φ i = c` for all `u ∈ I, φ ∈ ℝ`. Evaluating at `φ = 0, π, π/2`
  at some `u ∈ I` (`|u| < 1, r ≠ 0`) forces `a 0 = 0` and `a 1 = 0`; then `a 2 * f u + a 3 * g u` is
  constant on `I`, contradicting the non-collinearity hypothesis.
- (3a) At `ω = 1/2`, `f' = (1 - ω² u²)/(1 + ω² u²)`, `g' = -2 ω u / (1 + ω² u²)` satisfies `f'² + g'² = 1`
  by `field_simp; ring`; for the `g_{ru}` formula we state the exact closed-form for any unit-speed `(f, g)`
  so nothing depends on an unstated integration constant.
-/

namespace KS.Challenge

open KS.Defs

/-- Theorem 7.8(1): for a unit-speed plane curve `(f, g)` (`f'² + g'² = 1`), on every shell `r = const`
with `|u| < 1`, the induced shell metric components are
`g_{uu} = r² / (1 - u²)`, `g_{uφ} = 0`, `g_{φφ} = r² (1 - u²)`. -/
theorem ma_theorem78_round_shell_metric (f g : ℝ → ℝ) (r u φ : ℝ)
    (hu : u ^ 2 < 1)
    (hf : DifferentiableAt ℝ f u) (hg : DifferentiableAt ℝ g u)
    (hspeed : deriv f u ^ 2 + deriv g u ^ 2 = 1) :
    let Xu : Fin 4 → ℝ := fun i => deriv (fun s => embed78 f g r s φ i) u
    let Xφ : Fin 4 → ℝ := fun i => deriv (fun t => embed78 f g r u t i) φ
    dotProduct Xu Xu = r ^ 2 / (1 - u ^ 2) ∧
    dotProduct Xu Xφ = 0 ∧
    dotProduct Xφ Xφ = r ^ 2 * (1 - u ^ 2) := by
  sorry

/-- Theorem 7.8(2): if `(f, g)` is not contained in a straight line on `I ⊆ (-1, 1)` (i.e., no nonzero
`(a₂, a₃)` makes `a₂ f(u) + a₃ g(u)` constant on `I`), then for `r ≠ 0` the shell `r = const` lies in
no affine 3-plane `a · X = c` of `E⁴`. -/
theorem ma_theorem78_not_in_hyperplane (f g : ℝ → ℝ) (r : ℝ) (hr : r ≠ 0)
    (I : Set ℝ) (hne : I.Nonempty) (hI : ∀ u ∈ I, u ^ 2 < 1)
    (hnotline : ∀ a₂ a₃ c₀ : ℝ, (∀ u ∈ I, a₂ * f u + a₃ * g u = c₀) → a₂ = 0 ∧ a₃ = 0) :
    ∀ (a : Fin 4 → ℝ) (c : ℝ),
      (∀ u ∈ I, ∀ φ : ℝ, dotProduct a (embed78 f g r u φ) = c) → a = 0 := by
  sorry

/-- Theorem 7.8(3), unit-speed rational curve: for every `ω, u : ℝ`,
`f' = (1 - ω² u²) / (1 + ω² u²)` and `g' = -2 ω u / (1 + ω² u²)` satisfy `f'² + g'² = 1`. -/
theorem ma_theorem78_curve_unit_speed (ω u : ℝ) :
    ((1 - ω ^ 2 * u ^ 2) / (1 + ω ^ 2 * u ^ 2)) ^ 2 +
      (-2 * ω * u / (1 + ω ^ 2 * u ^ 2)) ^ 2 = 1 := by
  sorry

/-- Theorem 7.8(3), `g_{ru}` off-diagonal shell-orthogonality formula:
`∂_r X · ∂_u X = r (f f' + g g' - u) - (r² / √(1 - r²)) g'`. -/
theorem ma_theorem78_metric_ru (f g : ℝ → ℝ) (r u φ : ℝ)
    (hr : r ^ 2 < 1) (hu : u ^ 2 < 1)
    (hf : DifferentiableAt ℝ f u) (hg : DifferentiableAt ℝ g u) :
    let Xr : Fin 4 → ℝ := fun i => deriv (fun s => embed78 f g s u φ i) r
    let Xu : Fin 4 → ℝ := fun i => deriv (fun t => embed78 f g r t φ i) u
    dotProduct Xr Xu =
      r * (f u * deriv f u + g u * deriv g u - u) - (r ^ 2 / Real.sqrt (1 - r ^ 2)) * deriv g u := by
  sorry

/-- Vacuity for (1) and `g_{ru}`: the unit sphere `(f, g) = (id, 0)` at `r = 3/5, u = 3/5`
satisfies `hr`, `hu`, `hf`, `hg`, and `hspeed`. -/
example :
    ((3 / 5 : ℝ) ^ 2 < 1) ∧ ((3 / 5 : ℝ) ^ 2 < 1) ∧
    DifferentiableAt ℝ id (3 / 5 : ℝ) ∧
    DifferentiableAt ℝ (fun _ : ℝ => (0 : ℝ)) (3 / 5 : ℝ) ∧
    deriv id (3 / 5 : ℝ) ^ 2 + deriv (fun _ : ℝ => (0 : ℝ)) (3 / 5 : ℝ) ^ 2 = 1 := by
  refine ⟨by norm_num, by norm_num, differentiableAt_id, differentiableAt_const 0, ?_⟩
  simp

/-- Vacuity for (2): `(f, g) = (u, u²)` on `I = {-1/2, 0, 1/2}` at `r = 3/5`
satisfies `hr`, `hne`, `hI`, and `hnotline`. -/
example :
    ((3 / 5 : ℝ) ≠ 0) ∧
    ({(-1 / 2 : ℝ), 0, 1 / 2} : Set ℝ).Nonempty ∧
    (∀ u ∈ ({(-1 / 2 : ℝ), 0, 1 / 2} : Set ℝ), u ^ 2 < 1) ∧
    (∀ a₂ a₃ c₀ : ℝ,
      (∀ u ∈ ({(-1 / 2 : ℝ), 0, 1 / 2} : Set ℝ), a₂ * u + a₃ * u ^ 2 = c₀) →
      a₂ = 0 ∧ a₃ = 0) := by
  refine ⟨by norm_num, ⟨0, by simp⟩, ?_, ?_⟩
  · intro u hu
    rcases hu with rfl | rfl | rfl <;> norm_num
  · intro a₂ a₃ c₀ h
    have h1 := h (-1 / 2) (by simp)
    have h2 := h 0 (by simp)
    have h3 := h (1 / 2) (by simp)
    constructor <;> linarith

end KS.Challenge
