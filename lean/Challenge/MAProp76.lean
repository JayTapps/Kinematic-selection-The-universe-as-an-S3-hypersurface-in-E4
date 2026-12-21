import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Prop76`: MA Proposition 7.6, the Lorentz model of a shell and nesting

Canon, MA §7.3, Proposition 7.6: "Put `V = (1/(2 u₃)) (1, -u₁, -u₂, u₁² + u₂² + u₃²) ∈ ℝ⁴`,
`𝒬(V) = 4(V₀ V₃ - V₁² - V₂²)`, a quadratic form of signature `(1, 3)`, with polarisation
`ℬ(X, Y) = (1/2)(𝒬(X + Y) - 𝒬(X) - 𝒬(Y))`. Then:
1. `𝒬(V) = 1`;
2. `-𝒬(dV) = (du₁² + du₂² + du₃²) / u₃²`, so `|W| = |V'|`;
3. `E = (1/2) ℬ(V, N)`, with `N = (1, -p, -q, p² + q²)` null;
4. with `𝒴 = Φ V`, `𝒬(𝒴') = Φ'² - Φ² |W|²` and `ℬ(𝒴', V) = Φ'`.
So `H > 0` in every direction iff `Φ' > Φ |W|`, iff `r ↦ Φ V(r)` is a future-directed timelike curve
(`𝒬(𝒴') > 0` and `ℬ(𝒴', V) > 0`)."

Plan for the prover:
- (1) and (3) are direct rational algebra (`field_simp; ring`).
- (2) and (4) follow from componentwise `deriv` of `lorentzV` and `Φ • lorentzV`, using `𝒬(V) = 1`
  and `ℬ(V', V) = (1/2) (𝒬(V))' = 0` (`field_simp; ring`).
- (5) Nesting equivalence: by Cauchy–Schwarz on `ℝ³`, `min_{‖n‖=1} W · n = -‖W‖` (attained at
  `n = -W / ‖W‖` when `W ≠ 0`), so `(∀ n, ‖n‖² = 1 → Φ' + Φ (W · n) > 0) ↔ Φ' > Φ ‖W‖`, and for
  `Φ > 0` this is equivalent to `Φ' > 0 ∧ Φ'² - Φ² ‖W‖² > 0`.
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 7.6(1): `𝒬(V) = 1` for every `u₃ ≠ 0`. -/
theorem ma_prop76_hyperboloid (u₁ u₂ u₃ : ℝ) (hu₃ : u₃ ≠ 0) :
    lorentzQ (lorentzV u₁ u₂ u₃) = 1 := by
  sorry

/-- Proposition 7.6(2): `-𝒬(V') = (u₁'² + u₂'² + u₃'²) / u₃² = ‖W‖²`. -/
theorem ma_prop76_metric (u₁ u₂ u₃ : ℝ → ℝ) (r : ℝ)
    (hu₁ : DifferentiableAt ℝ u₁ r) (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r)
    (hu₃ : u₃ r ≠ 0) :
    -lorentzQ (fun i => deriv (fun s => lorentzV (u₁ s) (u₂ s) (u₃ s) i) r) =
      dotProduct (chartW u₁ u₂ u₃ r) (chartW u₁ u₂ u₃ r) := by
  sorry

/-- Proposition 7.6(3): `E = (1/2) ℬ(V, N)` with `𝒬(N) = 0`. -/
theorem ma_prop76_conformal_factor (u₁ u₂ u₃ p q : ℝ) (hu₃ : u₃ ≠ 0) :
    lorentzQ (lorentzN p q) = 0 ∧
    mobiusE u₁ u₂ u₃ p q = (1 / 2 : ℝ) * lorentzB (lorentzV u₁ u₂ u₃) (lorentzN p q) := by
  sorry

/-- Proposition 7.6(4): with `𝒴 = Φ V`, `𝒬(𝒴') = Φ'² - Φ² ‖W‖²` and `ℬ(𝒴', V) = Φ'`. -/
theorem ma_prop76_timelike_curve (Φ u₁ u₂ u₃ : ℝ → ℝ) (r : ℝ)
    (hΦ : DifferentiableAt ℝ Φ r) (hu₁ : DifferentiableAt ℝ u₁ r)
    (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r) (hu₃ : u₃ r ≠ 0) :
    let Y' : Fin 4 → ℝ := fun i => deriv (fun s => Φ s * lorentzV (u₁ s) (u₂ s) (u₃ s) i) r
    lorentzQ Y' = deriv Φ r ^ 2 - Φ r ^ 2 * dotProduct (chartW u₁ u₂ u₃ r) (chartW u₁ u₂ u₃ r) ∧
    lorentzB Y' (lorentzV (u₁ r) (u₂ r) (u₃ r)) = deriv Φ r := by
  sorry

/-- Proposition 7.6 (nesting criterion): for `Φ > 0`, `H = Φ' + Φ (W · n̂) > 0` for every unit `n̂ ∈ S²`
iff `Φ' > Φ √(W · W)` iff `Φ' > 0` and `Φ'² - Φ² (W · W) > 0`. -/
theorem ma_prop76_nesting_iff (Φ Φ' : ℝ) (W : Fin 3 → ℝ) (hΦ : 0 < Φ) :
    (∀ n : Fin 3 → ℝ, dotProduct n n = 1 → 0 < Φ' + Φ * dotProduct W n) ↔
      Φ * Real.sqrt (dotProduct W W) < Φ' ∧
      (0 < Φ' ∧ 0 < Φ' ^ 2 - Φ ^ 2 * dotProduct W W) := by
  sorry

/-- Vacuity: `u₃ = 1 ≠ 0` and `Φ = 1 > 0`. -/
example : (1 : ℝ) ≠ 0 ∧ (0 : ℝ) < 1 := ⟨one_ne_zero, zero_lt_one⟩

end KS.Challenge
