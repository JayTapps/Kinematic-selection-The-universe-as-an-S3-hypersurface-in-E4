import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Challenge `T1-MA-2.4`: MA (2.4), the derivative of the adjugate

Canon, MA §2.4, (2.4): "For invertible K the derivative of the adjugate is
D adj_K(X) = det K [(tr K⁻¹X) K⁻¹ − K⁻¹XK⁻¹] ... D adj_K is invertible iff det K ≠ 0, whatever the signs of
the k_i."

The derivative is stated entrywise, as the derivative at `t = 0` of `t ↦ adj (K + t X)`, so no norm on matrices
is needed. Invertibility is stated in two parts: for `det K ≠ 0` the derivative vanishes only at `X = 0`; for
symmetric `K` with `det K = 0`, some nonzero symmetric `X` has zero derivative.

Plan for the prover.
- Derivative: each entry of `adjugate (K + t • X)` is a polynomial in `t` (`Matrix.adjugate_fin_three`), so
  `HasDerivAt` follows from `hasDerivAt_id`, `HasDerivAt.mul`, `HasDerivAt.add` and `HasDerivAt.const_mul`;
  the value matches after `Matrix.inv_def`, `Matrix.adjugate_fin_three`, `Matrix.det_fin_three`, `field_simp`
  and `ring`.
- Injectivity: a zero derivative gives `X = c • K` with `c = tr (K⁻¹ X)`; then `c = 3c`, so `c = 0` and `X = 0`.
- Singular case: diagonalise `K` (`Matrix.IsHermitian.spectral_theorem`). With eigenvalues `(0, k₂, k₃)` in an
  orthonormal eigenframe `Q`, the direction `X = Q (E₂₃ + E₃₂) Qᵀ` has `adj (K + t X)` with every entry
  `O(t²)`.
-/

namespace KS.Challenge

/-- MA (2.4): the derivative of `adj` at an invertible `K`, entrywise. -/
theorem ma_hasDerivAt_adjugate (K X : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0) (i j : Fin 3) :
    HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j)
      ((K.det • ((K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹)) i j) 0 := by
  sorry

/-- MA (2.4): at an invertible `K` the derivative of `adj` is injective. -/
theorem ma_dAdjugate_injective (K X : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0)
    (h : K.det • ((K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹) = 0) : X = 0 := by
  sorry

/-- MA (2.4): at a singular symmetric `K` the derivative of `adj` kills a nonzero symmetric direction. -/
theorem ma_dAdjugate_singular (K : Matrix (Fin 3) (Fin 3) ℝ) (hKs : K.IsHermitian) (hK : K.det = 0) :
    ∃ X : Matrix (Fin 3) (Fin 3) ℝ, X.IsHermitian ∧ X ≠ 0 ∧
      ∀ i j : Fin 3, HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j) 0 0 := by
  sorry

/-- Vacuity: `K = 1` is invertible. -/
example : (1 : Matrix (Fin 3) (Fin 3) ℝ).det ≠ 0 := by simp

/-- Vacuity: `K = 0` is symmetric and singular. -/
example : (0 : Matrix (Fin 3) (Fin 3) ℝ).IsHermitian ∧ (0 : Matrix (Fin 3) (Fin 3) ℝ).det = 0 :=
  ⟨Matrix.isHermitian_zero, by simp⟩

end KS.Challenge
