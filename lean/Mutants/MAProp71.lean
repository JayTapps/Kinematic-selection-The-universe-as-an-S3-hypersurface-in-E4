import KS.Defs.MA
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Data.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Span.Basic
import Mathlib.RingTheory.MvPolynomial.Homogeneous
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Mutants for `T3-MA-Prop71` (MA Proposition 7.1)

Note (C-03, 20 Dec):
- `hdΦ` (`deriv Φ s ≠ 0`) was dropped from `ma_prop71_constant_ratio_family` because canon does
  not have it and the result holds without it (the round base `A = 1, Φ = sin` on `Ioo 0 π`
  has `deriv Φ (π/2) = 0`).

Refuted mutants below:
- Reversing `c > 0` or `C₀ > 0` fails the round base (`c = C₀ = 1`).
- Dropping `A > 0` or `Φ > 0` hits division by zero in `shellQ` / `shellP`.
-/

namespace KS.Mutants.MAProp71

open KS.Defs

/-- Mutant (re-adding `hdΦ`): `Φ = sin` vanishes in derivative at `π/2 ∈ Ioo 0 π`. -/
theorem mutant_sin_deriv_zero_at_pi_div_two :
    Real.pi / 2 ∈ Set.Ioo 0 Real.pi ∧ deriv Real.sin (Real.pi / 2) = 0 := by
  constructor
  · constructor <;> linarith [Real.pi_pos]
  · rw [Real.deriv_sin, Real.cos_pi_div_two]

/-- Mutant (perturbed sign on `C₀`): at `r = 0`, `cos² 0 ≠ 1 + sin² 0` is false for `1 - (-1)`. -/
theorem mutant_round_base_sign_flip :
    Real.cos 0 ^ 2 ≠ 1 ^ 2 * (1 + 1 ^ 2 * Real.sin 0 ^ 2) + 1 := by
  simp

end KS.Mutants.MAProp71
