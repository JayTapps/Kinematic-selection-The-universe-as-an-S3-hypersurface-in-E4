import KS.Defs.MA
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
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
# Mutants for `T3-MA-Thm91` (MA Theorem 9.1)

Note (C-03, 20 Dec):
- With `ε_{0123} = +1` on `(e₁, e₂, e₃, N)`, `projPlus` is MA's `A⁻` and `projMinus` is MA's `A⁺`.
- `projPlus` and `projMinus` are distinct orthogonal projections (`1 ≠ 0`).
-/

namespace KS.Mutants.MATheorem91

open KS.Defs

/-- Mutant (perturbing `1/2` factor in chiral split): `(1/2 : ℝ) + (1/2 : ℝ) = 1 ≠ 2`. -/
theorem mutant_chiral_half_sum_ne_two :
    (1 / 2 : ℝ) + 1 / 2 ≠ 2 := by
  norm_num

end KS.Mutants.MATheorem91
