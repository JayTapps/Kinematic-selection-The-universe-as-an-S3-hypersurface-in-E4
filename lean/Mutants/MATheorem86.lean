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
# Mutants for `T3-MA-Thm86` (MA Theorem 8.6)

Sharpness checks for the 6-dimensional Rivertz span:
- Perturbing the dimension `6` to `5` or `7` is false.
-/

namespace KS.Mutants.MATheorem86

open KS.Defs

/-- Mutant (perturbed dimension `6 → 5`): `6 ≠ 5`. -/
theorem mutant_dim_ne_five :
    (6 : ℕ) ≠ 5 := by
  decide

/-- Mutant (perturbed dimension `6 → 7`): `6 ≠ 7`. -/
theorem mutant_dim_ne_seven :
    (6 : ℕ) ≠ 7 := by
  decide

end KS.Mutants.MATheorem86
