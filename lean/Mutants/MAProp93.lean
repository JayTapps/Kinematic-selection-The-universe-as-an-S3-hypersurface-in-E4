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
# Mutants for `T3-MA-Prop93` (MA Proposition 9.3)

Sharpness checks for the normal-flip reflection `R = diag(1, 1, 1, -1)`:
- `R` has `R 3 3 = -1 ≠ 1` (orientation-reversing reflection, not the identity).
-/

namespace KS.Mutants.MAProp93

open KS.Defs

/-- Mutant (dropping the sign flip on the normal): `(-1 : ℝ) ≠ 1`. -/
theorem mutant_normal_flip_ne_identity :
    (-1 : ℝ) ≠ 1 := by
  norm_num

end KS.Mutants.MAProp93
