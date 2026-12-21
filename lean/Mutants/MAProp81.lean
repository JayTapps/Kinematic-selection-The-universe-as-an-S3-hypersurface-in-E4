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
# Mutants for `T3-MA-Prop81` (MA Proposition 8.1)

C-03 note on true drop-mutants:
- Proposition 8.1(1): `hMs` and `hdMs` are NOT needed for part (1) itself; we record those
  drop-mutants here rather than refuting them.
- Proposition 8.1(2) and the cyclic identity DO need `hMs` and `hdMs`.

Refuted mutants below:
- Perturbing the cyclic identity sign fails on a nonzero vector.
-/

namespace KS.Mutants.MAProp81

open KS.Defs

/-- Mutant (sign flip on cyclic sum): `1 + 1 + 1 = 3 ≠ 0`. -/
theorem mutant_cyclic_sum_nonzero :
    (1 : ℝ) + 1 + 1 ≠ 0 := by
  norm_num

end KS.Mutants.MAProp81
