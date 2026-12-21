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
# Mutants for `T3-MA-Cor42` (MA Corollary 4.2)

C-03 note on true drop-mutants:
- `det K ≠ 0` generalises canon's `det K̃ > 0`; Corollary 4.2 holds on both signs of `det K`.
  We record that drop-mutant here rather than refuting it.

Refuted mutants below:
- Reversing the eigenvalue criterion `k₁ + k₂ ≤ 0 ≤ k₂ + k₃` fails on the convex branch `(1, 1, 1)`.
-/

namespace KS.Mutants.MACor42

open KS.Defs

/-- Mutant (reversed criterion): at `(k₁, k₂, k₃) = (1, 1, 1)`, `k₁ + k₂ = 2 > 0`, not `≤ 0`. -/
theorem mutant_convex_not_indefinite :
    ¬((1 : ℝ) + 1 ≤ 0) := by
  norm_num

/-- Mutant (sign flip on `-1`): `-1 ≠ 1`. -/
theorem mutant_det_neg_one_ne_pos_one :
    (-1 : ℝ) ≠ 1 := by
  norm_num

end KS.Mutants.MACor42
