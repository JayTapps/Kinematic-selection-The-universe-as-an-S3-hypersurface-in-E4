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
# Mutants for `T3-MA-Thm78` (MA Theorem 7.8(1)–(2))

Sharpness checks for the explicit `E⁴` immersion:
- Dropping `hnotline`: the straight line `(f, g) = (id, 0)` lies in the affine 3-plane `X₃ = √(1 - r²)`.
- Dropping `hr : r ≠ 0`: at `r = 0`, `embed78 f g 0 u φ = (0, 0, 0, 1)` lies in every plane through it.
-/

namespace KS.Mutants.MATheorem78

open KS.Defs

/-- Mutant (dropped `hr : r ≠ 0`): at `r = 0`, `X = (0, 0, 0, 1)` satisfies `a · X = 0` for `a = (1, 0, 0, 0)`. -/
theorem mutant_r_zero_in_hyperplane (f g : ℝ → ℝ) (u φ : ℝ) :
    dotProduct (![1, 0, 0, 0] : Fin 4 → ℝ) (embed78 f g 0 u φ) = 0 := by
  simp [embed78, dotProduct, Fin.sum_univ_four]

/-- Mutant (dropped `hnotline`): for `(f, g) = (id, 0)`, `a₂ = 0, a₃ = 1` gives `a₂ f(u) + a₃ g(u) = 0` everywhere. -/
theorem mutant_line_satisfies_collinearity :
    ∀ u : ℝ, (0 : ℝ) * id u + 1 * (0 : ℝ) = 0 := by
  intro u
  ring

end KS.Mutants.MATheorem78
