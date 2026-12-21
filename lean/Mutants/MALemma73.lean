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
# Mutants for `T3-MA-Lem73` (MA Lemma 7.3)

Sharpness checks for the Möbius chart definitions:
- Dropping `u₃ > 0` breaks `mobiusE > 0` (`u₃ = -1` gives `E = -1/2 < 0`).
-/

namespace KS.Mutants.MALemma73

open KS.Defs

/-- Mutant (dropped `u₃ > 0`): at `(u₁, u₂, u₃, p, q) = (0, 0, -1, 0, 0)`, `E = -1/2 < 0`. -/
theorem mutant_negative_u3_gives_negative_E :
    mobiusE 0 0 (-1) 0 0 < 0 := by
  simp [mobiusE]

end KS.Mutants.MALemma73
