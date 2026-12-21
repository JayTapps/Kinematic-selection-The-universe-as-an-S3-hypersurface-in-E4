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
# Mutants for `T3-MA-Prop76` (MA Proposition 7.6)

Sharpness checks for the Lorentz model of a shell:
- Perturbing `𝒬(V) = 1` to `-1` fails at `(u₁, u₂, u₃) = (0, 0, 1)`.
-/

namespace KS.Mutants.MAProp76

open KS.Defs

/-- Mutant (flipped sign of `𝒬(V)`): at `(0, 0, 1)`, `𝒬(V) = 1 ≠ -1`. -/
theorem mutant_lorentzQ_ne_neg_one :
    lorentzQ (lorentzV 0 0 1) ≠ -1 := by
  simp [lorentzQ, lorentzV]
  norm_num

end KS.Mutants.MAProp76
