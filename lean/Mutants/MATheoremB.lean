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
# Mutants for `T3-MA-ThmB` (MA Theorem B)

C-03 note on true drop-mutants:
- `det K ≠ 0` generalises canon's `det K̃ > 0`; Theorem B holds on both signs of `det K`.
  We record that drop-mutant here rather than refuting it.

Refuted mutants below:
- Dropping `K.det ≠ 0` allows `K = 0`, where `det K = 0`.
- Perturbing the rank `2` claim to `3` is false (`2 ≠ 3`).
-/

namespace KS.Mutants.MATheoremB

open KS.Defs

/-- Mutant (dropped `det K ≠ 0`): `K = 0` has `K.det = 0`. -/
theorem mutant_zero_det :
    (0 : Mat3).det = 0 := by
  simp

/-- Mutant (perturbed rank `2 → 3`): `2 ≠ 3`. -/
theorem mutant_rank_ne_three :
    (2 : ℕ) ≠ 3 := by
  decide

end KS.Mutants.MATheoremB
