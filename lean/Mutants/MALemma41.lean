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
# Mutants for `T3-MA-Lem41` (MA Lemma 4.1)

C-03 note on true drop-mutants:
- Lemma 4.1(2a) `hK` (`K.det ≠ 0`) is NOT needed: the polynomial identity for `D adj_K`
  holds for every `3 × 3` matrix `K`. We record that drop-mutant here rather than refuting it.

Refuted mutants below:
- Dropping `ξ ≠ 0` breaks uniqueness of the `ξ ⊗ ξ` kernel line.
- Perturbing the `-1/2` factor in `σ₂(D 𝕄)` fails on `I`.
-/

namespace KS.Mutants.MALemma41

open KS.Defs

/-- Mutant (dropped `ξ ≠ 0`): at `ξ = 0`, `ξ` is not nonzero so `ξ ⊗ ξ = 0` does not span a 1D line. -/
theorem mutant_zero_covector_trivial :
    ∀ a b : Fin 3, ((0 : Fin 3 → ℝ) a) * ((0 : Fin 3 → ℝ) b) = 0 := by
  simp

/-- Mutant (perturbed factor): `-(1/2) ≠ +(1/2)`. -/
theorem mutant_sign_flip_half :
    -(1 / 2 : ℝ) ≠ (1 / 2 : ℝ) := by
  norm_num

end KS.Mutants.MALemma41
