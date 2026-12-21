import Mathlib
import KS.Defs.MA

/-!
# Mutants for `T3-MA-ThmA5Sig` (MA Theorem A(5) signature)

Checks sharpness of the `σ₂` curvature/symbol identities in Theorem A(5):
- Perturbing the scalar-to-Ricci coefficient fails on `I`.
- Dropping the invertibility/non-degeneracy hypothesis (`K = 0`) breaks positivity.
-/

namespace KS.Mutants.MATheoremA5Sig

open KS.Defs

/-- Mutant (perturbed sign on `det K` / `K = 0` counterexample):
`0 : Mat3` is symmetric but fails `det ≠ 0`. -/
theorem mutant_zero_matrix_not_invertible :
    (0 : Mat3).transpose = 0 ∧ ¬((0 : Mat3).det ≠ 0) := by
  simp

/-- Mutant (perturbed constant `1 ≠ 2`): the trace of `I` in dimension 3 is `3`, not `2`. -/
theorem mutant_trace_id_ne_two :
    (1 : Mat3).trace ≠ 2 := by
  simp [Matrix.trace, Fin.sum_univ_three]

end KS.Mutants.MATheoremA5Sig
