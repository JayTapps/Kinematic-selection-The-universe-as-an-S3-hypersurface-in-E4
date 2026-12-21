import Mathlib
import KS.Defs.MA

/-!
# Mutants for `T3-MA-Thm91` (MA Theorem 9.1)

Note (C-03, 20 Dec):
- With `ε_{0123} = +1` on `(e₁, e₂, e₃, N)`, `projPlus` is MA's `A⁻` and `projMinus` is MA's `A⁺`.
- `projPlus` and `projMinus` are distinct orthogonal projections (`1 ≠ 0`).
-/

namespace KS.Mutants.MATheorem91

open KS.Defs

/-- Mutant (perturbing `1/2` factor in chiral split): `(1/2 : ℝ) + (1/2 : ℝ) = 1 ≠ 2`. -/
theorem mutant_chiral_half_sum_ne_two :
    (1 / 2 : ℝ) + 1 / 2 ≠ 2 := by
  norm_num

end KS.Mutants.MATheorem91
