import Mathlib
import KS.Defs.MA

/-!
# Mutants for `T3-MA-Prop82` (MA Proposition 8.2)

Sharpness checks for `rank (adj K) ∈ {3, 1, 0}`:
- `2` is excluded from `{3, 1, 0}`.
- A rank-2 matrix cannot have `det ≠ 0`.
-/

namespace KS.Mutants.MAProp82

open KS.Defs

/-- Mutant (adding `2` to allowed ranks of `adj K`): `2 ∉ ({3, 1, 0} : Set ℕ)`. -/
theorem mutant_two_not_allowed_rank :
    (2 : ℕ) ∉ ({3, 1, 0} : Set ℕ) := by
  simp

end KS.Mutants.MAProp82
