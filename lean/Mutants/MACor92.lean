import Mathlib
import KS.Defs.MA

/-!
# Mutants for `T3-MA-Cor92` (MA Corollary 9.2)

Note (C-03, 20 Dec):
- Under the `ε_{0123} = +1` convention of `KS/Defs/MA.lean`, the equal-and-opposite labels are
  `∓(1/2) 𝒞` (so `label(F_-) - label(F_+) = 𝒞`).
- Perturbing the opposite sign to equal signs fails whenever `𝒞 ≠ 0`.
-/

namespace KS.Mutants.MACor92

open KS.Defs

/-- Mutant (wrong relative sign): `-(1/2) ≠ +(1/2)`. -/
theorem mutant_opposite_labels_distinct :
    (-(1 / 2 : ℝ)) ≠ (1 / 2 : ℝ) := by
  norm_num

end KS.Mutants.MACor92
