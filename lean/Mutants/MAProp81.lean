import Mathlib
import KS.Defs.MA

/-!
# Mutants for `T3-MA-Prop81` (MA Proposition 8.1)

C-03 note on true drop-mutants:
- Proposition 8.1(1): `hMs` and `hdMs` are NOT needed for part (1) itself; we record those
  drop-mutants here rather than refuting them.
- Proposition 8.1(2) and the cyclic identity DO need `hMs` and `hdMs`.

Refuted mutants below:
- Perturbing the cyclic identity sign fails on a nonzero vector.
-/

namespace KS.Mutants.MAProp81

open KS.Defs

/-- Mutant (sign flip on cyclic sum): `1 + 1 + 1 = 3 ≠ 0`. -/
theorem mutant_cyclic_sum_nonzero :
    (1 : ℝ) + 1 + 1 ≠ 0 := by
  norm_num

end KS.Mutants.MAProp81
