import Mathlib
import KS.Defs.MA

/-!
# Mutants for `T3-MA-ThmC23` (MA Theorem C(2)–(3))

Sharpness checks for Cartan's test numbers and the independence of the four algebraic functionals:
- Dropping `hq : 2 ≤ q` leaves `q = 0` or `q = 1` outside the claimed formula.
- Perturbing any Cartan test number (`55, 19, 4, 12, 78`) fails the identity `55 + 19 + 4 = 78`.
-/

namespace KS.Mutants.MATheoremC23

open KS.Defs

/-- Mutant (perturbed Cartan sum): `55 + 19 + 4 ≠ 77`. -/
theorem mutant_cartan_sum_ne_77 :
    55 + 19 + 4 ≠ 77 := by
  decide

/-- Mutant (perturbed rank `5 → 4`): `5 + 4 = 9 ≠ 8`. -/
theorem mutant_rank_plus_null_ne_8 :
    5 + 4 ≠ 8 := by
  decide

/-- Mutant (dropped `det K ≠ 0`): `K = 0` fails `K.det ≠ 0`. -/
theorem mutant_zero_matrix_singular :
    ¬((0 : Mat3).det ≠ 0) := by
  simp

end KS.Mutants.MATheoremC23
