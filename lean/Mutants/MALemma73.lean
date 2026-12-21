import Mathlib
import KS.Defs.MA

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
