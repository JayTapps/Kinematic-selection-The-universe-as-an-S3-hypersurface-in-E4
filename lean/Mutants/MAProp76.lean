import Mathlib
import KS.Defs.MA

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
