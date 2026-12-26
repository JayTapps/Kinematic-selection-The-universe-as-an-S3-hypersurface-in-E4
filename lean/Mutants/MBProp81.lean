import KS.Defs.MB
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T1-MB-Prop81` (MB Proposition 8.1, Steiner parallel hypersurfaces)

Verifies sharpness of Proposition 8.1:
1. Perturbing the sign of `H'(0)` (`-p₂ → +p₂`): fails at `(1, 1, 1)` (`-3 ≠ 3`).
2. Perturbing the coefficient of `H''(0)` (`2 p₃ → p₃`): fails at `(1, 1, 1)` (`6 ≠ 3`).
3. Perturbing Newton's `6 σ₃` coefficient (`2 p₃ → p₃`): fails at `(1, 1, 1)` (`6 ≠ 3`).
-/

namespace KS.Mutants.MBProp81

open KS.Defs

/-- Mutant (sign flip on `H'(0)`): `-p₂(1,1,1) = -3 ≠ p₂(1,1,1) = 3`. -/
theorem mutant_H_prime_sign_flip :
    -powerSum 1 1 1 2 ≠ powerSum 1 1 1 2 := by
  norm_num [powerSum]

/-- Mutant (perturbed factor `2 → 1` on `H''(0)`): `2 p₃(1,1,1) = 6 ≠ p₃(1,1,1) = 3`. -/
theorem mutant_H_double_prime_coeff :
    2 * powerSum 1 1 1 3 ≠ powerSum 1 1 1 3 := by
  norm_num [powerSum]

/-- Mutant (perturbed Newton coefficient `2 → 1` in `6 σ₃`): fails at `(1, 1, 1)`. -/
theorem mutant_newton_sigma3_coeff :
    6 * ((1 : ℝ) * 1 * 1) ≠
      powerSum 1 1 1 1 ^ 3 - 3 * powerSum 1 1 1 1 * powerSum 1 1 1 2 + powerSum 1 1 1 3 := by
  norm_num [powerSum]

end KS.Mutants.MBProp81
