import Mathlib.Algebra.Lie.Classical
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.NumberTheory.LSeries.RiemannZeta
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import KS.Constants.ZetaTT

/-!
# Mutation suite for `T2-ZetaTT0` (`Challenge/ZetaTTZero.lean`)

Refutes omitting the `n = 1, 2` subtraction, perturbed value `6` (dim SO(4)), and wrong `finrank`.
-/

namespace KS.Mutants.ZetaTTZero

/-- Mutant 1 (forget to subtract `n = 1, 2` modes): `2 ζ(-2) - 8 ζ(0) = 4 ≠ 10`. -/
theorem mutant_unsubtracted_not_ten :
    ¬ (2 * riemannZeta (-2) - 8 * riemannZeta 0 = (10 : ℂ)) := by
  rw [KS.Challenge.ks_riemannZeta_neg_two, KS.Challenge.ks_riemannZeta_zero]
  norm_num

/-- Mutant 2 (perturbed value `6 = dim SO(4)` instead of `10 = dim SO(4,1)`): false. -/
theorem mutant_zeta_TT_not_six :
    ¬ (2 * ((riemannZeta (-2)).re - 5) - 8 * ((riemannZeta 0).re - 2) = (6 : ℝ)) := by
  rw [KS.Challenge.ks_zeta_TT_zero_re]
  norm_num

/-- Mutant 3 (`finrank ℝ (so'(4,1)) = 6` is false). -/
theorem mutant_dim_so41_not_six :
    ¬ (Module.finrank ℝ (LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ) = 6) := by
  rw [KS.Challenge.ks_dim_so41]
  norm_num

/-- Mutant 4 (wrong sign on `ζ(0) = +1/2`): false. -/
theorem mutant_zeta_zero_pos : ¬ (riemannZeta 0 = (1 / 2 : ℂ)) := by
  rw [KS.Challenge.ks_riemannZeta_zero]
  norm_num

end KS.Mutants.ZetaTTZero
