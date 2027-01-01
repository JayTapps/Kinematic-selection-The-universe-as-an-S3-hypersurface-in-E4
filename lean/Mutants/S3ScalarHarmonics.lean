import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Order.Interval.Finset.Nat
import Mathlib.RingTheory.MvPolynomial.Basic
import Mathlib.RingTheory.MvPolynomial.Homogeneous
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import KS.Spectra.S3

/-!
# Mutation suite for `T2-S3Scalar` (`Challenge/S3ScalarHarmonics.lean`)

Refutes perturbed harmonic multiplicities (`k²` instead of `(k+1)²`, `2n - 1` from `S²`, `n³`),
and perturbed binomial dimension.
Note: `C(n+2, 3) - C(n, 3) = n²` holds trivially at `n = 0` (`0 - 0 = 0`), while canon labels
scalar levels `n ≥ 1`.
-/

namespace KS.Mutants.S3ScalarHarmonics

/-- Mutant 1 (`S²` multiplicity `2n - 1` instead of `S³` multiplicity `n²`): fails at `n = 3`. -/
theorem mutant_s2_count_fails :
    ¬ (∀ n : ℕ, 1 ≤ n → Nat.choose (n + 2) 3 - Nat.choose n 3 = 2 * n - 1) := by
  intro h
  have h3 := h 3 (by norm_num)
  revert h3; decide

/-- Mutant 2 (cubic count `n³` instead of `n²`): fails at `n = 2`. -/
theorem mutant_cubic_count_fails :
    ¬ (∀ n : ℕ, 1 ≤ n → Nat.choose (n + 2) 3 - Nat.choose n 3 = n ^ 3) := by
  intro h
  have h2 := h 2 (by norm_num)
  revert h2; decide

/-- Mutant 3 (shifted harmonic `finrank = k²` instead of `(k+1)²`): fails at `k = 0`. -/
theorem mutant_harmonic_finrank_k_sq :
    ¬ (∀ k : ℕ,
      Module.finrank ℝ
        (Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k).subtype
          (LinearMap.ker
            (∑ i : Fin 4,
              (MvPolynomial.pderiv i).toLinearMap.comp (MvPolynomial.pderiv i).toLinearMap))) =
        k ^ 2) := by
  intro h
  have h0 := h 0
  rw [KS.Challenge.ks_harmonic_poly_finrank_four 0] at h0
  norm_num at h0

/-- Mutant 4 (wrong homogeneous polynomial count `C(k + 2, 2)` from 3 variables instead of 4):
fails at `k = 1` (`3 ≠ 4`). -/
theorem mutant_three_var_finrank :
    ¬ (∀ k : ℕ,
      Module.finrank ℝ (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k) =
        Nat.choose (k + 2) 2) := by
  intro h
  have h1 := h 1
  rw [KS.Challenge.ks_homog_poly_finrank_four 1] at h1
  revert h1; decide

end KS.Mutants.S3ScalarHarmonics
