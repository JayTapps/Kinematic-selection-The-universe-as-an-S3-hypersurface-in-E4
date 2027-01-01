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
# Mutation suite for `T2-S3TT` (`Challenge/S3TTHarmonics.lean`)

Refutes `n = 2` having positive TT multiplicity, vector multiplicity `2(n² - 1)` in place of
`2(n² - 4)`, wrong York deficit (`6` instead of `10`), and dropping `3 ≤ n` in York balance.
-/

namespace KS.Mutants.S3TTHarmonics

/-- Mutant 1 (TT modes starting at `n = 2`): fails because `2(2² - 4) = 0`. -/
theorem mutant_tt_pos_at_n2 : ¬ (0 < 2 * (2 ^ 2 - 4)) := by
  norm_num

/-- Mutant 2 (transverse-vector count `2(n² - 1)` instead of TT count `2(n² - 4)`): fails at `n = 3`. -/
theorem mutant_vector_not_tt :
    ¬ (∀ n : ℕ, 2 ≤ n → (n + 2) * (n - 2) + (n - 2) * (n + 2) = 2 * (n ^ 2 - 1)) := by
  intro h
  have h3 := h 3 (by norm_num)
  norm_num at h3

/-- Mutant 3 (wrong York deficit `6 = dim SO(4)` instead of `10 = dim SO(4,1)`): fails at `n = 3`. -/
theorem mutant_york_deficit_6 :
    ¬ (∀ n : ℕ, 3 ≤ n →
      n ^ 2 + n ^ 2 + 2 * (n ^ 2 - 1) + 2 * (n ^ 2 - 4) + 6 = 6 * n ^ 2) := by
  intro h
  have h3 := h 3 (by norm_num)
  norm_num at h3

/-- Mutant 4 (drop `3 ≤ n` in York balance): fails at `n = 1` (`1 + 1 + 0 + 0 + 10 = 12 ≠ 6`). -/
theorem mutant_york_drop_ge3 :
    ¬ (∀ n : ℕ, n ^ 2 + n ^ 2 + 2 * (n ^ 2 - 1) + 2 * (n ^ 2 - 4) + 10 = 6 * n ^ 2) := by
  intro h
  have h1 := h 1
  norm_num at h1

/-- Mutant 5 (perturbed shell sum prefactor `2` instead of `4`): fails at `N = 3`. -/
theorem mutant_shell_sum_factor2 :
    ¬ (∀ N : ℕ, 2 ≤ N →
      ∑ n ∈ Finset.Icc 3 N, 2 * (n * (n ^ 2 - 4)) = (N - 2) * (N - 1) * (N + 2) * (N + 3)) := by
  intro h
  have h3 := h 3 (by norm_num)
  revert h3; decide

end KS.Mutants.S3TTHarmonics
