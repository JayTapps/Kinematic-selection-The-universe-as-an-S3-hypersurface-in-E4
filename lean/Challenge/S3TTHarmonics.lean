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

/-!
# Challenge `T2-S3TT`: transverse-traceless (TT) tensor harmonic multiplicities `2(n² - 4)` on `S³`

Canon:
- MA §2.6: "Transverse-traceless (TT) tensor harmonics exist for `n ≥ 3`, with rough-Laplacian
  eigenvalue `μ_n = n² - 3` and multiplicity `2(n² - 4)`, so `μ = 6, 13, 22, ...`."
- M4 §1 (Theorem 4.3 partial sum): `∑_{n=3}^N n(n² - 4) = (1/4)(N - 2)(N - 1)(N + 2)(N + 3)`.
- Backlog Item 1 / `AUDIT.md` row `T2-S3TT`: "TT harmonics on `S³` at level `n ≥ 3` have multiplicity
  `2(n² - 4)`."

Plan for the prover:
- Chiral `SO(4) ≃ (SU(2)_L × SU(2)_R)/ℤ₂` spin-2 dimension split:
  `(n + 2)(n - 2) + (n - 2)(n + 2) = 2(n² - 4)` for `n ≥ 2`.
- Positivity threshold: `0 < 2(n² - 4) ↔ 3 ≤ n` for `n ≥ 2`.
- Level-by-level York symmetric-2-tensor balance:
  `n² + n² + 2(n² - 1) + 2(n² - 4) + 10 = 6n²` for `n ≥ 3` (deficit `10 = dim SO(4, 1)`).
- Partial sum: induction on `N ≥ 2` for `4 ∑_{n=3}^N n(n² - 4) = (N - 2)(N - 1)(N + 2)(N + 3)`.
-/

namespace KS.Challenge

/-- Canon MA §2.6: chiral `SO(4)` spin-2 representation dimension identity
`((n+1)/2, (n-3)/2) ⊕ ((n-3)/2, (n+1)/2)` has dimension `2(n² - 4)` for `n ≥ 2`. -/
theorem ks_s3_tt_count_chiral_split (n : ℕ) (hn : 2 ≤ n) :
    (n + 2) * (n - 2) + (n - 2) * (n + 2) = 2 * (n ^ 2 - 4) := by
  sorry

/-- Canon MA §2.6: TT modes have strictly positive multiplicity iff `n ≥ 3` (none at `n = 2`). -/
theorem ks_s3_tt_pos_iff (n : ℕ) (hn : 2 ≤ n) :
    0 < 2 * (n ^ 2 - 4) ↔ 3 ≤ n := by
  sorry

/-- Level-by-level York decomposition balance on `S³` for `n ≥ 3`: trace scalar `n²`, longitudinal
scalar `n²`, transverse vector `2(n² - 1)`, and TT `2(n² - 4)` sum to `6n² - 10`
(equivalently `+ 10 = 6n²`, with conformal-Killing deficit `10 = dim SO(4, 1)`). -/
theorem ks_s3_tt_york_balance (n : ℕ) (hn : 3 ≤ n) :
    n ^ 2 + n ^ 2 + 2 * (n ^ 2 - 1) + 2 * (n ^ 2 - 4) + 10 = 6 * n ^ 2 := by
  sorry

/-- Canon MA §2.6: first three TT eigenvalues `μ_n = n² - 3 = 6, 13, 22` and multiplicities
`d_TT(n) = 2(n² - 4) = 10, 24, 42` for `n = 3, 4, 5`. -/
theorem ks_s3_tt_first_values :
    3 ^ 2 - 3 = 6 ∧ 4 ^ 2 - 3 = 13 ∧ 5 ^ 2 - 3 = 22 ∧
      2 * (3 ^ 2 - 4) = 10 ∧ 2 * (4 ^ 2 - 4) = 24 ∧ 2 * (5 ^ 2 - 4) = 42 := by
  sorry

/-- Canon M4 §1: closed-form partial sum of the four-way shell identity `n(n² - 4)` over `3 ≤ n ≤ N`,
cleared of division: `∑_{n=3}^N 4 n(n² - 4) = (N - 2)(N - 1)(N + 2)(N + 3)` for every `N ≥ 2`. -/
theorem ks_s3_tt_shell_sum (N : ℕ) (hN : 2 ≤ N) :
    ∑ n ∈ Finset.Icc 3 N, 4 * (n * (n ^ 2 - 4)) = (N - 2) * (N - 1) * (N + 2) * (N + 3) := by
  sorry

/-- Vacuity: `n = 3` satisfies `3 ≤ n` and gives multiplicity `10`. -/
example : 3 ≤ (3 : ℕ) ∧ 2 * (3 ^ 2 - 4) = 10 := by
  norm_num

end KS.Challenge
