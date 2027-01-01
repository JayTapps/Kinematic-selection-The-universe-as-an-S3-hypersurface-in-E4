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
# Challenge `T2-S3Scalar`: scalar harmonic multiplicities `n²` on `S³`

Canon:
- MA §2.6: "Scalar harmonics at level `n ≥ 1` have `-Δ`-eigenvalue `n² - 1` and multiplicity `n²`."
- Derivation §34j Route 2 (Remark 34j.5): "The scalar Laplacian on `S³(a)` has eigenvalue `ℓ(ℓ + 2)/a²`
  with degeneracy `(ℓ + 1)²`, `n = ℓ + 1`."
- Backlog Item 1: "the scalar count `n²` ... as the counting identities (dim of homogeneous polynomials of
  degree `k` in four variables is `C(k + 3, 3)`, so `C(n + 2, 3) - C(n, 3) = n²`); the dimension of
  harmonic polynomials as a `finrank` is a stretch goal (it needs the Laplacian onto `P_{k-2}`)."

Plan for the prover:
- Combinatorial counts: induction on `k` and `n` using `Nat.choose_succ_succ`.
- `finrank` of homogeneous degree-`k` polynomials in 4 variables: explicit `LinearEquiv` to functions
  on the finite set of triples `(a, b, c)` with `a + b + c ≤ k`, whose cardinality is `C(k + 3, 3)`.
- `finrank` of harmonic polynomials of degree `k` (`ker Δ` inside `homogeneousSubmodule (Fin 4) ℝ k`):
  use the positive-definite Fischer inner product `⟨p, q⟩ = ∑_d (∏ d_i!) c_d(p) c_d(q)` satisfying
  `⟨∂_i p, q⟩ = ⟨p, X_i q⟩`, so `⟨Δ p, q⟩ = ⟨p, r² q⟩`. Hence `Δ ∘ (r² ·)` is injective on `P_{k-2}`,
  thus surjective by finite-dimensionality, so `Δ : P_k → P_{k-2}` is surjective and rank–nullity gives
  `finrank (ker Δ_k) = C(k + 3, 3) - C(k + 1, 3) = (k + 1)²`.
-/

namespace KS.Challenge

/-- Closed-form binomial count for homogeneous polynomials of degree `k` in 4 variables:
`6 * C(k + 3, 3) = (k + 3)(k + 2)(k + 1)` and `C(k + 3, 3) = (k + 3)(k + 2)(k + 1) / 6`. -/
theorem ks_homog_poly_count_four (k : ℕ) :
    6 * Nat.choose (k + 3) 3 = (k + 3) * (k + 2) * (k + 1) ∧
      Nat.choose (k + 3) 3 = (k + 3) * (k + 2) * (k + 1) / 6 := by
  sorry

/-- Canon MA §2.6 & Backlog Item 1: scalar harmonic counting identity at level `n ≥ 1`,
`C(n + 2, 3) = n² + C(n, 3)` and `C(n + 2, 3) - C(n, 3) = n²`. -/
theorem ks_s3_scalar_count_identity (n : ℕ) (hn : 1 ≤ n) :
    Nat.choose (n + 2) 3 = n ^ 2 + Nat.choose n 3 ∧
      Nat.choose (n + 2) 3 - Nat.choose n 3 = n ^ 2 := by
  sorry

/-- Canon MA §2.6 / Remark 34j.5: eigenvalue relation `(ℓ + 1)² - 1 = ℓ(ℓ + 2)` at `n = ℓ + 1`. -/
theorem ks_s3_scalar_eigenvalue (ℓ : ℕ) :
    (ℓ + 1) ^ 2 - 1 = ℓ * (ℓ + 2) := by
  sorry

/-- Vector-space dimension of homogeneous polynomials of degree `k` in 4 variables over `ℝ`:
`finrank ℝ (homogeneousSubmodule (Fin 4) ℝ k) = C(k + 3, 3)`. -/
theorem ks_homog_poly_finrank_four (k : ℕ) :
    Module.finrank ℝ (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k) = Nat.choose (k + 3) 3 := by
  sorry

/-- Canon MA §2.6 (stretch goal, exact harmonic `finrank`): the space of harmonic homogeneous
polynomials of degree `k` in 4 variables over `ℝ` (`ker Δ` restricted to `P_k(ℝ⁴)`) has real
dimension `(k + 1)²` (i.e. `n²` at level `n = k + 1`). -/
theorem ks_harmonic_poly_finrank_four (k : ℕ) :
    Module.finrank ℝ
      (Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k).subtype
        (LinearMap.ker
          (∑ i : Fin 4,
            (MvPolynomial.pderiv i).toLinearMap.comp (MvPolynomial.pderiv i).toLinearMap))) =
      (k + 1) ^ 2 := by
  sorry

/-- Vacuity: `n = 1` satisfies `1 ≤ n` and `C(3, 3) - C(1, 3) = 1`. -/
example : 1 ≤ (1 : ℕ) ∧ Nat.choose (1 + 2) 3 - Nat.choose 1 3 = 1 ^ 2 := by
  decide

end KS.Challenge
