import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Prop82`: MA Proposition 8.2, the degenerate locus `det 𝕄 = 0`

Canon, MA §8.2, Proposition 8.2: "Let `det 𝕄(p) = 0`.
1. (Rank of the adjugate.) `rank(adj K)` is 3, 1 or 0 as `rank K` is 3, 2 or at most 1. So a rank-2 `𝕄`
   is never `adj K`, and on a realizable metric `det 𝕄(p) = 0` forces `rank 𝕄(p) ≤ 1`.
2. (Rank at most one.) If `rank 𝕄(p) ≤ 1`, then `ℙ(p) = 0`, `d(det 𝕄)(p) = 0` and `𝒯(p) = ℛ(p) = 0`.
3. (Non-realizable points, where the forms are not vacuous.) If `rank 𝕄(p) = 2`, with kernel spanned by a
   unit vector `v` and nonzero eigenvalues `m₁, m₂`, then `ℙ(p) = m₁ m₂ v ⊗ v ≠ 0` and
   `𝒯(p) = -m₁ m₂ d(det 𝕄) ∧ (v ⊗ v)`. So `𝒯(p) = 0` iff `d(det 𝕄)(p)` is parallel to `v`."

Plan for the prover:
- (1) Diagonalise symmetric `K` (or use Smith / SVD / `Matrix.rank` on `Fin 3`): `adj diag(k₁, k₂, k₃) =
  diag(k₂ k₃, k₁ k₃, k₁ k₂)`, whose nonzero diagonal entries count `3, 1, 0` as `rank K` is `3, 2, ≤ 1`.
  In particular `rank (adj K) ≠ 2` for every `3×3` matrix `K`.
- (2) By (1), `M.rank ≤ 1 → M.adjugate = 0`, so `polyP M = 0`, `M.det = 0`, `dDetM M dM = 0`, and every
  term of `polyT M dM` and `polyR M dM` vanishes identically.
- (3) With `M = Q * diag(m₁, m₂, 0) * Qᵀ`, `Qᵀ Q = 1`, `v = Q e₃`, `m₁ ≠ 0, m₂ ≠ 0`: `M.det = 0` and
  `M.adjugate = Q * diag(0, 0, m₁ m₂) * Qᵀ = (m₁ * m₂) • outer3 v v ≠ 0`. Substituting into `polyT` kills
  the `2 M.det * ...` term and leaves `-m₁ m₂ (dDetM a * v_b * v_c - dDetM b * v_a * v_c)`; this vanishes
  for all `a, b, c` iff `dDetM` is a scalar multiple of `v` (since `dotProduct v v = 1` and `m₁ m₂ ≠ 0`).
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 8.2(1a): for every `3×3` matrix `K`, `rank(adj K)` is `3`, `1`, or `0`
as `rank K` is `3`, `2`, or `≤ 1`. -/
theorem ma_prop82_rank_adjugate (K : Mat3) :
    (K.rank = 3 → K.adjugate.rank = 3) ∧
    (K.rank = 2 → K.adjugate.rank = 1) ∧
    (K.rank ≤ 1 → K.adjugate = 0) := by
  sorry

/-- Proposition 8.2(1b): a rank-2 matrix `M` is never `adj K` for any `K`. -/
theorem ma_prop82_rank2_not_adjugate (M : Mat3) (hM : M.rank = 2) :
    ¬ ∃ K : Mat3, K.adjugate = M := by
  sorry

/-- Proposition 8.2(2): if `rank M ≤ 1`, then `ℙ = 0`, `d(det M) = 0`, `𝒯 = 0`, and `ℛ = 0`. -/
theorem ma_prop82_rank_le_one_silent (M : Mat3) (dM : JetM) (hM : M.rank ≤ 1) :
    polyP M = 0 ∧ dDetM M dM = 0 ∧ polyT M dM = 0 ∧ polyR M dM = 0 := by
  sorry

/-- Proposition 8.2(3): if `M` has rank `2` in an orthonormal eigenframe `Q` (`Qᵀ Q = 1`) with
nonzero eigenvalues `m₁, m₂` and unit kernel vector `v = fun i => Q i 2`, then
`ℙ = (m₁ m₂) • (v ⊗ v) ≠ 0`, `𝒯_{abc} = -m₁ m₂ (∂_a det M · v_b v_c - ∂_b det M · v_a v_c)`,
and `𝒯 = 0` iff `d(det M)` is a scalar multiple of `v`. -/
theorem ma_prop82_rank2_condition (Q : Mat3) (m₁ m₂ : ℝ) (dM : JetM)
    (hQ : Q.transpose * Q = 1) (hm₁ : m₁ ≠ 0) (hm₂ : m₂ ≠ 0) :
    let M : Mat3 := Q * Matrix.diagonal ![m₁, m₂, 0] * Q.transpose
    let v : Vec3 := fun i => Q i 2
    polyP M = (m₁ * m₂) • outer3 v v ∧
    polyP M ≠ 0 ∧
    (∀ a b c : Fin 3,
      polyT M dM a b c = -(m₁ * m₂) * (dDetM M dM a * v b * v c - dDetM M dM b * v a * v c)) ∧
    (polyT M dM = 0 ↔ ∃ c : ℝ, dDetM M dM = c • v) := by
  sorry

/-- Vacuity: `Q = 1, m₁ = -1, m₂ = -2` is MA §8.2's explicit rank-2 example. -/
example : (1 : Mat3).transpose * 1 = 1 ∧ (-1 : ℝ) ≠ 0 ∧ (-2 : ℝ) ≠ 0 := by
  simp

end KS.Challenge
