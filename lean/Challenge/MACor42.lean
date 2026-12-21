import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Cor42`: MA Corollary 4.2, immersion kernel and slices `S_ξ`, `TT_ξ`

Canon, MA §4.1, Corollary 4.2: "Let `g ∈ 𝒰`, `K = K̃(g)(p)` and `ξ ≠ 0`.
1. `ker σ(ξ) = {ξ ⊙ v} ⊕ span{K}`.
2. `σ(ξ)` is injective on every complement of its kernel. The space `S_ξ = {h : h ξ = 0, ⟨h, Q_ξ⟩ = 0}`
   is one, at every `ξ`. When `h ξ = 0`, `⟨h, K⟩ = ⟨h, Q_ξ⟩`. At an umbilic point it is `TT_ξ`.
3. `TT_ξ` is a complement iff `ξᵀ T₁ ξ ≠ 0` (Theorem B(2)). `g` is TT-admissible at `p` iff `T₁` is
   definite at `p`. With principal values `k₁ ≤ k₂ ≤ k₃`:
   - a TT-characteristic covector exists iff `k₁ + k₂ ≤ 0 ≤ k₂ + k₃`;
   - the convex branch is TT-admissible everywhere;
   - on the indefinite branch, TT-admissibility holds iff `k₁ + k₂` and `k₂ + k₃` have the same sign."

Plan for the prover:
- (1) Show `K - compQ K ξ = symProd ξ w` with `w = 2 • K.mulVec ξ - (dotProduct ξ (K.mulVec ξ)) • ξ`,
  then invoke Theorem B(1); directness follows because `det K ≠ 0` whereas `symProd ξ v` has rank ≤ 2.
- (2) For `h ∈ S_ξ ∩ ker σ(ξ)`, `h ξ = 0` forces `h = c • Q_ξ`, then `0 = tr(h Q_ξ) = c * tr(Q_ξ²)`
  and `Q_ξ ≠ 0` gives `c = 0`; dimension count `2 + 4 = 6` gives complementarity.
- (3) Diagonalise `K` (`Matrix.IsHermitian.spectral_theorem`); the eigenvalues of `T₁ = (tr K) I - K`
  are `k₂ + k₃, k₁ + k₃, k₁ + k₂`, ordered `k₁ + k₂ ≤ k₁ + k₃ ≤ k₂ + k₃` when `k₁ ≤ k₂ ≤ k₃`.
-/

namespace KS.Challenge

open KS.Defs

/-- Corollary 4.2(1): `ker σ(ξ) = {ξ ⊙ v} ⊕ span{K}` (direct sum). -/
theorem ma_cor42_ker_immersions (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    LinearMap.ker (symbolFLin K ξ) =
      gaugeSubspace ξ ⊔ Submodule.span ℝ {⟨K, hKs⟩} ∧
    Disjoint (gaugeSubspace ξ) (Submodule.span ℝ {⟨K, hKs⟩}) := by
  sorry

/-- Corollary 4.2(2): `S_ξ` is a complement to `ker σ(ξ)` at every unit `ξ`,
and `⟨h, K⟩ = ⟨h, Q_ξ⟩` whenever `h ξ = 0`. -/
theorem ma_cor42_sliceS (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    IsCompl (sliceS K ξ) (LinearMap.ker (symbolFLin K ξ)) ∧
    (∀ h : Mat3, h.transpose = h → h.mulVec ξ = 0 → (h * K).trace = (h * compQ K ξ).trace) := by
  sorry

/-- Corollary 4.2(3a): `TT_ξ` is a complement to `ker σ(ξ)` iff `ξᵀ T₁ ξ ≠ 0`. -/
theorem ma_cor42_TT_compl_iff (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    IsCompl (TTAt ξ) (LinearMap.ker (symbolFLin K ξ)) ↔
      dotProduct ξ ((firstNewton K).mulVec ξ) ≠ 0 := by
  sorry

/-- Corollary 4.2(3b): for ordered principal curvatures `k₁ ≤ k₂ ≤ k₃` (`K = diag(k₁, k₂, k₃)`),
a nonzero TT-characteristic covector exists iff `k₁ + k₂ ≤ 0 ∧ 0 ≤ k₂ + k₃`. -/
theorem ma_cor42_TT_char_iff (k₁ k₂ k₃ : ℝ) (h12 : k₁ ≤ k₂) (h23 : k₂ ≤ k₃) :
    (∃ ξ : Vec3, ξ ≠ 0 ∧ dotProduct ξ ((firstNewton (Matrix.diagonal ![k₁, k₂, k₃])).mulVec ξ) = 0) ↔
      (k₁ + k₂ ≤ 0 ∧ 0 ≤ k₂ + k₃) := by
  sorry

/-- Corollary 4.2(3c): on the convex branch (`K` definite, `K.PosDef ∨ (-K).PosDef`),
`T₁` is definite so no TT-characteristic covector exists. -/
theorem ma_cor42_convex_TT_admissible (K : Mat3) (hK : K.PosDef ∨ (-K).PosDef) :
    (firstNewton K).PosDef ∨ (-(firstNewton K)).PosDef := by
  sorry

/-- Vacuity: `K = diag(2, 2, -1)` is invertible and `T₁ = diag(1, 1, 4)` is positive definite. -/
example : (Matrix.diagonal ![2, 2, -1] : Mat3).det ≠ 0 := by
  norm_num [Matrix.det_diagonal, Fin.prod_univ_three]

end KS.Challenge
