import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-ThmB`: MA Theorem B, the principal symbol

Canon, MA §4.1, Theorem B: "Let `g ∈ 𝒰`, `p ∈ Σ`, `K = K̃(g)(p)` and `ξ ≠ 0`.
1. `σ(ξ)` has rank exactly 2, and `ker σ(ξ) = {ξ ⊙ v : v ∈ T*_p} ⊕ span{Q_ξ}`, a space of dimension 4.
2. Let `T₁ = σ₁ g - K` be the first Newton tensor. On `TT_ξ = {h : h ξ = 0, tr h = 0}`,
   `σ(ξ)` is injective iff `ξᵀ T₁ ξ ≠ 0`.
3. `Q_ξ` is a multiple of `P` iff `K|_{ξ^⊥}` is a multiple of the identity. This holds for every `ξ`
   iff `K ∝ g`."

Plan for the prover:
- (1) Use Lemma 4.1(1)-(3) and invertibility of `dAdjPoly K` when `det K ≠ 0`: `symbolF K ξ h = 0` iff
  `dAdjInv K (sigma2DM ξ h) = c • outer3 ξ ξ` iff `sigma2DM ξ h = c • adj2 ξ (compQ K ξ)` iff
  `projPerp ξ * h * projPerp ξ = c' • compQ K ξ`; split `h = P h P + ξ ⊙ v`, show `compQ K ξ ≠ 0`
  (else `rank K ≤ 2`, contradicting `det K ≠ 0`), and compute `finrank (range) = 2`, `finrank (ker) = 4`.
- (2) On `TT_ξ`, `h ξ = 0` kills `ξ ⊙ v` leaving `h = c • Q_ξ`, which is trace-free iff
  `c * (compQ K ξ).trace = 0`; check `(compQ K ξ).trace = ξᵀ T₁ ξ` for unit `ξ`.
- (3) For every orthonormal pair `u, w`, choose unit `ξ ⊥ u, w`; `compQ K ξ = c • projPerp ξ` yields
  `uᵀ K u = wᵀ K w` and `uᵀ K w = 0`, forcing `K = c₀ • 1`.
-/

namespace KS.Challenge

open KS.Defs

/-- Theorem B(1a): for symmetric invertible `K` and unit `ξ`, `σ(ξ)` has rank `2`. -/
theorem ma_theoremB_rank (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    Module.finrank ℝ (LinearMap.range (symbolFLin K ξ)) = 2 := by
  sorry

/-- Theorem B(1b): `ker σ(ξ) = {ξ ⊙ v} ⊔ span{Q_ξ}` (a direct sum of dimension `4`). -/
theorem ma_theoremB_ker (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    LinearMap.ker (symbolFLin K ξ) =
      gaugeSubspace ξ ⊔ Submodule.span ℝ {⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩} ∧
    Disjoint (gaugeSubspace ξ) (Submodule.span ℝ {⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩}) ∧
    Module.finrank ℝ (LinearMap.ker (symbolFLin K ξ)) = 4 := by
  sorry

/-- Theorem B(2): on `TT_ξ`, `σ(ξ)` is injective iff `ξᵀ T₁ ξ ≠ 0`. -/
theorem ma_theoremB_TT_injective_iff (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    LinearMap.ker ((symbolFLin K ξ).domRestrict (TTAt ξ)) = ⊥ ↔
      dotProduct ξ ((firstNewton K).mulVec ξ) ≠ 0 := by
  sorry

/-- Theorem B(3): `Q_ξ` is a multiple of `P` for every unit `ξ` iff `K` is a scalar multiple of `I`. -/
theorem ma_theoremB_umbilic_iff (K : Mat3) (hKs : K.transpose = K) :
    (∀ ξ : Vec3, dotProduct ξ ξ = 1 → ∃ c : ℝ, compQ K ξ = c • projPerp ξ) ↔
      ∃ c : ℝ, K = c • (1 : Mat3) := by
  sorry

/-- Vacuity: `K = I` is symmetric and invertible, `ξ = e₁` is unit. -/
example : (1 : Mat3).transpose = 1 ∧ (1 : Mat3).det ≠ 0 ∧ dotProduct (![1, 0, 0] : Vec3) ![1, 0, 0] = 1 := by
  simp [dotProduct, Fin.sum_univ_three]

end KS.Challenge
