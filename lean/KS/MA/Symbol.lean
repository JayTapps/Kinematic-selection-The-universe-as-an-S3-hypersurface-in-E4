/-!
# Proof Sketch: MA §4.1 — Principal Symbol (`Lemma 4.1`, `Theorem B`, `Corollary 4.2`)

Targets:
- `Challenge/MALemma41.lean` (`ma_lemma41_sigma2DM`, `ma_lemma41_sigma2DM_gauge`,
  `ma_lemma41_adj2_involutive`, `ma_lemma41_dAdjPoly`, `ma_lemma41_dAdj_outer`,
  `ma_lemma41_codSymbol_ker`);
- `Challenge/MATheoremB.lean` (`ma_theoremB_rank`, `ma_theoremB_ker`,
  `ma_theoremB_TT_injective_iff`, `ma_theoremB_umbilic_iff`);
- `Challenge/MACor42.lean` (`ma_cor42_ker_immersions`, `ma_cor42_sliceS`,
  `ma_cor42_TT_compl_iff`, `ma_cor42_TT_char_iff`, `ma_cor42_convex_TT_admissible`).

## Proof plan (following MA §4.1)

1. **Lemma 4.1 (`MALemma41`):**
   - `(1a)` Expand `sigma2DM`, `sigma2Ric`, `sigma2Scalar`, `adj2`, `projPerp` entrywise (`ext i j`,
     `fin_cases i <;> fin_cases j`), use `hh : h.transpose = h` and `hξ : dotProduct ξ ξ = 1`, close by `ring`.
   - `(1b)` Substitute `h = symProd ξ v` into `(1a)`: `projPerp ξ * symProd ξ v * projPerp ξ = 0`
     since `(projPerp ξ).mulVec ξ = 0`.
   - `(1c)` For `Y` symmetric with `Y ξ = 0`, `(adj2 ξ Y).trace = Y.trace * (projPerp ξ).trace - Y.trace
     = 2 * Y.trace - Y.trace = Y.trace` (as `(projPerp ξ).trace = 3 - ‖ξ‖² = 2`), so
     `adj2 ξ (adj2 ξ Y) = Y.trace • projPerp ξ - (Y.trace • projPerp ξ - Y) = Y`.
   - `(2a)` Apply `Matrix.adjugate_fin_three` to `(K + t • X).adjugate i j` (quadratic polynomial in `t`),
     differentiate at `t = 0` via `hasDerivAt_id`, `HasDerivAt.mul`, `HasDerivAt.add`, `HasDerivAt.sub`,
     and match with `dAdjPoly K X i j` using `hK : K.transpose = K` and `ring`.
   - `(2b)` Direct entrywise identity (`ext i j; fin_cases i <;> fin_cases j`) using `hK` and `hξ`.
   - `(3)` Forward: contract `ξ a * L b c - ξ b * L a c = 0` with `ξ a`, sum over `a`, divide by
     `dotProduct ξ ξ > 0` (`dotProduct_self_pos_of_ne_zero`) to get `L b c = ξ b * w c`; symmetry
     `L b c = L c b` forces `w = c₀ • ξ`. Backward: immediate by `mul_comm` / `sub_self`.

2. **Theorem B (`MATheoremB`):**
   - First prove the algebraic inverse lemma: for invertible `K` (`K.det ≠ 0`),
     `dAdjInv K (dAdjPoly K X) = X` and `dAdjPoly K (dAdjInv K Y) = Y` (via `Matrix.det_fin_three`,
     `field_simp`, `ring`, or Cayley–Hamilton).
   - `(1b)` Using Lemma 4.1(1)-(3) and the inverse lemma: `h ∈ ker (symbolFLin K ξ)` iff
     `dAdjInv K (sigma2DM ξ h) = c • outer3 ξ ξ` iff `sigma2DM ξ h = c • adj2 ξ (compQ K ξ)` iff
     `projPerp ξ * h * projPerp ξ = (-2 * c) • compQ K ξ` iff `h = symProd ξ v + c' • compQ K ξ`.
     Show `compQ K ξ ≠ 0` (else `rank K ≤ 2`, contradicting `K.det ≠ 0`), proving disjointness from
     `gaugeSubspace ξ` (dimension 3) and `finrank (ker) = 3 + 1 = 4`.
   - `(1a)` Rank–nullity (`LinearMap.finrank_range_add_finrank_ker`) on `finrank sym3Submodule = 6`
     gives `finrank (range) = 6 - 4 = 2`.
   - `(2)` Intersect `ker (symbolFLin K ξ)` with `TTAt ξ`: `h ξ = 0` kills `symProd ξ v`, leaving
     `h = c • compQ K ξ`, which has trace `c * (compQ K ξ).trace = c * dotProduct ξ ((firstNewton K).mulVec ξ)`.
   - `(3)` For any orthonormal `u, w`, choose unit `ξ = u × w` (cross product in `ℝ³`) perpendicular to
     both; `compQ K ξ = c • projPerp ξ` yields `uᵀ K u = wᵀ K w` and `uᵀ K w = 0`, forcing `K = c₀ • 1`.

3. **Corollary 4.2 (`MACor42`):**
   - `(1)` Identity `K - compQ K ξ = symProd ξ (2 • K.mulVec ξ - (dotProduct ξ (K.mulVec ξ)) • ξ)`
     shows `gaugeSubspace ξ ⊔ span{compQ K ξ} = gaugeSubspace ξ ⊔ span{K}`; disjointness because
     `K.det ≠ 0` while every `symProd ξ v` has `det = 0`.
   - `(2)` For `h ∈ sliceS K ξ ∩ ker`, `h ξ = 0` forces `h = c • compQ K ξ`, then
     `0 = (h * compQ K ξ).trace = c * ∑ i j, (compQ K ξ i j)^2` forces `c = 0` (`compQ K ξ ≠ 0`).
     Compute `finrank (sliceS K ξ) = 2` and conclude `IsCompl` via `Submodule.isCompl_iff_disjoint_and_finrank_add_eq`.
   - `(3)` `(3a)` follows from Theorem B(2) and `finrank (TTAt ξ) = 2`. `(3b)` expands
     `ξᵀ T₁ ξ = (k₂ + k₃) ξ₀² + (k₁ + k₃) ξ₁² + (k₁ + k₂) ξ₂²` with `k₁ + k₂ ≤ k₁ + k₃ ≤ k₂ + k₃`.
     `(3c)` diagonalises `K` via `Matrix.IsHermitian.spectral_theorem` (`PosDef` gives `k_i > 0`,
     hence `k_i + k_j > 0`).
-/

namespace KS.MA.Symbol

end KS.MA.Symbol
