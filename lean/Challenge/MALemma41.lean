import KS.Defs.MA
import Mathlib.Algebra.Order.Star.Real
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Challenge `T3-MA-Lem41`: MA Lemma 4.1, the three factors of the principal symbol

Canon, MA §4.1, Lemma 4.1:
1. `σ₂(D 𝕄)(ξ) h = -(1/2) adj₂(P h P)`. It vanishes on `{ξ ⊙ v}` and maps `Sym²(ξ^⊥)` bijectively to itself.
2. For every symmetric `K`, `D adj_K(X) = K X + X K - σ₁ X - (tr X) K + (σ₁ tr X - tr(K X)) g`,
   and `D adj_K(ξ ⊗ ξ) = adj₂(Q_ξ)`.
3. On symmetric `L`, `ξ ∧ L = 0` iff `L ∈ span {ξ ⊗ ξ}`.

Plan for the prover:
- (1) Unfold `sigma2DM`, `sigma2Ric`, `sigma2Scalar`, `adj2`, `projPerp` with `dotProduct ξ ξ = 1`; direct
  entrywise algebra (`fin_cases`, `ring`) gives `σ₂(D 𝕄)(ξ) h = -(1/2) adj₂(P h P)` and `adj₂(adj₂ Y) = Y`
  on `{Y | Yᵀ = Y ∧ Y ξ = 0}`.
- (2) Entrywise derivative of `t ↦ adjugate (K + t • X)` at `t = 0` (`Matrix.adjugate_fin_three`, `HasDerivAt`)
  matches `dAdjPoly K X`; at `X = outer3 ξ ξ` with `dotProduct ξ ξ = 1`, direct computation gives `adj2 ξ (compQ K ξ)`.
- (3) Contract `ξ a * L b c - ξ b * L a c = 0` with `ξ a` (`∑ a, ξ a * ...`) using `dotProduct ξ ξ = 1`
  to get `L b c = ξ b * w c`, then symmetry of `L` forces `w = c₀ • ξ`.
-/

namespace KS.Challenge

open KS.Defs

/-- Lemma 4.1(1a): for unit `ξ` and symmetric `h`, `σ₂(D 𝕄)(ξ) h = -(1/2) adj₂(P h P)`. -/
theorem ma_lemma41_sigma2DM (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) (h : Mat3) (hh : h.transpose = h) :
    sigma2DM ξ h = -(1 / 2 : ℝ) • adj2 ξ (projPerp ξ * h * projPerp ξ) := by
  sorry

/-- Lemma 4.1(1b): `σ₂(D 𝕄)(ξ)` vanishes on `{ξ ⊙ v}`. -/
theorem ma_lemma41_sigma2DM_gauge (ξ v : Vec3) (hξ : dotProduct ξ ξ = 1) :
    sigma2DM ξ (symProd ξ v) = 0 := by
  sorry

/-- Lemma 4.1(1c): `adj₂` is an involution on symmetric matrices supported on `ξ^⊥`,
so `σ₂(D 𝕄)(ξ)` maps `Sym²(ξ^⊥)` bijectively onto itself. -/
theorem ma_lemma41_adj2_involutive (ξ : Vec3) (hξ : dotProduct ξ ξ = 1)
    (Y : Mat3) (hYs : Y.transpose = Y) (hY : Y.mulVec ξ = 0) :
    adj2 ξ (adj2 ξ Y) = Y := by
  sorry

/-- Lemma 4.1(2a): for every symmetric `K` and every `X`, the polynomial formula `dAdjPoly K X`
is the entrywise derivative of `t ↦ adj(K + t X)` at `t = 0`. -/
theorem ma_lemma41_dAdjPoly (K X : Mat3) (hK : K.transpose = K) (i j : Fin 3) :
    HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j) (dAdjPoly K X i j) 0 := by
  sorry

/-- Lemma 4.1(2b): for every symmetric `K` and unit `ξ`, `D adj_K(ξ ⊗ ξ) = adj₂(Q_ξ)`. -/
theorem ma_lemma41_dAdj_outer (K : Mat3) (hK : K.transpose = K) (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    dAdjPoly K (outer3 ξ ξ) = adj2 ξ (compQ K ξ) := by
  sorry

/-- Lemma 4.1(3): for `ξ ≠ 0` and symmetric `L`, `ξ ∧ L = 0` iff `L ∈ span{ξ ⊗ ξ}`. -/
theorem ma_lemma41_codSymbol_ker (ξ : Vec3) (hξ : ξ ≠ 0) (L : Mat3) (hLs : L.transpose = L) :
    codSymbol ξ L = 0 ↔ ∃ c : ℝ, L = c • outer3 ξ ξ := by
  sorry

/-- Vacuity: `ξ = e₁` is a unit vector, and `K = 1` is symmetric. -/
example : dotProduct (![1, 0, 0] : Vec3) ![1, 0, 0] = 1 ∧ (1 : Mat3).transpose = 1 := by
  simp [dotProduct, Fin.sum_univ_three]

end KS.Challenge
