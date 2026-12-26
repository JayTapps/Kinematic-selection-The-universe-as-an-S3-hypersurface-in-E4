import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-HomogTable`: MB Corollary 4.6, Table 1, and Remark 4.12 (`S³`, `SL̃₂`, `Nil`, `Ẽ(2)`, `E(1,1)`)

Canon, MB §4.2–§4.4:
- Corollary 4.6 (unimodular frame): in a Milnor frame `[e_j, e_k] = λ_i e_i`, `Ric` is diagonal
  with entries `2 μ_j μ_k` and `𝕄` is diagonal with entries `m_i = μ_i λ_i - μ_j μ_k`, where
  `μ_i = (1/2)(λ₁ + λ₂ + λ₃) - λ_i`. If `m₁ = m₂ = 0` then `m₃ = 0` (flat).
- Table 1 (§4.3):
  - `S³`, Milnor `(1, 1, 1)`: `𝕄 = (1/4) I`, `det 𝕄 = 1/64`.
  - `SL̃₂(ℝ)`, Milnor `(1, 1, -1)`: `𝕄 = diag(1/4, 1/4, -7/4)`, `det 𝕄 = -7/64`.
  - `Nil`, Milnor `(1, 0, 0)`: `𝕄 = diag(-3/4, 1/4, 1/4)`, `det 𝕄 = -3/64`.
- Remark 4.12 (`Ẽ(2)` and `E(1,1)`): for `λ = (λ₁, λ₂, 0)`,
  `R = -(λ₁ - λ₂)² / 2` and `det 𝕄 = -(λ₁ - λ₂)⁴ (3 λ₁ + λ₂) (λ₁ + 3 λ₂) / 64`.
  Hence on `Ẽ(2)` (`λ₁, λ₂ > 0`), `λ₁ ≠ λ₂` forces `det 𝕄 < 0`; on `E(1,1)` (`λ₁ > 0 > λ₂`),
  `det 𝕄 > 0` iff `-3 λ₁ < λ₂ ∧ λ₂ < -λ₁ / 3`.
-/

namespace KS.Challenge

open KS.Defs

/-- Milnor's closed-form Ricci and `𝕄 = -G` formulas match the Koszul connection directly. -/
theorem mb_milnor_ric_and_M (l₁ l₂ l₃ : ℝ) :
    let lam : Fin 3 → ℝ := ![l₁, l₂, l₃]
    let μ₁ := milnorMu lam 0
    let μ₂ := milnorMu lam 1
    let μ₃ := milnorMu lam 2
    milnorRic lam = Matrix.diagonal ![2 * μ₂ * μ₃, 2 * μ₃ * μ₁, 2 * μ₁ * μ₂] ∧
    milnorM lam = Matrix.diagonal ![μ₁ * l₁ - μ₂ * μ₃, μ₂ * l₂ - μ₃ * μ₁, μ₃ * l₃ - μ₁ * μ₂] := by
  sorry

/-- MB Table 1: `S³` `(1,1,1)`, `SL̃₂(ℝ)` `(1,1,-1)`, and `Nil` `(1,0,0)` determinants and `𝕄`. -/
theorem mb_thurston_table_rows :
    milnorM ![1, 1, 1] = ((1 / 4 : ℝ)) • (1 : MBMat3) ∧
    (milnorM ![1, 1, 1]).det = 1 / 64 ∧
    milnorM ![1, 1, -1] = Matrix.diagonal ![(1 / 4 : ℝ), 1 / 4, -7 / 4] ∧
    (milnorM ![1, 1, -1]).det = -7 / 64 ∧
    milnorM ![1, 0, 0] = Matrix.diagonal ![(-3 / 4 : ℝ), 1 / 4, 1 / 4] ∧
    (milnorM ![1, 0, 0]).det = -3 / 64 := by
  sorry

/-- MB Remark 4.12 (`Ẽ(2)` and `E(1,1)`): closed forms for `R` and `det 𝕄` on `(λ₁, λ₂, 0)`,
and exact sign characterizations on `Ẽ(2)` and `E(1,1)`. -/
theorem mb_e2_and_e11_closed_forms (l₁ l₂ : ℝ) :
    (milnorRic ![l₁, l₂, 0]).trace = -(l₁ - l₂) ^ 2 / 2 ∧
    (milnorM ![l₁, l₂, 0]).det =
      -(l₁ - l₂) ^ 4 * (3 * l₁ + l₂) * (l₁ + 3 * l₂) / 64 ∧
    (0 < l₁ → 0 < l₂ → l₁ ≠ l₂ → (milnorM ![l₁, l₂, 0]).det < 0) ∧
    (0 < l₁ → l₂ < 0 →
      (0 < (milnorM ![l₁, l₂, 0]).det ↔ -3 * l₁ < l₂ ∧ l₂ < -l₁ / 3)) := by
  sorry

/-- MB Corollary 4.6 (unimodular rank-one exclusion): if two eigenvalues of `𝕄` vanish
(`m₁ = m₂ = 0`), then the third vanishes too (`m₃ = 0`), so the metric is flat. -/
theorem mb_cor46_unimodular_rank_le_one (l₁ l₂ l₃ : ℝ)
    (hm1 : milnorM ![l₁, l₂, l₃] 0 0 = 0)
    (hm2 : milnorM ![l₁, l₂, l₃] 1 1 = 0) :
    milnorM ![l₁, l₂, l₃] 2 2 = 0 := by
  sorry

/-- Vacuity: `(1, 1, 0)` meets `λ₁, λ₂ > 0`; `(1, -1, 0)` meets `0 < λ₁`, `λ₂ < 0`, and
`-3 λ₁ < λ₂ < -λ₁/3`; `(0, 0, 0)` satisfies `m₁ = m₂ = 0`. -/
example :
    (0 : ℝ) < 1 ∧ (-1 : ℝ) < 0 ∧ -3 * (1 : ℝ) < -1 ∧ (-1 : ℝ) < -(1 : ℝ) / 3 ∧
    milnorM ![0, 0, 0] 0 0 = 0 ∧ milnorM ![0, 0, 0] 1 1 = 0 := by
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, ?_, ?_⟩ <;>
    (rw [milnorM_eq_diag]; simp [milnorMu])

end KS.Challenge
