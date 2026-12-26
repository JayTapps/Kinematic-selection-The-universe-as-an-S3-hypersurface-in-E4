import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Challenge `T1-MB-Thm32`: MB Theorem 3.2 (pointwise core) & Corollary 3.3(2) (Jung bound)

Canon, MB §3.1, Lemma 3.1 & Theorem 3.2: "At a point `p` farthest from `o` at distance `R > 0`,
`K_p ≥ (1/R) g_p` as quadratic forms. Every principal curvature at `p` is at least `1/R`, and
`det K(p) ≥ R⁻³`. Hence `det 𝕄(p) = (det K(p))² ≥ R⁻⁶ > 0`, with equality on the round sphere
of radius `R` (`K = (1/R) I`)."
Corollary 3.3(2): "With `0 < R ≤ d √(2/5)` (Jung's theorem in `ℝ⁴`), `R⁻⁶ ≥ 125 / (8 d⁶)`."
-/

namespace KS.Challenge

open KS.Defs

/-- Theorem 3.2 pointwise core: if `K = Q diag(k₁, k₂, k₃) Qᵀ` (`Qᵀ Q = 1`) satisfies
`K ≥ (1/R) I` as quadratic forms (`R > 0`), then `k_i ≥ R⁻¹`, `det K ≥ R⁻³`, and
`det(adj K) ≥ R⁻⁶ > 0`. -/
theorem mb_theorem32_farthest_point_core (Q : MBMat3) (k₁ k₂ k₃ R : ℝ)
    (hR : 0 < R) (hQ : Q.transpose * Q = 1)
    (hquad : ∀ v : Fin 3 → ℝ,
      R⁻¹ * (∑ i : Fin 3, v i ^ 2) ≤
        ∑ i : Fin 3, ∑ j : Fin 3,
          v i * (Q * Matrix.diagonal ![k₁, k₂, k₃] * Q.transpose) i j * v j) :
    let K := Q * Matrix.diagonal ![k₁, k₂, k₃] * Q.transpose
    R⁻¹ ≤ k₁ ∧ R⁻¹ ≤ k₂ ∧ R⁻¹ ≤ k₃ ∧
      (R ^ 3)⁻¹ ≤ K.det ∧ (R ^ 6)⁻¹ ≤ K.adjugate.det ∧ 0 < K.adjugate.det := by
  sorry

/-- Theorem 3.2 equality case: on `K = R⁻¹ • 1` (`R > 0`), `det(adj K) = (R ^ 6)⁻¹`. -/
theorem mb_theorem32_sphere_equality (R : ℝ) (hR : 0 < R) :
    (R⁻¹ • (1 : MBMat3)).adjugate.det = (R ^ 6)⁻¹ := by
  sorry

/-- Corollary 3.3(2) Jung bound: `0 < R ≤ d √(2/5)` (`d > 0`) implies `125 / (8 d⁶) ≤ (R ^ 6)⁻¹`. -/
theorem mb_cor33_jung_bound (R d : ℝ) (hR : 0 < R) (hd : 0 < d)
    (hjung : R ≤ d * Real.sqrt (2 / 5)) :
    125 / (8 * d ^ 6) ≤ (R ^ 6)⁻¹ := by
  sorry

/-- Vacuity: `Q = 1`, `k = (1, 2, 3)`, `R = 1` satisfies every hypothesis of Theorem 3.2's core. -/
example :
    (0 : ℝ) < 1 ∧ (1 : MBMat3).transpose * (1 : MBMat3) = 1 ∧
    (∀ v : Fin 3 → ℝ,
      (1 : ℝ)⁻¹ * (∑ i : Fin 3, v i ^ 2) ≤
        ∑ i : Fin 3, ∑ j : Fin 3,
          v i * ((1 : MBMat3) * Matrix.diagonal ![(1 : ℝ), 2, 3] * (1 : MBMat3).transpose) i j * v j) := by
  refine ⟨by norm_num, by simp, ?_⟩
  intro v
  simp [Matrix.transpose_one, Matrix.one_mul, Matrix.mul_one, Fin.sum_univ_three,
    Matrix.diagonal_apply]
  nlinarith [sq_nonneg (v 0), sq_nonneg (v 1), sq_nonneg (v 2)]

end KS.Challenge
