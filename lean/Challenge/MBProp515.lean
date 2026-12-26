import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Challenge `T1-MB-Prop515`: MB Proposition 5.15, double eigenvalue of `L`

Canon, MB §5.6, Proposition 5.15: "`S_f` has the eigenvectors of `L_f`, with eigenvalues
`μ_i = (1/2)(λ_i λ_j + λ_i λ_k - λ_j λ_k)` for `{i, j, k} = {1, 2, 3}`, so
`μ_i - μ_j = λ_k (λ_i - λ_j)`. Where `L_f` has a double eigenvalue `ψ`,
`S_f = ψ L_f - (1/2) ψ² γ`."

Pointwise algebraic form in an orthonormal frame:
1. For a diagonal matrix `L = diag(λ₁, λ₂, λ₃)`, `symMatS L` is diagonal with entries
   `((1/2)(λ₁ λ₂ + λ₁ λ₃ - λ₂ λ₃), (1/2)(λ₂ λ₁ + λ₂ λ₃ - λ₁ λ₃), (1/2)(λ₃ λ₁ + λ₃ λ₂ - λ₁ λ₂))`,
   and the difference of eigenvalues satisfies `μ₁ - μ₂ = λ₃ (λ₁ - λ₂)`.
2. For any symmetric matrix `L = Q * diag(ψ, ψ, λ) * Qᵀ` with an orthonormal eigenframe
   `Qᵀ * Q = 1` (double eigenvalue `ψ`), `symMatS L = ψ • L - ((1/2) * ψ²) • 1`.
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 5.15(1): eigenvalues of `S(L) = -adj L + (1/2) σ₂(L) I` on a diagonal matrix. -/
theorem mb_prop515_diagonal_eigenvalues (l₁ l₂ l₃ : ℝ) :
    symMatS (Matrix.diagonal ![l₁, l₂, l₃]) =
      Matrix.diagonal ![
        (1 / 2 : ℝ) * (l₁ * l₂ + l₁ * l₃ - l₂ * l₃),
        (1 / 2 : ℝ) * (l₂ * l₁ + l₂ * l₃ - l₁ * l₃),
        (1 / 2 : ℝ) * (l₃ * l₁ + l₃ * l₂ - l₁ * l₂)] ∧
    (1 / 2 : ℝ) * (l₁ * l₂ + l₁ * l₃ - l₂ * l₃) -
      (1 / 2 : ℝ) * (l₂ * l₁ + l₂ * l₃ - l₁ * l₃) = l₃ * (l₁ - l₂) := by
  sorry

/-- Proposition 5.15(2): a double eigenvalue `ψ` of `L` in any orthonormal eigenframe
`Qᵀ * Q = 1` gives `S(L) = ψ L - (1/2) ψ² I`. -/
theorem mb_prop515_double_eigenvalue (Q : MBMat3) (ψ mu : ℝ) (hQ : Q.transpose * Q = 1) :
    let L := Q * Matrix.diagonal ![ψ, ψ, mu] * Q.transpose
    symMatS L = ψ • L - ((1 / 2 : ℝ) * ψ ^ 2) • (1 : MBMat3) := by
  sorry

/-- Vacuity: `Q = 1` satisfies `Qᵀ * Q = 1`, and `ψ = 2, λ = 5` is a concrete non-scalar instance. -/
example : (1 : MBMat3).transpose * (1 : MBMat3) = 1 := by
  simp

end KS.Challenge
