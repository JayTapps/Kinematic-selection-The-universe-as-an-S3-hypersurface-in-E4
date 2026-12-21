import Mathlib

/-!
# Challenge `T1-MA-ThmA5Sig`: MA Theorem A(5), indefinite signature `(+,-,-)`

Canon, MA §3, Theorem A(5): "If det 𝕄 > 0 and 𝕄 is indefinite, then 𝕄 has signature (+,-,-), and K̃ has
exactly one principal value of sign opposite to the other two."

This completes `Challenge/MATheoremA5.lean` (C-07), whose docstring noted: "The signature statement of
Theorem A(5), (+,-,-) in the indefinite case, is the next challenge."

Pointwise form: any real symmetric `3×3` matrix `M` with `det M > 0` and `¬ M.PosDef` diagonalises in an
orthonormal frame `Q` (`Qᵀ Q = 1`) as `diag(m₁, m₂, m₃)` with `m₁ > 0, m₂ < 0, m₃ < 0`; and its Gauss
solution `K̃ = √(det M) • M⁻¹` diagonalises in the same frame as `diag(k₁, k₂, k₃)` with `k₁ > 0, k₂ < 0,
k₃ < 0` (exactly one principal value of sign opposite to the other two).

Plan for the prover: diagonalise `M` via `Matrix.IsHermitian.spectral_theorem` into an orthonormal eigenbasis
with eigenvalues `(a, b, c)`. Since `det M = a * b * c > 0`, none vanishes and either all three are positive
(contradicting `¬ M.PosDef`) or exactly one is positive and two are negative; permute the columns of `Q` so
`m₁ > 0, m₂ < 0, m₃ < 0`. For `K̃ = √(det M) • M⁻¹`, its eigenvalues in the same frame are `√(m₁ m₂ m₃) / m_i`,
which share the signs of `m_i`.
-/

namespace KS.Challenge

/-- Theorem A(5), indefinite signature: if `M` is symmetric with `det M > 0` and not positive definite,
then `M` has signature `(+,-,-)` in an orthonormal eigenframe. -/
theorem ma_indefinite_signature_M (M : Matrix (Fin 3) (Fin 3) ℝ)
    (hMs : M.IsHermitian) (hdet : 0 < M.det) (hnot : ¬ M.PosDef) :
    ∃ (Q : Matrix (Fin 3) (Fin 3) ℝ) (m₁ m₂ m₃ : ℝ),
      Q.transpose * Q = 1 ∧ 0 < m₁ ∧ m₂ < 0 ∧ m₃ < 0 ∧
      M = Q * Matrix.diagonal ![m₁, m₂, m₃] * Q.transpose := by
  sorry

/-- Theorem A(5), indefinite `K̃`: under the same hypotheses, `K̃ = √(det M) • M⁻¹` has exactly one
principal curvature of sign opposite to the other two (signature `(+,-,-)`). -/
theorem ma_indefinite_signature_Ktilde (M : Matrix (Fin 3) (Fin 3) ℝ)
    (hMs : M.IsHermitian) (hdet : 0 < M.det) (hnot : ¬ M.PosDef) :
    ∃ (Q : Matrix (Fin 3) (Fin 3) ℝ) (k₁ k₂ k₃ : ℝ),
      Q.transpose * Q = 1 ∧ 0 < k₁ ∧ k₂ < 0 ∧ k₃ < 0 ∧
      (Real.sqrt M.det • M⁻¹) = Q * Matrix.diagonal ![k₁, k₂, k₃] * Q.transpose := by
  sorry

/-- Vacuity (Example 3.3, Flamm): `M = diag(2, -1, -1)` is symmetric, has `det M = 2 > 0`,
and is not positive definite. -/
example :
    (Matrix.diagonal ![2, -1, -1] : Matrix (Fin 3) (Fin 3) ℝ).IsHermitian ∧
    0 < (Matrix.diagonal ![2, -1, -1] : Matrix (Fin 3) (Fin 3) ℝ).det ∧
    ¬ (Matrix.diagonal ![2, -1, -1] : Matrix (Fin 3) (Fin 3) ℝ).PosDef := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp
  · norm_num [Matrix.det_diagonal, Fin.prod_univ_three]
  · intro hpd
    have h := hpd.2 (x := Finsupp.single (1 : Fin 3) (1 : ℝ)) (by simp)
    norm_num [Finsupp.sum_single_index] at h

end KS.Challenge
