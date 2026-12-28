import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Data.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Proved MA Theorem A(5): Indefinite Signature `(+,-,-)` (`KS.MA.TheoremA5Sig`)

Targets: `Challenge/MATheoremA5Sig.lean` (`T1-MA-ThmA5Sig`: `ma_indefinite_signature_M`,
`ma_indefinite_signature_Ktilde`).
-/

namespace KS.Challenge

/-! ## Permutation helpers for `3×3` orthogonal conjugation -/

private def swap01 : Matrix (Fin 3) (Fin 3) ℝ :=
  !![0, 1, 0; 1, 0, 0; 0, 0, 1]

private def swap02 : Matrix (Fin 3) (Fin 3) ℝ :=
  !![0, 0, 1; 0, 1, 0; 1, 0, 0]

private lemma swap01_orth : swap01.transpose * swap01 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [swap01, Matrix.mul_apply, Fin.sum_univ_three]

private lemma swap02_orth : swap02.transpose * swap02 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [swap02, Matrix.mul_apply, Fin.sum_univ_three]

private lemma swap01_conj_diag (a b c : ℝ) :
    swap01 * Matrix.diagonal ![b, a, c] * swap01.transpose = Matrix.diagonal ![a, b, c] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [swap01, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private lemma swap02_conj_diag (a b c : ℝ) :
    swap02 * Matrix.diagonal ![c, b, a] * swap02.transpose = Matrix.diagonal ![a, b, c] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [swap02, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private lemma diag_eq_vec3 (e : Fin 3 → ℝ) :
    Matrix.diagonal e = Matrix.diagonal ![e 0, e 1, e 2] := by
  congr 1
  funext i
  fin_cases i <;> rfl

/-- Theorem A(5), indefinite signature: if `M` is symmetric with `det M > 0` and not positive definite,
then `M` has signature `(+,-,-)` in an orthonormal eigenframe. -/
theorem ma_indefinite_signature_M (M : Matrix (Fin 3) (Fin 3) ℝ)
    (hMs : M.IsHermitian) (hdet : 0 < M.det) (hnot : ¬ M.PosDef) :
    ∃ (Q : Matrix (Fin 3) (Fin 3) ℝ) (m₁ m₂ m₃ : ℝ),
      Q.transpose * Q = 1 ∧ 0 < m₁ ∧ m₂ < 0 ∧ m₃ < 0 ∧
      M = Q * Matrix.diagonal ![m₁, m₂, m₃] * Q.transpose := by
  let Q₀ : Matrix (Fin 3) (Fin 3) ℝ := (hMs.eigenvectorUnitary : Matrix (Fin 3) (Fin 3) ℝ)
  let e : Fin 3 → ℝ := hMs.eigenvalues
  have hQ₀ : Q₀.transpose * Q₀ = 1 := by
    have h := Unitary.coe_star_mul_self hMs.eigenvectorUnitary
    simpa [Q₀, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] using h
  have hspec : M = Q₀ * Matrix.diagonal ![e 0, e 1, e 2] * Q₀.transpose := by
    have h := hMs.spectral_theorem
    rw [← diag_eq_vec3 e]
    simpa [Q₀, e, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose,
      Matrix.conjTranspose_eq_transpose_of_trivial, Function.comp_def] using h
  have hprod : 0 < e 0 * e 1 * e 2 := by
    have hd := hMs.det_eq_prod_eigenvalues
    rw [Fin.prod_univ_three] at hd
    change M.det = e 0 * e 1 * e 2 at hd
    linarith
  have hnot_all_pos : ¬ (0 < e 0 ∧ 0 < e 1 ∧ 0 < e 2) := by
    intro ⟨h0, h1, h2⟩
    apply hnot
    exact hMs.posDef_iff_eigenvalues_pos.mpr fun i => by fin_cases i <;> assumption
  have hne0 : e 0 ≠ 0 := by intro h; rw [h] at hprod; norm_num at hprod
  have hne1 : e 1 ≠ 0 := by intro h; rw [h] at hprod; norm_num at hprod
  have hne2 : e 2 ≠ 0 := by intro h; rw [h] at hprod; norm_num at hprod
  rcases lt_or_gt_of_ne hne0 with h0 | h0 <;>
  rcases lt_or_gt_of_ne hne1 with h1 | h1 <;>
  rcases lt_or_gt_of_ne hne2 with h2 | h2
  · exfalso; nlinarith [mul_pos_of_neg_of_neg h0 h1]
  · refine ⟨Q₀ * swap02, e 2, e 1, e 0, ?_, h2, h1, h0, ?_⟩
    · calc (Q₀ * swap02).transpose * (Q₀ * swap02)
          = swap02.transpose * (Q₀.transpose * Q₀) * swap02 := by
              rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
        _ = 1 := by rw [hQ₀, Matrix.mul_one, swap02_orth]
    · calc M = Q₀ * Matrix.diagonal ![e 0, e 1, e 2] * Q₀.transpose := hspec
        _ = Q₀ * (swap02 * Matrix.diagonal ![e 2, e 1, e 0] * swap02.transpose) * Q₀.transpose := by
              rw [swap02_conj_diag]
        _ = (Q₀ * swap02) * Matrix.diagonal ![e 2, e 1, e 0] * (Q₀ * swap02).transpose := by
              rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
  · refine ⟨Q₀ * swap01, e 1, e 0, e 2, ?_, h1, h0, h2, ?_⟩
    · calc (Q₀ * swap01).transpose * (Q₀ * swap01)
          = swap01.transpose * (Q₀.transpose * Q₀) * swap01 := by
              rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
        _ = 1 := by rw [hQ₀, Matrix.mul_one, swap01_orth]
    · calc M = Q₀ * Matrix.diagonal ![e 0, e 1, e 2] * Q₀.transpose := hspec
        _ = Q₀ * (swap01 * Matrix.diagonal ![e 1, e 0, e 2] * swap01.transpose) * Q₀.transpose := by
              rw [swap01_conj_diag]
        _ = (Q₀ * swap01) * Matrix.diagonal ![e 1, e 0, e 2] * (Q₀ * swap01).transpose := by
              rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
  · exfalso; nlinarith [mul_neg_of_neg_of_pos h0 h1]
  · exact ⟨Q₀, e 0, e 1, e 2, hQ₀, h0, h1, h2, hspec⟩
  · exfalso; nlinarith [mul_neg_of_pos_of_neg h0 h1]
  · exfalso; nlinarith [mul_pos h0 h1]
  · exact (hnot_all_pos ⟨h0, h1, h2⟩).elim

/-- Theorem A(5), indefinite `K̃`: under the same hypotheses, `K̃ = √(det M) • M⁻¹` has exactly one
principal curvature of sign opposite to the other two (signature `(+,-,-)`). -/
theorem ma_indefinite_signature_Ktilde (M : Matrix (Fin 3) (Fin 3) ℝ)
    (hMs : M.IsHermitian) (hdet : 0 < M.det) (hnot : ¬ M.PosDef) :
    ∃ (Q : Matrix (Fin 3) (Fin 3) ℝ) (k₁ k₂ k₃ : ℝ),
      Q.transpose * Q = 1 ∧ 0 < k₁ ∧ k₂ < 0 ∧ k₃ < 0 ∧
      (Real.sqrt M.det • M⁻¹) = Q * Matrix.diagonal ![k₁, k₂, k₃] * Q.transpose := by
  obtain ⟨Q, m₁, m₂, m₃, hQtQ, hm₁, hm₂, hm₃, hM⟩ := ma_indefinite_signature_M M hMs hdet hnot
  have hQdet : Q.det ≠ 0 := by
    intro h0
    have hd := congrArg Matrix.det hQtQ
    rw [Matrix.det_mul, Matrix.det_transpose, h0, Matrix.det_one] at hd
    norm_num at hd
  have hQQt : Q * Q.transpose = 1 := by
    have hinv : Q⁻¹ = Q.transpose := Matrix.inv_eq_left_inv hQtQ
    rw [← hinv]
    exact Matrix.mul_nonsing_inv Q (isUnit_iff_ne_zero.mpr hQdet)
  have hMinv : M⁻¹ = Q * Matrix.diagonal ![m₁⁻¹, m₂⁻¹, m₃⁻¹] * Q.transpose := by
    apply Matrix.inv_eq_right_inv
    rw [hM]
    calc Q * Matrix.diagonal ![m₁, m₂, m₃] * Q.transpose *
            (Q * Matrix.diagonal ![m₁⁻¹, m₂⁻¹, m₃⁻¹] * Q.transpose)
        = Q * (Matrix.diagonal ![m₁, m₂, m₃] * (Q.transpose * Q) *
            Matrix.diagonal ![m₁⁻¹, m₂⁻¹, m₃⁻¹]) * Q.transpose := by
            simp only [Matrix.mul_assoc]
      _ = Q * (Matrix.diagonal ![m₁, m₂, m₃] * Matrix.diagonal ![m₁⁻¹, m₂⁻¹, m₃⁻¹]) *
            Q.transpose := by rw [hQtQ, Matrix.mul_one]
      _ = Q * (1 : Matrix (Fin 3) (Fin 3) ℝ) * Q.transpose := by
            congr 2
            ext i j
            fin_cases i <;> fin_cases j <;>
              simp [Matrix.mul_apply, Fin.sum_univ_three, hm₁.ne', hm₂.ne, hm₃.ne]
      _ = 1 := by rw [Matrix.mul_one, hQQt]
  set s := Real.sqrt M.det
  have hs : 0 < s := Real.sqrt_pos.mpr hdet
  refine ⟨Q, s * m₁⁻¹, s * m₂⁻¹, s * m₃⁻¹, hQtQ,
    mul_pos hs (inv_pos.mpr hm₁),
    mul_neg_of_pos_of_neg hs (inv_lt_zero'.mpr hm₂),
    mul_neg_of_pos_of_neg hs (inv_lt_zero'.mpr hm₃), ?_⟩
  rw [hMinv]
  have hsm : s • (Matrix.diagonal ![m₁⁻¹, m₂⁻¹, m₃⁻¹] : Matrix (Fin 3) (Fin 3) ℝ) =
      Matrix.diagonal ![s * m₁⁻¹, s * m₂⁻¹, s * m₃⁻¹] := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp
  rw [← hsm, Matrix.mul_smul, Matrix.smul_mul]

end KS.Challenge
