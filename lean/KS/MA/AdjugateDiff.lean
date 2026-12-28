import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Proved MA (2.4): Derivative of the `3×3` Adjugate (`KS.MA.AdjugateDiff`)

Targets: `Challenge/MAAdjugateDiff.lean` (`T1-MA-2.4`: `ma_hasDerivAt_adjugate`,
`ma_dAdjugate_injective`, `ma_dAdjugate_singular`).
-/

namespace KS.Challenge

/-! ## Cayley–Hamilton polynomial derivative of `adj` on `3×3` matrices -/

private def dAdjPoly3 (K X : Matrix (Fin 3) (Fin 3) ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  K * X + X * K - K.trace • X - X.trace • K +
    (K.trace * X.trace - (K * X).trace) • (1 : Matrix (Fin 3) (Fin 3) ℝ)

private lemma adjugate_eq_cayley_hamilton (M : Matrix (Fin 3) (Fin 3) ℝ) :
    M.adjugate = M * M - M.trace • M +
      ((1 / 2 : ℝ) * (M.trace ^ 2 - (M * M).trace)) • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.adjugate_fin_three, Matrix.mul_apply, Matrix.trace, Fin.sum_univ_three] <;> ring

private lemma adjugate_add_smul_expand (K X : Matrix (Fin 3) (Fin 3) ℝ) (t : ℝ) (i j : Fin 3) :
    (K + t • X).adjugate i j =
      K.adjugate i j + t * dAdjPoly3 K X i j + t ^ 2 * X.adjugate i j := by
  rw [adjugate_eq_cayley_hamilton (K + t • X), adjugate_eq_cayley_hamilton K,
    adjugate_eq_cayley_hamilton X]
  have htr : (K + t • X).trace = K.trace + t * X.trace := by
    rw [Matrix.trace_add, Matrix.trace_smul, smul_eq_mul]
  have hmul : (K + t • X) * (K + t • X) =
      K * K + t • (K * X + X * K) + (t ^ 2) • (X * X) := by
    ext a b
    simp only [Matrix.add_apply, Matrix.mul_apply, Matrix.smul_apply, smul_eq_mul,
      Fin.sum_univ_three]
    ring
  have htr2 : ((K + t • X) * (K + t • X)).trace =
      (K * K).trace + 2 * t * (K * X).trace + t ^ 2 * (X * X).trace := by
    rw [hmul, Matrix.trace_add, Matrix.trace_add, Matrix.trace_smul, Matrix.trace_smul,
      Matrix.trace_add, Matrix.trace_mul_comm X K]
    simp only [smul_eq_mul]
    ring
  rw [htr2, hmul, htr]
  simp only [dAdjPoly3, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

private lemma hasDerivAt_quad (a b c : ℝ) :
    HasDerivAt (fun t : ℝ => a + t * b + t ^ 2 * c) b 0 := by
  have h0 : HasDerivAt (fun _ : ℝ => a) 0 0 := hasDerivAt_const (0 : ℝ) a
  have h1 : HasDerivAt (fun t : ℝ => t * b) (1 * b) 0 := (hasDerivAt_id (0 : ℝ)).mul_const b
  have h2 : HasDerivAt (fun t : ℝ => t ^ 2 * c) ((2 : ℕ) * (0 : ℝ) ^ (2 - 1) * c) 0 :=
    (hasDerivAt_pow 2 (0 : ℝ)).mul_const c
  have h12 := (h0.add h1).add h2
  convert h12 using 1
  ring

private lemma hasDerivAt_adjugate_poly (K X : Matrix (Fin 3) (Fin 3) ℝ) (i j : Fin 3) :
    HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j) (dAdjPoly3 K X i j) 0 := by
  have hfun : (fun t : ℝ => (K + t • X).adjugate i j) =
      (fun t : ℝ => K.adjugate i j + t * dAdjPoly3 K X i j + t ^ 2 * X.adjugate i j) := by
    funext t
    exact adjugate_add_smul_expand K X t i j
  rw [hfun]
  exact hasDerivAt_quad (K.adjugate i j) (dAdjPoly3 K X i j) (X.adjugate i j)

private lemma mul_dAdjPoly3_add_mul_adjugate (K X : Matrix (Fin 3) (Fin 3) ℝ) :
    K * dAdjPoly3 K X + X * K.adjugate =
      (K.adjugate * X).trace • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [dAdjPoly3, Matrix.adjugate_fin_three, Matrix.mul_apply, Matrix.vecMul, dotProduct,
      Matrix.trace, Fin.sum_univ_three] <;> ring

private lemma dAdjPoly3_eq_inv_form (K X : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0) :
    dAdjPoly3 K X = K.det • ((K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹) := by
  have hu : IsUnit K.det := isUnit_iff_ne_zero.mpr hK
  have hmul : K * dAdjPoly3 K X =
      (K.adjugate * X).trace • (1 : Matrix (Fin 3) (Fin 3) ℝ) - X * K.adjugate := by
    have h := mul_dAdjPoly3_add_mul_adjugate K X
    exact eq_sub_of_add_eq h
  have hadj : K.adjugate = K.det • K⁻¹ := by
    rw [Matrix.inv_def, Ring.inverse_eq_inv, smul_smul, mul_inv_cancel₀ hK, one_smul]
  calc dAdjPoly3 K X
      = K⁻¹ * (K * dAdjPoly3 K X) := by
          rw [← Matrix.mul_assoc, Matrix.nonsing_inv_mul K hu, Matrix.one_mul]
    _ = K⁻¹ * ((K.adjugate * X).trace • (1 : Matrix (Fin 3) (Fin 3) ℝ) - X * K.adjugate) := by
          rw [hmul]
    _ = (K.adjugate * X).trace • K⁻¹ - K⁻¹ * X * K.adjugate := by
          rw [Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one, Matrix.mul_assoc]
    _ = K.det • ((K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹) := by
          rw [hadj, Matrix.smul_mul, Matrix.trace_smul, Matrix.mul_smul, smul_eq_mul,
            smul_sub, smul_smul]

/-- MA (2.4): the derivative of `adj` at an invertible `K`, entrywise. -/
theorem ma_hasDerivAt_adjugate (K X : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0) (i j : Fin 3) :
    HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j)
      ((K.det • ((K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹)) i j) 0 := by
  rw [← dAdjPoly3_eq_inv_form K X hK]
  exact hasDerivAt_adjugate_poly K X i j

/-- MA (2.4): at an invertible `K` the derivative of `adj` is injective. -/
theorem ma_dAdjugate_injective (K X : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0)
    (h : K.det • ((K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹) = 0) : X = 0 := by
  have hu : IsUnit K.det := isUnit_iff_ne_zero.mpr hK
  have h1 : (K⁻¹ * X).trace • K⁻¹ - K⁻¹ * X * K⁻¹ = 0 :=
    (smul_eq_zero.mp h).resolve_left hK
  have h2 : K⁻¹ * X * K⁻¹ = (K⁻¹ * X).trace • K⁻¹ := (sub_eq_zero.mp h1).symm
  have h3 : K⁻¹ * X = (K⁻¹ * X).trace • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
    calc K⁻¹ * X
        = (K⁻¹ * X * K⁻¹) * K := by
            rw [Matrix.mul_assoc, Matrix.nonsing_inv_mul K hu, Matrix.mul_one]
      _ = ((K⁻¹ * X).trace • K⁻¹) * K := by rw [h2]
      _ = (K⁻¹ * X).trace • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
            rw [Matrix.smul_mul, Matrix.nonsing_inv_mul K hu]
  have htr : (K⁻¹ * X).trace = 0 := by
    have h4 := congrArg Matrix.trace h3
    rw [Matrix.trace_smul, Matrix.trace_one, Fintype.card_fin] at h4
    simp only [smul_eq_mul, Nat.cast_ofNat] at h4
    linarith
  rw [htr, zero_smul] at h3
  calc X = K * (K⁻¹ * X) := by
          rw [← Matrix.mul_assoc, Matrix.mul_nonsing_inv K hu, Matrix.one_mul]
    _ = K * 0 := by rw [h3]
    _ = 0 := Matrix.mul_zero K

/-! ## Singular case helpers -/

private def swap01Diff : Matrix (Fin 3) (Fin 3) ℝ :=
  !![0, 1, 0; 1, 0, 0; 0, 0, 1]

private def swap02Diff : Matrix (Fin 3) (Fin 3) ℝ :=
  !![0, 0, 1; 0, 1, 0; 1, 0, 0]

private lemma swap01Diff_orth : swap01Diff.transpose * swap01Diff = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [swap01Diff, Matrix.mul_apply, Fin.sum_univ_three]

private lemma swap02Diff_orth : swap02Diff.transpose * swap02Diff = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [swap02Diff, Matrix.mul_apply, Fin.sum_univ_three]

private lemma swap01Diff_conj (a b c : ℝ) :
    swap01Diff * Matrix.diagonal ![b, a, c] * swap01Diff.transpose = Matrix.diagonal ![a, b, c] := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [swap01Diff, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private lemma swap02Diff_conj (a b c : ℝ) :
    swap02Diff * Matrix.diagonal ![c, b, a] * swap02Diff.transpose = Matrix.diagonal ![a, b, c] := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [swap02Diff, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private def E12 : Matrix (Fin 3) (Fin 3) ℝ :=
  !![0, 0, 0; 0, 0, 1; 0, 1, 0]

private def E00 : Matrix (Fin 3) (Fin 3) ℝ :=
  !![1, 0, 0; 0, 0, 0; 0, 0, 0]

private lemma E12_transpose : E12.transpose = E12 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [E12]

private lemma adjugate_diag0_plus_E12 (k₂ k₃ t : ℝ) :
    (Matrix.diagonal ![0, k₂, k₃] + t • E12).adjugate = (k₂ * k₃ - t ^ 2) • E00 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.adjugate_fin_three, E12, E00] <;> ring

/-- MA (2.4): at a singular symmetric `K` the derivative of `adj` kills a nonzero symmetric direction. -/
theorem ma_dAdjugate_singular (K : Matrix (Fin 3) (Fin 3) ℝ) (hKs : K.IsHermitian) (hK : K.det = 0) :
    ∃ X : Matrix (Fin 3) (Fin 3) ℝ, X.IsHermitian ∧ X ≠ 0 ∧
      ∀ i j : Fin 3, HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j) 0 0 := by
  let Q₀ : Matrix (Fin 3) (Fin 3) ℝ := (hKs.eigenvectorUnitary : Matrix (Fin 3) (Fin 3) ℝ)
  let e : Fin 3 → ℝ := hKs.eigenvalues
  have hQ₀ : Q₀.transpose * Q₀ = 1 := by
    have h := Unitary.coe_star_mul_self hKs.eigenvectorUnitary
    simpa [Q₀, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] using h
  have hdiag : Matrix.diagonal e = Matrix.diagonal ![e 0, e 1, e 2] := by
    congr 1; funext i; fin_cases i <;> rfl
  have hspec : K = Q₀ * Matrix.diagonal ![e 0, e 1, e 2] * Q₀.transpose := by
    have h := hKs.spectral_theorem
    rw [← hdiag]
    simpa [Q₀, e, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose,
      Matrix.conjTranspose_eq_transpose_of_trivial, Function.comp_def] using h
  have hprod : e 0 * e 1 * e 2 = 0 := by
    have hd := hKs.det_eq_prod_eigenvalues
    rw [Fin.prod_univ_three] at hd
    change K.det = e 0 * e 1 * e 2 at hd
    linarith
  have hzero : ∃ (Q : Matrix (Fin 3) (Fin 3) ℝ) (k₂ k₃ : ℝ),
      Q.transpose * Q = 1 ∧ K = Q * Matrix.diagonal ![0, k₂, k₃] * Q.transpose := by
    rcases mul_eq_zero.mp hprod with h01 | h2
    · rcases mul_eq_zero.mp h01 with h0 | h1
      · refine ⟨Q₀, e 1, e 2, hQ₀, ?_⟩
        rw [hspec, h0]
      · refine ⟨Q₀ * swap01Diff, e 0, e 2, ?_, ?_⟩
        · calc (Q₀ * swap01Diff).transpose * (Q₀ * swap01Diff)
              = swap01Diff.transpose * (Q₀.transpose * Q₀) * swap01Diff := by
                  rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
            _ = 1 := by rw [hQ₀, Matrix.mul_one, swap01Diff_orth]
        · rw [hspec, h1, ← swap01Diff_conj (e 0) 0 (e 2), Matrix.transpose_mul]
          simp only [Matrix.mul_assoc]
    · refine ⟨Q₀ * swap02Diff, e 1, e 0, ?_, ?_⟩
      · calc (Q₀ * swap02Diff).transpose * (Q₀ * swap02Diff)
            = swap02Diff.transpose * (Q₀.transpose * Q₀) * swap02Diff := by
                rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
          _ = 1 := by rw [hQ₀, Matrix.mul_one, swap02Diff_orth]
      · rw [hspec, h2, ← swap02Diff_conj (e 0) (e 1) 0, Matrix.transpose_mul]
        simp only [Matrix.mul_assoc]
  obtain ⟨Q, k₂, k₃, hQtQ, hKeq⟩ := hzero
  refine ⟨Q * E12 * Q.transpose, ?_, ?_, ?_⟩
  · change (Q * E12 * Q.transpose).conjTranspose = Q * E12 * Q.transpose
    rw [Matrix.conjTranspose_eq_transpose_of_trivial, Matrix.transpose_mul, Matrix.transpose_mul,
      Matrix.transpose_transpose, E12_transpose, Matrix.mul_assoc]
  · intro hX0
    have hE0 : E12 = 0 := by
      calc E12 = (Q.transpose * Q) * E12 * (Q.transpose * Q) := by rw [hQtQ, Matrix.one_mul, Matrix.mul_one]
        _ = Q.transpose * (Q * E12 * Q.transpose) * Q := by simp only [Matrix.mul_assoc]
        _ = Q.transpose * 0 * Q := by rw [hX0]
        _ = 0 := by simp
    have h12 := congrFun (congrFun hE0 1) 2
    simp [E12] at h12
  · intro i j
    set C : ℝ := (Q.transpose.adjugate * E00 * Q.adjugate) i j
    have hfun : (fun t : ℝ => (K + t • (Q * E12 * Q.transpose)).adjugate i j) =
        (fun t : ℝ => (k₂ * k₃ - t ^ 2) * C) := by
      funext t
      have hfactor : K + t • (Q * E12 * Q.transpose) =
          Q * (Matrix.diagonal ![0, k₂, k₃] + t • E12) * Q.transpose := by
        rw [hKeq, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul]
      rw [hfactor, Matrix.adjugate_mul_distrib, Matrix.adjugate_mul_distrib,
        adjugate_diag0_plus_E12, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_apply, smul_eq_mul]
      simp only [C, Matrix.mul_assoc]
    rw [hfun]
    have hsub : HasDerivAt (fun t : ℝ => k₂ * k₃ - t ^ 2) (0 - (2 : ℕ) * (0 : ℝ) ^ (2 - 1)) 0 :=
      (hasDerivAt_const (0 : ℝ) (k₂ * k₃)).sub (hasDerivAt_pow 2 (0 : ℝ))
    have hp := hsub.mul_const C
    convert hp using 1
    ring

end KS.Challenge
