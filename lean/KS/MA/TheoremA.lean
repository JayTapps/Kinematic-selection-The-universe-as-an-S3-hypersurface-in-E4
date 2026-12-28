import KS.MA.Adjugate
import Mathlib.Algebra.Order.Star.Real
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Basic.Real.Sign
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Proved MA Theorem A(1), (2), (3), (5) (`KS.MA.TheoremA`)

Targets:
- `Challenge/MATheoremA1.lean` (`T1-MA-ThmA1`: `ma_gate`, `ma_det_smul_one`, `ma_hyperbolic_fails_gate`);
- `Challenge/MATheoremA2.lean` (`T1-MA-ThmA2`: `ma_adjugate_Ktilde`);
- `Challenge/MATheoremA3.lean` (`T1-MA-ThmA3`: `ma_branch`, `ma_adjugate_eq_iff`);
- `Challenge/MATheoremA5.lean` (`T1-MA-ThmA5`: `ma_posDef_iff_Ktilde`, `ma_adjugate_posDef_iff`, `ma_not_negDef`).
-/

namespace KS.Challenge

/-! ## Helpers -/

private lemma inv_eq_det_inv_smul_adjugate (M : Matrix (Fin 3) (Fin 3) ℝ) :
    M⁻¹ = M.det⁻¹ • M.adjugate := by
  rw [Matrix.inv_def, Ring.inverse_eq_inv]

private lemma adjugate_eq_det_smul_inv {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0) :
    M.adjugate = M.det • M⁻¹ := by
  rw [inv_eq_det_inv_smul_adjugate, smul_smul, mul_inv_cancel₀ hM, one_smul]

private lemma adjugate_neg_fin3 (K : Matrix (Fin 3) (Fin 3) ℝ) :
    (-K).adjugate = K.adjugate := by
  rw [← neg_one_smul ℝ K, Matrix.adjugate_smul, Fintype.card_fin]
  norm_num

/-! ## Theorem A(1): the gate (`T1-MA-ThmA1`) -/

/-- Theorem A(1): the gate, `det (adj K) ≥ 0`. -/
theorem ma_gate (K : Matrix (Fin 3) (Fin 3) ℝ) : 0 ≤ K.adjugate.det := by
  rw [ma_det_adjugate]
  exact sq_nonneg K.det

/-- Theorem A(1): constant curvature `κ` has `det (κ • Id) = κ³`. -/
theorem ma_det_smul_one (κ : ℝ) : (κ • (1 : Matrix (Fin 3) (Fin 3) ℝ)).det = κ ^ 3 := by
  rw [Matrix.det_smul, Fintype.card_fin, Matrix.det_one, mul_one]

/-- Theorem A(1): a hyperbolic `𝕄 = κ • Id`, `κ < 0`, is the adjugate of no `K`. -/
theorem ma_hyperbolic_fails_gate (κ : ℝ) (hκ : κ < 0) :
    ¬ ∃ K : Matrix (Fin 3) (Fin 3) ℝ, K.adjugate = κ • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
  rintro ⟨K, hK⟩
  have h1 : 0 ≤ K.adjugate.det := ma_gate K
  rw [hK, ma_det_smul_one] at h1
  have h2 : κ ^ 3 < 0 := by
    have hsq : 0 < κ ^ 2 := sq_pos_of_neg hκ
    have h3 : κ ^ 3 = κ * κ ^ 2 := by ring
    rw [h3]
    exact mul_neg_of_neg_of_pos hκ hsq
  linarith

/-! ## Theorem A(2): Gauss by construction (`T1-MA-ThmA2`) -/

/-- Theorem A(2): `adj (√(det M) • M⁻¹) = M` when `det M > 0`. -/
theorem ma_adjugate_Ktilde (M : Matrix (Fin 3) (Fin 3) ℝ) (hM : 0 < M.det) :
    (Real.sqrt M.det • M⁻¹).adjugate = M := by
  have hne : M.det ≠ 0 := hM.ne'
  rw [Matrix.adjugate_smul, Fintype.card_fin]
  norm_num
  rw [Real.sq_sqrt hM.le, inv_eq_det_inv_smul_adjugate, Matrix.adjugate_smul, Fintype.card_fin]
  norm_num
  rw [ma_adjugate_adjugate, smul_smul, smul_smul]
  have hcoeff : M.det * (M.det ^ 2)⁻¹ * M.det = 1 := by
    field_simp [hne]
  rw [hcoeff, one_smul]

/-! ## Theorem A(3): the branch (`T1-MA-ThmA3`) -/

/-- Theorem A(3): `adj K = M` with `det K ≠ 0` forces `K = sign (det K) • K̃`. -/
theorem ma_branch (K M : Matrix (Fin 3) (Fin 3) ℝ) (hKM : K.adjugate = M) (hK : K.det ≠ 0) :
    K = Real.sign K.det • (Real.sqrt M.det • M⁻¹) := by
  subst hKM
  rw [ma_det_adjugate, Real.sqrt_sq_eq_abs]
  rw [inv_eq_det_inv_smul_adjugate, ma_det_adjugate, ma_adjugate_adjugate]
  rw [smul_smul, smul_smul, smul_smul]
  have hcoeff : Real.sign K.det * |K.det| * (K.det ^ 2)⁻¹ * K.det = 1 := by
    rcases lt_or_gt_of_ne hK with hneg | hpos
    · rw [Real.sign_of_neg hneg, abs_of_neg hneg]
      field_simp [hK]
    · rw [Real.sign_of_pos hpos, abs_of_pos hpos]
      field_simp [hK]
  rw [hcoeff, one_smul]

/-- Remark 3.1 (Beez–Killing in closed form): `adj K' = adj K` with `det K ≠ 0` iff `K' = ±K`. -/
theorem ma_adjugate_eq_iff (K K' : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0) :
    K'.adjugate = K.adjugate ↔ K' = K ∨ K' = -K := by
  constructor
  · intro h
    have hK' : K'.det ≠ 0 := by
      intro h0
      have hdet : K'.adjugate.det = K.adjugate.det := congrArg Matrix.det h
      rw [ma_det_adjugate, ma_det_adjugate, h0] at hdet
      norm_num at hdet
      exact hK (sq_eq_zero_iff.mp hdet.symm)
    have h1 := ma_branch K K.adjugate rfl hK
    have h2 := ma_branch K' K.adjugate h hK'
    rcases Real.sign_apply_eq_of_ne_zero K.det hK with hs1 | hs1 <;>
    rcases Real.sign_apply_eq_of_ne_zero K'.det hK' with hs2 | hs2
    · left; rw [h1, h2, hs1, hs2]
    · right; rw [h1, h2, hs1, hs2]; simp
    · right; rw [h1, h2, hs1, hs2]; simp
    · left; rw [h1, h2, hs1, hs2]
  · rintro (rfl | rfl)
    · rfl
    · exact adjugate_neg_fin3 K

/-! ## Theorem A(5): convexity (`T1-MA-ThmA5`) -/

/-- Theorem A(5): `M` is positive definite iff `K̃ = √(det M) • M⁻¹` is. -/
theorem ma_posDef_iff_Ktilde (M : Matrix (Fin 3) (Fin 3) ℝ) :
    M.PosDef ↔ (Real.sqrt M.det • M⁻¹).PosDef := by
  constructor
  · intro hM
    exact hM.inv.smul (Real.sqrt_pos.mpr hM.det_pos)
  · intro hK
    have hdet : 0 < M.det := by
      by_contra hle
      push_neg at hle
      have hsq0 : Real.sqrt M.det = 0 := Real.sqrt_eq_zero_of_nonpos hle
      have h0 : (Real.sqrt M.det • M⁻¹).det = 0 := by
        simp [hsq0]
      linarith [hK.det_pos]
    have hsqrt : 0 < Real.sqrt M.det := Real.sqrt_pos.mpr hdet
    have hMinv : M⁻¹.PosDef := by
      have hEq : M⁻¹ = (Real.sqrt M.det)⁻¹ • (Real.sqrt M.det • M⁻¹) := by
        rw [smul_smul, inv_mul_cancel₀ hsqrt.ne', one_smul]
      rw [hEq]
      exact hK.smul (inv_pos.mpr hsqrt)
    have hM : M = M⁻¹⁻¹ :=
      (Matrix.nonsing_inv_nonsing_inv M (isUnit_iff_ne_zero.mpr hdet.ne')).symm
    rw [hM]
    exact hMinv.inv

/-- Theorem A(5), proof: `adj K` is positive definite iff `K` is definite. -/
theorem ma_adjugate_posDef_iff (K : Matrix (Fin 3) (Fin 3) ℝ) :
    K.adjugate.PosDef ↔ K.PosDef ∨ (-K).PosDef := by
  constructor
  · intro hA
    have hK : K.det ≠ 0 := by
      intro h0
      have hd := hA.det_pos
      rw [ma_det_adjugate, h0] at hd
      norm_num at hd
    rcases lt_or_gt_of_ne hK with hneg | hpos
    · right
      have hneg_det : 0 < (-K).det := by
        rw [Matrix.det_neg, Fintype.card_fin]
        norm_num
        linarith
      have hinv : (-K)⁻¹ = (-K).det⁻¹ • K.adjugate := by
        rw [inv_eq_det_inv_smul_adjugate, adjugate_neg_fin3]
      have hinvPD : (-K)⁻¹.PosDef := by
        rw [hinv]
        exact hA.smul (inv_pos.mpr hneg_det)
      have hEq : -K = (-K)⁻¹⁻¹ :=
        (Matrix.nonsing_inv_nonsing_inv (-K) (isUnit_iff_ne_zero.mpr hneg_det.ne')).symm
      rw [hEq]
      exact hinvPD.inv
    · left
      have hinvPD : K⁻¹.PosDef := by
        rw [inv_eq_det_inv_smul_adjugate]
        exact hA.smul (inv_pos.mpr hpos)
      have hEq : K = K⁻¹⁻¹ :=
        (Matrix.nonsing_inv_nonsing_inv K (isUnit_iff_ne_zero.mpr hpos.ne')).symm
      rw [hEq]
      exact hinvPD.inv
  · rintro (hK | hK)
    · rw [adjugate_eq_det_smul_inv hK.det_pos.ne']
      exact hK.inv.smul hK.det_pos
    · rw [← adjugate_neg_fin3 K, adjugate_eq_det_smul_inv hK.det_pos.ne']
      exact hK.inv.smul hK.det_pos

/-- Theorem A(5): `𝕄` is never negative definite where `det 𝕄 > 0`. -/
theorem ma_not_negDef (M : Matrix (Fin 3) (Fin 3) ℝ) (hM : 0 < M.det) : ¬ (-M).PosDef := by
  intro hneg
  have h := hneg.det_pos
  rw [Matrix.det_neg, Fintype.card_fin] at h
  norm_num at h
  linarith

end KS.Challenge
