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
# Proved MA §4.1 — Principal Symbol (`KS.MA.Symbol`)

Targets:
- `Challenge/MALemma41.lean` (`T3-MA-Lem41`: `ma_lemma41_sigma2DM`, `ma_lemma41_sigma2DM_gauge`,
  `ma_lemma41_adj2_involutive`, `ma_lemma41_dAdjPoly`, `ma_lemma41_dAdj_outer`,
  `ma_lemma41_codSymbol_ker`);
- `Challenge/MATheoremB.lean` (`T3-MA-ThmB`: `ma_theoremB_rank`, `ma_theoremB_ker`,
  `ma_theoremB_TT_injective_iff`, `ma_theoremB_umbilic_iff`);
- `Challenge/MACor42.lean` (`T3-MA-Cor42`: `ma_cor42_ker_immersions`, `ma_cor42_sliceS`,
  `ma_cor42_TT_compl_iff`, `ma_cor42_TT_char_iff`, `ma_cor42_convex_TT_admissible`).
-/

namespace KS.Challenge

open KS.Defs

/-! ## Algebraic helpers for `outer3`, `projPerp`, `dAdjPoly`, and `dAdjInv` -/

private lemma outer3_mul_outer3 (a b c d : Vec3) :
    outer3 a b * outer3 c d = (dotProduct b c) • outer3 a d := by
  ext i j
  simp only [outer3, Matrix.mul_apply, Matrix.of_apply, Matrix.smul_apply, dotProduct,
    smul_eq_mul, Fin.sum_univ_three]
  ring

private lemma mul_outer3 (M : Mat3) (a b : Vec3) :
    M * outer3 a b = outer3 (M.mulVec a) b := by
  ext i j
  simp only [outer3, Matrix.mul_apply, Matrix.of_apply, Matrix.mulVec, dotProduct,
    Fin.sum_univ_three]
  ring

private lemma outer3_mul (a b : Vec3) (M : Mat3) :
    outer3 a b * M = outer3 a (M.transpose.mulVec b) := by
  ext i j
  simp only [outer3, Matrix.mul_apply, Matrix.of_apply, Matrix.mulVec, dotProduct,
    Matrix.transpose_apply, Fin.sum_univ_three]
  ring

private lemma outer3_mulVec (a b v : Vec3) :
    (outer3 a b).mulVec v = (dotProduct b v) • a := by
  funext i
  simp only [outer3, Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.smul_apply, smul_eq_mul,
    Fin.sum_univ_three]
  ring

private lemma trace_outer3 (a b : Vec3) : (outer3 a b).trace = dotProduct a b := by
  simp [outer3, Matrix.trace, Matrix.diag, dotProduct, Fin.sum_univ_three]

private lemma projPerp_mulVec_self {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    (projPerp ξ).mulVec ξ = 0 := by
  rw [projPerp, Matrix.sub_mulVec, Matrix.one_mulVec, outer3_mulVec, hξ, one_smul, sub_self]

private lemma projPerp_transpose (ξ : Vec3) : (projPerp ξ).transpose = projPerp ξ := by
  ext i j
  simp [projPerp, outer3, Matrix.one_apply, eq_comm, mul_comm]

private lemma projPerp_mul_self {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    projPerp ξ * projPerp ξ = projPerp ξ := by
  rw [projPerp, Matrix.mul_sub, Matrix.sub_mul, Matrix.sub_mul, Matrix.one_mul, Matrix.mul_one,
    outer3_mul_outer3, hξ, one_smul]
  ext i j; simp

private lemma projPerp_trace {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    (projPerp ξ).trace = 2 := by
  rw [projPerp, Matrix.trace_sub, Matrix.trace_one, Fintype.card_fin, trace_outer3, hξ]
  norm_num

private lemma compQ_expand {K : Mat3} (hKs : K.transpose = K) (ξ : Vec3) :
    compQ K ξ =
      K - outer3 ξ (K.mulVec ξ) - outer3 (K.mulVec ξ) ξ +
        (dotProduct ξ (K.mulVec ξ)) • outer3 ξ ξ := by
  rw [compQ, projPerp, Matrix.sub_mul, Matrix.one_mul, outer3_mul, hKs,
    Matrix.mul_sub, Matrix.mul_one, mul_outer3, Matrix.sub_mulVec, outer3_mulVec]
  ext i j
  simp only [outer3, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.of_apply,
    Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  rw [dotProduct_comm (K.mulVec ξ) ξ]
  ring

private lemma compQ_mulVec_self {K : Mat3} {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    (compQ K ξ).mulVec ξ = 0 := by
  rw [compQ, ← Matrix.mulVec_mulVec, projPerp_mulVec_self hξ, Matrix.mulVec_zero]

private lemma compQ_trace {K : Mat3} (hKs : K.transpose = K) {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    (compQ K ξ).trace = K.trace - dotProduct ξ (K.mulVec ξ) := by
  rw [compQ_expand hKs ξ, Matrix.trace_add, Matrix.trace_sub, Matrix.trace_sub,
    Matrix.trace_smul, trace_outer3, trace_outer3, trace_outer3, hξ,
    dotProduct_comm (K.mulVec ξ) ξ]
  simp only [smul_eq_mul]
  ring

private lemma compQ_trace_eq_firstNewton {K : Mat3} (hKs : K.transpose = K) {ξ : Vec3}
    (hξ : dotProduct ξ ξ = 1) :
    (compQ K ξ).trace = dotProduct ξ ((firstNewton K).mulVec ξ) := by
  rw [compQ_trace hKs hξ, firstNewton, Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec,
    dotProduct_sub, dotProduct_smul, hξ, smul_eq_mul, mul_one]

private lemma sym_decomp {h : Mat3} (hh : h.transpose = h) (ξ : Vec3) :
    h = compQ h ξ + symProd ξ (2 • h.mulVec ξ - (dotProduct ξ (h.mulVec ξ)) • ξ) := by
  rw [compQ_expand hh ξ, symProd]
  ext i j
  simp only [outer3, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, Matrix.of_apply,
    Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  ring

private lemma det_symProd_eq_zero (ξ v : Vec3) : (symProd ξ v).det = 0 := by
  simp [symProd, outer3, Matrix.det_fin_three]
  ring

private lemma symProd_mulVec_self_eq_zero_iff {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) (v : Vec3) :
    (symProd ξ v).mulVec ξ = 0 ↔ v = 0 := by
  constructor
  · intro hv
    have h1 : (dotProduct v ξ) • ξ + v = 0 := by
      funext i
      have hi := congrFun hv i
      simp only [symProd, outer3, Matrix.mulVec, dotProduct, Matrix.smul_apply, Matrix.add_apply,
        Matrix.of_apply, Pi.zero_apply, Fin.sum_univ_three, smul_eq_mul] at hi
      simp only [dotProduct, Pi.add_apply, Pi.smul_apply, Pi.zero_apply, smul_eq_mul,
        Fin.sum_univ_three]
      simp only [dotProduct, Fin.sum_univ_three] at hξ
      have halg : (v 0 * ξ 0 + v 1 * ξ 1 + v 2 * ξ 2) * ξ i +
          v i * (ξ 0 * ξ 0 + ξ 1 * ξ 1 + ξ 2 * ξ 2) =
          2 * (1 / 2 * (ξ i * v 0 + v i * ξ 0) * ξ 0 +
               1 / 2 * (ξ i * v 1 + v i * ξ 1) * ξ 1 +
               1 / 2 * (ξ i * v 2 + v i * ξ 2) * ξ 2) := by ring
      rw [hξ, mul_one, hi, mul_zero] at halg
      exact halg
    have hdot : dotProduct ξ ((dotProduct v ξ) • ξ + v) = 0 := by rw [h1, dotProduct_zero]
    rw [dotProduct_add, dotProduct_smul, hξ, smul_eq_mul, mul_one, dotProduct_comm ξ v] at hdot
    have hdv : dotProduct v ξ = 0 := by linarith
    rw [hdv, zero_smul, zero_add] at h1
    exact h1
  · rintro rfl
    have h0 : symProd ξ 0 = 0 := by ext i j; simp [symProd, outer3]
    rw [h0, Matrix.zero_mulVec]

private lemma compQ_ne_zero_of_det_ne_zero {K : Mat3} (hKs : K.transpose = K) (hK : K.det ≠ 0)
    {ξ : Vec3} : compQ K ξ ≠ 0 := by
  intro hQ0
  have h1 := sym_decomp hKs ξ
  rw [hQ0, zero_add] at h1
  have hd : K.det = 0 := by rw [h1]; exact det_symProd_eq_zero ξ _
  exact hK hd

private lemma adjugate_eq_ch (M : Mat3) :
    M.adjugate = M * M - M.trace • M +
      ((1 / 2 : ℝ) * (M.trace ^ 2 - (M * M).trace)) • (1 : Mat3) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.adjugate_fin_three, Matrix.mul_apply, Matrix.trace, Fin.sum_univ_three] <;> ring

private lemma mul_dAdjPoly_add_mul_adj (K X : Mat3) :
    K * dAdjPoly K X + X * K.adjugate = (K.adjugate * X).trace • (1 : Mat3) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [dAdjPoly, Matrix.adjugate_fin_three, Matrix.mul_apply, Matrix.vecMul, dotProduct,
      Matrix.trace, Fin.sum_univ_three] <;> ring

private lemma dAdjInv_dAdjPoly {K : Mat3} (hK : K.det ≠ 0) (X : Mat3) :
    dAdjInv K (dAdjPoly K X) = X := by
  have h1 : K * dAdjPoly K X = (K.adjugate * X).trace • (1 : Mat3) - X * K.adjugate :=
    eq_sub_of_add_eq (mul_dAdjPoly_add_mul_adj K X)
  have htr : (K * dAdjPoly K X).trace = 2 * (K.adjugate * X).trace := by
    rw [h1, Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_one, Fintype.card_fin,
      Matrix.trace_mul_comm X K.adjugate]
    simp only [smul_eq_mul, Nat.cast_ofNat]
    ring
  have hmul : K * dAdjPoly K X * K = (K.adjugate * X).trace • K - K.det • X := by
    rw [h1, Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.mul_assoc,
      Matrix.adjugate_mul, Matrix.mul_smul, Matrix.mul_one]
  rw [dAdjInv, htr, hmul]
  ext i j
  simp only [Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul]
  field_simp [hK]
  ring

private lemma dAdjPoly_dAdjInv {K : Mat3} (hK : K.det ≠ 0) (Y : Mat3) :
    dAdjPoly K (dAdjInv K Y) = Y := by
  have hdet_dAdj : K.det • dAdjPoly K (dAdjInv K Y) =
      (K.adjugate * dAdjInv K Y).trace • K.adjugate - K.adjugate * dAdjInv K Y * K.adjugate := by
    calc K.det • dAdjPoly K (dAdjInv K Y)
        = (K.adjugate * K) * dAdjPoly K (dAdjInv K Y) := by
            rw [Matrix.adjugate_mul, Matrix.smul_mul, Matrix.one_mul]
      _ = K.adjugate * (K * dAdjPoly K (dAdjInv K Y)) := by rw [Matrix.mul_assoc]
      _ = K.adjugate * ((K.adjugate * dAdjInv K Y).trace • (1 : Mat3) - dAdjInv K Y * K.adjugate) := by
            rw [eq_sub_of_add_eq (mul_dAdjPoly_add_mul_adj K (dAdjInv K Y))]
      _ = (K.adjugate * dAdjInv K Y).trace • K.adjugate - K.adjugate * dAdjInv K Y * K.adjugate := by
            rw [Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one, Matrix.mul_assoc]
  have hAX : K.adjugate * dAdjInv K Y =
      ((1 / 2 : ℝ) * (K * Y).trace) • (1 : Mat3) - Y * K := by
    rw [dAdjInv, Matrix.mul_smul, Matrix.mul_sub, Matrix.mul_smul, Matrix.adjugate_mul,
      ← Matrix.mul_assoc K.adjugate (K * Y) K, ← Matrix.mul_assoc K.adjugate K Y,
      Matrix.adjugate_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.smul_mul,
      smul_sub, smul_smul, smul_smul, smul_smul]
    ext i j
    simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    field_simp [hK]
  have htrAX : (K.adjugate * dAdjInv K Y).trace = (1 / 2 : ℝ) * (K * Y).trace := by
    rw [hAX, Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_one, Fintype.card_fin,
      Matrix.trace_mul_comm Y K]
    simp only [smul_eq_mul, Nat.cast_ofNat]
    ring
  have hAXA : K.adjugate * dAdjInv K Y * K.adjugate =
      ((1 / 2 : ℝ) * (K * Y).trace) • K.adjugate - K.det • Y := by
    rw [hAX, Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.mul_assoc,
      Matrix.mul_adjugate, Matrix.mul_smul, Matrix.mul_one]
  rw [htrAX, hAXA] at hdet_dAdj
  have hsimp : K.det • dAdjPoly K (dAdjInv K Y) = K.det • Y := by
    rw [hdet_dAdj]
    ext i j; simp
  have h3 := congrArg (fun A : Mat3 => K.det⁻¹ • A) hsimp
  simpa [smul_smul, inv_mul_cancel₀ hK] using h3

private lemma dAdjInv_transpose {K Y : Mat3} (hKs : K.transpose = K) (hYs : Y.transpose = Y) :
    (dAdjInv K Y).transpose = dAdjInv K Y := by
  simp only [dAdjInv, Matrix.transpose_smul, Matrix.transpose_sub, Matrix.transpose_mul,
    hKs, hYs, Matrix.mul_assoc]

private lemma sigma2DM_transpose {ξ : Vec3} {h : Mat3} (hh : h.transpose = h) :
    (sigma2DM ξ h).transpose = sigma2DM ξ h := by
  ext i j
  have hij : h j i = h i j := congrFun (congrFun hh i) j
  simp only [sigma2DM, sigma2Ric, outer3, Matrix.transpose_apply, Matrix.neg_apply,
    Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.of_apply, Matrix.one_apply,
    smul_eq_mul, eq_comm (a := j), hij]
  ring

/-! ## Lemma 4.1 (`T3-MA-Lem41`) -/

/-- Lemma 4.1(1a): for unit `ξ` and symmetric `h`, `σ₂(D 𝕄)(ξ) h = -(1/2) adj₂(P h P)`. -/
theorem ma_lemma41_sigma2DM (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) (h : Mat3) (hh : h.transpose = h) :
    sigma2DM ξ h = -(1 / 2 : ℝ) • adj2 ξ (projPerp ξ * h * projPerp ξ) := by
  have hQ : projPerp ξ * h * projPerp ξ = compQ h ξ := rfl
  rw [hQ, adj2, compQ_trace hh hξ, compQ_expand hh ξ, projPerp, sigma2DM, sigma2Ric, sigma2Scalar, hξ]
  ext i j
  simp only [Matrix.neg_apply, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
  ring

/-- Lemma 4.1(1b): `σ₂(D 𝕄)(ξ)` vanishes on `{ξ ⊙ v}`. -/
theorem ma_lemma41_sigma2DM_gauge (ξ v : Vec3) (hξ : dotProduct ξ ξ = 1) :
    sigma2DM ξ (symProd ξ v) = 0 := by
  rw [ma_lemma41_sigma2DM ξ hξ (symProd ξ v) (symProd_mem_sym3 ξ v)]
  have h0 : projPerp ξ * symProd ξ v * projPerp ξ = 0 := by
    have hPξ : (projPerp ξ).mulVec ξ = 0 := projPerp_mulVec_self hξ
    have h1 : projPerp ξ * outer3 ξ v = 0 := by
      rw [mul_outer3, hPξ]; ext i j; simp [outer3]
    have h2 : outer3 v ξ * projPerp ξ = 0 := by
      rw [outer3_mul, projPerp_transpose, hPξ]; ext i j; simp [outer3]
    rw [symProd, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_add, Matrix.add_mul, h1,
      Matrix.zero_mul, Matrix.mul_assoc, h2, Matrix.mul_zero, add_zero, smul_zero]
  rw [h0]
  ext i j
  simp [adj2]

/-- Lemma 4.1(1c): `adj₂` is an involution on symmetric matrices supported on `ξ^⊥`,
so `σ₂(D 𝕄)(ξ)` maps `Sym²(ξ^⊥)` bijectively onto itself. -/
theorem ma_lemma41_adj2_involutive (ξ : Vec3) (hξ : dotProduct ξ ξ = 1)
    (Y : Mat3) (_hYs : Y.transpose = Y) (_hY : Y.mulVec ξ = 0) :
    adj2 ξ (adj2 ξ Y) = Y := by
  have htr : (adj2 ξ Y).trace = Y.trace := by
    rw [adj2, Matrix.trace_sub, Matrix.trace_smul, projPerp_trace hξ, smul_eq_mul]
    ring
  rw [adj2, htr, adj2]
  ext i j
  simp only [Matrix.sub_apply]
  ring

/-- Lemma 4.1(2a): for every symmetric `K` and every `X`, the polynomial formula `dAdjPoly K X`
is the entrywise derivative of `t ↦ adj(K + t X)` at `t = 0`. -/
theorem ma_lemma41_dAdjPoly (K X : Mat3) (_hK : K.transpose = K) (i j : Fin 3) :
    HasDerivAt (fun t : ℝ => (K + t • X).adjugate i j) (dAdjPoly K X i j) 0 := by
  have hexp : ∀ t : ℝ, (K + t • X).adjugate i j =
      K.adjugate i j + t * dAdjPoly K X i j + t ^ 2 * X.adjugate i j := by
    intro t
    rw [adjugate_eq_ch (K + t • X), adjugate_eq_ch K, adjugate_eq_ch X]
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
    simp only [dAdjPoly, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    ring
  have hfun : (fun t : ℝ => (K + t • X).adjugate i j) =
      (fun t : ℝ => K.adjugate i j + t * dAdjPoly K X i j + t ^ 2 * X.adjugate i j) :=
    funext hexp
  rw [hfun]
  have h0 : HasDerivAt (fun _ : ℝ => K.adjugate i j) 0 0 := hasDerivAt_const (0 : ℝ) _
  have h1 : HasDerivAt (fun t : ℝ => t * dAdjPoly K X i j) (1 * dAdjPoly K X i j) 0 :=
    (hasDerivAt_id (0 : ℝ)).mul_const (dAdjPoly K X i j)
  have h2 : HasDerivAt (fun t : ℝ => t ^ 2 * X.adjugate i j)
      ((2 : ℕ) * (0 : ℝ) ^ (2 - 1) * X.adjugate i j) 0 :=
    (hasDerivAt_pow 2 (0 : ℝ)).mul_const (X.adjugate i j)
  convert (h0.add h1).add h2 using 1
  ring

/-- Lemma 4.1(2b): for every symmetric `K` and unit `ξ`, `D adj_K(ξ ⊗ ξ) = adj₂(Q_ξ)`. -/
theorem ma_lemma41_dAdj_outer (K : Mat3) (hK : K.transpose = K) (ξ : Vec3)
    (hξ : dotProduct ξ ξ = 1) :
    dAdjPoly K (outer3 ξ ξ) = adj2 ξ (compQ K ξ) := by
  rw [dAdjPoly, mul_outer3, outer3_mul, hK, trace_outer3, hξ, trace_outer3,
    dotProduct_comm (K.mulVec ξ) ξ, adj2, compQ_trace hK hξ, compQ_expand hK ξ, projPerp]
  ext i j
  simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

/-- Lemma 4.1(3): for `ξ ≠ 0` and symmetric `L`, `ξ ∧ L = 0` iff `L ∈ span{ξ ⊗ ξ}`. -/
theorem ma_lemma41_codSymbol_ker (ξ : Vec3) (hξ : ξ ≠ 0) (L : Mat3) (hLs : L.transpose = L) :
    codSymbol ξ L = 0 ↔ ∃ c : ℝ, L = c • outer3 ξ ξ := by
  constructor
  · intro hcod
    have hnorm : 0 < dotProduct ξ ξ := by
      have hex : ∃ i : Fin 3, ξ i ≠ 0 := by
        by_contra hall
        push_neg at hall
        exact hξ (funext hall)
      obtain ⟨i₀, hi₀⟩ := hex
      have hsq : ∀ i : Fin 3, 0 ≤ ξ i * ξ i := fun i => mul_self_nonneg (ξ i)
      have hpos : 0 < ξ i₀ * ξ i₀ := mul_self_pos.mpr hi₀
      have hge : ξ i₀ * ξ i₀ ≤ ∑ i : Fin 3, ξ i * ξ i :=
        Finset.single_le_sum (fun i _ => hsq i) (Finset.mem_univ i₀)
      change 0 < ∑ i : Fin 3, ξ i * ξ i
      linarith
    have hne : dotProduct ξ ξ ≠ 0 := hnorm.ne'
    have hrel : ∀ a b c : Fin 3, ξ a * L b c = ξ b * L a c := by
      intro a b c
      have h0 : codSymbol ξ L a b c = 0 := by rw [hcod]; rfl
      simp only [codSymbol] at h0
      linarith
    let w : Vec3 := fun c => (dotProduct ξ ξ)⁻¹ * ∑ a : Fin 3, ξ a * L a c
    have hLw : ∀ b c : Fin 3, L b c = ξ b * w c := by
      intro b c
      have hsum : dotProduct ξ ξ * L b c = ξ b * ∑ a : Fin 3, ξ a * L a c := by
        calc dotProduct ξ ξ * L b c
            = ∑ a : Fin 3, ξ a * ξ a * L b c := by
                simp only [dotProduct, Finset.sum_mul]
          _ = ∑ a : Fin 3, ξ a * (ξ b * L a c) := by
                refine Finset.sum_congr rfl fun a _ => ?_
                rw [mul_assoc, hrel a b c]
          _ = ξ b * ∑ a : Fin 3, ξ a * L a c := by
                rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun a _ => by ring
      have := congrArg (fun x => (dotProduct ξ ξ)⁻¹ * x) hsum
      simp only [← mul_assoc, inv_mul_cancel₀ hne, one_mul] at this
      simp only [w]
      linarith
    let c₀ : ℝ := (dotProduct ξ ξ)⁻¹ * dotProduct ξ w
    have hw : ∀ c : Fin 3, w c = c₀ * ξ c := by
      intro c
      have hsym : ∀ b : Fin 3, ξ b * w c = ξ c * w b := by
        intro b
        rw [← hLw b c, ← hLw c b]
        exact congrFun (congrFun hLs c) b
      have hsum : dotProduct ξ ξ * w c = ξ c * dotProduct ξ w := by
        calc dotProduct ξ ξ * w c
            = ∑ b : Fin 3, ξ b * ξ b * w c := by simp only [dotProduct, Finset.sum_mul]
          _ = ∑ b : Fin 3, ξ b * (ξ c * w b) := by
                refine Finset.sum_congr rfl fun b _ => ?_
                rw [mul_assoc, hsym b]
          _ = ξ c * dotProduct ξ w := by
                simp only [dotProduct, Finset.mul_sum]
                refine Finset.sum_congr rfl fun b _ => by ring
      have := congrArg (fun x => (dotProduct ξ ξ)⁻¹ * x) hsum
      simp only [← mul_assoc, inv_mul_cancel₀ hne, one_mul] at this
      simp only [c₀]
      linarith
    refine ⟨c₀, ?_⟩
    ext b c
    rw [hLw b c, hw c]
    simp [outer3]
    ring
  · rintro ⟨c, rfl⟩
    funext a b c'
    simp [codSymbol, outer3]
    ring

/-! ## Finite-dimensional infrastructure for `sym3Submodule` -/

private def sym3EquivFin6 : sym3Submodule ≃ₗ[ℝ] (Fin 6 → ℝ) where
  toFun h := ![h.1 0 0, h.1 1 1, h.1 2 2, h.1 0 1, h.1 0 2, h.1 1 2]
  map_add' h₁ h₂ := by ext i; fin_cases i <;> rfl
  map_smul' r h := by ext i; fin_cases i <;> rfl
  invFun v :=
    ⟨!![v 0, v 3, v 4; v 3, v 1, v 5; v 4, v 5, v 2], by
      change (!![v 0, v 3, v 4; v 3, v 1, v 5; v 4, v 5, v 2] : Mat3).transpose = _
      ext i j; fin_cases i <;> fin_cases j <;> rfl⟩
  left_inv h := by
    apply Subtype.ext
    have h10 : h.1 1 0 = h.1 0 1 := congrFun (congrFun h.2 0) 1
    have h20 : h.1 2 0 = h.1 0 2 := congrFun (congrFun h.2 0) 2
    have h21 : h.1 2 1 = h.1 1 2 := congrFun (congrFun h.2 1) 2
    ext i j
    fin_cases i <;> fin_cases j <;> simp [h10, h20, h21]
  right_inv v := by
    ext i; fin_cases i <;> rfl

private local instance : Module.Finite ℝ sym3Submodule :=
  Module.Finite.equiv sym3EquivFin6.symm

private lemma finrank_sym3 : Module.finrank ℝ sym3Submodule = 6 := by
  rw [sym3EquivFin6.finrank_eq, Module.finrank_pi]
  simp

private noncomputable def gaugeMap (ξ : Vec3) : Vec3 →ₗ[ℝ] sym3Submodule where
  toFun v := ⟨symProd ξ v, symProd_mem_sym3 ξ v⟩
  map_add' v₁ v₂ := by
    apply Subtype.ext
    ext i j
    simp only [symProd, outer3, Submodule.coe_add, Matrix.add_apply, Matrix.smul_apply,
      Matrix.of_apply, Pi.add_apply, smul_eq_mul]
    ring
  map_smul' r v := by
    apply Subtype.ext
    ext i j
    simp only [symProd, outer3, Submodule.coe_smul_of_tower, Matrix.smul_apply, Matrix.add_apply,
      Matrix.of_apply, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
    ring

private lemma range_gaugeMap (ξ : Vec3) : LinearMap.range (gaugeMap ξ) = gaugeSubspace ξ := by
  apply le_antisymm
  · rintro h ⟨v, rfl⟩
    exact Submodule.subset_span ⟨v, rfl⟩
  · rw [gaugeSubspace, Submodule.span_le]
    rintro h ⟨v, hv⟩
    exact ⟨v, Subtype.ext hv.symm⟩

private lemma gaugeMap_injective {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    Function.Injective (gaugeMap ξ) := by
  intro v₁ v₂ h
  have hsub : gaugeMap ξ (v₁ - v₂) = 0 := by rw [map_sub, h, sub_self]
  have hmat : symProd ξ (v₁ - v₂) = 0 := congrArg Subtype.val hsub
  have hmul : (symProd ξ (v₁ - v₂)).mulVec ξ = 0 := by rw [hmat, Matrix.zero_mulVec]
  exact sub_eq_zero.mp ((symProd_mulVec_self_eq_zero_iff hξ (v₁ - v₂)).mp hmul)

private lemma finrank_gaugeSubspace {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) :
    Module.finrank ℝ (gaugeSubspace ξ) = 3 := by
  rw [← range_gaugeMap ξ, LinearMap.finrank_range_of_inj (gaugeMap_injective hξ), Module.finrank_pi]
  simp

private lemma mem_gaugeSubspace_iff (ξ : Vec3) (h : sym3Submodule) :
    h ∈ gaugeSubspace ξ ↔ ∃ v : Vec3, h.1 = symProd ξ v := by
  rw [← range_gaugeMap ξ]
  constructor
  · rintro ⟨v, rfl⟩; exact ⟨v, rfl⟩
  · rintro ⟨v, hv⟩; exact ⟨v, Subtype.ext hv.symm⟩

private lemma mem_ker_symbolFLin_iff {K : Mat3} (hKs : K.transpose = K) (hK : K.det ≠ 0)
    {ξ : Vec3} (hξ : dotProduct ξ ξ = 1) (h : sym3Submodule) :
    h ∈ LinearMap.ker (symbolFLin K ξ) ↔ ∃ c : ℝ, compQ h.1 ξ = c • compQ K ξ := by
  have hξne : ξ ≠ 0 := by
    intro h0; rw [h0, dotProduct_zero] at hξ; norm_num at hξ
  have hLsym : (dAdjInv K (sigma2DM ξ h.1)).transpose = dAdjInv K (sigma2DM ξ h.1) :=
    dAdjInv_transpose hKs (sigma2DM_transpose h.2)
  change codSymbol ξ (dAdjInv K (sigma2DM ξ h.1)) = 0 ↔ _
  rw [ma_lemma41_codSymbol_ker ξ hξne _ hLsym]
  constructor
  · rintro ⟨c, hc⟩
    have hsig : sigma2DM ξ h.1 = c • adj2 ξ (compQ K ξ) := by
      have h1 := congrArg (dAdjPoly K) hc
      rw [dAdjPoly_dAdjInv hK] at h1
      have hlin : dAdjPoly K (c • outer3 ξ ξ) = c • dAdjPoly K (outer3 ξ ξ) := by
        ext i j
        simp only [dAdjPoly, Matrix.mul_smul, Matrix.smul_mul, Matrix.trace_smul,
          Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
        ring
      rw [hlin, ma_lemma41_dAdj_outer K hKs ξ hξ] at h1
      exact h1
    rw [ma_lemma41_sigma2DM ξ hξ h.1 h.2] at hsig
    have hadj : adj2 ξ (compQ h.1 ξ) = (-2 * c) • adj2 ξ (compQ K ξ) := by
      have h2 := congrArg (fun A : Mat3 => (-2 : ℝ) • A) hsig
      simp only [smul_smul] at h2
      norm_num at h2
      simpa [compQ] using h2
    have hinv := congrArg (adj2 ξ) hadj
    have hadj_smul : adj2 ξ ((-2 * c) • adj2 ξ (compQ K ξ)) =
        (-2 * c) • adj2 ξ (adj2 ξ (compQ K ξ)) := by
      ext i j; simp only [adj2, Matrix.trace_smul, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]; ring
    rw [hadj_smul,
      ma_lemma41_adj2_involutive ξ hξ (compQ h.1 ξ) (compQ_mem_sym3 h.2 ξ) (compQ_mulVec_self hξ),
      ma_lemma41_adj2_involutive ξ hξ (compQ K ξ) (compQ_mem_sym3 hKs ξ) (compQ_mulVec_self hξ)] at hinv
    exact ⟨-2 * c, hinv⟩
  · rintro ⟨c, hc⟩
    refine ⟨-(1 / 2 : ℝ) * c, ?_⟩
    rw [ma_lemma41_sigma2DM ξ hξ h.1 h.2]
    change dAdjInv K (-(1 / 2 : ℝ) • adj2 ξ (compQ h.1 ξ)) = _
    rw [hc]
    have hadj_smul : adj2 ξ (c • compQ K ξ) = c • adj2 ξ (compQ K ξ) := by
      ext i j; simp only [adj2, Matrix.trace_smul, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]; ring
    rw [hadj_smul, smul_smul, ← ma_lemma41_dAdj_outer K hKs ξ hξ]
    have hinv_smul : dAdjInv K ((-(1 / 2 : ℝ) * c) • dAdjPoly K (outer3 ξ ξ)) =
        (-(1 / 2 : ℝ) * c) • dAdjInv K (dAdjPoly K (outer3 ξ ξ)) :=
      (dAdjInvLin K).map_smul _ _
    rw [hinv_smul, dAdjInv_dAdjPoly hK]

/-! ## Theorem B (`T3-MA-ThmB`) -/

/-- Theorem B(1b): `ker σ(ξ) = {ξ ⊙ v} ⊔ span{Q_ξ}` (a direct sum of dimension `4`). -/
theorem ma_theoremB_ker (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    LinearMap.ker (symbolFLin K ξ) =
      gaugeSubspace ξ ⊔ Submodule.span ℝ {⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩} ∧
    Disjoint (gaugeSubspace ξ) (Submodule.span ℝ {⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩}) ∧
    Module.finrank ℝ (LinearMap.ker (symbolFLin K ξ)) = 4 := by
  let qElem : sym3Submodule := ⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩
  have hqne : qElem ≠ 0 := by
    intro h0
    exact compQ_ne_zero_of_det_ne_zero hKs hK (congrArg Subtype.val h0)
  have hker_eq : LinearMap.ker (symbolFLin K ξ) =
      gaugeSubspace ξ ⊔ Submodule.span ℝ {qElem} := by
    apply le_antisymm
    · intro h hh
      obtain ⟨c, hc⟩ := (mem_ker_symbolFLin_iff hKs hK hξ h).mp hh
      let w : Vec3 := 2 • h.1.mulVec ξ - (dotProduct ξ (h.1.mulVec ξ)) • ξ
      have hdecomp : h = ⟨symProd ξ w, symProd_mem_sym3 ξ w⟩ + c • qElem := by
        apply Subtype.ext
        have hd := sym_decomp h.2 ξ
        rw [hc] at hd
        change h.1 = symProd ξ w + c • compQ K ξ
        rw [add_comm]
        exact hd
      rw [hdecomp]
      exact Submodule.add_mem_sup
        ((mem_gaugeSubspace_iff ξ _).mpr ⟨w, rfl⟩)
        (Submodule.smul_mem _ c (Submodule.subset_span (Set.mem_singleton qElem)))
    · refine sup_le ?_ ?_
      · intro h hh
        obtain ⟨v, hv⟩ := (mem_gaugeSubspace_iff ξ h).mp hh
        change codSymbol ξ (dAdjInv K (sigma2DM ξ h.1)) = 0
        rw [hv, ma_lemma41_sigma2DM_gauge ξ v hξ]
        have h0 : dAdjInv K 0 = 0 := (dAdjInvLin K).map_zero
        rw [h0]
        exact (codSymbolLin ξ).map_zero
      · rw [Submodule.span_singleton_le_iff_mem]
        rw [mem_ker_symbolFLin_iff hKs hK hξ qElem]
        refine ⟨1, ?_⟩
        simp only [qElem, one_smul, compQ]
        rw [← Matrix.mul_assoc (projPerp ξ) (projPerp ξ * K),
          ← Matrix.mul_assoc (projPerp ξ) (projPerp ξ) K,
          projPerp_mul_self hξ, Matrix.mul_assoc (projPerp ξ * K), projPerp_mul_self hξ]
  have hdisj : Disjoint (gaugeSubspace ξ) (Submodule.span ℝ {qElem}) := by
    rw [Submodule.disjoint_def]
    intro h h1 h2
    obtain ⟨v, hv⟩ := (mem_gaugeSubspace_iff ξ h).mp h1
    obtain ⟨c, hc⟩ := Submodule.mem_span_singleton.mp h2
    have heq : symProd ξ v = c • compQ K ξ := by
      rw [← hv, ← hc]; rfl
    have hmul : (symProd ξ v).mulVec ξ = 0 := by
      rw [heq, Matrix.smul_mulVec, compQ_mulVec_self hξ, smul_zero]
    have hv0 : v = 0 := (symProd_mulVec_self_eq_zero_iff hξ v).mp hmul
    apply Subtype.ext
    rw [hv, hv0]
    ext i j; simp [symProd, outer3]
  have hdim : Module.finrank ℝ (LinearMap.ker (symbolFLin K ξ)) = 4 := by
    rw [hker_eq]
    have hsum := Submodule.finrank_sup_add_finrank_inf_eq (gaugeSubspace ξ) (Submodule.span ℝ {qElem})
    rw [hdisj.eq_bot, finrank_bot, add_zero, finrank_gaugeSubspace hξ,
      finrank_span_singleton hqne] at hsum
    exact hsum
  exact ⟨hker_eq, hdisj, hdim⟩

/-- Theorem B(1a): for symmetric invertible `K` and unit `ξ`, `σ(ξ)` has rank `2`. -/
theorem ma_theoremB_rank (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    Module.finrank ℝ (LinearMap.range (symbolFLin K ξ)) = 2 := by
  have hrn := LinearMap.finrank_range_add_finrank_ker (symbolFLin K ξ)
  have hker := (ma_theoremB_ker K hKs hK ξ hξ).2.2
  rw [finrank_sym3, hker] at hrn
  omega

/-- Theorem B(2): on `TT_ξ`, `σ(ξ)` is injective iff `ξᵀ T₁ ξ ≠ 0`. -/
theorem ma_theoremB_TT_injective_iff (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    LinearMap.ker ((symbolFLin K ξ).domRestrict (TTAt ξ)) = ⊥ ↔
      dotProduct ξ ((firstNewton K).mulVec ξ) ≠ 0 := by
  have hker_eq := (ma_theoremB_ker K hKs hK ξ hξ).1
  have htrQ : (compQ K ξ).trace = dotProduct ξ ((firstNewton K).mulVec ξ) :=
    compQ_trace_eq_firstNewton hKs hξ
  constructor
  · intro hinj htr0
    have hQ_TT : (⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩ : sym3Submodule) ∈ TTAt ξ :=
      ⟨compQ_mulVec_self hξ, by rw [htrQ, htr0]⟩
    have hQ_ker : (⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩ : sym3Submodule) ∈ LinearMap.ker (symbolFLin K ξ) := by
      rw [hker_eq]
      exact Submodule.mem_sup_right (Submodule.subset_span (Set.mem_singleton _))
    let x : TTAt ξ := ⟨⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩, hQ_TT⟩
    have hx_mem : x ∈ LinearMap.ker ((symbolFLin K ξ).domRestrict (TTAt ξ)) := hQ_ker
    rw [hinj, Submodule.mem_bot] at hx_mem
    have hQ0 : compQ K ξ = 0 := congrArg (fun y : TTAt ξ => y.1.1) hx_mem
    exact compQ_ne_zero_of_det_ne_zero hKs hK hQ0
  · intro hne
    rw [Submodule.eq_bot_iff]
    intro x hx
    have hx_ker : x.1 ∈ LinearMap.ker (symbolFLin K ξ) := hx
    obtain ⟨c, hc⟩ := (mem_ker_symbolFLin_iff hKs hK hξ x.1).mp hx_ker
    have hx_mul : x.1.1.mulVec ξ = 0 := x.2.1
    have hx_eq : x.1.1 = c • compQ K ξ := by
      have hd := sym_decomp x.1.2 ξ
      rw [hx_mul, smul_zero, dotProduct_zero, zero_smul, sub_zero] at hd
      have h0 : symProd ξ 0 = 0 := by ext i j; simp [symProd, outer3]
      rw [h0, add_zero, hc] at hd
      exact hd
    have htr_x : x.1.1.trace = 0 := x.2.2
    rw [hx_eq, Matrix.trace_smul, smul_eq_mul, htrQ] at htr_x
    have hc0 : c = 0 := (mul_eq_zero.mp htr_x).resolve_right hne
    apply Subtype.ext; apply Subtype.ext
    rw [hx_eq, hc0, zero_smul]
    rfl

/-- Theorem B(3): `Q_ξ` is a multiple of `P` for every unit `ξ` iff `K` is a scalar multiple of `I`. -/
theorem ma_theoremB_umbilic_iff (K : Mat3) (hKs : K.transpose = K) :
    (∀ ξ : Vec3, dotProduct ξ ξ = 1 → ∃ c : ℝ, compQ K ξ = c • projPerp ξ) ↔
      ∃ c : ℝ, K = c • (1 : Mat3) := by
  constructor
  · intro h
    have h0_unit : dotProduct (![1, 0, 0] : Vec3) ![1, 0, 0] = 1 := by
      simp [dotProduct, Fin.sum_univ_three]
    have h1_unit : dotProduct (![0, 1, 0] : Vec3) ![0, 1, 0] = 1 := by
      simp [dotProduct, Fin.sum_univ_three]
    have h2_unit : dotProduct (![0, 0, 1] : Vec3) ![0, 0, 1] = 1 := by
      simp [dotProduct, Fin.sum_univ_three]
    obtain ⟨c₀, hc₀⟩ := h ![1, 0, 0] h0_unit
    obtain ⟨c₁, hc₁⟩ := h ![0, 1, 0] h1_unit
    obtain ⟨c₂, hc₂⟩ := h ![0, 0, 1] h2_unit
    have e0_11 := congrFun (congrFun hc₀ 1) 1
    have e0_22 := congrFun (congrFun hc₀ 2) 2
    have e0_12 := congrFun (congrFun hc₀ 1) 2
    have e1_00 := congrFun (congrFun hc₁ 0) 0
    have e1_22 := congrFun (congrFun hc₁ 2) 2
    have e1_02 := congrFun (congrFun hc₁ 0) 2
    have e2_00 := congrFun (congrFun hc₂ 0) 0
    have e2_11 := congrFun (congrFun hc₂ 1) 1
    have e2_01 := congrFun (congrFun hc₂ 0) 1
    simp [compQ, projPerp, outer3, Matrix.mul_apply, Fin.sum_univ_three] at e0_11 e0_22 e0_12 e1_00 e1_22 e1_02 e2_00 e2_11 e2_01
    have h10 : K 1 0 = K 0 1 := congrFun (congrFun hKs 0) 1
    have h20 : K 2 0 = K 0 2 := congrFun (congrFun hKs 0) 2
    have h21 : K 2 1 = K 1 2 := congrFun (congrFun hKs 1) 2
    refine ⟨c₀, ?_⟩
    ext i j
    have hi : i = 0 ∨ i = 1 ∨ i = 2 := by fin_cases i <;> simp
    have hj : j = 0 ∨ j = 1 ∨ j = 2 := by fin_cases j <;> simp
    rcases hi with rfl | rfl | rfl <;> rcases hj with rfl | rfl | rfl <;>
      simp [h10, h20, h21] <;> linarith
  · rintro ⟨c, rfl⟩ ξ hξ
    refine ⟨c, ?_⟩
    rw [compQ, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, projPerp_mul_self hξ]

/-! ## Corollary 4.2 (`T3-MA-Cor42`) -/

/-- Corollary 4.2(1): `ker σ(ξ) = {ξ ⊙ v} ⊕ span{K}` (direct sum). -/
theorem ma_cor42_ker_immersions (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    LinearMap.ker (symbolFLin K ξ) =
      gaugeSubspace ξ ⊔ Submodule.span ℝ {⟨K, hKs⟩} ∧
    Disjoint (gaugeSubspace ξ) (Submodule.span ℝ {⟨K, hKs⟩}) := by
  have hker := (ma_theoremB_ker K hKs hK ξ hξ).1
  let w : Vec3 := 2 • K.mulVec ξ - (dotProduct ξ (K.mulVec ξ)) • ξ
  have hKdecomp : (⟨K, hKs⟩ : sym3Submodule) =
      ⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩ + ⟨symProd ξ w, symProd_mem_sym3 ξ w⟩ :=
    Subtype.ext (sym_decomp hKs ξ)
  have hw_mem : (⟨symProd ξ w, symProd_mem_sym3 ξ w⟩ : sym3Submodule) ∈ gaugeSubspace ξ :=
    (mem_gaugeSubspace_iff ξ _).mpr ⟨w, rfl⟩
  constructor
  · rw [hker]
    apply le_antisymm
    · refine sup_le le_sup_left ?_
      rw [Submodule.span_singleton_le_iff_mem]
      have hQeq : (⟨compQ K ξ, compQ_mem_sym3 hKs ξ⟩ : sym3Submodule) =
          ⟨K, hKs⟩ - ⟨symProd ξ w, symProd_mem_sym3 ξ w⟩ := eq_sub_of_add_eq hKdecomp.symm
      rw [hQeq]
      exact Submodule.sub_mem _ (Submodule.mem_sup_right (Submodule.subset_span (Set.mem_singleton _)))
        (Submodule.mem_sup_left hw_mem)
    · refine sup_le le_sup_left ?_
      rw [Submodule.span_singleton_le_iff_mem, hKdecomp, add_comm]
      exact Submodule.add_mem_sup hw_mem (Submodule.subset_span (Set.mem_singleton _))
  · rw [Submodule.disjoint_def]
    intro h h1 h2
    obtain ⟨v, hv⟩ := (mem_gaugeSubspace_iff ξ h).mp h1
    obtain ⟨c, hc⟩ := Submodule.mem_span_singleton.mp h2
    have heq : c • K = symProd ξ v := by
      have := congrArg Subtype.val hc
      change c • K = h.1 at this
      rw [this, hv]
    have hdet : c ^ 3 * K.det = 0 := by
      have hd := congrArg Matrix.det heq
      rw [Matrix.det_smul, Fintype.card_fin, det_symProd_eq_zero] at hd
      exact hd
    have hc0 : c = 0 := by
      have hpow : c ^ 3 = 0 := (mul_eq_zero.mp hdet).resolve_right hK
      by_contra hcne
      exact pow_ne_zero 3 hcne hpow
    rw [← hc, hc0, zero_smul]

private lemma isCompl_of_disjoint_finrank_ge {S T : Submodule ℝ sym3Submodule}
    (hdisj : Disjoint S T) (hS : 2 ≤ Module.finrank ℝ S) (hT : Module.finrank ℝ T = 4) :
    IsCompl S T := by
  have hsum := Submodule.finrank_sup_add_finrank_inf_eq S T
  rw [hdisj.eq_bot, finrank_bot, add_zero, hT] at hsum
  have hle : Module.finrank ℝ (S ⊔ T : Submodule ℝ sym3Submodule) ≤ 6 := by
    rw [← finrank_sym3]
    exact Submodule.finrank_le _
  have htop : (S ⊔ T : Submodule ℝ sym3Submodule) = ⊤ :=
    Submodule.eq_top_of_finrank_eq (by rw [finrank_sym3]; omega)
  exact ⟨hdisj, codisjoint_iff.mpr htop⟩

/-- Corollary 4.2(2): `S_ξ` is a complement to `ker σ(ξ)` at every unit `ξ`,
and `⟨h, K⟩ = ⟨h, Q_ξ⟩` whenever `h ξ = 0`. -/
theorem ma_cor42_sliceS (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    IsCompl (sliceS K ξ) (LinearMap.ker (symbolFLin K ξ)) ∧
    (∀ h : Mat3, h.transpose = h → h.mulVec ξ = 0 → (h * K).trace = (h * compQ K ξ).trace) := by
  have hdisj : Disjoint (sliceS K ξ) (LinearMap.ker (symbolFLin K ξ)) := by
    rw [Submodule.disjoint_def]
    intro h hS hker
    obtain ⟨c, hc⟩ := (mem_ker_symbolFLin_iff hKs hK hξ h).mp hker
    have hh_eq : h.1 = c • compQ K ξ := by
      have hd := sym_decomp h.2 ξ
      rw [hS.1, smul_zero, dotProduct_zero, zero_smul, sub_zero] at hd
      have h0 : symProd ξ 0 = 0 := by ext i j; simp [symProd, outer3]
      rw [h0, add_zero, hc] at hd
      exact hd
    have htr : (h.1 * compQ K ξ).trace = 0 := hS.2
    rw [hh_eq, Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul] at htr
    have hQsym : (compQ K ξ).transpose = compQ K ξ := compQ_mem_sym3 hKs ξ
    have hQpos : 0 < (compQ K ξ * compQ K ξ).trace := by
      have hQne : compQ K ξ ≠ 0 := compQ_ne_zero_of_det_ne_zero hKs hK
      have hex : ∃ i j : Fin 3, compQ K ξ i j ≠ 0 := by
        by_contra hall; push_neg at hall
        exact hQne (Matrix.ext fun i j => hall i j)
      obtain ⟨i₀, j₀, hij₀⟩ := hex
      have htr_sum : (compQ K ξ * compQ K ξ).trace =
          ∑ i : Fin 3, ∑ j : Fin 3, compQ K ξ i j * compQ K ξ i j := by
        simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
        rw [← congrFun (congrFun hQsym i) j]; rfl
      rw [htr_sum]
      have hterm : 0 < compQ K ξ i₀ j₀ * compQ K ξ i₀ j₀ := mul_self_pos.mpr hij₀
      have hinner : compQ K ξ i₀ j₀ * compQ K ξ i₀ j₀ ≤
          ∑ j : Fin 3, compQ K ξ i₀ j * compQ K ξ i₀ j :=
        Finset.single_le_sum (fun j _ => mul_self_nonneg _) (Finset.mem_univ j₀)
      have houter : (∑ j : Fin 3, compQ K ξ i₀ j * compQ K ξ i₀ j) ≤
          ∑ i : Fin 3, ∑ j : Fin 3, compQ K ξ i j * compQ K ξ i j :=
        Finset.single_le_sum (fun i _ => Finset.sum_nonneg fun j _ => mul_self_nonneg _)
          (Finset.mem_univ i₀)
      linarith
    have hc0 : c = 0 := (mul_eq_zero.mp htr).resolve_right hQpos.ne'
    apply Subtype.ext
    rw [hh_eq, hc0, zero_smul]
    rfl
  let Ψ : sym3Submodule →ₗ[ℝ] (Vec3 × ℝ) :=
    { toFun := fun h => (h.1.mulVec ξ, (h.1 * compQ K ξ).trace)
      map_add' := fun h₁ h₂ =>
        Prod.ext (Matrix.add_mulVec h₁.1 h₂.1 ξ) (by simp [Matrix.add_mul, Matrix.trace_add])
      map_smul' := fun r h =>
        Prod.ext
          (by funext i
              simp only [Submodule.coe_smul_of_tower, Prod.smul_fst, Matrix.mulVec, dotProduct,
                Matrix.smul_apply, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
              refine Finset.sum_congr rfl fun j _ => by ring)
          (by simp [Matrix.smul_mul, Matrix.trace_smul]) }
  have hkerΨ : LinearMap.ker Ψ = sliceS K ξ := by
    ext h; simp [Ψ, sliceS, LinearMap.mem_ker, Prod.ext_iff]
  have hdimS : 2 ≤ Module.finrank ℝ (sliceS K ξ) := by
    have hrn := LinearMap.finrank_range_add_finrank_ker Ψ
    have hle : Module.finrank ℝ (LinearMap.range Ψ) ≤ Module.finrank ℝ (Vec3 × ℝ) :=
      Submodule.finrank_le _
    have hprod : Module.finrank ℝ (Vec3 × ℝ) = 4 := by
      rw [Module.finrank_prod, Module.finrank_pi, Module.finrank_self]
      simp
    rw [finrank_sym3, hkerΨ] at hrn
    omega
  refine ⟨isCompl_of_disjoint_finrank_ge hdisj hdimS (ma_theoremB_ker K hKs hK ξ hξ).2.2, ?_⟩
  intro h hh hmul
  conv_lhs => rw [sym_decomp hKs ξ]
  rw [Matrix.mul_add, Matrix.trace_add]
  have hzero : (h * symProd ξ (2 • K.mulVec ξ - (dotProduct ξ (K.mulVec ξ)) • ξ)).trace = 0 := by
    let w := 2 • K.mulVec ξ - (dotProduct ξ (K.mulVec ξ)) • ξ
    have h1 : (h * outer3 ξ w).trace = 0 := by
      rw [mul_outer3, hmul, trace_outer3, zero_dotProduct]
    have h2 : (h * outer3 w ξ).trace = 0 := by
      rw [mul_outer3, trace_outer3, dotProduct_comm]
      have hvec : dotProduct ξ (h.mulVec w) = dotProduct (h.transpose.mulVec ξ) w := by
        simp only [dotProduct, Matrix.mulVec, Matrix.transpose_apply, Fin.sum_univ_three]; ring
      rw [hvec, hh, hmul, zero_dotProduct]
    change (h * symProd ξ w).trace = 0
    rw [symProd, Matrix.mul_smul, Matrix.mul_add, Matrix.trace_smul, Matrix.trace_add, h1, h2,
      add_zero, smul_zero]
  rw [hzero, add_zero]

/-- Corollary 4.2(3a): `TT_ξ` is a complement to `ker σ(ξ)` iff `ξᵀ T₁ ξ ≠ 0`. -/
theorem ma_cor42_TT_compl_iff (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (ξ : Vec3) (hξ : dotProduct ξ ξ = 1) :
    IsCompl (TTAt ξ) (LinearMap.ker (symbolFLin K ξ)) ↔
      dotProduct ξ ((firstNewton K).mulVec ξ) ≠ 0 := by
  have hdisj_iff : Disjoint (TTAt ξ) (LinearMap.ker (symbolFLin K ξ)) ↔
      LinearMap.ker ((symbolFLin K ξ).domRestrict (TTAt ξ)) = ⊥ := by
    rw [Submodule.disjoint_def, Submodule.eq_bot_iff]
    constructor
    · intro hd x hx
      apply Subtype.ext
      exact hd x.1 x.2 hx
    · intro hk h hTT hker
      exact congrArg Subtype.val (hk ⟨h, hTT⟩ hker)
  rw [← ma_theoremB_TT_injective_iff K hKs hK ξ hξ, ← hdisj_iff]
  constructor
  · exact fun hc => hc.disjoint
  · intro hdisj
    let Ψ : sym3Submodule →ₗ[ℝ] (Vec3 × ℝ) :=
      { toFun := fun h => (h.1.mulVec ξ, h.1.trace)
        map_add' := fun h₁ h₂ =>
          Prod.ext (Matrix.add_mulVec h₁.1 h₂.1 ξ) (by simp [Matrix.trace_add])
        map_smul' := fun r h =>
          Prod.ext
            (by funext i
                simp only [Submodule.coe_smul_of_tower, Prod.smul_fst, Matrix.mulVec, dotProduct,
                  Matrix.smul_apply, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
                refine Finset.sum_congr rfl fun j _ => by ring)
            (by simp [Matrix.trace_smul]) }
    have hkerΨ : LinearMap.ker Ψ = TTAt ξ := by
      ext h; simp [Ψ, TTAt, LinearMap.mem_ker, Prod.ext_iff]
    have hdimTT : 2 ≤ Module.finrank ℝ (TTAt ξ) := by
      have hrn := LinearMap.finrank_range_add_finrank_ker Ψ
      have hle : Module.finrank ℝ (LinearMap.range Ψ) ≤ Module.finrank ℝ (Vec3 × ℝ) :=
        Submodule.finrank_le _
      have hprod : Module.finrank ℝ (Vec3 × ℝ) = 4 := by
        rw [Module.finrank_prod, Module.finrank_pi, Module.finrank_self]
        simp
      rw [finrank_sym3, hkerΨ] at hrn
      omega
    exact isCompl_of_disjoint_finrank_ge hdisj hdimTT (ma_theoremB_ker K hKs hK ξ hξ).2.2

/-- Corollary 4.2(3b): for ordered principal curvatures `k₁ ≤ k₂ ≤ k₃` (`K = diag(k₁, k₂, k₃)`),
a nonzero TT-characteristic covector exists iff `k₁ + k₂ ≤ 0 ∧ 0 ≤ k₂ + k₃`. -/
theorem ma_cor42_TT_char_iff (k₁ k₂ k₃ : ℝ) (h12 : k₁ ≤ k₂) (h23 : k₂ ≤ k₃) :
    (∃ ξ : Vec3, ξ ≠ 0 ∧ dotProduct ξ ((firstNewton (Matrix.diagonal ![k₁, k₂, k₃])).mulVec ξ) = 0) ↔
      (k₁ + k₂ ≤ 0 ∧ 0 ≤ k₂ + k₃) := by
  have hquad : ∀ ξ : Vec3,
      dotProduct ξ ((firstNewton (Matrix.diagonal ![k₁, k₂, k₃])).mulVec ξ) =
        (k₂ + k₃) * ξ 0 ^ 2 + (k₁ + k₃) * ξ 1 ^ 2 + (k₁ + k₂) * ξ 2 ^ 2 := by
    intro ξ
    simp [firstNewton, Matrix.trace, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
    ring
  constructor
  · rintro ⟨ξ, hξ, h0⟩
    rw [hquad] at h0
    have hsq_pos : 0 < ξ 0 ^ 2 + ξ 1 ^ 2 + ξ 2 ^ 2 := by
      have hex : ∃ i : Fin 3, ξ i ≠ 0 := by
        by_contra hall; push_neg at hall; exact hξ (funext hall)
      obtain ⟨i₀, hi₀⟩ := hex
      have hi : i₀ = 0 ∨ i₀ = 1 ∨ i₀ = 2 := by fin_cases i₀ <;> simp
      rcases hi with rfl | rfl | rfl <;>
        nlinarith [sq_pos_of_ne_zero hi₀, sq_nonneg (ξ 0), sq_nonneg (ξ 1), sq_nonneg (ξ 2)]
    constructor
    · by_contra hgt; push_neg at hgt
      have h13 : 0 < k₁ + k₃ := by linarith
      have h23' : 0 < k₂ + k₃ := by linarith
      nlinarith [sq_nonneg (ξ 0), sq_nonneg (ξ 1), sq_nonneg (ξ 2)]
    · by_contra hlt; push_neg at hlt
      have h13 : k₁ + k₃ < 0 := by linarith
      have h12' : k₁ + k₂ < 0 := by linarith
      nlinarith [sq_nonneg (ξ 0), sq_nonneg (ξ 1), sq_nonneg (ξ 2)]
  · rintro ⟨ha, hb⟩
    by_cases hboth : k₁ + k₂ = 0 ∧ k₂ + k₃ = 0
    · refine ⟨![1, 0, 0], ?_, ?_⟩
      · intro h0; have := congrFun h0 0; norm_num at this
      · rw [hquad]; simp [hboth.1, hboth.2]
    · let ξ : Vec3 := ![Real.sqrt (-(k₁ + k₂)), 0, Real.sqrt (k₂ + k₃)]
      have hsq0 : Real.sqrt (-(k₁ + k₂)) ^ 2 = -(k₁ + k₂) := Real.sq_sqrt (by linarith)
      have hsq2 : Real.sqrt (k₂ + k₃) ^ 2 = k₂ + k₃ := Real.sq_sqrt hb
      refine ⟨ξ, ?_, ?_⟩
      · intro h0
        have hz0 : Real.sqrt (-(k₁ + k₂)) = 0 := congrFun h0 0
        have hz2 : Real.sqrt (k₂ + k₃) = 0 := congrFun h0 2
        have h1 : -(k₁ + k₂) = 0 := by rw [← hsq0, hz0]; norm_num
        have h2 : k₂ + k₃ = 0 := by rw [← hsq2, hz2]; norm_num
        exact hboth ⟨by linarith, h2⟩
      · rw [hquad]
        simp only [ξ, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
          Matrix.tail_cons, Matrix.head_cons, hsq0, hsq2]
        ring

private lemma firstNewton_posDef_of_posDef {K : Mat3} (hK : K.PosDef) :
    (firstNewton K).PosDef := by
  have hH : K.IsHermitian := hK.isHermitian
  let U := hH.eigenvectorUnitary
  let e : Fin 3 → ℝ := hH.eigenvalues
  have he : ∀ i : Fin 3, 0 < e i := fun i => hK.eigenvalues_pos i
  have hspec : K = (U : Mat3) * Matrix.diagonal e * star (U : Mat3) := by
    simpa [U, e, Unitary.conjStarAlgAut_apply, Function.comp_def] using hH.spectral_theorem
  have htr : K.trace = e 0 + e 1 + e 2 := by
    have ht := hH.trace_eq_sum_eigenvalues
    rw [Fin.sum_univ_three] at ht
    simpa [e] using ht
  let d : Fin 3 → ℝ := fun i => (e 0 + e 1 + e 2) - e i
  have hd_pos : ∀ i : Fin 3, 0 < d i := by
    intro i
    have hi : i = 0 ∨ i = 1 ∨ i = 2 := by fin_cases i <;> simp
    rcases hi with rfl | rfl | rfl <;> simp only [d] <;> linarith [he 0, he 1, he 2]
  have hFN : firstNewton K = (U : Mat3) * Matrix.diagonal d * star (U : Mat3) := by
    have hU : (U : Mat3) * star (U : Mat3) = 1 := Unitary.coe_mul_star_self U
    rw [firstNewton, htr, hspec]
    have hdiag : (e 0 + e 1 + e 2) • (1 : Mat3) - Matrix.diagonal e = Matrix.diagonal d := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [d]
    calc (e 0 + e 1 + e 2) • (1 : Mat3) - (U : Mat3) * Matrix.diagonal e * star (U : Mat3)
        = (U : Mat3) * ((e 0 + e 1 + e 2) • (1 : Mat3)) * star (U : Mat3) -
            (U : Mat3) * Matrix.diagonal e * star (U : Mat3) := by
              rw [Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul, hU]
      _ = (U : Mat3) * ((e 0 + e 1 + e 2) • (1 : Mat3) - Matrix.diagonal e) * star (U : Mat3) := by
              rw [Matrix.mul_sub, Matrix.sub_mul]
      _ = (U : Mat3) * Matrix.diagonal d * star (U : Mat3) := by rw [hdiag]
  rw [hFN]
  have hdiagPD : (Matrix.diagonal d).PosDef := Matrix.posDef_diagonal_iff.mpr hd_pos
  have hu : IsUnit (U : Mat3) := Unitary.isUnit_coe
  exact (Matrix.IsUnit.posDef_star_right_conjugate_iff hu).mpr hdiagPD

/-- Corollary 4.2(3c): on the convex branch (`K` definite, `K.PosDef ∨ (-K).PosDef`),
`T₁` is definite so no TT-characteristic covector exists. -/
theorem ma_cor42_convex_TT_admissible (K : Mat3) (hK : K.PosDef ∨ (-K).PosDef) :
    (firstNewton K).PosDef ∨ (-(firstNewton K)).PosDef := by
  rcases hK with hpos | hneg
  · exact Or.inl (firstNewton_posDef_of_posDef hpos)
  · right
    have heq : -(firstNewton K) = firstNewton (-K) := by
      ext i j
      simp [firstNewton, Matrix.trace_neg]
      ring
    rw [heq]
    exact firstNewton_posDef_of_posDef hneg

end KS.Challenge
