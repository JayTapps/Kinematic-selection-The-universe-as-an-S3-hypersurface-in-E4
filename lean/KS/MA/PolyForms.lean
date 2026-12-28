import KS.Defs.MA
import KS.MA.Adjugate
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Proved MA §8 — Polynomial Forms `𝒯`, `ℛ`, Degenerate Locus, and Rivertz Span (`KS.MA.PolyForms`)

Targets:
- `Challenge/MAProp81.lean` (`T1-MA-Prop8.1`: `ma_prop81_polyT_eq`, `ma_prop81_polyR_eq`,
  `ma_prop81_equiv_on_U`, `ma_prop81_trace_zero`, `ma_prop81_cyclic_identity`, `ma_prop81_dualW`);
- `Challenge/MAProp82.lean` (`T3-MA-Prop82`: `ma_prop82_rank_adjugate`,
  `ma_prop82_rank2_not_adjugate`, `ma_prop82_rank_le_one_silent`, `ma_prop82_rank2_condition`);
- `Challenge/MATheorem86.lean` (`T3-MA-Thm86`: `ma_theorem86_rivertz_span_W`).
-/

namespace KS.Challenge

open KS.Defs

private lemma fin3_or (i : Fin 3) : i = 0 ∨ i = 1 ∨ i = 2 := by
  fin_cases i <;> simp

/-! ## Helpers for Proposition 8.1 -/

private lemma det_smul_dAdjPoly_eq (M Y : Mat3) :
    M.det • dAdjPoly M Y = (M.adjugate * Y).trace • M.adjugate - M.adjugate * Y * M.adjugate := by
  have hmul : M * dAdjPoly M Y + Y * M.adjugate = (M.adjugate * Y).trace • (1 : Mat3) := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [dAdjPoly, Matrix.adjugate_fin_three, Matrix.mul_apply, Matrix.vecMul, dotProduct,
        Matrix.trace, Fin.sum_univ_three] <;> ring
  calc M.det • dAdjPoly M Y
      = (M.adjugate * M) * dAdjPoly M Y := by rw [Matrix.adjugate_mul, Matrix.smul_mul, Matrix.one_mul]
    _ = M.adjugate * (M * dAdjPoly M Y) := by rw [Matrix.mul_assoc]
    _ = M.adjugate * ((M.adjugate * Y).trace • (1 : Mat3) - Y * M.adjugate) := by
          rw [eq_sub_of_add_eq hmul]
    _ = (M.adjugate * Y).trace • M.adjugate - M.adjugate * Y * M.adjugate := by
          rw [Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one, Matrix.mul_assoc]

private lemma kTilde_eq_inv_sqrt_smul_adj (M : Mat3) (hdet : 0 < M.det) :
    kTilde M = (Real.sqrt M.det)⁻¹ • M.adjugate := by
  have hne : M.det ≠ 0 := hdet.ne'
  have hs : Real.sqrt M.det ≠ 0 := (Real.sqrt_pos.mpr hdet).ne'
  rw [kTilde, Matrix.inv_def, Ring.inverse_eq_inv, smul_smul]
  congr 1
  have hsq : Real.sqrt M.det * Real.sqrt M.det = M.det := Real.mul_self_sqrt hdet.le
  field_simp [hne, hs]
  linarith

private lemma kTilde_det_eq_sqrt (M : Mat3) (hdet : 0 < M.det) :
    (kTilde M).det = Real.sqrt M.det := by
  have hs : Real.sqrt M.det ≠ 0 := (Real.sqrt_pos.mpr hdet).ne'
  rw [kTilde_eq_inv_sqrt_smul_adj M hdet, Matrix.det_smul, Fintype.card_fin, ma_det_adjugate]
  have hsq : Real.sqrt M.det ^ 2 = M.det := Real.sq_sqrt hdet.le
  have hpow : Real.sqrt M.det ^ 4 = M.det ^ 2 := by
    have : Real.sqrt M.det ^ 4 = (Real.sqrt M.det ^ 2) ^ 2 := by ring
    rw [this, hsq]
  field_simp [hs]
  linarith

private lemma scale_dAdjInv_kTilde (M Y : Mat3) (hdet : 0 < M.det) :
    (2 * (M.det * Real.sqrt M.det)) • dAdjInv (kTilde M) Y =
      (M.adjugate * Y).trace • M.adjugate - (2 : ℝ) • (M.adjugate * Y * M.adjugate) := by
  have hφ : Real.sqrt M.det ≠ 0 := (Real.sqrt_pos.mpr hdet).ne'
  have hφ2 : Real.sqrt M.det ^ 2 = M.det := Real.sq_sqrt hdet.le
  rw [dAdjInv, kTilde_det_eq_sqrt M hdet, kTilde_eq_inv_sqrt_smul_adj M hdet]
  rw [Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul, Matrix.smul_mul, Matrix.mul_smul]
  rw [smul_smul, smul_smul, smul_smul]
  ext i j
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  set s : ℝ := Real.sqrt M.det
  rw [← hφ2]
  field_simp [hφ]

private lemma two_det_dAdjPoly_sub (M Y : Mat3) (hdet : 0 < M.det) :
    (2 * M.det) • dAdjPoly M Y - (M.adjugate * Y).trace • M.adjugate =
      (2 * (M.det * Real.sqrt M.det)) • dAdjInv (kTilde M) Y := by
  rw [scale_dAdjInv_kTilde M Y hdet]
  have h1 := det_smul_dAdjPoly_eq M Y
  have h2 : (2 * M.det) • dAdjPoly M Y = (2 : ℝ) • (M.det • dAdjPoly M Y) := by
    rw [smul_smul]
  rw [h2, h1, smul_sub, smul_smul]
  ext i j
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

private lemma dAdjInv_kTilde_mul_M (M Y : Mat3) (hdet : 0 < M.det) :
    Real.sqrt M.det • (dAdjInv (kTilde M) Y * M) =
      ((1 / 2 : ℝ) * (M.adjugate * Y).trace) • (1 : Mat3) - M.adjugate * Y := by
  have hne : M.det ≠ 0 := hdet.ne'
  have h1 := congrArg (fun A : Mat3 => A * M) (scale_dAdjInv_kTilde M Y hdet)
  simp only [Matrix.smul_mul, Matrix.sub_mul] at h1
  rw [Matrix.mul_assoc (M.adjugate * Y) M.adjugate M, Matrix.adjugate_mul, Matrix.mul_smul,
    Matrix.mul_one] at h1
  ext i j
  have hij := congrFun (congrFun h1 i) j
  simp only [Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul] at hij ⊢
  field_simp [hne] at hij ⊢
  linarith

/-! ## Proposition 8.1 (`T1-MA-Prop8.1`) -/

/-- Proposition 8.1(1): on `{det 𝕄 > 0}`, `𝒯 = 2 (det 𝕄)^{3/2} F`. -/
theorem ma_prop81_polyT_eq (M : Mat3) (dM : JetM)
    (_hMs : M.transpose = M) (_hdMs : ∀ a, (dM a).transpose = dM a) (hdet : 0 < M.det)
    (a b c : Fin 3) :
    polyT M dM a b c = 2 * (M.det * Real.sqrt M.det) * codKTilde M dM a b c := by
  have ha := congrFun (congrFun (two_det_dAdjPoly_sub M (dM a) hdet) b) c
  have hb := congrFun (congrFun (two_det_dAdjPoly_sub M (dM b) hdet) a) c
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul] at ha hb
  simp only [polyT, dPolyP, dDetM, polyP, codKTilde]
  linarith

/-- Proposition 8.1(2): on `{det 𝕄 > 0}`, `ℛ_{ab}^d = √(det 𝕄) ∑_c F_{ab}^c 𝕄_c^d`. -/
theorem ma_prop81_polyR_eq (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdet : 0 < M.det)
    (a b d : Fin 3) :
    polyR M dM a b d = Real.sqrt M.det * ∑ c : Fin 3, codKTilde M dM a b c * M c d := by
  have hPs : M.adjugate.transpose = M.adjugate := by
    rw [Matrix.adjugate_transpose, hMs]
  have hsym : ∀ u : Fin 3, ∀ i j : Fin 3, (dM u * M.adjugate) j i = (M.adjugate * dM u) i j := by
    intro u i j
    have htr : (dM u * M.adjugate).transpose = M.adjugate * dM u := by
      rw [Matrix.transpose_mul, hPs, hdMs u]
    exact congrFun (congrFun htr i) j
  have ha := congrFun (congrFun (dAdjInv_kTilde_mul_M M (dM a) hdet) b) d
  have hb := congrFun (congrFun (dAdjInv_kTilde_mul_M M (dM b) hdet) a) d
  simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul] at ha hb
  have hsum : ∑ c : Fin 3, codKTilde M dM a b c * M c d =
      (dAdjInv (kTilde M) (dM a) * M) b d - (dAdjInv (kTilde M) (dM b) * M) a d := by
    simp only [codKTilde, Matrix.mul_apply, sub_mul, Finset.sum_sub_distrib]
  rw [hsum, mul_sub, ha, hb]
  simp only [polyR, dDetM, polyP, hsym a b d, hsym b a d]
  ring

/-- Proposition 8.1(3): on `{det 𝕄 > 0}`, `𝒯 = 0 ↔ ℛ = 0 ↔ F = 0`. -/
theorem ma_prop81_equiv_on_U (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdet : 0 < M.det) :
    (polyT M dM = 0 ↔ codKTilde M dM = 0) ∧ (polyR M dM = 0 ↔ codKTilde M dM = 0) := by
  have hφ : Real.sqrt M.det ≠ 0 := (Real.sqrt_pos.mpr hdet).ne'
  have hc : 2 * (M.det * Real.sqrt M.det) ≠ 0 :=
    mul_ne_zero two_ne_zero (mul_ne_zero hdet.ne' hφ)
  have hu : IsUnit M.det := isUnit_iff_ne_zero.mpr hdet.ne'
  constructor
  · constructor
    · intro hT
      funext a b c
      have h0 : polyT M dM a b c = 0 := by rw [hT]; rfl
      rw [ma_prop81_polyT_eq M dM hMs hdMs hdet a b c] at h0
      exact (mul_eq_zero.mp h0).resolve_left hc
    · intro hF
      funext a b c
      rw [ma_prop81_polyT_eq M dM hMs hdMs hdet a b c, hF]
      simp
  · constructor
    · intro hR
      funext a b c
      have hsum : ∀ d : Fin 3, ∑ k : Fin 3, codKTilde M dM a b k * M k d = 0 := by
        intro d
        have h0 : polyR M dM a b d = 0 := by rw [hR]; rfl
        rw [ma_prop81_polyR_eq M dM hMs hdMs hdet a b d] at h0
        exact (mul_eq_zero.mp h0).resolve_left hφ
      have hmul : ∑ d : Fin 3, (∑ k : Fin 3, codKTilde M dM a b k * M k d) * M⁻¹ d c = 0 := by
        simp [hsum]
      have hswap : ∑ d : Fin 3, (∑ k : Fin 3, codKTilde M dM a b k * M k d) * M⁻¹ d c =
          ∑ k : Fin 3, codKTilde M dM a b k * (M * M⁻¹) k c := by
        simp only [Finset.sum_mul, Matrix.mul_apply, Finset.mul_sum, mul_assoc]
        exact Finset.sum_comm
      rw [hswap, Matrix.mul_nonsing_inv M hu] at hmul
      simpa [Matrix.one_apply] using hmul
    · intro hF
      funext a b d
      rw [ma_prop81_polyR_eq M dM hMs hdMs hdet a b d, hF]
      simp

/-- Proposition 8.1(5a): under contracted Bianchi (`div 𝕄 = 0`), `∑_b ℛ_{ab}^b = 0`. -/
theorem ma_prop81_trace_zero (M : Mat3) (dM : JetM)
    (_hMs : M.transpose = M) (_hdMs : ∀ a, (dM a).transpose = dM a) (hdiv : divFreeM dM)
    (a : Fin 3) :
    ∑ b : Fin 3, polyR M dM a b b = 0 := by
  have htr : ∑ b : Fin 3, (dM a * polyP M) b b = dDetM M dM a := by
    change (dM a * polyP M).trace = (polyP M * dM a).trace
    exact Matrix.trace_mul_comm (dM a) (polyP M)
  have hterm1 :
      ∑ b : Fin 3, (1 / 2 : ℝ) *
        (dDetM M dM a * (if b = b then (1 : ℝ) else 0) -
          dDetM M dM b * (if a = b then (1 : ℝ) else 0)) = dDetM M dM a := by
    rcases fin3_or a with rfl | rfl | rfl <;>
      simp only [Fin.sum_univ_three, ↓reduceIte, Fin.isValue, Fin.reduceEq] <;> ring
  have hterm3 : ∑ b : Fin 3, (dM b * polyP M) b a = 0 := by
    simp only [Matrix.mul_apply]
    rw [Finset.sum_comm]
    refine Finset.sum_eq_zero fun c _ => ?_
    rw [← Finset.sum_mul]
    have hc : ∑ b : Fin 3, dM b b c = 0 := hdiv c
    rw [hc, zero_mul]
  have hexp : ∑ b : Fin 3, polyR M dM a b b =
      (∑ b : Fin 3, (1 / 2 : ℝ) *
        (dDetM M dM a * (if b = b then (1 : ℝ) else 0) -
          dDetM M dM b * (if a = b then (1 : ℝ) else 0))) -
      (∑ b : Fin 3, (dM a * polyP M) b b) +
      (∑ b : Fin 3, (dM b * polyP M) b a) := by
    simp only [polyR, Finset.sum_add_distrib, Finset.sum_sub_distrib]
  rw [hexp, hterm1, htr, hterm3]
  ring

/-- Proposition 8.1(5b): the cyclic identity `∑_{cyc(a,b,c)} ∑_d ℛ_{ab}^d ℙ_{dc} = 0` holds identically. -/
theorem ma_prop81_cyclic_identity (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a)
    (a b c : Fin 3) :
    (∑ d : Fin 3, polyR M dM a b d * polyP M d c) +
    (∑ d : Fin 3, polyR M dM b c d * polyP M d a) +
    (∑ d : Fin 3, polyR M dM c a d * polyP M d b) = 0 := by
  have hPs : (polyP M).transpose = polyP M := by
    rw [polyP, Matrix.adjugate_transpose, hMs]
  have hP_sym : ∀ i j : Fin 3, polyP M i j = polyP M j i :=
    fun i j => congrFun (congrFun hPs j) i
  have hQ_sym : ∀ u : Fin 3, ∀ i j : Fin 3,
      (polyP M * dM u * polyP M) i j = (polyP M * dM u * polyP M) j i := by
    intro u i j
    have ht : (polyP M * dM u * polyP M).transpose = polyP M * dM u * polyP M := by
      rw [Matrix.transpose_mul, Matrix.transpose_mul, hPs, hdMs u, Matrix.mul_assoc]
    exact congrFun (congrFun ht j) i
  have hterm : ∀ u v w : Fin 3,
      ∑ d : Fin 3, polyR M dM u v d * polyP M d w =
        (1 / 2 : ℝ) * (dDetM M dM u * polyP M v w - dDetM M dM v * polyP M u w) -
        (polyP M * dM u * polyP M) v w + (polyP M * dM v * polyP M) u w := by
    intro u v w
    have h1 : ∀ k i : Fin 3,
        ∑ d : Fin 3, (dM k * polyP M) d i * polyP M d w = (polyP M * dM k * polyP M) i w := by
      intro k i
      have htr : (dM k * polyP M).transpose = polyP M * dM k := by
        rw [Matrix.transpose_mul, hPs, hdMs k]
      calc ∑ d : Fin 3, (dM k * polyP M) d i * polyP M d w
          = ∑ d : Fin 3, (polyP M * dM k) i d * polyP M d w := by
              refine Finset.sum_congr rfl fun d _ => ?_
              rw [← congrFun (congrFun htr i) d]; rfl
        _ = (polyP M * dM k * polyP M) i w := by
              rw [Matrix.mul_apply]
    simp only [polyR, add_mul, sub_mul, Finset.sum_add_distrib, Finset.sum_sub_distrib, h1]
    have hdelta :
        ∑ d : Fin 3, (1 / 2 : ℝ) *
          (dDetM M dM u * (if v = d then (1 : ℝ) else 0) -
            dDetM M dM v * (if u = d then (1 : ℝ) else 0)) * polyP M d w =
          (1 / 2 : ℝ) * (dDetM M dM u * polyP M v w - dDetM M dM v * polyP M u w) := by
      rcases fin3_or u with rfl | rfl | rfl <;> rcases fin3_or v with rfl | rfl | rfl <;>
        simp only [Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, ↓reduceIte] <;> ring
    rw [hdelta]
  rw [hterm a b c, hterm b c a, hterm c a b]
  rw [hP_sym c b, hP_sym a c, hP_sym b a, hQ_sym a c b, hQ_sym b a c, hQ_sym c b a]
  ring

/-- MA §8.1 (dualisation after Prop 8.1): under contracted Bianchi (`div 𝕄 = 0`),
`W` is symmetric (`Wᵀ = W`) and satisfies the scalar identity `tr(W ℙ) = 0`. -/
theorem ma_prop81_dualW (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdiv : divFreeM dM) :
    (dualW M dM).transpose = dualW M dM ∧ (dualW M dM * polyP M).trace = 0 := by
  have h10 : ∀ d : Fin 3, polyR M dM 1 0 d = -polyR M dM 0 1 d := fun d => by simp only [polyR]; ring
  have h20 : ∀ d : Fin 3, polyR M dM 2 0 d = -polyR M dM 0 2 d := fun d => by simp only [polyR]; ring
  have h21 : ∀ d : Fin 3, polyR M dM 2 1 d = -polyR M dM 1 2 d := fun d => by simp only [polyR]; ring
  have hdiag : ∀ a d : Fin 3, polyR M dM a a d = 0 := fun a d => by simp only [polyR]; ring
  have htr0 := ma_prop81_trace_zero M dM hMs hdMs hdiv
  have ht0 := htr0 0
  have ht1 := htr0 1
  have ht2 := htr0 2
  simp only [Fin.sum_univ_three, hdiag, h10, h20, h21] at ht0 ht1 ht2
  constructor
  · ext c d
    change dualW M dM d c = dualW M dM c d
    rcases fin3_or c with rfl | rfl | rfl <;> rcases fin3_or d with rfl | rfl | rfl <;>
      simp only [dualW, Matrix.of_apply, leviCivita3, Fin.sum_univ_three, Fin.isValue,
        Fin.reduceEq, and_false, false_and, ↓reduceIte, and_true, h10, h20, h21, hdiag] <;>
      linarith
  · have hcyc := ma_prop81_cyclic_identity M dM hMs hdMs 0 1 2
    simp only [Fin.sum_univ_three, h10, h20, h21] at hcyc
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, dualW, Matrix.of_apply,
      leviCivita3, Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, and_false, false_and,
      ↓reduceIte, and_true, h10, h20, h21, hdiag]
    linarith

/-! ## Proposition 8.2 (`T3-MA-Prop82`) -/

private lemma rank_le_one_iff_outer (K : Mat3) :
    K.rank ≤ 1 ↔ ∃ u v : Vec3, K = outer3 u v := by
  constructor
  · intro hrank
    by_cases hK0 : K = 0
    · refine ⟨0, 0, ?_⟩; ext i j; simp [hK0, outer3]
    · have hex : ∃ j₀ : Fin 3, K.mulVec (Pi.single j₀ 1) ≠ 0 := by
        by_contra hall; push_neg at hall
        apply hK0
        ext i j
        have := congrFun (hall j) i
        simpa [Matrix.mulVec_single_one] using this
      obtain ⟨j₀, hj₀⟩ := hex
      let u : Vec3 := K.mulVec (Pi.single j₀ 1)
      have hu_mem : u ∈ LinearMap.range K.mulVecLin := ⟨Pi.single j₀ 1, rfl⟩
      have hspan_le : Submodule.span ℝ ({u} : Set Vec3) ≤ LinearMap.range K.mulVecLin :=
        (Submodule.span_singleton_le_iff_mem u _).mpr hu_mem
      have hspan_eq : Submodule.span ℝ ({u} : Set Vec3) = LinearMap.range K.mulVecLin := by
        have hdim1 : Module.finrank ℝ (Submodule.span ℝ ({u} : Set Vec3)) = 1 :=
          finrank_span_singleton hj₀
        have hle : Module.finrank ℝ (LinearMap.range K.mulVecLin) ≤
            Module.finrank ℝ (Submodule.span ℝ ({u} : Set Vec3)) := by
          rw [hdim1]; exact hrank
        exact Submodule.eq_of_le_of_finrank_le hspan_le hle
      have hcol : ∀ j : Fin 3, ∃ c : ℝ, K.mulVec (Pi.single j 1) = c • u := by
        intro j
        have hmem : K.mulVec (Pi.single j 1) ∈ Submodule.span ℝ ({u} : Set Vec3) := by
          rw [hspan_eq]; exact ⟨Pi.single j 1, rfl⟩
        obtain ⟨c, hc⟩ := Submodule.mem_span_singleton.mp hmem
        exact ⟨c, hc.symm⟩
      choose v hv using hcol
      refine ⟨u, v, ?_⟩
      ext i j
      have hij := congrFun (hv j) i
      simp only [Matrix.mulVec_single_one, Matrix.col_apply, Pi.smul_apply, smul_eq_mul] at hij
      simp only [outer3, Matrix.of_apply]
      rw [hij, mul_comm]
  · rintro ⟨u, v, rfl⟩
    have hle : LinearMap.range (outer3 u v).mulVecLin ≤ Submodule.span ℝ ({u} : Set Vec3) := by
      rintro _ ⟨x, rfl⟩
      have hx : (outer3 u v).mulVec x = (dotProduct v x) • u := by
        funext i
        simp only [outer3, Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.smul_apply,
          smul_eq_mul, Fin.sum_univ_three]
        ring
      change (outer3 u v).mulVec x ∈ Submodule.span ℝ ({u} : Set Vec3)
      rw [hx]
      exact Submodule.smul_mem _ _ (Submodule.subset_span (Set.mem_singleton u))
    have h1 := Submodule.finrank_mono hle
    have h2 : Module.finrank ℝ (Submodule.span ℝ ({u} : Set Vec3)) ≤ 1 := by
      by_cases hu : u = 0
      · subst hu; rw [Submodule.span_zero_singleton, finrank_bot]; norm_num
      · rw [finrank_span_singleton hu]
    exact h1.trans h2

private lemma adjugate_eq_zero_of_rank_le_one {K : Mat3} (hK : K.rank ≤ 1) :
    K.adjugate = 0 := by
  obtain ⟨u, v, rfl⟩ := (rank_le_one_iff_outer K).mp hK
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.adjugate_fin_three, outer3] <;> ring

private lemma rank_le_one_of_adjugate_eq_zero {K : Mat3} (hA : K.adjugate = 0) :
    K.rank ≤ 1 := by
  by_cases hK0 : K = 0
  · rw [hK0, Matrix.rank_zero]; norm_num
  · have hex : ∃ i₀ j₀ : Fin 3, K i₀ j₀ ≠ 0 := by
      by_contra hall; push_neg at hall
      exact hK0 (Matrix.ext fun i j => hall i j)
    obtain ⟨i₀, j₀, hij₀⟩ := hex
    have hminor : ∀ i j : Fin 3, K i₀ j₀ * K i j = K i j₀ * K i₀ j := by
      have ha00 := congrFun (congrFun hA 0) 0; have ha01 := congrFun (congrFun hA 0) 1
      have ha02 := congrFun (congrFun hA 0) 2; have ha10 := congrFun (congrFun hA 1) 0
      have ha11 := congrFun (congrFun hA 1) 1; have ha12 := congrFun (congrFun hA 1) 2
      have ha20 := congrFun (congrFun hA 2) 0; have ha21 := congrFun (congrFun hA 2) 1
      have ha22 := congrFun (congrFun hA 2) 2
      simp only [Matrix.adjugate_fin_three, Matrix.zero_apply, Matrix.of_apply,
        Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.tail_cons, Matrix.head_cons, Matrix.empty_val'] at ha00 ha01 ha02 ha10 ha11 ha12 ha20 ha21 ha22
      intro i j
      rcases fin3_or i₀ with rfl | rfl | rfl <;> rcases fin3_or j₀ with rfl | rfl | rfl <;>
        rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
        linarith
    rw [rank_le_one_iff_outer]
    refine ⟨fun i => K i j₀, fun j => (K i₀ j₀)⁻¹ * K i₀ j, ?_⟩
    ext i j
    simp only [outer3, Matrix.of_apply]
    have h := hminor i j
    field_simp [hij₀]
    linarith

private lemma det_ne_zero_of_rank_eq_three {K : Mat3} (hK : K.rank = 3) : K.det ≠ 0 := by
  have hpi : Module.finrank ℝ Vec3 = 3 := by rw [Module.finrank_pi]; simp
  have htop : LinearMap.range K.mulVecLin = ⊤ :=
    Submodule.eq_top_of_finrank_eq (by rw [hpi]; exact hK)
  have hcol : ∀ j : Fin 3, ∃ v : Vec3, K.mulVec v = Pi.single j 1 := by
    intro j
    have hmem : (Pi.single j (1 : ℝ) : Vec3) ∈ LinearMap.range K.mulVecLin := by
      rw [htop]; trivial
    exact hmem
  choose cols hcols using hcol
  let B : Mat3 := Matrix.of fun i j => cols j i
  have hKB : K * B = 1 := by
    ext i j
    have hij := congrFun (hcols j) i
    simp only [Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply, B]
    simp only [Matrix.mulVec, dotProduct, Pi.single_apply] at hij
    simpa [eq_comm] using hij
  intro hdet
  have hd := congrArg Matrix.det hKB
  rw [Matrix.det_mul, Matrix.det_one, hdet, zero_mul] at hd
  norm_num at hd

/-- Proposition 8.2(1a): for every `3×3` matrix `K`, `rank(adj K)` is `3`, `1`, or `0`
as `rank K` is `3`, `2`, or `≤ 1`. -/
theorem ma_prop82_rank_adjugate (K : Mat3) :
    (K.rank = 3 → K.adjugate.rank = 3) ∧
    (K.rank = 2 → K.adjugate.rank = 1) ∧
    (K.rank ≤ 1 → K.adjugate = 0) := by
  refine ⟨?_, ?_, fun h => adjugate_eq_zero_of_rank_le_one h⟩
  · intro h3
    have hdet : K.det ≠ 0 := det_ne_zero_of_rank_eq_three h3
    have hadj_det : K.adjugate.det ≠ 0 := by
      rw [ma_det_adjugate]; exact pow_ne_zero 2 hdet
    simpa [Fintype.card_fin] using Matrix.rank_of_det_ne_zero hadj_det
  · intro h2
    have hdet : K.det = 0 := by
      by_contra hne
      have h3 : K.rank = 3 := by simpa [Fintype.card_fin] using Matrix.rank_of_det_ne_zero hne
      omega
    have hmul0 : K * K.adjugate = 0 := by rw [Matrix.mul_adjugate, hdet, zero_smul]
    have hle1 : K.adjugate.rank ≤ 1 := by
      have hge := Matrix.rank_mul_ge K K.adjugate
      rw [hmul0, Matrix.rank_zero, Fintype.card_fin, h2] at hge
      omega
    have hne0 : K.adjugate ≠ 0 := by
      intro hA0
      have hle := rank_le_one_of_adjugate_eq_zero hA0
      omega
    have hpos : 0 < K.adjugate.rank := by
      by_contra h0
      have hrank0 : K.adjugate.rank = 0 := by omega
      have hbot : LinearMap.range K.adjugate.mulVecLin = ⊥ := Submodule.finrank_eq_zero.mp hrank0
      apply hne0
      ext i j
      have hmem : K.adjugate.mulVec (Pi.single j 1) ∈ LinearMap.range K.adjugate.mulVecLin :=
        ⟨Pi.single j 1, rfl⟩
      rw [hbot, Submodule.mem_bot] at hmem
      have hij := congrFun hmem i
      simpa [Matrix.mulVec_single_one] using hij
    omega

/-- Proposition 8.2(1b): a rank-2 matrix `M` is never `adj K` for any `K`. -/
theorem ma_prop82_rank2_not_adjugate (M : Mat3) (hM : M.rank = 2) :
    ¬ ∃ K : Mat3, K.adjugate = M := by
  rintro ⟨K, rfl⟩
  have hle : K.rank ≤ 3 := by simpa [Fintype.card_fin] using Matrix.rank_le_card_width K
  obtain ⟨h3, h2, h1⟩ := ma_prop82_rank_adjugate K
  rcases Nat.lt_or_eq_of_le hle with hlt | heq
  · rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hlt) with hlt2 | heq2
    · have h0 := h1 (Nat.le_of_lt_succ hlt2)
      rw [h0, Matrix.rank_zero] at hM; norm_num at hM
    · have := h2 heq2; omega
  · have := h3 heq; omega

/-- Proposition 8.2(2): if `rank M ≤ 1`, then `ℙ = 0`, `d(det M) = 0`, `𝒯 = 0`, and `ℛ = 0`. -/
theorem ma_prop82_rank_le_one_silent (M : Mat3) (dM : JetM) (hM : M.rank ≤ 1) :
    polyP M = 0 ∧ dDetM M dM = 0 ∧ polyT M dM = 0 ∧ polyR M dM = 0 := by
  have hP0 : polyP M = 0 := adjugate_eq_zero_of_rank_le_one hM
  have hdet0 : M.det = 0 := by
    by_contra hne
    have h3 : M.rank = 3 := by simpa [Fintype.card_fin] using Matrix.rank_of_det_ne_zero hne
    omega
  have hdDet0 : dDetM M dM = 0 := by
    funext a
    simp [dDetM, hP0]
  refine ⟨hP0, hdDet0, ?_, ?_⟩
  · funext a b c
    simp [polyT, hdet0, hdDet0, hP0]
  · funext a b d
    simp [polyR, hdDet0, hP0]

/-- Proposition 8.2(3): if `M` has rank `2` in an orthonormal eigenframe `Q` (`Qᵀ Q = 1`) with
nonzero eigenvalues `m₁, m₂` and unit kernel vector `v = fun i => Q i 2`, then
`ℙ = (m₁ m₂) • (v ⊗ v) ≠ 0`, `𝒯_{abc} = -m₁ m₂ (∂_a det M · v_b v_c - ∂_b det M · v_a v_c)`,
and `𝒯 = 0` iff `d(det M)` is a scalar multiple of `v`. -/
theorem ma_prop82_rank2_condition (Q : Mat3) (m₁ m₂ : ℝ) (dM : JetM)
    (hQ : Q.transpose * Q = 1) (hm₁ : m₁ ≠ 0) (hm₂ : m₂ ≠ 0) :
    let M : Mat3 := Q * Matrix.diagonal ![m₁, m₂, 0] * Q.transpose
    let v : Vec3 := fun i => Q i 2
    polyP M = (m₁ * m₂) • outer3 v v ∧
    polyP M ≠ 0 ∧
    (∀ a b c : Fin 3,
      polyT M dM a b c = -(m₁ * m₂) * (dDetM M dM a * v b * v c - dDetM M dM b * v a * v c)) ∧
    (polyT M dM = 0 ↔ ∃ c : ℝ, dDetM M dM = c • v) := by
  let M : Mat3 := Q * Matrix.diagonal ![m₁, m₂, 0] * Q.transpose
  let v : Vec3 := fun i => Q i 2
  have hQdet_sq : Q.det ^ 2 = 1 := by
    have hd := congrArg Matrix.det hQ
    rw [Matrix.det_mul, Matrix.det_transpose, Matrix.det_one] at hd
    linarith [sq Q.det]
  have hQdet_ne : Q.det ≠ 0 := by intro h0; rw [h0] at hQdet_sq; norm_num at hQdet_sq
  have hQinv : Q⁻¹ = Q.transpose := Matrix.inv_eq_left_inv hQ
  have hQadj : Q.adjugate = Q.det • Q.transpose := by
    rw [← hQinv, Matrix.inv_def, Ring.inverse_eq_inv, smul_smul, mul_inv_cancel₀ hQdet_ne, one_smul]
  have hQtadj : Q.transpose.adjugate = Q.det • Q := by
    rw [← Matrix.adjugate_transpose, hQadj, Matrix.transpose_smul, Matrix.transpose_transpose]
  have hdiag_adj : (Matrix.diagonal ![m₁, m₂, 0] : Mat3).adjugate = Matrix.diagonal ![0, 0, m₁ * m₂] := by
    rw [Matrix.adjugate_fin_three]
    ext i j
    rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
      simp [Matrix.tail_cons]
  have hP_eq : polyP M = (m₁ * m₂) • outer3 v v := by
    have h1 : M.adjugate = Q.transpose.adjugate * (Matrix.diagonal ![m₁, m₂, 0] : Mat3).adjugate * Q.adjugate := by
      simp only [M, Matrix.adjugate_mul_distrib, Matrix.mul_assoc]
    rw [polyP, h1, hQtadj, hQadj, hdiag_adj, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul,
      smul_smul, show Q.det * Q.det = Q.det ^ 2 by ring, hQdet_sq, one_smul]
    ext i j
    simp only [outer3, Matrix.mul_apply, Matrix.of_apply, Matrix.smul_apply, Matrix.transpose_apply,
      smul_eq_mul, Fin.sum_univ_three, v, Matrix.diagonal_apply, Fin.isValue, Fin.reduceEq,
      ↓reduceIte, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons,
      Matrix.head_cons]
    ring
  have hv_unit : dotProduct v v = 1 := by
    have h22 := congrFun (congrFun hQ 2) 2
    simpa [v, dotProduct, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three] using h22
  have hP_ne : polyP M ≠ 0 := by
    intro h0
    have htr : (polyP M).trace = 0 := by rw [h0, Matrix.trace_zero]
    rw [hP_eq, Matrix.trace_smul, smul_eq_mul] at htr
    have htr_outer : (outer3 v v).trace = 1 := by
      simpa [outer3, Matrix.trace, Matrix.diag, dotProduct, Fin.sum_univ_three] using hv_unit
    rw [htr_outer, mul_one] at htr
    exact mul_ne_zero hm₁ hm₂ htr
  have hMdet : M.det = 0 := by
    simp only [M, Matrix.det_mul, Matrix.det_diagonal, Fin.prod_univ_three,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons,
      Matrix.head_cons, mul_zero, zero_mul]
  have hT_eq : ∀ a b c : Fin 3,
      polyT M dM a b c = -(m₁ * m₂) * (dDetM M dM a * v b * v c - dDetM M dM b * v a * v c) := by
    intro a b c
    simp only [polyT, hMdet, hP_eq, outer3, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul]
    ring
  refine ⟨hP_eq, hP_ne, hT_eq, ?_⟩
  constructor
  · intro hT0
    refine ⟨dotProduct (dDetM M dM) v, ?_⟩
    funext a
    have hsum : ∑ b : Fin 3, ∑ c : Fin 3,
        (dDetM M dM a * v b * v c - dDetM M dM b * v a * v c) * (v b * v c) = 0 := by
      refine Finset.sum_eq_zero fun b _ => Finset.sum_eq_zero fun c _ => ?_
      have h0 : polyT M dM a b c = 0 := by rw [hT0]; rfl
      rw [hT_eq a b c] at h0
      have hfac : dDetM M dM a * v b * v c - dDetM M dM b * v a * v c = 0 :=
        (mul_eq_zero.mp h0).resolve_left (neg_ne_zero.mpr (mul_ne_zero hm₁ hm₂))
      rw [hfac, zero_mul]
    have hexpand : ∑ b : Fin 3, ∑ c : Fin 3,
        (dDetM M dM a * v b * v c - dDetM M dM b * v a * v c) * (v b * v c) =
        (dDetM M dM a * dotProduct v v - dotProduct (dDetM M dM) v * v a) * dotProduct v v := by
      rcases fin3_or a with rfl | rfl | rfl <;>
        (simp only [dotProduct, Fin.sum_univ_three]; ring)
    rw [hexpand, hv_unit] at hsum
    simp only [Pi.smul_apply, smul_eq_mul]
    linarith
  · rintro ⟨c, hc⟩
    funext a b k
    rw [hT_eq a b k, hc]
    simp only [Pi.smul_apply, Pi.zero_apply, smul_eq_mul, v]
    ring

/-! ## Theorem 8.6 (`T3-MA-Thm86`): Rivertz's polynomials span `W` -/

noncomputable section

/-- Subspace of `CurvJet3 → ℝ` spanned by the six symmetric components `W^{cd}` (`c ≤ d`). -/
def spanW : Submodule ℝ (CurvJet3 → ℝ) :=
  Submodule.span ℝ { f : CurvJet3 → ℝ | ∃ c d : Fin 3, f = fun J => jetW J c d }

/-- Subspace of `CurvJet3 → ℝ` spanned by the frame relabellings of Rivertz's `r₁` and `r₂`
(which generate Rivertz's six-dimensional space, MA §8.4). -/
def spanRivertz : Submodule ℝ (CurvJet3 → ℝ) :=
  Submodule.span ℝ
    ({ f : CurvJet3 → ℝ | ∃ σ : Equiv.Perm (Fin 3), f = fun J => rivertzR1 (relabelJet σ J) } ∪
     { f : CurvJet3 → ℝ | ∃ σ : Equiv.Perm (Fin 3), f = fun J => rivertzR2 (relabelJet σ J) })

private lemma curvJet3_R_diag1 (J : CurvJet3) (i k l : Fin 3) : J.R i i k l = 0 := by
  have h := J.R_skew1 i i k l; linarith

private lemma curvJet3_R_diag2 (J : CurvJet3) (i j k : Fin 3) : J.R i j k k = 0 := by
  have h := J.R_skew2 i j k k; linarith

private lemma curvJet3_S_diag1 (J : CurvJet3) (i k l m : Fin 3) : J.S i i k l m = 0 := by
  have h := J.S_skew1 i i k l m; linarith

private lemma curvJet3_S_diag2 (J : CurvJet3) (i j k m : Fin 3) : J.S i j k k m = 0 := by
  have h := J.S_skew2 i j k k m; linarith

private lemma jetM_val (J : CurvJet3) :
    jetM J 0 0 = J.R 1 2 1 2 ∧ jetM J 0 1 = -J.R 0 2 1 2 ∧ jetM J 0 2 = J.R 0 1 1 2 ∧
    jetM J 1 0 = -J.R 0 2 1 2 ∧ jetM J 1 1 = J.R 0 2 0 2 ∧ jetM J 1 2 = -J.R 0 1 0 2 ∧
    jetM J 2 0 = J.R 0 1 1 2 ∧ jetM J 2 1 = -J.R 0 1 0 2 ∧ jetM J 2 2 = J.R 0 1 0 1 := by
  have hr00 := curvJet3_R_diag1 J
  have hs00 := curvJet3_R_diag2 J
  have hr10 : ∀ k l, J.R 1 0 k l = -J.R 0 1 k l := fun k l => J.R_skew1 0 1 k l
  have hr20 : ∀ k l, J.R 2 0 k l = -J.R 0 2 k l := fun k l => J.R_skew1 0 2 k l
  have hr21 : ∀ k l, J.R 2 1 k l = -J.R 1 2 k l := fun k l => J.R_skew1 1 2 k l
  have hs10 : ∀ i j, J.R i j 1 0 = -J.R i j 0 1 := fun i j => J.R_skew2 i j 0 1
  have hs20 : ∀ i j, J.R i j 2 0 = -J.R i j 0 2 := fun i j => J.R_skew2 i j 0 2
  have hs21 : ∀ i j, J.R i j 2 1 = -J.R i j 1 2 := fun i j => J.R_skew2 i j 1 2
  have hp1 : J.R 0 2 0 1 = J.R 0 1 0 2 := J.R_pair 0 1 0 2
  have hp2 : J.R 1 2 0 1 = J.R 0 1 1 2 := J.R_pair 0 1 1 2
  have hp3 : J.R 1 2 0 2 = J.R 0 2 1 2 := J.R_pair 0 2 1 2
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp only [jetM, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, Matrix.of_apply,
      Matrix.trace, Matrix.diag, smul_eq_mul, Fin.sum_univ_three, Fin.isValue, Fin.reduceEq,
      ↓reduceIte, hr00, hs00, hr10, hr20, hr21, hs10, hs20, hs21, hp1, hp2, hp3]; ring)

private lemma jetDM_val (J : CurvJet3) (m : Fin 3) :
    jetDM J m 0 0 = J.S 1 2 1 2 m ∧ jetDM J m 0 1 = -J.S 0 2 1 2 m ∧ jetDM J m 0 2 = J.S 0 1 1 2 m ∧
    jetDM J m 1 0 = -J.S 0 2 1 2 m ∧ jetDM J m 1 1 = J.S 0 2 0 2 m ∧ jetDM J m 1 2 = -J.S 0 1 0 2 m ∧
    jetDM J m 2 0 = J.S 0 1 1 2 m ∧ jetDM J m 2 1 = -J.S 0 1 0 2 m ∧ jetDM J m 2 2 = J.S 0 1 0 1 m := by
  have hr00 := curvJet3_S_diag1 J
  have hs00 := curvJet3_S_diag2 J
  have hr10 : ∀ k l, J.S 1 0 k l m = -J.S 0 1 k l m := fun k l => J.S_skew1 0 1 k l m
  have hr20 : ∀ k l, J.S 2 0 k l m = -J.S 0 2 k l m := fun k l => J.S_skew1 0 2 k l m
  have hr21 : ∀ k l, J.S 2 1 k l m = -J.S 1 2 k l m := fun k l => J.S_skew1 1 2 k l m
  have hs10 : ∀ i j, J.S i j 1 0 m = -J.S i j 0 1 m := fun i j => J.S_skew2 i j 0 1 m
  have hs20 : ∀ i j, J.S i j 2 0 m = -J.S i j 0 2 m := fun i j => J.S_skew2 i j 0 2 m
  have hs21 : ∀ i j, J.S i j 2 1 m = -J.S i j 1 2 m := fun i j => J.S_skew2 i j 1 2 m
  have hp1 : J.S 0 2 0 1 m = J.S 0 1 0 2 m := J.S_pair 0 1 0 2 m
  have hp2 : J.S 1 2 0 1 m = J.S 0 1 1 2 m := J.S_pair 0 1 1 2 m
  have hp3 : J.S 1 2 0 2 m = J.S 0 2 1 2 m := J.S_pair 0 2 1 2 m
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp only [jetDM, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, Matrix.of_apply,
      Matrix.trace, Matrix.diag, smul_eq_mul, Fin.sum_univ_three, Fin.isValue, Fin.reduceEq,
      ↓reduceIte, hr00, hs00, hr10, hr20, hr21, hs10, hs20, hs21, hp1, hp2, hp3]; ring)

private lemma jetM_transpose (J : CurvJet3) : (jetM J).transpose = jetM J := by
  have hm := jetM_val J
  ext i j
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;> simp [hm]

private lemma jetDM_transpose (J : CurvJet3) (m : Fin 3) : (jetDM J m).transpose = jetDM J m := by
  have hm := jetDM_val J m
  ext i j
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;> simp [hm]

private lemma jetDM_divFree (J : CurvJet3) : divFreeM (jetDM J) := by
  intro b
  have h0 := jetDM_val J 0; have h1 := jetDM_val J 1; have h2 := jetDM_val J 2
  have hb0 := J.S_bianchi2 0 1 0 1 2
  have hb1 := J.S_bianchi2 0 2 0 1 2
  have hb2 := J.S_bianchi2 1 2 0 1 2
  have hs0 : J.S 0 1 2 0 1 = -J.S 0 1 0 2 1 := J.S_skew2 0 1 0 2 1
  have hs1 : J.S 0 2 2 0 1 = -J.S 0 2 0 2 1 := J.S_skew2 0 2 0 2 1
  have hs2 : J.S 1 2 2 0 1 = -J.S 1 2 0 2 1 := J.S_skew2 1 2 0 2 1
  have hp1 : J.S 0 2 0 1 2 = J.S 0 1 0 2 2 := J.S_pair 0 1 0 2 2
  have hp2 : J.S 1 2 0 1 2 = J.S 0 1 1 2 2 := J.S_pair 0 1 1 2 2
  have hp3 : J.S 1 2 0 2 1 = J.S 0 2 1 2 1 := J.S_pair 0 2 1 2 1
  rw [hs0] at hb0; rw [hs1, hp1] at hb1; rw [hs2, hp2, hp3] at hb2
  rcases fin3_or b with rfl | rfl | rfl <;> simp only [Fin.sum_univ_three, h0, h1, h2] <;> linarith

private lemma jetW_transpose (J : CurvJet3) : (jetW J).transpose = jetW J :=
  (ma_prop81_dualW (jetM J) (jetDM J) (jetM_transpose J) (jetDM_transpose J) (jetDM_divFree J)).1

private lemma rivertzR1_eq_neg_jetW22 (J : CurvJet3) : rivertzR1 J = -jetW J 2 2 := by
  have hM := jetM_val J
  have hD0 := jetDM_val J 0; have hD1 := jetDM_val J 1; have hD2 := jetDM_val J 2
  simp only [rivertzR1, jetW, dualW, Matrix.of_apply, leviCivita3, polyR, dDetM, polyP,
    Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.adjugate_fin_three,
    Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.tail_cons, Matrix.head_cons, Matrix.empty_val', Fin.sum_univ_three, Fin.isValue,
    Fin.reduceEq, and_false, false_and, ↓reduceIte, and_true, hM, hD0, hD1, hD2]
  ring

private lemma rivertzR2_eq_two_jetW12 (J : CurvJet3) : rivertzR2 J = 2 * jetW J 1 2 := by
  have hM := jetM_val J
  have hD0 := jetDM_val J 0; have hD1 := jetDM_val J 1; have hD2 := jetDM_val J 2
  have hb0 := J.S_bianchi2 0 1 0 1 2
  have hs0 : J.S 0 1 2 0 1 = -J.S 0 1 0 2 1 := J.S_skew2 0 1 0 2 1
  rw [hs0] at hb0
  have hb1 := J.S_bianchi2 0 2 0 1 2
  have hs1 : J.S 0 2 2 0 1 = -J.S 0 2 0 2 1 := J.S_skew2 0 2 0 2 1
  have hp1 : J.S 0 2 0 1 2 = J.S 0 1 0 2 2 := J.S_pair 0 1 0 2 2
  rw [hs1, hp1] at hb1
  have hb2 := J.S_bianchi2 1 2 0 1 2
  have hs2 : J.S 1 2 2 0 1 = -J.S 1 2 0 2 1 := J.S_skew2 1 2 0 2 1
  have hp2 : J.S 1 2 0 1 2 = J.S 0 1 1 2 2 := J.S_pair 0 1 1 2 2
  have hp3 : J.S 1 2 0 2 1 = J.S 0 2 1 2 1 := J.S_pair 0 2 1 2 1
  rw [hs2, hp2, hp3] at hb2
  have hS01 : J.S 0 1 1 2 0 = J.S 0 1 0 2 1 - J.S 0 1 0 1 2 := by linarith
  have hS02 : J.S 0 2 1 2 0 = J.S 0 2 0 2 1 - J.S 0 1 0 2 2 := by linarith
  have hS12 : J.S 1 2 1 2 0 = J.S 0 2 1 2 1 - J.S 0 1 1 2 2 := by linarith
  simp only [rivertzR2, jetW, dualW, Matrix.of_apply, leviCivita3, polyR, dDetM, polyP,
    Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.adjugate_fin_three,
    Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.tail_cons, Matrix.head_cons, Matrix.empty_val', Fin.sum_univ_three, Fin.isValue,
    Fin.reduceEq, and_false, false_and, ↓reduceIte, and_true, hM, hD0, hD1, hD2, hS01, hS02, hS12]
  ring

private lemma leviCivita3_perm (σ : Equiv.Perm (Fin 3)) (a b c : Fin 3) :
    leviCivita3 (σ a) (σ b) (σ c) = leviCivita3 (σ 0) (σ 1) (σ 2) * leviCivita3 a b c := by
  have h01 : σ 0 ≠ σ 1 := fun h => by have := σ.injective h; norm_num at this
  have h02 : σ 0 ≠ σ 2 := fun h => by have := σ.injective h; norm_num at this
  have h12 : σ 1 ≠ σ 2 := fun h => by have := σ.injective h; norm_num at this
  rcases fin3_or (σ 0) with hs0 | hs0 | hs0 <;>
    rcases fin3_or (σ 1) with hs1 | hs1 | hs1 <;>
    rcases fin3_or (σ 2) with hs2 | hs2 | hs2 <;>
    first
      | (rw [hs0, hs1] at h01; exact absurd rfl h01)
      | (rw [hs0, hs2] at h02; exact absurd rfl h02)
      | (rw [hs1, hs2] at h12; exact absurd rfl h12)
      | (rcases fin3_or a with rfl | rfl | rfl <;>
          rcases fin3_or b with rfl | rfl | rfl <;>
          rcases fin3_or c with rfl | rfl | rfl <;>
          simp [hs0, hs1, hs2, leviCivita3])

private lemma jetM_relabelJet (σ : Equiv.Perm (Fin 3)) (J : CurvJet3) (j l : Fin 3) :
    jetM (relabelJet σ J) j l = jetM J (σ j) (σ l) := by
  simp only [jetM, relabelJet, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply,
    Matrix.of_apply, Matrix.trace, Matrix.diag, smul_eq_mul]
  have hRic : ∀ a b : Fin 3, ∑ i : Fin 3, J.R (σ i) (σ a) (σ i) (σ b) =
      ∑ i : Fin 3, J.R i (σ a) i (σ b) := fun a b => Equiv.sum_comp σ (fun i => J.R i (σ a) i (σ b))
  have htr : ∑ a : Fin 3, ∑ i : Fin 3, J.R (σ i) (σ a) (σ i) (σ a) =
      ∑ a : Fin 3, ∑ i : Fin 3, J.R i a i a := by
    simp only [hRic]
    exact Equiv.sum_comp σ (fun a => ∑ i : Fin 3, J.R i a i a)
  rw [htr, hRic j l]
  have heq : (j = l) ↔ (σ j = σ l) := σ.injective.eq_iff.symm
  by_cases h : j = l
  · rw [if_pos h, if_pos (heq.mp h)]
  · rw [if_neg h, if_neg (mt heq.mpr h)]

private lemma jetDM_relabelJet (σ : Equiv.Perm (Fin 3)) (J : CurvJet3) (m j l : Fin 3) :
    jetDM (relabelJet σ J) m j l = jetDM J (σ m) (σ j) (σ l) := by
  simp only [jetDM, relabelJet, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply,
    Matrix.of_apply, Matrix.trace, Matrix.diag, smul_eq_mul]
  have hdRic : ∀ a b : Fin 3, ∑ i : Fin 3, J.S (σ i) (σ a) (σ i) (σ b) (σ m) =
      ∑ i : Fin 3, J.S i (σ a) i (σ b) (σ m) :=
    fun a b => Equiv.sum_comp σ (fun i => J.S i (σ a) i (σ b) (σ m))
  have htr : ∑ a : Fin 3, ∑ i : Fin 3, J.S (σ i) (σ a) (σ i) (σ a) (σ m) =
      ∑ a : Fin 3, ∑ i : Fin 3, J.S i a i a (σ m) := by
    simp only [hdRic]
    exact Equiv.sum_comp σ (fun a => ∑ i : Fin 3, J.S i a i a (σ m))
  rw [htr, hdRic j l]
  have heq : (j = l) ↔ (σ j = σ l) := σ.injective.eq_iff.symm
  by_cases h : j = l
  · rw [if_pos h, if_pos (heq.mp h)]
  · rw [if_neg h, if_neg (mt heq.mpr h)]

private lemma polyP_relabelJet (σ : Equiv.Perm (Fin 3)) (J : CurvJet3) (i j : Fin 3) :
    polyP (jetM (relabelJet σ J)) i j = polyP (jetM J) (σ i) (σ j) := by
  let P : Mat3 := Matrix.of fun a b => if σ a = b then (1 : ℝ) else 0
  have hPtP : P.transpose * P = 1 := by
    ext a b
    simp only [P, Matrix.mul_apply, Matrix.transpose_apply, Matrix.of_apply, Matrix.one_apply]
    calc ∑ k : Fin 3, (if σ k = a then (1 : ℝ) else 0) * (if σ k = b then 1 else 0)
        = ∑ k' : Fin 3, (if k' = a then (1 : ℝ) else 0) * (if k' = b then 1 else 0) :=
            Equiv.sum_comp σ (fun k' => (if k' = a then (1 : ℝ) else 0) * (if k' = b then 1 else 0))
      _ = if a = b then 1 else 0 := by fin_cases a <;> fin_cases b <;> simp [Fin.sum_univ_three]
  have hPdet_sq : P.det ^ 2 = 1 := by
    have hd := congrArg Matrix.det hPtP
    rw [Matrix.det_mul, Matrix.det_transpose, Matrix.det_one] at hd
    linarith [sq P.det]
  have hPdet_ne : P.det ≠ 0 := by intro h0; rw [h0] at hPdet_sq; norm_num at hPdet_sq
  have hPadj : P.adjugate = P.det • P.transpose := by
    have hinv : P⁻¹ = P.transpose := Matrix.inv_eq_left_inv hPtP
    rw [← hinv, Matrix.inv_def, Ring.inverse_eq_inv, smul_smul, mul_inv_cancel₀ hPdet_ne, one_smul]
  have hPtadj : P.transpose.adjugate = P.det • P := by
    rw [← Matrix.adjugate_transpose, hPadj, Matrix.transpose_smul, Matrix.transpose_transpose]
  have hconj : jetM (relabelJet σ J) = P * jetM J * P.transpose := by
    ext a b
    rw [jetM_relabelJet]
    simp only [P, Matrix.mul_apply, Matrix.transpose_apply, Matrix.of_apply]
    have h1 : ∀ k : Fin 3, (∑ m : Fin 3, (if σ a = m then (1 : ℝ) else 0) * jetM J m k) =
        jetM J (σ a) k := by
      intro k
      rw [Finset.sum_eq_single (σ a)]
      · simp
      · intro m _ hm; simp [Ne.symm hm]
      · intro h; exact (h (Finset.mem_univ _)).elim
    simp only [h1]
    rw [Finset.sum_eq_single (σ b)]
    · simp
    · intro k _ hk; simp [Ne.symm hk]
    · intro h; exact (h (Finset.mem_univ _)).elim
  have hadj : polyP (jetM (relabelJet σ J)) = P * polyP (jetM J) * P.transpose := by
    rw [polyP, hconj, Matrix.adjugate_mul_distrib, Matrix.adjugate_mul_distrib, hPtadj, hPadj,
      Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
      show P.det * P.det = P.det ^ 2 by ring, hPdet_sq, one_smul, polyP, Matrix.mul_assoc]
  rw [hadj]
  simp only [P, Matrix.mul_apply, Matrix.transpose_apply, Matrix.of_apply]
  have h1 : ∀ k : Fin 3, (∑ m : Fin 3, (if σ i = m then (1 : ℝ) else 0) * polyP (jetM J) m k) =
      polyP (jetM J) (σ i) k := by
    intro k
    rw [Finset.sum_eq_single (σ i)]
    · simp
    · intro m _ hm; simp [Ne.symm hm]
    · intro h; exact (h (Finset.mem_univ _)).elim
  simp only [h1]
  rw [Finset.sum_eq_single (σ j)]
  · simp
  · intro k _ hk; simp [Ne.symm hk]
  · intro h; exact (h (Finset.mem_univ _)).elim

private lemma jetW_relabelJet (σ : Equiv.Perm (Fin 3)) (J : CurvJet3) (c d : Fin 3) :
    jetW (relabelJet σ J) c d = leviCivita3 (σ 0) (σ 1) (σ 2) * jetW J (σ c) (σ d) := by
  have hdDet : ∀ a : Fin 3, dDetM (jetM (relabelJet σ J)) (jetDM (relabelJet σ J)) a =
      dDetM (jetM J) (jetDM J) (σ a) := by
    intro a
    simp only [dDetM, Matrix.trace, Matrix.diag, Matrix.mul_apply, polyP_relabelJet, jetDM_relabelJet]
    calc ∑ i : Fin 3, ∑ k : Fin 3, polyP (jetM J) (σ i) (σ k) * jetDM J (σ a) (σ k) (σ i)
        = ∑ i : Fin 3, ∑ k : Fin 3, polyP (jetM J) (σ i) k * jetDM J (σ a) k (σ i) := by
            refine Finset.sum_congr rfl fun i _ =>
              Equiv.sum_comp σ (fun k => polyP (jetM J) (σ i) k * jetDM J (σ a) k (σ i))
      _ = ∑ i : Fin 3, ∑ k : Fin 3, polyP (jetM J) i k * jetDM J (σ a) k i :=
            Equiv.sum_comp σ (fun i => ∑ k : Fin 3, polyP (jetM J) i k * jetDM J (σ a) k i)
  have hR : ∀ a b k : Fin 3, polyR (jetM (relabelJet σ J)) (jetDM (relabelJet σ J)) a b k =
      polyR (jetM J) (jetDM J) (σ a) (σ b) (σ k) := by
    intro a b k
    simp only [polyR, hdDet, Matrix.mul_apply, jetDM_relabelJet, polyP_relabelJet]
    have hmul : ∀ u v : Fin 3,
        ∑ m : Fin 3, jetDM J (σ u) (σ k) (σ m) * polyP (jetM J) (σ m) (σ v) =
        ∑ m : Fin 3, jetDM J (σ u) (σ k) m * polyP (jetM J) m (σ v) :=
      fun u v => Equiv.sum_comp σ (fun m => jetDM J (σ u) (σ k) m * polyP (jetM J) m (σ v))
    rw [hmul a b, hmul b a]
    have hb : (b = k) ↔ (σ b = σ k) := σ.injective.eq_iff.symm
    have ha : (a = k) ↔ (σ a = σ k) := σ.injective.eq_iff.symm
    by_cases h1 : b = k <;> by_cases h2 : a = k <;> simp [h1, h2, hb, ha]
  have hsgn_sq : leviCivita3 (σ 0) (σ 1) (σ 2) ^ 2 = 1 := by
    have h01 : σ 0 ≠ σ 1 := fun h => by have := σ.injective h; norm_num at this
    have h02 : σ 0 ≠ σ 2 := fun h => by have := σ.injective h; norm_num at this
    have h12 : σ 1 ≠ σ 2 := fun h => by have := σ.injective h; norm_num at this
    rcases fin3_or (σ 0) with hs0 | hs0 | hs0 <;>
      rcases fin3_or (σ 1) with hs1 | hs1 | hs1 <;>
      rcases fin3_or (σ 2) with hs2 | hs2 | hs2 <;>
      first
        | (rw [hs0, hs1] at h01; exact absurd rfl h01)
        | (rw [hs0, hs2] at h02; exact absurd rfl h02)
        | (rw [hs1, hs2] at h12; exact absurd rfl h12)
        | (rw [hs0, hs1, hs2]; simp [leviCivita3])
  simp only [jetW, dualW, Matrix.of_apply, hR]
  have hlc : ∀ a b : Fin 3, leviCivita3 c a b =
      leviCivita3 (σ 0) (σ 1) (σ 2) * leviCivita3 (σ c) (σ a) (σ b) := by
    intro a b
    rw [leviCivita3_perm σ c a b, ← mul_assoc, show leviCivita3 (σ 0) (σ 1) (σ 2) *
      leviCivita3 (σ 0) (σ 1) (σ 2) = leviCivita3 (σ 0) (σ 1) (σ 2) ^ 2 by ring, hsgn_sq, one_mul]
  simp only [hlc, mul_assoc, ← Finset.mul_sum]
  have hsum : ∑ a : Fin 3, ∑ b : Fin 3,
      leviCivita3 (σ c) (σ a) (σ b) * polyR (jetM J) (jetDM J) (σ a) (σ b) (σ d) =
      ∑ a : Fin 3, ∑ b : Fin 3,
      leviCivita3 (σ c) a b * polyR (jetM J) (jetDM J) a b (σ d) := by
    calc ∑ a : Fin 3, ∑ b : Fin 3,
          leviCivita3 (σ c) (σ a) (σ b) * polyR (jetM J) (jetDM J) (σ a) (σ b) (σ d)
        = ∑ a : Fin 3, ∑ b : Fin 3,
          leviCivita3 (σ c) (σ a) b * polyR (jetM J) (jetDM J) (σ a) b (σ d) := by
            refine Finset.sum_congr rfl fun a _ =>
              Equiv.sum_comp σ (fun b => leviCivita3 (σ c) (σ a) b * polyR (jetM J) (jetDM J) (σ a) b (σ d))
      _ = ∑ a : Fin 3, ∑ b : Fin 3,
          leviCivita3 (σ c) a b * polyR (jetM J) (jetDM J) a b (σ d) :=
            Equiv.sum_comp σ (fun a => ∑ b : Fin 3, leviCivita3 (σ c) a b * polyR (jetM J) (jetDM J) a b (σ d))
  rw [hsum]
  ring

/-! ### Explicit 6 delta-function `CurvJet3` points for linear independence -/

private def pairIdx (i j : Fin 3) : Fin 3 :=
  if (i = 0 ∧ j = 1) ∨ (i = 1 ∧ j = 0) then 0
  else if (i = 0 ∧ j = 2) ∨ (i = 2 ∧ j = 0) then 1
  else 2

private def pairSign (i j : Fin 3) : ℝ :=
  if i = j then 0 else if i < j then 1 else -1

private lemma pairSign_skew (i j : Fin 3) : pairSign j i = -pairSign i j := by
  fin_cases i <;> fin_cases j <;> simp [pairSign]

private lemma pairIdx_comm (i j : Fin 3) : pairIdx j i = pairIdx i j := by
  fin_cases i <;> fin_cases j <;> simp [pairIdx]

private def sCoeff (s00_0 s01_0 s01_1 s01_2 s02_1 : ℝ) (p q m : Fin 3) : ℝ :=
  if p = 0 ∧ q = 0 ∧ m = 0 then s00_0
  else if ((p = 0 ∧ q = 1) ∨ (p = 1 ∧ q = 0)) ∧ m = 0 then s01_0
  else if ((p = 0 ∧ q = 1) ∨ (p = 1 ∧ q = 0)) ∧ m = 1 then s01_1
  else if ((p = 0 ∧ q = 1) ∨ (p = 1 ∧ q = 0)) ∧ m = 2 then s01_2
  else if ((p = 0 ∧ q = 2) ∨ (p = 2 ∧ q = 0)) ∧ m = 0 then s01_1
  else if ((p = 0 ∧ q = 2) ∨ (p = 2 ∧ q = 0)) ∧ m = 1 then s02_1
  else if ((p = 1 ∧ q = 2) ∨ (p = 2 ∧ q = 1)) ∧ m = 0 then -s01_2
  else 0

private lemma sCoeff_comm (s00_0 s01_0 s01_1 s01_2 s02_1 : ℝ) (p q m : Fin 3) :
    sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 q p m = sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 p q m := by
  fin_cases p <;> fin_cases q <;> fin_cases m <;> simp [sCoeff]

private lemma sCoeff_bianchi (s00_0 s01_0 s01_1 s01_2 s02_1 : ℝ) (p k l m : Fin 3) :
    pairSign k l * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 p (pairIdx k l) m +
    pairSign l m * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 p (pairIdx l m) k +
    pairSign m k * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 p (pairIdx m k) l = 0 := by
  fin_cases p <;> fin_cases k <;> fin_cases l <;> fin_cases m <;>
    (simp [pairSign, pairIdx, sCoeff]; try ring)

private def mkDiagJet (r0 r1 r2 s00_0 s01_0 s01_1 s01_2 s02_1 : ℝ) : CurvJet3 where
  R i j k l :=
    pairSign i j * pairSign k l *
      (if pairIdx i j = pairIdx k l then
        (if pairIdx i j = 0 then r0 else if pairIdx i j = 1 then r1 else r2)
      else 0)
  S i j k l m :=
    pairSign i j * pairSign k l * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx k l) m
  R_skew1 i j k l := by rw [pairSign_skew i j, pairIdx_comm i j]; ring
  R_skew2 i j k l := by rw [pairSign_skew k l, pairIdx_comm k l]; ring
  R_pair i j k l := by
    by_cases h : pairIdx k l = pairIdx i j
    · simp only [h, eq_comm, ↓reduceIte]; ring
    · simp only [h, Ne.symm h, ↓reduceIte]; ring
  S_skew1 i j k l m := by rw [pairSign_skew i j, pairIdx_comm i j]; ring
  S_skew2 i j k l m := by rw [pairSign_skew k l, pairIdx_comm k l]; ring
  S_pair i j k l m := by rw [sCoeff_comm]; ring
  S_bianchi2 i j k l m := by
    have hb := sCoeff_bianchi s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) k l m
    have hfact :
        pairSign i j * pairSign k l * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx k l) m +
        pairSign i j * pairSign l m * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx l m) k +
        pairSign i j * pairSign m k * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx m k) l =
        pairSign i j * (
          pairSign k l * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx k l) m +
          pairSign l m * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx l m) k +
          pairSign m k * sCoeff s00_0 s01_0 s01_1 s01_2 s02_1 (pairIdx i j) (pairIdx m k) l) := by ring
    rw [hfact, hb, mul_zero]

private def wBasis : Fin 6 → (CurvJet3 → ℝ)
  | 0 => fun J => jetW J 0 0
  | 1 => fun J => jetW J 1 1
  | 2 => fun J => jetW J 2 2
  | 3 => fun J => jetW J 0 1
  | 4 => fun J => jetW J 0 2
  | 5 => fun J => jetW J 1 2

private def testJets : Fin 6 → CurvJet3
  | 0 => mkDiagJet 0 1 1 0 0 0 0 1
  | 1 => mkDiagJet 0 1 1 0 1 0 0 0
  | 2 => mkDiagJet 1 0 1 0 1 0 0 0
  | 3 => mkDiagJet 0 1 1 0 0 1 0 0
  | 4 => mkDiagJet 1 0 1 0 0 0 1 0
  | 5 => mkDiagJet 0 1 1 1 0 0 0 0

private lemma dualW_of_diag_entries {M : Mat3} {dM : Fin 3 → Mat3}
    {r0 r1 r2 s00_0 s01_0 s01_1 s01_2 s02_1 : ℝ}
    (hM : M 0 0 = r2 ∧ M 0 1 = 0 ∧ M 0 2 = 0 ∧
          M 1 0 = 0 ∧ M 1 1 = r1 ∧ M 1 2 = 0 ∧
          M 2 0 = 0 ∧ M 2 1 = 0 ∧ M 2 2 = r0)
    (hD0 : dM 0 0 0 = 0 ∧ dM 0 0 1 = s01_2 ∧ dM 0 0 2 = s01_1 ∧
           dM 0 1 0 = s01_2 ∧ dM 0 1 1 = 0 ∧ dM 0 1 2 = -s01_0 ∧
           dM 0 2 0 = s01_1 ∧ dM 0 2 1 = -s01_0 ∧ dM 0 2 2 = s00_0)
    (hD1 : dM 1 0 0 = 0 ∧ dM 1 0 1 = 0 ∧ dM 1 0 2 = s02_1 ∧
           dM 1 1 0 = 0 ∧ dM 1 1 1 = 0 ∧ dM 1 1 2 = -s01_1 ∧
           dM 1 2 0 = s02_1 ∧ dM 1 2 1 = -s01_1 ∧ dM 1 2 2 = 0)
    (hD2 : dM 2 0 0 = 0 ∧ dM 2 0 1 = 0 ∧ dM 2 0 2 = 0 ∧
           dM 2 1 0 = 0 ∧ dM 2 1 1 = 0 ∧ dM 2 1 2 = -s01_2 ∧
           dM 2 2 0 = 0 ∧ dM 2 2 1 = -s01_2 ∧ dM 2 2 2 = 0) :
    dualW M dM 0 0 = -r1 * r2 * s02_1 ∧
    dualW M dM 1 1 = -r1 * r2 * s01_0 ∧
    dualW M dM 2 2 = r0 * r2 * s01_0 + r0 * r1 * s02_1 ∧
    dualW M dM 0 1 = r1 * r2 * s01_1 ∧
    dualW M dM 0 2 = -r0 * r2 * s01_2 ∧
    dualW M dM 1 2 = r1 * r2 * s00_0 / 2 := by
  have hP : polyP M 0 0 = r1 * r0 ∧ polyP M 0 1 = 0 ∧ polyP M 0 2 = 0 ∧
      polyP M 1 0 = 0 ∧ polyP M 1 1 = r2 * r0 ∧ polyP M 1 2 = 0 ∧
      polyP M 2 0 = 0 ∧ polyP M 2 1 = 0 ∧ polyP M 2 2 = r2 * r1 := by
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
      (simp only [polyP, Matrix.adjugate_fin_three, Matrix.of_apply, Matrix.cons_val',
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons,
        Matrix.head_cons, Matrix.empty_val', hM]; ring)
  have hdet : dDetM M dM 0 = r2 * r1 * s00_0 ∧ dDetM M dM 1 = 0 ∧ dDetM M dM 2 = 0 := by
    refine ⟨?_, ?_, ?_⟩ <;>
      (simp only [dDetM, Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_three,
        hP, hD0, hD1, hD2]; ring)
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp only [dualW, polyR, leviCivita3, Matrix.of_apply, Matrix.mul_apply, Fin.sum_univ_three,
      Fin.isValue, Fin.reduceEq, and_false, false_and, ↓reduceIte, and_true,
      hP, hdet, hD0, hD1, hD2]; ring)

private lemma jetW_mkDiagJet (r0 r1 r2 s00_0 s01_0 s01_1 s01_2 s02_1 : ℝ) :
    let J := mkDiagJet r0 r1 r2 s00_0 s01_0 s01_1 s01_2 s02_1
    jetW J 0 0 = -r1 * r2 * s02_1 ∧
    jetW J 1 1 = -r1 * r2 * s01_0 ∧
    jetW J 2 2 = r0 * r2 * s01_0 + r0 * r1 * s02_1 ∧
    jetW J 0 1 = r1 * r2 * s01_1 ∧
    jetW J 0 2 = -r0 * r2 * s01_2 ∧
    jetW J 1 2 = r1 * r2 * s00_0 / 2 := by
  intro J
  have hM : jetM J 0 0 = r2 ∧ jetM J 0 1 = 0 ∧ jetM J 0 2 = 0 ∧
      jetM J 1 0 = 0 ∧ jetM J 1 1 = r1 ∧ jetM J 1 2 = 0 ∧
      jetM J 2 0 = 0 ∧ jetM J 2 1 = 0 ∧ jetM J 2 2 = r0 := by
    rcases jetM_val J with ⟨m00, m01, m02, m10, m11, m12, m20, m21, m22⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · rw [m00]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m01]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m02]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m10]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m11]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m12]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m20]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m21]; simp [J, mkDiagJet, pairSign, pairIdx]
    · rw [m22]; simp [J, mkDiagJet, pairSign, pairIdx]
  have hD0 : jetDM J 0 0 0 = 0 ∧ jetDM J 0 0 1 = s01_2 ∧ jetDM J 0 0 2 = s01_1 ∧
      jetDM J 0 1 0 = s01_2 ∧ jetDM J 0 1 1 = 0 ∧ jetDM J 0 1 2 = -s01_0 ∧
      jetDM J 0 2 0 = s01_1 ∧ jetDM J 0 2 1 = -s01_0 ∧ jetDM J 0 2 2 = s00_0 := by
    rcases jetDM_val J 0 with ⟨d00, d01, d02, d10, d11, d12, d20, d21, d22⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · rw [d00]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d01]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d02]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d10]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d11]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d12]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d20]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d21]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d22]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
  have hD1 : jetDM J 1 0 0 = 0 ∧ jetDM J 1 0 1 = 0 ∧ jetDM J 1 0 2 = s02_1 ∧
      jetDM J 1 1 0 = 0 ∧ jetDM J 1 1 1 = 0 ∧ jetDM J 1 1 2 = -s01_1 ∧
      jetDM J 1 2 0 = s02_1 ∧ jetDM J 1 2 1 = -s01_1 ∧ jetDM J 1 2 2 = 0 := by
    rcases jetDM_val J 1 with ⟨d00, d01, d02, d10, d11, d12, d20, d21, d22⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · rw [d00]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d01]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d02]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d10]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d11]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d12]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d20]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d21]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d22]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
  have hD2 : jetDM J 2 0 0 = 0 ∧ jetDM J 2 0 1 = 0 ∧ jetDM J 2 0 2 = 0 ∧
      jetDM J 2 1 0 = 0 ∧ jetDM J 2 1 1 = 0 ∧ jetDM J 2 1 2 = -s01_2 ∧
      jetDM J 2 2 0 = 0 ∧ jetDM J 2 2 1 = -s01_2 ∧ jetDM J 2 2 2 = 0 := by
    rcases jetDM_val J 2 with ⟨d00, d01, d02, d10, d11, d12, d20, d21, d22⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · rw [d00]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d01]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d02]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d10]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d11]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d12]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d20]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d21]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
    · rw [d22]; simp [J, mkDiagJet, pairSign, pairIdx, sCoeff]
  exact dualW_of_diag_entries hM hD0 hD1 hD2

private def diagVal : Fin 6 → ℝ
  | 0 => -1
  | 1 => -1
  | 2 => 1
  | 3 => 1
  | 4 => -1
  | 5 => 1 / 2

private lemma diagVal_ne_zero (k : Fin 6) : diagVal k ≠ 0 := by
  fin_cases k <;> simp [diagVal]

private lemma wBasis_eval_testJets (k m : Fin 6) :
    wBasis m (testJets k) = if k = m then diagVal k else 0 := by
  fin_cases k
  · have h := jetW_mkDiagJet 0 1 1 0 0 0 0 1
    fin_cases m <;> simp [wBasis, testJets, diagVal, h]
  · have h := jetW_mkDiagJet 0 1 1 0 1 0 0 0
    fin_cases m <;> simp [wBasis, testJets, diagVal, h]
  · have h := jetW_mkDiagJet 1 0 1 0 1 0 0 0
    fin_cases m <;> simp [wBasis, testJets, diagVal, h]
  · have h := jetW_mkDiagJet 0 1 1 0 0 1 0 0
    fin_cases m <;> simp [wBasis, testJets, diagVal, h]
  · have h := jetW_mkDiagJet 1 0 1 0 0 0 1 0
    fin_cases m <;> simp [wBasis, testJets, diagVal, h]
  · have h := jetW_mkDiagJet 0 1 1 1 0 0 0 0
    fin_cases m <;> simp [wBasis, testJets, diagVal, h]

/-- Theorem 8.6: on the space of algebraic curvature 3-jets (`CurvJet3`), the six components of `W`
and the frame relabellings of Rivertz's polynomials `r₁, r₂` span the exact same 6-dimensional space. -/
theorem ma_theorem86_rivertz_span_W :
    spanRivertz = spanW ∧ Module.finrank ℝ spanW = 6 := by
  have hmemW : ∀ c d : Fin 3, (fun J => jetW J c d) ∈ spanW :=
    fun c d => Submodule.subset_span ⟨c, d, rfl⟩
  have hR_le_W : spanRivertz ≤ spanW := by
    rw [spanRivertz, Submodule.span_le]
    rintro f (⟨σ, rfl⟩ | ⟨σ, rfl⟩)
    · have hfn : (fun J => rivertzR1 (relabelJet σ J)) =
          (-leviCivita3 (σ 0) (σ 1) (σ 2)) • (fun J => jetW J (σ 2) (σ 2)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR1_eq_neg_jetW22, jetW_relabelJet]
        ring
      rw [hfn]
      exact Submodule.smul_mem _ _ (hmemW (σ 2) (σ 2))
    · have hfn : (fun J => rivertzR2 (relabelJet σ J)) =
          (2 * leviCivita3 (σ 0) (σ 1) (σ 2)) • (fun J => jetW J (σ 1) (σ 2)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR2_eq_two_jetW12, jetW_relabelJet]
        ring
      rw [hfn]
      exact Submodule.smul_mem _ _ (hmemW (σ 1) (σ 2))
  have hmemR1 : ∀ σ : Equiv.Perm (Fin 3), (fun J => rivertzR1 (relabelJet σ J)) ∈ spanRivertz :=
    fun σ => Submodule.subset_span (Or.inl ⟨σ, rfl⟩)
  have hmemR2 : ∀ σ : Equiv.Perm (Fin 3), (fun J => rivertzR2 (relabelJet σ J)) ∈ spanRivertz :=
    fun σ => Submodule.subset_span (Or.inr ⟨σ, rfl⟩)
  have hW_in_R : ∀ c d : Fin 3, (fun J => jetW J c d) ∈ spanRivertz := by
    have hW22 : (fun J => jetW J 2 2) ∈ spanRivertz := by
      have hfn : (fun J => jetW J 2 2) = (-1 : ℝ) • (fun J => rivertzR1 (relabelJet 1 J)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR1_eq_neg_jetW22, jetW_relabelJet]
        simp [leviCivita3]
      rw [hfn]; exact Submodule.smul_mem _ _ (hmemR1 1)
    have hW12 : (fun J => jetW J 1 2) ∈ spanRivertz := by
      have hfn : (fun J => jetW J 1 2) = (1 / 2 : ℝ) • (fun J => rivertzR2 (relabelJet 1 J)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR2_eq_two_jetW12, jetW_relabelJet]
        simp [leviCivita3]
      rw [hfn]; exact Submodule.smul_mem _ _ (hmemR2 1)
    have hW11 : (fun J => jetW J 1 1) ∈ spanRivertz := by
      let σ : Equiv.Perm (Fin 3) := Equiv.swap 1 2
      have hfn : (fun J => jetW J 1 1) = (1 : ℝ) • (fun J => rivertzR1 (relabelJet σ J)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR1_eq_neg_jetW22, jetW_relabelJet]
        simp [σ, Equiv.swap_apply_def, leviCivita3]
      rw [hfn]; exact Submodule.smul_mem _ _ (hmemR1 σ)
    have hW00 : (fun J => jetW J 0 0) ∈ spanRivertz := by
      let σ : Equiv.Perm (Fin 3) := Equiv.swap 0 2
      have hfn : (fun J => jetW J 0 0) = (1 : ℝ) • (fun J => rivertzR1 (relabelJet σ J)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR1_eq_neg_jetW22, jetW_relabelJet]
        simp [σ, Equiv.swap_apply_def, leviCivita3]
      rw [hfn]; exact Submodule.smul_mem _ _ (hmemR1 σ)
    have hW02 : (fun J => jetW J 0 2) ∈ spanRivertz := by
      let σ : Equiv.Perm (Fin 3) := Equiv.swap 0 1
      have hfn : (fun J => jetW J 0 2) = (-(1 / 2) : ℝ) • (fun J => rivertzR2 (relabelJet σ J)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR2_eq_two_jetW12, jetW_relabelJet]
        simp [σ, Equiv.swap_apply_def, leviCivita3] <;> ring
      rw [hfn]; exact Submodule.smul_mem _ _ (hmemR2 σ)
    have hW01 : (fun J => jetW J 0 1) ∈ spanRivertz := by
      let σ : Equiv.Perm (Fin 3) := Equiv.swap 0 2
      have hfn : (fun J => jetW J 0 1) = (-(1 / 2) : ℝ) • (fun J => rivertzR2 (relabelJet σ J)) := by
        funext J
        simp only [Pi.smul_apply, smul_eq_mul]
        rw [rivertzR2_eq_two_jetW12, jetW_relabelJet]
        have hsym : jetW J 1 0 = jetW J 0 1 := congrFun (congrFun (jetW_transpose J) 0) 1
        simp [σ, Equiv.swap_apply_def, leviCivita3, hsym] <;> ring
      rw [hfn]; exact Submodule.smul_mem _ _ (hmemR2 σ)
    have hsym_mem : ∀ c d : Fin 3, (fun J => jetW J c d) = (fun J => jetW J d c) := by
      intro c d; funext J; exact congrFun (congrFun (jetW_transpose J) d) c
    intro c d
    rcases fin3_or c with rfl | rfl | rfl <;> rcases fin3_or d with rfl | rfl | rfl
    · exact hW00
    · exact hW01
    · exact hW02
    · rw [hsym_mem 1 0]; exact hW01
    · exact hW11
    · exact hW12
    · rw [hsym_mem 2 0]; exact hW02
    · rw [hsym_mem 2 1]; exact hW12
    · exact hW22
  have hW_le_R : spanW ≤ spanRivertz := by
    rw [spanW, Submodule.span_le]
    rintro f ⟨c, d, rfl⟩
    exact hW_in_R c d
  have hEq : spanRivertz = spanW := le_antisymm hR_le_W hW_le_R
  -- Prove finrank spanW = 6 via explicit LinearEquiv `(Fin 6 → ℝ) ≃ₗ[ℝ] spanW`
  have hwMem : ∀ k : Fin 6, wBasis k ∈ spanW := by
    intro k; fin_cases k <;> exact hmemW _ _
  let φ : (Fin 6 → ℝ) →ₗ[ℝ] spanW :=
    { toFun := fun g => ∑ m : Fin 6, g m • ⟨wBasis m, hwMem m⟩
      map_add' := fun g₁ g₂ => by
        simp only [Pi.add_apply, add_smul, Finset.sum_add_distrib]
      map_smul' := fun r g => by
        simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.smul_sum, smul_smul] }
  have hφ_coe : ∀ g : Fin 6 → ℝ, (φ g).1 = ∑ m : Fin 6, g m • wBasis m := fun g => by
    simp [φ]
  have hφ_inj : Function.Injective φ := by
    intro g₁ g₂ h
    funext k
    have hval := congrFun (congrArg Subtype.val h) (testJets k)
    have hsum : ∀ g : Fin 6 → ℝ, (φ g).1 (testJets k) = g k * diagVal k := by
      intro g
      rw [hφ_coe]
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, wBasis_eval_testJets]
      rw [Finset.sum_eq_single k]
      · simp
      · intro m _ hm; simp [Ne.symm hm]
      · intro h'; exact (h' (Finset.mem_univ k)).elim
    rw [hsum g₁, hsum g₂] at hval
    exact mul_right_cancel₀ (diagVal_ne_zero k) hval
  have hφ_surj : Function.Surjective φ := by
    intro y
    have hle : spanW ≤ LinearMap.range (Submodule.subtype spanW ∘ₗ φ) := by
      conv_lhs => rw [spanW]
      rw [Submodule.span_le]
      rintro f ⟨c, d, rfl⟩
      have hsym_eq : ∀ i j : Fin 3, (fun J => jetW J i j) = (fun J => jetW J j i) :=
        fun i j => funext fun J => congrFun (congrFun (jetW_transpose J) j) i
      have hmk : ∀ k : Fin 6, wBasis k ∈ LinearMap.range (Submodule.subtype spanW ∘ₗ φ) := by
        intro k
        refine ⟨Pi.single k 1, ?_⟩
        rw [LinearMap.comp_apply, Submodule.coe_subtype, hφ_coe]
        rw [Finset.sum_eq_single k]
        · simp
        · intro m _ hm; simp [Pi.single_eq_of_ne hm]
        · intro h'; exact (h' (Finset.mem_univ k)).elim
      rcases fin3_or c with rfl | rfl | rfl <;> rcases fin3_or d with rfl | rfl | rfl
      · exact hmk 0
      · exact hmk 3
      · exact hmk 4
      · rw [hsym_eq 1 0]; exact hmk 3
      · exact hmk 1
      · exact hmk 5
      · rw [hsym_eq 2 0]; exact hmk 4
      · rw [hsym_eq 2 1]; exact hmk 5
      · exact hmk 2
    obtain ⟨g, hg⟩ := hle y.2
    exact ⟨g, Subtype.ext hg⟩
  let e : (Fin 6 → ℝ) ≃ₗ[ℝ] spanW := LinearEquiv.ofBijective φ ⟨hφ_inj, hφ_surj⟩
  have hdim : Module.finrank ℝ spanW = 6 := by
    rw [← e.finrank_eq, Module.finrank_pi, Fintype.card_fin]
  exact ⟨hEq, hdim⟩

end

end KS.Challenge
