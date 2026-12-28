import KS.Defs.MA
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Proved MA §9 — The Chiral Form (`KS.MA.Chiral`)

Targets:
- `Challenge/MATheorem91.lean` (`T3-MA-Thm91`: `ma_theorem91_chiral_ideals`, `ma_theorem91_chiral_flatness`);
- `Challenge/MACor92.lean` (`T3-MA-Cor92`: `ma_cor92_equal_and_opposite`);
- `Challenge/MAProp93.lean` (`T3-MA-Prop93`: `ma_prop93_normal_flip_swaps_chiral`).
-/

namespace KS.Challenge

open KS.Defs

/-! ## Literal-index extensionality and fast entrywise evaluation lemmas -/

private lemma vec3_ext {u v : Vec3} (h0 : u 0 = v 0) (h1 : u 1 = v 1) (h2 : u 2 = v 2) :
    u = v := by
  funext i; fin_cases i <;> assumption

private lemma mat4_ext {A B : Mat4}
    (h00 : A 0 0 = B 0 0) (h01 : A 0 1 = B 0 1) (h02 : A 0 2 = B 0 2) (h03 : A 0 3 = B 0 3)
    (h10 : A 1 0 = B 1 0) (h11 : A 1 1 = B 1 1) (h12 : A 1 2 = B 1 2) (h13 : A 1 3 = B 1 3)
    (h20 : A 2 0 = B 2 0) (h21 : A 2 1 = B 2 1) (h22 : A 2 2 = B 2 2) (h23 : A 2 3 = B 2 3)
    (h30 : A 3 0 = B 3 0) (h31 : A 3 1 = B 3 1) (h32 : A 3 2 = B 3 2) (h33 : A 3 3 = B 3 3) :
    A = B := by
  ext i j; fin_cases i <;> fin_cases j <;> assumption

private lemma hodge4_val (M : Mat4) :
    hodge4 M 0 0 = 0 ∧
    hodge4 M 0 1 = (M 2 3 - M 3 2) / 2 ∧
    hodge4 M 0 2 = (-M 1 3 + M 3 1) / 2 ∧
    hodge4 M 0 3 = (M 1 2 - M 2 1) / 2 ∧
    hodge4 M 1 0 = (-M 2 3 + M 3 2) / 2 ∧
    hodge4 M 1 1 = 0 ∧
    hodge4 M 1 2 = (M 0 3 - M 3 0) / 2 ∧
    hodge4 M 1 3 = (-M 0 2 + M 2 0) / 2 ∧
    hodge4 M 2 0 = (M 1 3 - M 3 1) / 2 ∧
    hodge4 M 2 1 = (-M 0 3 + M 3 0) / 2 ∧
    hodge4 M 2 2 = 0 ∧
    hodge4 M 2 3 = (M 0 1 - M 1 0) / 2 ∧
    hodge4 M 3 0 = (-M 1 2 + M 2 1) / 2 ∧
    hodge4 M 3 1 = (M 0 2 - M 2 0) / 2 ∧
    hodge4 M 3 2 = (-M 0 1 + M 1 0) / 2 ∧
    hodge4 M 3 3 = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp [hodge4, leviCivita4, Fin.sum_univ_four]; try ring)

private lemma so4Block_val (ω : Mat3) (k : Vec3) :
    so4Block ω k 0 0 = ω 0 0 ∧ so4Block ω k 0 1 = ω 0 1 ∧ so4Block ω k 0 2 = ω 0 2 ∧ so4Block ω k 0 3 = -k 0 ∧
    so4Block ω k 1 0 = ω 1 0 ∧ so4Block ω k 1 1 = ω 1 1 ∧ so4Block ω k 1 2 = ω 1 2 ∧ so4Block ω k 1 3 = -k 1 ∧
    so4Block ω k 2 0 = ω 2 0 ∧ so4Block ω k 2 1 = ω 2 1 ∧ so4Block ω k 2 2 = ω 2 2 ∧ so4Block ω k 2 3 = -k 2 ∧
    so4Block ω k 3 0 = k 0 ∧ so4Block ω k 3 1 = k 1 ∧ so4Block ω k 3 2 = k 2 ∧ so4Block ω k 3 3 = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> simp [so4Block]

private lemma normalFlipR_val :
    normalFlipR 0 0 = 1 ∧ normalFlipR 0 1 = 0 ∧ normalFlipR 0 2 = 0 ∧ normalFlipR 0 3 = 0 ∧
    normalFlipR 1 0 = 0 ∧ normalFlipR 1 1 = 1 ∧ normalFlipR 1 2 = 0 ∧ normalFlipR 1 3 = 0 ∧
    normalFlipR 2 0 = 0 ∧ normalFlipR 2 1 = 0 ∧ normalFlipR 2 2 = 1 ∧ normalFlipR 2 3 = 0 ∧
    normalFlipR 3 0 = 0 ∧ normalFlipR 3 1 = 0 ∧ normalFlipR 3 2 = 0 ∧ normalFlipR 3 3 = -1 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> simp [normalFlipR]

private lemma projPlus_add (A B : Mat4) : projPlus (A + B) = projPlus A + projPlus B := by
  have hAB := hodge4_val (A + B)
  have hA := hodge4_val A
  have hB := hodge4_val B
  apply mat4_ext <;>
    (simp only [projPlus, Matrix.smul_apply, Matrix.add_apply, smul_eq_mul, hAB, hA, hB]; ring)

private lemma projMinus_add (A B : Mat4) : projMinus (A + B) = projMinus A + projMinus B := by
  have hAB := hodge4_val (A + B)
  have hA := hodge4_val A
  have hB := hodge4_val B
  apply mat4_ext <;>
    (simp only [projMinus, Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, smul_eq_mul,
      hAB, hA, hB]; ring)

private lemma projPlus_zero : projPlus (0 : Mat4) = 0 := by
  have h0 := hodge4_val 0
  apply mat4_ext <;>
    (simp only [projPlus, Matrix.smul_apply, Matrix.add_apply, Matrix.zero_apply, smul_eq_mul, h0]; ring)

private lemma projMinus_zero : projMinus (0 : Mat4) = 0 := by
  have h0 := hodge4_val 0
  apply mat4_ext <;>
    (simp only [projMinus, Matrix.smul_apply, Matrix.sub_apply, Matrix.zero_apply, smul_eq_mul, h0]; ring)

private lemma projPlus_add_projMinus (M : Mat4) : projPlus M + projMinus M = M := by
  ext a b
  simp only [projPlus, projMinus, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

private lemma isSO4_diag {X : Mat4} (hX : isSO4 X) (i : Fin 4) : X i i = 0 := by
  have h := congrFun (congrFun hX i) i
  simp only [Matrix.transpose_apply, Matrix.neg_apply] at h
  linarith

private lemma isSO4_skew {X : Mat4} (hX : isSO4 X) (i j : Fin 4) : X j i = -X i j :=
  congrFun (congrFun hX i) j

private lemma so4Block_isSO4 {ω : Mat3} (hω : ω.transpose = -ω) (k : Vec3) :
    isSO4 (so4Block ω k) := by
  have h00 : ω 0 0 = 0 := by have h := congrFun (congrFun hω 0) 0; simp at h; linarith
  have h11 : ω 1 1 = 0 := by have h := congrFun (congrFun hω 1) 1; simp at h; linarith
  have h22 : ω 2 2 = 0 := by have h := congrFun (congrFun hω 2) 2; simp at h; linarith
  have h10 : ω 1 0 = -ω 0 1 := congrFun (congrFun hω 0) 1
  have h20 : ω 2 0 = -ω 0 2 := congrFun (congrFun hω 0) 2
  have h21 : ω 2 1 = -ω 1 2 := congrFun (congrFun hω 1) 2
  have hb := so4Block_val ω k
  apply mat4_ext <;>
    simp only [Matrix.transpose_apply, Matrix.neg_apply, hb, h00, h11, h22, h10, h20, h21] <;>
    ring

private lemma so4Block_eq_zero_iff (G : Mat3) (C : Vec3) :
    so4Block G C = 0 ↔ G = 0 ∧ C = 0 := by
  have hb := so4Block_val G C
  constructor
  · intro h
    constructor
    · ext i j
      fin_cases i <;> fin_cases j
      · simpa [hb] using congrFun (congrFun h 0) 0
      · simpa [hb] using congrFun (congrFun h 0) 1
      · simpa [hb] using congrFun (congrFun h 0) 2
      · simpa [hb] using congrFun (congrFun h 1) 0
      · simpa [hb] using congrFun (congrFun h 1) 1
      · simpa [hb] using congrFun (congrFun h 1) 2
      · simpa [hb] using congrFun (congrFun h 2) 0
      · simpa [hb] using congrFun (congrFun h 2) 1
      · simpa [hb] using congrFun (congrFun h 2) 2
    · apply vec3_ext
      · simpa [hb] using congrFun (congrFun h 3) 0
      · simpa [hb] using congrFun (congrFun h 3) 1
      · simpa [hb] using congrFun (congrFun h 3) 2
  · rintro ⟨rfl, rfl⟩
    apply mat4_ext <;> simp only [hb, Matrix.zero_apply, Pi.zero_apply, neg_zero]

/-! ## Theorem 9.1 (`T3-MA-Thm91`) -/

/-- Theorem 9.1(1): `𝔰𝔲(2)_+` and `𝔰𝔲(2)_-` commute inside `𝔰𝔬(4)`, and `P_±` are Lie-algebra
projections (`test_343` P1). -/
theorem ma_theorem91_chiral_ideals (X Y : Mat4) (hX : isSO4 X) (hY : isSO4 Y) :
    comm4 (projPlus X) (projMinus Y) = 0 ∧
    projPlus (comm4 X Y) = comm4 (projPlus X) (projPlus Y) ∧
    projMinus (comm4 X Y) = comm4 (projMinus X) (projMinus Y) := by
  have hx00 := isSO4_diag hX 0; have hx11 := isSO4_diag hX 1
  have hx22 := isSO4_diag hX 2; have hx33 := isSO4_diag hX 3
  have hx10 := isSO4_skew hX 0 1; have hx20 := isSO4_skew hX 0 2; have hx30 := isSO4_skew hX 0 3
  have hx21 := isSO4_skew hX 1 2; have hx31 := isSO4_skew hX 1 3; have hx32 := isSO4_skew hX 2 3
  have hy00 := isSO4_diag hY 0; have hy11 := isSO4_diag hY 1
  have hy22 := isSO4_diag hY 2; have hy33 := isSO4_diag hY 3
  have hy10 := isSO4_skew hY 0 1; have hy20 := isSO4_skew hY 0 2; have hy30 := isSO4_skew hY 0 3
  have hy21 := isSO4_skew hY 1 2; have hy31 := isSO4_skew hY 1 3; have hy32 := isSO4_skew hY 2 3
  have hXstar := hodge4_val X
  have hYstar := hodge4_val Y
  have hCstar := hodge4_val (X * Y - Y * X)
  refine ⟨?_, ?_, ?_⟩
  · apply mat4_ext <;>
      simp only [comm4, projPlus, projMinus, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply,
        Matrix.mul_apply, Matrix.zero_apply, smul_eq_mul, Fin.sum_univ_four, hXstar, hYstar,
        hx00, hx11, hx22, hx33, hx10, hx20, hx30, hx21, hx31, hx32,
        hy00, hy11, hy22, hy33, hy10, hy20, hy30, hy21, hy31, hy32] <;>
      ring
  · apply mat4_ext <;>
      simp only [comm4, projPlus, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply,
        Matrix.mul_apply, smul_eq_mul, Fin.sum_univ_four, hXstar, hYstar, hCstar,
        hx00, hx11, hx22, hx33, hx10, hx20, hx30, hx21, hx31, hx32,
        hy00, hy11, hy22, hy33, hy10, hy20, hy30, hy21, hy31, hy32] <;>
      ring
  · apply mat4_ext <;>
      simp only [comm4, projMinus, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply,
        Matrix.mul_apply, smul_eq_mul, Fin.sum_univ_four, hXstar, hYstar, hCstar,
        hx00, hx11, hx22, hx33, hx10, hx20, hx30, hx21, hx31, hx32,
        hy00, hy11, hy22, hy33, hy10, hy20, hy30, hy21, hy31, hy32] <;>
      ring

/-- Theorem 9.1(2): the adapted `𝔰𝔬(4)` curvature splits into tangential Gauss residual and normal
Codazzi residual, its chiral projections equal `F_{A^±}`, and `F_{A^+} = F_{A^-} = 0` iff Gauss and
Codazzi both vanish (`test_343` P2). -/
theorem ma_theorem91_chiral_flatness
    (ω : Fin 3 → Mat3) (dω : Fin 3 → Fin 3 → Mat3) (K : Mat3) (dK : Fin 3 → Fin 3 → Vec3)
    (hω : ∀ a, (ω a).transpose = -ω a) (hdω : ∀ a b, (dω a b).transpose = -dω a b)
    (a b : Fin 3) :
    let Ω := adaptedOmega ω K
    let dΩ : Fin 3 → Fin 3 → Mat4 := fun u v => so4Block (dω u v) (dK u v)
    let R2 : Fin 3 → Fin 3 → Mat3 := fun u v => dω u v + (ω u * ω v - ω v * ω u)
    let Fp := curv2Form (chiralAPlus ω K) (fun u v => projPlus (dΩ u v)) a b
    let Fm := curv2Form (chiralAMinus ω K) (fun u v => projMinus (dΩ u v)) a b
    curv2Form Ω dΩ a b = so4Block (gaussResidual R2 K a b) (codazziResidual ω dK K a b) ∧
    Fp = projPlus (curv2Form Ω dΩ a b) ∧
    Fm = projMinus (curv2Form Ω dΩ a b) ∧
    ((Fp = 0 ∧ Fm = 0) ↔
      (gaussResidual R2 K a b = 0 ∧ codazziResidual ω dK K a b = 0)) := by
  have hwa : isSO4 (adaptedOmega ω K a) := so4Block_isSO4 (hω a) _
  have hwb : isSO4 (adaptedOmega ω K b) := so4Block_isSO4 (hω b) _
  have hideals := ma_theorem91_chiral_ideals (adaptedOmega ω K a) (adaptedOmega ω K b) hwa hwb
  have hcurv : curv2Form (adaptedOmega ω K) (fun u v => so4Block (dω u v) (dK u v)) a b =
      so4Block
        (gaussResidual (fun u v => dω u v + (ω u * ω v - ω v * ω u)) K a b)
        (codazziResidual ω dK K a b) := by
    have ha00 : ω a 0 0 = 0 := by have h := congrFun (congrFun (hω a) 0) 0; simp at h; linarith
    have ha11 : ω a 1 1 = 0 := by have h := congrFun (congrFun (hω a) 1) 1; simp at h; linarith
    have ha22 : ω a 2 2 = 0 := by have h := congrFun (congrFun (hω a) 2) 2; simp at h; linarith
    have ha10 : ω a 1 0 = -ω a 0 1 := congrFun (congrFun (hω a) 0) 1
    have ha20 : ω a 2 0 = -ω a 0 2 := congrFun (congrFun (hω a) 0) 2
    have ha21 : ω a 2 1 = -ω a 1 2 := congrFun (congrFun (hω a) 1) 2
    have hb00 : ω b 0 0 = 0 := by have h := congrFun (congrFun (hω b) 0) 0; simp at h; linarith
    have hb11 : ω b 1 1 = 0 := by have h := congrFun (congrFun (hω b) 1) 1; simp at h; linarith
    have hb22 : ω b 2 2 = 0 := by have h := congrFun (congrFun (hω b) 2) 2; simp at h; linarith
    have hb10 : ω b 1 0 = -ω b 0 1 := congrFun (congrFun (hω b) 0) 1
    have hb20 : ω b 2 0 = -ω b 0 2 := congrFun (congrFun (hω b) 0) 2
    have hb21 : ω b 2 1 = -ω b 1 2 := congrFun (congrFun (hω b) 1) 2
    have hOa := so4Block_val (ω a) (fun i => K i a)
    have hOb := so4Block_val (ω b) (fun i => K i b)
    have hdO := so4Block_val (dω a b) (dK a b)
    have hRes := so4Block_val
      (gaussResidual (fun u v => dω u v + (ω u * ω v - ω v * ω u)) K a b)
      (codazziResidual ω dK K a b)
    apply mat4_ext <;>
      simp only [curv2Form, comm4, adaptedOmega, Matrix.add_apply, Matrix.sub_apply,
        Matrix.mul_apply, Fin.sum_univ_four, hOa, hOb, hdO, hRes] <;>
      (try simp only [gaussResidual, codazziResidual, outer3, Matrix.add_apply, Matrix.sub_apply,
        Matrix.mul_apply, Matrix.of_apply, Matrix.mulVec, dotProduct, Pi.add_apply, Pi.sub_apply,
        Fin.sum_univ_three,
        ha00, ha11, ha22, ha10, ha20, ha21, hb00, hb11, hb22, hb10, hb20, hb21]) <;>
      ring
  have hFp : curv2Form (chiralAPlus ω K) (fun u v => projPlus (so4Block (dω u v) (dK u v))) a b =
      projPlus (curv2Form (adaptedOmega ω K) (fun u v => so4Block (dω u v) (dK u v)) a b) := by
    simp only [curv2Form, chiralAPlus, projPlus_add, hideals.2.1]
  have hFm : curv2Form (chiralAMinus ω K) (fun u v => projMinus (so4Block (dω u v) (dK u v))) a b =
      projMinus (curv2Form (adaptedOmega ω K) (fun u v => so4Block (dω u v) (dK u v)) a b) := by
    simp only [curv2Form, chiralAMinus, projMinus_add, hideals.2.2]
  refine ⟨hcurv, hFp, hFm, ?_⟩
  constructor
  · rintro ⟨h1, h2⟩
    have hsum : curv2Form (adaptedOmega ω K) (fun u v => so4Block (dω u v) (dK u v)) a b = 0 := by
      rw [← projPlus_add_projMinus (curv2Form (adaptedOmega ω K) (fun u v => so4Block (dω u v) (dK u v)) a b),
        ← hFp, ← hFm, h1, h2, add_zero]
    rw [hcurv] at hsum
    exact (so4Block_eq_zero_iff _ _).mp hsum
  · rintro ⟨hG, hC⟩
    have h0 : curv2Form (adaptedOmega ω K) (fun u v => so4Block (dω u v) (dK u v)) a b = 0 := by
      rw [hcurv, hG, hC]
      exact (so4Block_eq_zero_iff 0 0).mpr ⟨rfl, rfl⟩
    rw [hFp, hFm, h0, projPlus_zero, projMinus_zero]
    exact ⟨rfl, rfl⟩

/-! ## Corollary 9.2 (`T3-MA-Cor92`) -/

/-- Corollary 9.2: whenever the Gauss residual vanishes (`𝒢 = 0`, as holds identically for `K = K̃` on `𝒰`),
the `𝔰𝔲(2)`-labels of `F_{A^+}` and `F_{A^-}` are equal and opposite, and `𝒞 = label(F_{A^-}) - label(F_{A^+})`. -/
theorem ma_cor92_equal_and_opposite
    (ω : Fin 3 → Mat3) (dω : Fin 3 → Fin 3 → Mat3) (K : Mat3) (dK : Fin 3 → Fin 3 → Vec3)
    (hω : ∀ a, (ω a).transpose = -ω a) (hdω : ∀ a b, (dω a b).transpose = -dω a b)
    (a b : Fin 3)
    (hGauss : gaussResidual (fun u v => dω u v + (ω u * ω v - ω v * ω u)) K a b = 0) :
    let dΩ : Fin 3 → Fin 3 → Mat4 := fun u v => so4Block (dω u v) (dK u v)
    let Fp := curv2Form (chiralAPlus ω K) (fun u v => projPlus (dΩ u v)) a b
    let Fm := curv2Form (chiralAMinus ω K) (fun u v => projMinus (dΩ u v)) a b
    let C := codazziResidual ω dK K a b
    su2Label Fp = -(1 / 2 : ℝ) • C ∧
    su2Label Fm = (1 / 2 : ℝ) • C ∧
    su2Label Fp = -su2Label Fm ∧
    C = su2Label Fm - su2Label Fp := by
  have hflat := ma_theorem91_chiral_flatness ω dω K dK hω hdω a b
  let C := codazziResidual ω dK K a b
  have hFp_eq : curv2Form (chiralAPlus ω K) (fun u v => projPlus (so4Block (dω u v) (dK u v))) a b =
      projPlus (so4Block 0 C) := by
    rw [hflat.2.1, hflat.1, hGauss]
  have hFm_eq : curv2Form (chiralAMinus ω K) (fun u v => projMinus (so4Block (dω u v) (dK u v))) a b =
      projMinus (so4Block 0 C) := by
    rw [hflat.2.2.1, hflat.1, hGauss]
  have hB := so4Block_val (0 : Mat3) C
  have hH := hodge4_val (so4Block 0 C)
  have hlp : su2Label (projPlus (so4Block 0 C)) = -(1 / 2 : ℝ) • C := by
    apply vec3_ext <;>
      simp only [su2Label, projPlus, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.tail_cons, Matrix.head_cons, Matrix.smul_apply, Matrix.add_apply, Matrix.zero_apply,
        Pi.neg_apply, Pi.smul_apply, smul_eq_mul, hH, hB] <;>
      ring
  have hlm : su2Label (projMinus (so4Block 0 C)) = (1 / 2 : ℝ) • C := by
    apply vec3_ext <;>
      simp only [su2Label, projMinus, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.tail_cons, Matrix.head_cons, Matrix.smul_apply, Matrix.sub_apply, Matrix.zero_apply,
        Pi.smul_apply, smul_eq_mul, hH, hB] <;>
      ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [hFp_eq, hlp]
  · rw [hFm_eq, hlm]
  · rw [hFp_eq, hFm_eq, hlp, hlm]
    funext i; simp only [Pi.neg_apply, Pi.smul_apply, smul_eq_mul]; ring
  · rw [hFp_eq, hFm_eq, hlp, hlm]
    funext i; simp only [Pi.sub_apply, Pi.neg_apply, Pi.smul_apply, smul_eq_mul]; ring

/-! ## Proposition 9.3 (`T3-MA-Prop93`) -/

/-- Proposition 9.3: conjugating `Ω(ω, K)` by `R = diag(1, 1, 1, -1)` negates `K` and swaps
the self-dual and anti-self-dual halves `A^+ ↔ A^-` (`test_343` P5). -/
theorem ma_prop93_normal_flip_swaps_chiral (ω : Fin 3 → Mat3) (K : Mat3) (a : Fin 3) :
    normalFlipR * adaptedOmega ω K a * normalFlipR = adaptedOmega ω (-K) a ∧
    normalFlipR * chiralAPlus ω K a * normalFlipR = chiralAMinus ω (-K) a ∧
    normalFlipR * chiralAMinus ω K a * normalFlipR = chiralAPlus ω (-K) a ∧
    su2Label (chiralAPlus ω (-K) a) = su2Label (chiralAMinus ω K a) ∧
    su2Label (chiralAMinus ω (-K) a) = su2Label (chiralAPlus ω K a) := by
  have hR := normalFlipR_val
  have hOp := so4Block_val (ω a) (fun i => K i a)
  have hOm := so4Block_val (ω a) (fun i => -K i a)
  have hHp := hodge4_val (so4Block (ω a) (fun i => K i a))
  have hHm := hodge4_val (so4Block (ω a) (fun i => -K i a))
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · apply mat4_ext <;>
      simp only [adaptedOmega, Matrix.mul_apply, Matrix.neg_apply, Fin.sum_univ_four,
        hR, hOp, hOm] <;>
      ring
  · apply mat4_ext <;>
      simp only [chiralAPlus, chiralAMinus, adaptedOmega, projPlus, projMinus,
        Matrix.mul_apply, Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.neg_apply,
        smul_eq_mul, Fin.sum_univ_four, hR, hOp, hOm, hHp, hHm] <;>
      ring
  · apply mat4_ext <;>
      simp only [chiralAPlus, chiralAMinus, adaptedOmega, projPlus, projMinus,
        Matrix.mul_apply, Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.neg_apply,
        smul_eq_mul, Fin.sum_univ_four, hR, hOp, hOm, hHp, hHm] <;>
      ring
  · apply vec3_ext <;>
      simp only [su2Label, chiralAPlus, chiralAMinus, adaptedOmega, projPlus, projMinus,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons,
        Matrix.head_cons, Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.neg_apply,
        smul_eq_mul, hOp, hOm, hHp, hHm] <;>
      ring
  · apply vec3_ext <;>
      simp only [su2Label, chiralAPlus, chiralAMinus, adaptedOmega, projPlus, projMinus,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons,
        Matrix.head_cons, Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.neg_apply,
        smul_eq_mul, hOp, hOm, hHp, hHm] <;>
      ring

end KS.Challenge
