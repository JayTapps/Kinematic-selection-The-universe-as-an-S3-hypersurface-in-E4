import KS.Defs.MA
import Mathlib.Algebra.MvPolynomial.Basic
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.Data.Finsupp.Basic
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.RingTheory.MvPolynomial.Homogeneous
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Proved MA §4.2 — Prolonged Symbol Ranks and Cartan's Test (`KS.MA.SymbolProlong`)

Targets: `Challenge/MATheoremC23.lean` (`T3-MA-ThmC23`):
- `ma_theoremC2_rank5`
- `ma_theoremC3_ker_eq_immersions`
- `ma_theoremC3_cartan_test`
-/

namespace KS.Challenge

open KS.Defs

noncomputable section

private lemma fin3_or (i : Fin 3) : i = 0 ∨ i = 1 ∨ i = 2 := by
  fin_cases i <;> simp

private lemma fin4_or (i : Fin 4) : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by
  fin_cases i <;> simp

/-! ## 1. Homogeneous polynomials in 3 variables, dimensions, and Euler identities -/

private lemma finsupp_deg3 (d : Fin 3 →₀ ℕ) : Finsupp.degree d = d 0 + d 1 + d 2 := by
  have hhom : (MvPolynomial.monomial d (1 : ℝ)).IsHomogeneous (Finsupp.degree d) :=
    MvPolynomial.isHomogeneous_monomial (1 : ℝ) rfl
  have hmem : d ∈ (MvPolynomial.monomial d (1 : ℝ)).support := by
    rw [MvPolynomial.mem_support_iff, MvPolynomial.coeff_monomial]
    simp
  have hdeg : Finsupp.degree d = ∑ i ∈ d.support, d i :=
    hhom.degree_eq_sum_deg_support hmem
  rw [hdeg]
  have hsum : ∑ i ∈ d.support, d i = ∑ i : Fin 3, d i :=
    Finset.sum_subset (Finset.subset_univ _) fun i _ hi => by
      by_contra hne
      exact hi (Finsupp.mem_support_iff.mpr hne)
  rw [hsum, Fin.sum_univ_three]

private abbrev MonoIdx (q : ℕ) :=
  { ab : Fin (q + 1) × Fin (q + 1) // ab.1.val + ab.2.val ≤ q }

private def toDeg (q : ℕ) (x : MonoIdx q) : Fin 3 →₀ ℕ :=
  Finsupp.single 0 x.1.1.val + Finsupp.single 1 x.1.2.val +
    Finsupp.single 2 (q - x.1.1.val - x.1.2.val)

private lemma toDeg_apply0 (q : ℕ) (x : MonoIdx q) : toDeg q x 0 = x.1.1.val := by
  simp [toDeg, Finsupp.single_apply]

private lemma toDeg_apply1 (q : ℕ) (x : MonoIdx q) : toDeg q x 1 = x.1.2.val := by
  simp [toDeg, Finsupp.single_apply]

private lemma toDeg_apply2 (q : ℕ) (x : MonoIdx q) :
    toDeg q x 2 = q - x.1.1.val - x.1.2.val := by
  simp [toDeg, Finsupp.single_apply]

private lemma toDeg_degree (q : ℕ) (x : MonoIdx q) : Finsupp.degree (toDeg q x) = q := by
  rw [finsupp_deg3, toDeg_apply0, toDeg_apply1, toDeg_apply2]
  have := x.2
  omega

private lemma toDeg_injective (q : ℕ) : Function.Injective (toDeg q) := by
  intro x y h
  have h0 : x.1.1.val = y.1.1.val := by
    have := congrArg (fun d : Fin 3 →₀ ℕ => d 0) h
    simpa [toDeg_apply0] using this
  have h1 : x.1.2.val = y.1.2.val := by
    have := congrArg (fun d : Fin 3 →₀ ℕ => d 1) h
    simpa [toDeg_apply1] using this
  exact Subtype.ext (Prod.ext (Fin.ext h0) (Fin.ext h1))

private lemma exists_toDeg_of_degree {q : ℕ} {d : Fin 3 →₀ ℕ} (hd : Finsupp.degree d = q) :
    ∃ x : MonoIdx q, toDeg q x = d := by
  rw [finsupp_deg3] at hd
  refine ⟨⟨(⟨d 0, by omega⟩, ⟨d 1, by omega⟩), by dsimp; omega⟩, ?_⟩
  ext i
  rcases fin3_or i with rfl | rfl | rfl
  · simp [toDeg_apply0]
  · simp [toDeg_apply1]
  · simp [toDeg_apply2]; omega

private lemma two_mul_card_monoIdx (q : ℕ) :
    2 * Fintype.card (MonoIdx q) = (q + 1) * (q + 2) := by
  induction q with
  | zero =>
    have h1 : Fintype.card (MonoIdx 0) = 1 := by
      rw [Fintype.card_eq_one_iff]
      refine ⟨⟨(0, 0), by simp⟩, fun ⟨⟨a, b⟩, h⟩ => ?_⟩
      apply Subtype.ext
      apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega
    omega
  | succ q ih =>
    let e : MonoIdx (q + 1) ≃ MonoIdx q ⊕ Fin (q + 2) :=
      { toFun := fun x =>
          if h : x.1.1.val + x.1.2.val ≤ q then
            Sum.inl ⟨(⟨x.1.1.val, by omega⟩, ⟨x.1.2.val, by omega⟩), h⟩
          else
            Sum.inr ⟨x.1.1.val, by omega⟩
        invFun := fun s =>
          match s with
          | Sum.inl y =>
            ⟨(⟨y.1.1.val, by omega⟩, ⟨y.1.2.val, by omega⟩), by have := y.2; dsimp; omega⟩
          | Sum.inr k =>
            ⟨(⟨k.val, by omega⟩, ⟨q + 1 - k.val, by omega⟩), by dsimp; omega⟩
        left_inv := fun x => by
          have hx := x.2
          dsimp
          split_ifs with h
          · apply Subtype.ext; apply Prod.ext <;> apply Fin.ext <;> rfl
          · apply Subtype.ext; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega
        right_inv := fun s => by
          cases s with
          | inl y =>
            have hy := y.2
            dsimp
            rw [dif_pos hy]
          | inr k =>
            have hk : ¬(k.val + (q + 1 - k.val) ≤ q) := by omega
            dsimp
            rw [dif_neg hk] }
    have hcard : Fintype.card (MonoIdx (q + 1)) = Fintype.card (MonoIdx q) + (q + 2) := by
      rw [Fintype.card_congr e, Fintype.card_sum, Fintype.card_fin]
    have hmul : (q + 1) * (q + 2) + 2 * (q + 2) = (q + 1 + 1) * (q + 1 + 2) := by ring
    rw [hcard, mul_add, ih, hmul]

private lemma card_monoIdx (q : ℕ) : Fintype.card (MonoIdx q) = (q + 1) * (q + 2) / 2 := by
  have h := two_mul_card_monoIdx q
  omega

private def scalarHomogEquiv (q : ℕ) : scalarHomog q ≃ₗ[ℝ] (MonoIdx q → ℝ) where
  toFun p x := p.1.coeff (toDeg q x)
  map_add' p₁ p₂ := by funext x; simp [MvPolynomial.coeff_add]
  map_smul' r p := by funext x; simp [MvPolynomial.coeff_smul]
  invFun c :=
    ⟨∑ x : MonoIdx q, MvPolynomial.monomial (toDeg q x) (c x),
      (scalarHomog q).sum_mem fun x _ =>
        MvPolynomial.isHomogeneous_monomial (c x) (toDeg_degree q x)⟩
  left_inv p := by
    apply Subtype.ext
    apply MvPolynomial.ext
    intro d
    simp only [MvPolynomial.coeff_sum, MvPolynomial.coeff_monomial]
    by_cases hd : Finsupp.degree d = q
    · obtain ⟨x, rfl⟩ := exists_toDeg_of_degree hd
      rw [Finset.sum_eq_single x]
      · simp
      · intro y _ hy
        simp [mt (fun heq => toDeg_injective q heq) hy]
      · intro h; exact (h (Finset.mem_univ x)).elim
    · have hp0 : p.1.coeff d = 0 := MvPolynomial.IsHomogeneous.coeff_eq_zero p.2 hd
      rw [hp0]
      refine Finset.sum_eq_zero fun y _ => ?_
      have hne : toDeg q y ≠ d := fun heq => hd (by rw [← heq, toDeg_degree])
      simp [hne]
  right_inv c := by
    funext x
    simp only [MvPolynomial.coeff_sum, MvPolynomial.coeff_monomial]
    rw [Finset.sum_eq_single x]
    · simp
    · intro y _ hy
      simp [mt (fun heq => toDeg_injective q heq) hy]
    · intro h; exact (h (Finset.mem_univ x)).elim

private local instance scalarHomog_finite (q : ℕ) : Module.Finite ℝ (scalarHomog q) :=
  Module.Finite.equiv (scalarHomogEquiv q).symm

private lemma finrank_scalarHomog (q : ℕ) :
    Module.finrank ℝ (scalarHomog q) = (q + 1) * (q + 2) / 2 := by
  rw [(scalarHomogEquiv q).finrank_eq, Module.finrank_pi, card_monoIdx]

private def vecHomogEquiv (q : ℕ) : vecHomog q ≃ₗ[ℝ] (Fin 3 → scalarHomog q) where
  toFun ω i := ⟨ω.1 i, ω.2 i⟩
  map_add' _ _ := rfl
  map_smul' _ _ := rfl
  invFun f := ⟨fun i => (f i).1, fun i => (f i).2⟩
  left_inv _ := rfl
  right_inv _ := rfl

private local instance vecHomog_finite (q : ℕ) : Module.Finite ℝ (vecHomog q) :=
  Module.Finite.equiv (vecHomogEquiv q).symm

private lemma finrank_vecHomog (q : ℕ) :
    Module.finrank ℝ (vecHomog q) = 3 * ((q + 1) * (q + 2) / 2) := by
  rw [(vecHomogEquiv q).finrank_eq, Module.finrank_pi_fintype, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, smul_eq_mul, finrank_scalarHomog]

private def sym2HomogEquiv (q : ℕ) : sym2Homog q ≃ₗ[ℝ] (Fin 6 → scalarHomog q) where
  toFun h k :=
    match k with
    | 0 => ⟨h.1 0 0, h.2.2 0 0⟩
    | 1 => ⟨h.1 1 1, h.2.2 1 1⟩
    | 2 => ⟨h.1 2 2, h.2.2 2 2⟩
    | 3 => ⟨h.1 0 1, h.2.2 0 1⟩
    | 4 => ⟨h.1 0 2, h.2.2 0 2⟩
    | 5 => ⟨h.1 1 2, h.2.2 1 2⟩
  map_add' h₁ h₂ := by ext k; fin_cases k <;> rfl
  map_smul' r h := by ext k; fin_cases k <;> rfl
  invFun f :=
    ⟨fun i j =>
        match i, j with
        | 0, 0 => (f 0).1
        | 1, 1 => (f 1).1
        | 2, 2 => (f 2).1
        | 0, 1 | 1, 0 => (f 3).1
        | 0, 2 | 2, 0 => (f 4).1
        | 1, 2 | 2, 1 => (f 5).1,
      ⟨fun i j => by fin_cases i <;> fin_cases j <;> rfl,
       fun i j => by fin_cases i <;> fin_cases j <;> exact (f _).2⟩⟩
  left_inv h := by
    apply Subtype.ext
    funext i j
    rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl
    · rfl
    · rfl
    · rfl
    · exact (h.2.1 1 0).symm
    · rfl
    · rfl
    · exact (h.2.1 2 0).symm
    · exact (h.2.1 2 1).symm
    · rfl
  right_inv f := by ext k; fin_cases k <;> rfl

private local instance sym2Homog_finite (q : ℕ) : Module.Finite ℝ (sym2Homog q) :=
  Module.Finite.equiv (sym2HomogEquiv q).symm

private lemma finrank_sym2Homog (q : ℕ) :
    Module.finrank ℝ (sym2Homog q) = 6 * ((q + 1) * (q + 2) / 2) := by
  rw [(sym2HomogEquiv q).finrank_eq, Module.finrank_pi_fintype, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, smul_eq_mul, finrank_scalarHomog]

private lemma C_mul_mem_scalarHomog {q : ℕ} (c : ℝ) {p : Poly3} (hp : p ∈ scalarHomog q) :
    MvPolynomial.C c * p ∈ scalarHomog q := by
  rw [← MvPolynomial.smul_eq_C_mul]
  exact (scalarHomog q).smul_mem c hp

private lemma X_mul_mem_scalarHomog {q : ℕ} (i : Fin 3) {p : Poly3} (hp : p ∈ scalarHomog q) :
    MvPolynomial.X i * p ∈ scalarHomog (q + 1) := by
  have h : (MvPolynomial.X i * p).IsHomogeneous (1 + q) := (MvPolynomial.isHomogeneous_X ℝ i).mul hp
  rw [add_comm] at h
  exact h

private lemma mul_X_mem_scalarHomog {q : ℕ} (i : Fin 3) {p : Poly3} (hp : p ∈ scalarHomog q) :
    p * MvPolynomial.X i ∈ scalarHomog (q + 1) := by
  rw [mul_comm]
  exact X_mul_mem_scalarHomog i hp

private lemma pderiv_mem_scalarHomog {q : ℕ} {p : Poly3} (hp : p ∈ scalarHomog (q + 1)) (i : Fin 3) :
    MvPolynomial.pderiv i p ∈ scalarHomog q := by
  have hrep : p = ∑ x : MonoIdx (q + 1),
      MvPolynomial.monomial (toDeg (q + 1) x) (p.coeff (toDeg (q + 1) x)) :=
    (congrArg Subtype.val ((scalarHomogEquiv (q + 1)).left_inv ⟨p, hp⟩)).symm
  rw [hrep, map_sum]
  refine (scalarHomog q).sum_mem fun x _ => ?_
  rw [MvPolynomial.pderiv_monomial]
  set s : Fin 3 →₀ ℕ := toDeg (q + 1) x
  by_cases hsi : s i = 0
  · simp [hsi]
  · refine MvPolynomial.isHomogeneous_monomial _ ?_
    have hsdeg : s 0 + s 1 + s 2 = q + 1 := by
      rw [← finsupp_deg3]; exact toDeg_degree (q + 1) x
    rw [finsupp_deg3]
    rcases fin3_or i with rfl | rfl | rfl <;>
      simp [Finsupp.tsub_apply, Finsupp.single_apply] at hsi ⊢ <;> omega

private lemma pderiv_C_mul (i : Fin 3) (c : ℝ) (p : Poly3) :
    MvPolynomial.pderiv i (MvPolynomial.C c * p) = MvPolynomial.C c * MvPolynomial.pderiv i p := by
  rw [MvPolynomial.pderiv_mul, MvPolynomial.pderiv_C, zero_mul, zero_add]

private lemma pderiv_mul_C (i : Fin 3) (p : Poly3) (c : ℝ) :
    MvPolynomial.pderiv i (p * MvPolynomial.C c) = MvPolynomial.pderiv i p * MvPolynomial.C c := by
  rw [mul_comm, pderiv_C_mul, mul_comm]

private lemma X_mul_pderiv_monomial_aux (k : Fin 3) (d : Fin 3 →₀ ℕ) (r : ℝ) :
    MvPolynomial.X k * MvPolynomial.pderiv k (MvPolynomial.monomial d r) =
      MvPolynomial.C ((d k : ℕ) : ℝ) * MvPolynomial.monomial d r := by
  rw [MvPolynomial.pderiv_monomial]
  by_cases hk : d k = 0
  · simp [hk]
  · have hX : (MvPolynomial.X k : Poly3) = MvPolynomial.monomial (Finsupp.single k 1) 1 := rfl
    have hdk : Finsupp.single k 1 + (d - Finsupp.single k 1) = d := by
      ext j
      by_cases hj : j = k
      · subst hj; simp [Finsupp.single_apply]; omega
      · simp [Finsupp.single_apply, hj]
    rw [hX, MvPolynomial.monomial_mul, hdk, one_mul, ← MvPolynomial.smul_eq_C_mul]
    apply MvPolynomial.ext
    intro s
    simp only [MvPolynomial.coeff_smul, MvPolynomial.coeff_monomial, smul_eq_mul, nsmul_eq_mul]
    split_ifs <;> ring

private lemma euler_monomial (d : Fin 3 →₀ ℕ) (r : ℝ) :
    ∑ k : Fin 3, MvPolynomial.X k * MvPolynomial.pderiv k (MvPolynomial.monomial d r) =
      MvPolynomial.C ((Finsupp.degree d : ℕ) : ℝ) * MvPolynomial.monomial d r := by
  simp only [X_mul_pderiv_monomial_aux, Fin.sum_univ_three, ← add_mul, ← MvPolynomial.C_add,
    finsupp_deg3, Nat.cast_add]

private lemma euler_pderiv {q : ℕ} {p : Poly3} (hp : p ∈ scalarHomog q) :
    ∑ k : Fin 3, MvPolynomial.X k * MvPolynomial.pderiv k p = MvPolynomial.C (q : ℝ) * p := by
  have hrep : p = ∑ x : MonoIdx q, MvPolynomial.monomial (toDeg q x) (p.coeff (toDeg q x)) :=
    (congrArg Subtype.val ((scalarHomogEquiv q).left_inv ⟨p, hp⟩)).symm
  conv_lhs => rw [hrep]
  simp only [map_sum, Finset.mul_sum]
  rw [Finset.sum_comm]
  conv_rhs => rw [hrep, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [euler_monomial, toDeg_degree]

private lemma euler_double_pderiv {q : ℕ} {p : Poly3} (hp : p ∈ scalarHomog (q + 2)) :
    ∑ a : Fin 3, ∑ b : Fin 3,
      MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv b p) =
      MvPolynomial.C (((q + 2 : ℕ) : ℝ) * ((q + 1 : ℕ) : ℝ)) * p := by
  have h1 : ∀ b : Fin 3,
      ∑ a : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv b p) =
        MvPolynomial.C ((q + 1 : ℕ) : ℝ) * (MvPolynomial.X b * MvPolynomial.pderiv b p) := by
    intro b
    have hinner := euler_pderiv (pderiv_mem_scalarHomog hp b)
    have hmul := congrArg (fun f => MvPolynomial.X b * f) hinner
    simp only [Finset.mul_sum] at hmul
    calc ∑ a : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv b p)
        = ∑ a : Fin 3, MvPolynomial.X b * (MvPolynomial.X a * MvPolynomial.pderiv a (MvPolynomial.pderiv b p)) := by
            refine Finset.sum_congr rfl fun a _ => by ring
      _ = MvPolynomial.X b * (MvPolynomial.C ((q + 1 : ℕ) : ℝ) * MvPolynomial.pderiv b p) := hmul
      _ = MvPolynomial.C ((q + 1 : ℕ) : ℝ) * (MvPolynomial.X b * MvPolynomial.pderiv b p) := by ring
  rw [Finset.sum_comm]
  simp_rw [h1]
  rw [← Finset.mul_sum, euler_pderiv hp, ← mul_assoc, ← MvPolynomial.C_mul,
    mul_comm ((q + 1 : ℕ) : ℝ)]

private lemma eq_zero_of_C_mul_eq_zero {c : ℝ} (hc : c ≠ 0) {p : Poly3}
    (h : MvPolynomial.C c * p = 0) : p = 0 := by
  have h1 := congrArg (fun f => MvPolynomial.C c⁻¹ * f) h
  rw [← mul_assoc, ← MvPolynomial.C_mul, inv_mul_cancel₀ hc, map_one, one_mul, mul_zero] at h1
  exact h1

private lemma eq_zero_of_hess_eq_zero {q : ℕ} (hq : 2 ≤ q) {p : Poly3} (hp : p ∈ scalarHomog q)
    (hhess : ∀ i j : Fin 3, MvPolynomial.pderiv i (MvPolynomial.pderiv j p) = 0) : p = 0 := by
  obtain ⟨d, rfl⟩ : ∃ d, q = d + 2 := ⟨q - 2, by omega⟩
  have heul := euler_double_pderiv hp
  have h0 : ∑ a : Fin 3, ∑ b : Fin 3,
      MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv b p) = 0 := by
    refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun b _ => ?_
    rw [hhess a b, mul_zero]
  rw [h0] at heul
  have hcne : (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) ≠ 0 := by positivity
  exact eq_zero_of_C_mul_eq_zero hcne heul.symm

private lemma pderiv_eq_zero_iff (idx : Fin 3) (p : Poly3) :
    MvPolynomial.pderiv idx p = 0 ↔ ∀ d : Fin 3 →₀ ℕ, d idx ≠ 0 → p.coeff d = 0 := by
  constructor
  · intro hp d hd
    let m : Fin 3 →₀ ℕ := d - Finsupp.single idx 1
    have hmd : m + Finsupp.single idx 1 = d := by
      ext i
      by_cases hi : i = idx
      · subst hi; simp [m, Finsupp.single_apply]; omega
      · simp [m, Finsupp.single_apply, hi]
    have hcoeff : (MvPolynomial.pderiv idx p).coeff m = 0 := by rw [hp]; simp
    rw [MvPolynomial.coeff_pderiv, hmd] at hcoeff
    have hne : ((m idx : ℝ) + 1) ≠ 0 := by positivity
    exact (mul_eq_zero.mp hcoeff).resolve_right hne
  · intro hall
    apply MvPolynomial.ext
    intro m
    rw [MvPolynomial.coeff_pderiv]
    have hne : ((m + Finsupp.single idx (1 : ℕ) : Fin 3 →₀ ℕ) idx) ≠ 0 := by
      simp [Finsupp.single_apply]
    rw [hall _ hne, zero_mul]
    simp

/-! ## 2. Polynomial matrix algebra: `polyDAdjPoly`, `polyDAdjInv`, `diffDM`, `diffCod` -/

private def polyDAdjPoly (K : Mat3) (X : PolyMat3) : PolyMat3 :=
  let KX := constMulPoly K X
  let XK := polyMulConst X K
  let trX := polyTrace X
  let trKX := polyTrace KX
  fun i j =>
    KX i j + XK i j - MvPolynomial.C K.trace * X i j - MvPolynomial.C (K i j) * trX +
      (if i = j then (1 : Poly3) else 0) * (MvPolynomial.C K.trace * trX - trKX)

private def symGrad (ω : Fin 3 → Poly3) : PolyMat3 :=
  fun i j => MvPolynomial.C (1 / 2 : ℝ) * (MvPolynomial.pderiv i (ω j) + MvPolynomial.pderiv j (ω i))

private def phiK (K : Mat3) (φ : Poly3) : PolyMat3 :=
  fun i j => MvPolynomial.C (K i j) * φ

private def hessPoly (φ : Poly3) : PolyMat3 :=
  fun i j => MvPolynomial.pderiv i (MvPolynomial.pderiv j φ)

private abbrev CPoly : ℝ →+* Poly3 := MvPolynomial.C
private abbrev PolyMat3M := Matrix (Fin 3) (Fin 3) Poly3

private lemma pderiv_comm_10 (p : Poly3) :
    MvPolynomial.pderiv 1 (MvPolynomial.pderiv 0 p) = MvPolynomial.pderiv 0 (MvPolynomial.pderiv 1 p) :=
  MvPolynomial.pderiv_comm 1 0 p

private lemma pderiv_comm_20 (p : Poly3) :
    MvPolynomial.pderiv 2 (MvPolynomial.pderiv 0 p) = MvPolynomial.pderiv 0 (MvPolynomial.pderiv 2 p) :=
  MvPolynomial.pderiv_comm 2 0 p

private lemma pderiv_comm_21 (p : Poly3) :
    MvPolynomial.pderiv 2 (MvPolynomial.pderiv 1 p) = MvPolynomial.pderiv 1 (MvPolynomial.pderiv 2 p) :=
  MvPolynomial.pderiv_comm 2 1 p

private lemma mul_polyDAdjPoly (K : Mat3) (X : PolyMat3) :
    K.map CPoly * Matrix.of (polyDAdjPoly K X) + Matrix.of X * K.adjugate.map CPoly =
      (K.adjugate.map CPoly * Matrix.of X).trace • (1 : PolyMat3M) := by
  apply Matrix.ext; intro i j
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
    simp [CPoly, polyDAdjPoly, constMulPoly, polyMulConst, polyTrace, Matrix.adjugate_fin_three,
      Matrix.mul_apply, Matrix.trace, Matrix.diag, Fin.sum_univ_three, map_mul, map_add,
      map_sub, map_neg] <;> ring

private lemma adj_mul_const_poly (K : Mat3) :
    K.adjugate.map CPoly * K.map CPoly =
      CPoly K.det • (1 : PolyMat3M) := by
  apply Matrix.ext; intro i j
  have h := congrFun (congrFun (Matrix.adjugate_mul K) i) j
  have hC := congrArg CPoly h
  by_cases hij : i = j <;>
    simpa [hij, Matrix.mul_apply, Matrix.one_apply, map_sum, map_mul, smul_eq_mul] using hC

private lemma const_mul_adj_poly (K : Mat3) :
    K.map CPoly * K.adjugate.map CPoly =
      CPoly K.det • (1 : PolyMat3M) := by
  apply Matrix.ext; intro i j
  have h := congrFun (congrFun (Matrix.mul_adjugate K) i) j
  have hC := congrArg CPoly h
  by_cases hij : i = j <;>
    simpa [hij, Matrix.mul_apply, Matrix.one_apply, map_sum, map_mul, smul_eq_mul] using hC

private lemma polyDAdjInv_polyDAdjPoly {K : Mat3} (hK : K.det ≠ 0) (X : PolyMat3) :
    polyDAdjInv K (polyDAdjPoly K X) = X := by
  let XM : PolyMat3M := Matrix.of X
  let YM : PolyMat3M := Matrix.of (polyDAdjPoly K X)
  let KC : PolyMat3M := K.map CPoly
  let AC : PolyMat3M := K.adjugate.map CPoly
  have hmul_adj : KC * YM + XM * AC = (AC * XM).trace • (1 : PolyMat3M) :=
    mul_polyDAdjPoly K X
  have hAK : AC * KC = CPoly K.det • (1 : PolyMat3M) := adj_mul_const_poly K
  have h1 : KC * YM = (AC * XM).trace • (1 : PolyMat3M) - XM * AC := eq_sub_of_add_eq hmul_adj
  have htr : (KC * YM).trace = 2 * (AC * XM).trace := by
    rw [h1, Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_one, Fintype.card_fin,
      Matrix.trace_mul_comm XM AC]
    simp only [smul_eq_mul, Nat.cast_ofNat]
    ring
  have hKYK : KC * YM * KC = (AC * XM).trace • KC - CPoly K.det • XM := by
    rw [h1, Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.mul_assoc, hAK,
      Matrix.mul_smul, Matrix.mul_one]
  funext i j
  have htr' : polyTrace (constMulPoly K (polyDAdjPoly K X)) = 2 * (AC * XM).trace := by
    rw [← htr]
    simp only [polyTrace, constMulPoly, Matrix.trace, Matrix.diag, Matrix.mul_apply,
      KC, YM, CPoly, Matrix.map_apply, Matrix.of_apply]
  have hKYK' : polyMulConst (constMulPoly K (polyDAdjPoly K X)) K i j =
      (AC * XM).trace * MvPolynomial.C (K i j) - MvPolynomial.C K.det * X i j := by
    have h := congrFun (congrFun hKYK i) j
    simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.mul_apply] at h
    simp only [KC, YM, XM, CPoly, Matrix.map_apply, Matrix.of_apply, smul_eq_mul] at h
    simpa only [polyMulConst, constMulPoly] using h
  simp only [polyDAdjInv, htr', hKYK', MvPolynomial.C_mul]
  have hcancel : MvPolynomial.C (1 / K.det) * MvPolynomial.C K.det = (1 : Poly3) := by
    rw [← MvPolynomial.C_mul, one_div_mul_cancel hK, map_one]
  have hhalf2 : MvPolynomial.C (1 / 2 : ℝ) * (2 : Poly3) = 1 := by
    rw [show (2 : Poly3) = MvPolynomial.C (2 : ℝ) from (map_ofNat CPoly 2).symm,
      ← MvPolynomial.C_mul, show (1 / 2 : ℝ) * 2 = 1 by norm_num, map_one]
  calc MvPolynomial.C (1 / K.det) *
        (MvPolynomial.C (1 / 2) * MvPolynomial.C (K i j) * (2 * (AC * XM).trace) -
          ((AC * XM).trace * MvPolynomial.C (K i j) - MvPolynomial.C K.det * X i j))
      = (MvPolynomial.C (1 / K.det) * MvPolynomial.C K.det) * X i j +
          MvPolynomial.C (1 / K.det) * (MvPolynomial.C (1 / 2) * 2 - 1) *
            MvPolynomial.C (K i j) * (AC * XM).trace := by ring
    _ = 1 * X i j + MvPolynomial.C (1 / K.det) * (1 - 1) *
          MvPolynomial.C (K i j) * (AC * XM).trace := by rw [hcancel, hhalf2]
    _ = X i j := by ring

private lemma polyDAdjPoly_polyDAdjInv {K : Mat3} (hK : K.det ≠ 0) (Y : PolyMat3) :
    polyDAdjPoly K (polyDAdjInv K Y) = Y := by
  let YM : PolyMat3M := Matrix.of Y
  let KC : PolyMat3M := K.map CPoly
  let AC : PolyMat3M := K.adjugate.map CPoly
  let XM : PolyMat3M := Matrix.of (polyDAdjInv K Y)
  let PXM : PolyMat3M := Matrix.of (polyDAdjPoly K (polyDAdjInv K Y))
  have hmul_adj : KC * PXM + XM * AC = (AC * XM).trace • (1 : PolyMat3M) :=
    mul_polyDAdjPoly K (polyDAdjInv K Y)
  have hAK : AC * KC = CPoly K.det • (1 : PolyMat3M) := adj_mul_const_poly K
  have hKA : KC * AC = CPoly K.det • (1 : PolyMat3M) := const_mul_adj_poly K
  have hAX : AC * XM = (CPoly (1 / 2 : ℝ) * (KC * YM).trace) • (1 : PolyMat3M) - YM * KC := by
    have hX : XM = CPoly (1 / K.det) •
        ((CPoly (1 / 2 : ℝ) * (KC * YM).trace) • KC - KC * YM * KC) := by
      apply Matrix.ext; intro i j
      simp only [Matrix.smul_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.trace, Matrix.diag]
      simp only [XM, YM, KC, CPoly, polyDAdjInv, constMulPoly, polyMulConst, polyTrace,
        Matrix.of_apply, Matrix.map_apply, smul_eq_mul, MvPolynomial.C_mul]
      ring
    rw [hX, Matrix.mul_smul, Matrix.mul_sub, Matrix.mul_smul, hAK,
      Matrix.mul_assoc KC YM KC, ← Matrix.mul_assoc AC KC (YM * KC), hAK,
      Matrix.smul_mul, Matrix.one_mul]
    have hcancel : CPoly (1 / K.det) * CPoly K.det = (1 : Poly3) := by
      rw [← map_mul, one_div_mul_cancel hK, map_one]
    apply Matrix.ext; intro i j
    simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    calc CPoly (1 / K.det) *
          (CPoly (1 / 2) * (KC * YM).trace * (CPoly K.det * (1 : PolyMat3M) i j) -
            CPoly K.det * (YM * KC) i j)
        = (CPoly (1 / K.det) * CPoly K.det) *
            (CPoly (1 / 2) * (KC * YM).trace * (1 : PolyMat3M) i j - (YM * KC) i j) := by ring
      _ = CPoly (1 / 2) * (KC * YM).trace * (1 : PolyMat3M) i j - (YM * KC) i j := by
            rw [hcancel, one_mul]
  have htrAX : (AC * XM).trace = CPoly (1 / 2 : ℝ) * (KC * YM).trace := by
    rw [hAX, Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_one, Fintype.card_fin,
      Matrix.trace_mul_comm YM KC]
    simp only [smul_eq_mul, Nat.cast_ofNat]
    have h3 : CPoly (1 / 2 : ℝ) * (3 : Poly3) - 1 = CPoly (1 / 2 : ℝ) := by
      rw [show (3 : Poly3) = CPoly 3 from (map_ofNat CPoly 3).symm,
        show (1 : Poly3) = CPoly 1 from (map_one CPoly).symm, ← map_mul, ← map_sub]
      congr 1; norm_num
    calc CPoly (1 / 2) * (KC * YM).trace * 3 - (KC * YM).trace
        = (CPoly (1 / 2) * 3 - 1) * (KC * YM).trace := by ring
      _ = CPoly (1 / 2) * (KC * YM).trace := by rw [h3]
  have hdet_lhs : CPoly K.det • PXM = CPoly K.det • YM := by
    calc CPoly K.det • PXM
        = (AC * KC) * PXM := by rw [hAK, Matrix.smul_mul, Matrix.one_mul]
      _ = AC * (KC * PXM) := by rw [Matrix.mul_assoc]
      _ = AC * ((AC * XM).trace • (1 : PolyMat3M) - XM * AC) := by
            rw [eq_sub_of_add_eq hmul_adj]
      _ = (AC * XM).trace • AC - (AC * XM) * AC := by
            rw [Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one, Matrix.mul_assoc]
      _ = (CPoly (1 / 2 : ℝ) * (KC * YM).trace) • AC -
            ((CPoly (1 / 2 : ℝ) * (KC * YM).trace) • (1 : PolyMat3M) - YM * KC) * AC := by
            rw [htrAX, hAX]
      _ = YM * (KC * AC) := by
            rw [Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.mul_assoc]
            exact sub_sub_cancel _ _
      _ = CPoly K.det • YM := by rw [hKA, Matrix.mul_smul, Matrix.mul_one]
  funext i j
  have hij : MvPolynomial.C K.det * polyDAdjPoly K (polyDAdjInv K Y) i j = MvPolynomial.C K.det * Y i j := by
    have h := congrFun (congrFun hdet_lhs i) j
    simp only [PXM, YM, CPoly, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul] at h
    exact h
  have hsub : MvPolynomial.C K.det * (polyDAdjPoly K (polyDAdjInv K Y) i j - Y i j) = 0 := by
    rw [mul_sub]
    exact sub_eq_zero.mpr hij
  exact sub_eq_zero.mp (eq_zero_of_C_mul_eq_zero hK hsub)

private lemma diffDM_sym (h : PolyMat3) (hsym : ∀ i j, h i j = h j i) (i j : Fin 3) :
    diffDM h i j = diffDM h j i := by
  have h10 : h 1 0 = h 0 1 := hsym 1 0
  have h20 : h 2 0 = h 0 2 := hsym 2 0
  have h21 : h 2 1 = h 1 2 := hsym 2 1
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
    simp only [diffDM, diffRic, diffScalar, polyTrace, Fin.sum_univ_three, Fin.isValue,
      Fin.reduceEq, ↓reduceIte, h10, h20, h21, pderiv_comm_10, pderiv_comm_20,
      pderiv_comm_21] <;> ring

private lemma polyDAdjInv_sym (K : Mat3) (hKs : K.transpose = K) (Y : PolyMat3)
    (hYs : ∀ i j, Y i j = Y j i) (i j : Fin 3) :
    polyDAdjInv K Y i j = polyDAdjInv K Y j i := by
  have hk10 : K 1 0 = K 0 1 := congrFun (congrFun hKs 0) 1
  have hk20 : K 2 0 = K 0 2 := congrFun (congrFun hKs 0) 2
  have hk21 : K 2 1 = K 1 2 := congrFun (congrFun hKs 1) 2
  have hy10 : Y 1 0 = Y 0 1 := hYs 1 0
  have hy20 : Y 2 0 = Y 0 2 := hYs 2 0
  have hy21 : Y 2 1 = Y 1 2 := hYs 2 1
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
    simp only [polyDAdjInv, constMulPoly, polyMulConst, polyTrace, Fin.sum_univ_three,
      hk10, hk20, hk21, hy10, hy20, hy21] <;> ring

private lemma diffDM_homog {q : ℕ} {h : PolyMat3} (hh : ∀ i j, h i j ∈ scalarHomog (q + 2))
    (i j : Fin 3) : diffDM h i j ∈ scalarHomog q := by
  have h2 : ∀ a b c d : Fin 3, MvPolynomial.pderiv a (MvPolynomial.pderiv b (h c d)) ∈ scalarHomog q :=
    fun a b c d => pderiv_mem_scalarHomog (pderiv_mem_scalarHomog (hh c d) b) a
  have htr : polyTrace h ∈ scalarHomog (q + 2) :=
    (scalarHomog (q + 2)).sum_mem fun k _ => hh k k
  have hric : diffRic h i j ∈ scalarHomog q := by
    unfold diffRic
    refine C_mul_mem_scalarHomog _ ?_
    refine (scalarHomog q).sub_mem ((scalarHomog q).sub_mem ((scalarHomog q).add_mem ?_ ?_) ?_) ?_
    · exact (scalarHomog q).sum_mem fun k _ => h2 i k k j
    · exact (scalarHomog q).sum_mem fun k _ => h2 j k i k
    · exact (scalarHomog q).sum_mem fun k _ => h2 k k i j
    · exact pderiv_mem_scalarHomog (pderiv_mem_scalarHomog htr j) i
  have hsc : diffScalar h ∈ scalarHomog q := by
    unfold diffScalar
    refine (scalarHomog q).sub_mem ?_ ?_
    · exact (scalarHomog q).sum_mem fun a _ => (scalarHomog q).sum_mem fun b _ => h2 a b a b
    · exact (scalarHomog q).sum_mem fun k _ => pderiv_mem_scalarHomog (pderiv_mem_scalarHomog htr k) k
  unfold diffDM
  refine (scalarHomog q).neg_mem ((scalarHomog q).sub_mem hric ?_)
  by_cases hij : i = j
  · simp only [hij, ↓reduceIte, one_mul]; exact C_mul_mem_scalarHomog _ hsc
  · simp only [hij, ↓reduceIte, zero_mul]; exact (scalarHomog q).zero_mem

private lemma polyDAdjInv_homog {q : ℕ} (K : Mat3) {Y : PolyMat3}
    (hY : ∀ i j, Y i j ∈ scalarHomog q) (i j : Fin 3) :
    polyDAdjInv K Y i j ∈ scalarHomog q := by
  have hKY : ∀ a b, constMulPoly K Y a b ∈ scalarHomog q := fun a b =>
    (scalarHomog q).sum_mem fun k _ => C_mul_mem_scalarHomog _ (hY k b)
  have hKYK : polyMulConst (constMulPoly K Y) K i j ∈ scalarHomog q :=
    (scalarHomog q).sum_mem fun k _ => by
      rw [mul_comm]; exact C_mul_mem_scalarHomog _ (hKY i k)
  have htr : polyTrace (constMulPoly K Y) ∈ scalarHomog q :=
    (scalarHomog q).sum_mem fun k _ => hKY k k
  unfold polyDAdjInv
  exact C_mul_mem_scalarHomog _ ((scalarHomog q).sub_mem (C_mul_mem_scalarHomog _ htr) hKYK)

private lemma div_diffDM (h : PolyMat3) (hsym : ∀ i j, h i j = h j i) (j : Fin 3) :
    ∑ i : Fin 3, MvPolynomial.pderiv i (diffDM h i j) = 0 := by
  have h10 : h 1 0 = h 0 1 := hsym 1 0
  have h20 : h 2 0 = h 0 2 := hsym 2 0
  have h21 : h 2 1 = h 1 2 := hsym 2 1
  rcases fin3_or j with rfl | rfl | rfl <;>
    simp only [diffDM, diffRic, diffScalar, polyTrace, Fin.sum_univ_three, Fin.isValue,
      Fin.reduceEq, ↓reduceIte, one_mul, zero_mul, sub_zero, map_neg, map_sub, map_add,
      map_zero, pderiv_C_mul, h10, h20, h21, pderiv_comm_10, pderiv_comm_20,
      pderiv_comm_21] <;> ring

private lemma diffDM_symGrad (ω : Fin 3 → Poly3) : diffDM (symGrad ω) = 0 := by
  funext i j
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
    simp only [diffDM, diffRic, diffScalar, polyTrace, symGrad, Fin.sum_univ_three, Fin.isValue,
      Fin.reduceEq, ↓reduceIte, one_mul, zero_mul, sub_zero, Pi.zero_apply, map_add, map_sub,
      map_neg, pderiv_C_mul, pderiv_comm_10, pderiv_comm_20, pderiv_comm_21] <;> ring

private lemma diffDM_phiK (K : Mat3) (hKs : K.transpose = K) (φ : Poly3) :
    diffDM (phiK K φ) = -(1 / 2 : ℝ) • polyDAdjPoly K (hessPoly φ) := by
  have hk10 : K 1 0 = K 0 1 := congrFun (congrFun hKs 0) 1
  have hk20 : K 2 0 = K 0 2 := congrFun (congrFun hKs 0) 2
  have hk21 : K 2 1 = K 1 2 := congrFun (congrFun hKs 1) 2
  funext i j
  rcases fin3_or i with rfl | rfl | rfl <;> rcases fin3_or j with rfl | rfl | rfl <;>
    simp only [diffDM, diffRic, diffScalar, polyTrace, phiK, polyDAdjPoly, constMulPoly,
      polyMulConst, hessPoly, Matrix.trace, Matrix.diag, Pi.smul_apply, MvPolynomial.smul_eq_C_mul,
      Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, ↓reduceIte,
      one_mul, zero_mul, sub_zero, map_add, pderiv_C_mul, MvPolynomial.C_add, map_neg,
      hk10, hk20, hk21, pderiv_comm_10, pderiv_comm_20, pderiv_comm_21] <;> ring

private lemma diffCod_hess (φ : Poly3) : diffCod (hessPoly φ) = 0 := by
  funext a b c
  simp only [diffCod, hessPoly, Pi.zero_apply]
  rw [MvPolynomial.pderiv_comm a b, sub_self]

private def linRiem (S : PolyMat3) (a i b j : Fin 3) : Poly3 :=
  MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b)) +
    MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a)) -
    MvPolynomial.pderiv a (MvPolynomial.pderiv b (S i j)) -
    MvPolynomial.pderiv i (MvPolynomial.pderiv j (S a b))

private def posA : Fin 3 → Fin 3
  | 0 => 1
  | 1 => 2
  | 2 => 0

private def posJ : Fin 3 → Fin 3
  | 0 => 2
  | 1 => 0
  | 2 => 1

private lemma leviCivita3_diag (a r : Fin 3) : leviCivita3 a a r = 0 := by
  rcases fin3_or a with rfl | rfl | rfl <;> rcases fin3_or r with rfl | rfl | rfl <;>
    simp [leviCivita3]

private lemma leviCivita3_pos (p r : Fin 3) :
    leviCivita3 (posA p) (posJ p) r = if r = p then 1 else 0 := by
  rcases fin3_or p with rfl | rfl | rfl <;> rcases fin3_or r with rfl | rfl | rfl <;>
    simp [posA, posJ, leviCivita3]

private lemma leviCivita3_neg (p r : Fin 3) :
    leviCivita3 (posJ p) (posA p) r = if r = p then -1 else 0 := by
  rcases fin3_or p with rfl | rfl | rfl <;> rcases fin3_or r with rfl | rfl | rfl <;>
    simp [posA, posJ, leviCivita3]

private lemma pair_decomp (u v : Fin 3) :
    u = v ∨ (∃ p : Fin 3, u = posA p ∧ v = posJ p) ∨ (∃ p : Fin 3, u = posJ p ∧ v = posA p) := by
  rcases fin3_or u with rfl | rfl | rfl <;> rcases fin3_or v with rfl | rfl | rfl
  · exact Or.inl rfl
  · exact Or.inr (Or.inl ⟨2, rfl, rfl⟩)
  · exact Or.inr (Or.inr ⟨1, rfl, rfl⟩)
  · exact Or.inr (Or.inr ⟨2, rfl, rfl⟩)
  · exact Or.inl rfl
  · exact Or.inr (Or.inl ⟨0, rfl, rfl⟩)
  · exact Or.inr (Or.inl ⟨1, rfl, rfl⟩)
  · exact Or.inr (Or.inr ⟨0, rfl, rfl⟩)
  · exact Or.inl rfl

/-- Linearised 3D Riemann curvature equals the double Hodge dual of `diffDM S` (MA §4.2). -/
private lemma linRiem_eq_diffDM (S : PolyMat3) (hSs : ∀ i j, S i j = S j i) (a i b j : Fin 3) :
    linRiem S a i b j =
      2 * ∑ p : Fin 3, ∑ q : Fin 3,
        MvPolynomial.C (leviCivita3 a j p * leviCivita3 b i q) * diffDM S p q := by
  have h10 : S 1 0 = S 0 1 := hSs 1 0
  have h20 : S 2 0 = S 0 2 := hSs 2 0
  have h21 : S 2 1 = S 1 2 := hSs 2 1
  have h2half : (2 : Poly3) * MvPolynomial.C (1 / 2 : ℝ) = 1 := by
    rw [show (2 : Poly3) = MvPolynomial.C (2 : ℝ) from (map_ofNat CPoly 2).symm,
      ← MvPolynomial.C_mul, show (2 : ℝ) * (1 / 2 : ℝ) = 1 by norm_num, map_one]
  have h2C : ∀ f : Poly3, 2 * (MvPolynomial.C (1 / 2 : ℝ) * f) = f := fun f => by
    rw [← mul_assoc, h2half, one_mul]
  have hcore : ∀ p q : Fin 3, linRiem S (posA p) (posJ q) (posA q) (posJ p) = 2 * diffDM S p q := by
    intro p q
    rcases fin3_or p with rfl | rfl | rfl <;> rcases fin3_or q with rfl | rfl | rfl <;>
      simp only [linRiem, posA, posJ, diffDM, diffRic, diffScalar, polyTrace, Fin.sum_univ_three,
        Fin.isValue, Fin.reduceEq, ↓reduceIte, one_mul, zero_mul, sub_zero, mul_neg, mul_sub,
        map_add, h2C, h10, h20, h21, pderiv_comm_10, pderiv_comm_20, pderiv_comm_21] <;> ring
  have hdiag1 : ∀ u w z : Fin 3, linRiem S u w z u = 0 := fun u w z => by
    unfold linRiem
    have e1 := sub_eq_zero.mpr (MvPolynomial.pderiv_comm u w (S u z))
    have e2 := sub_eq_zero.mpr (MvPolynomial.pderiv_comm z u (S w u))
    calc _ = (MvPolynomial.pderiv u (MvPolynomial.pderiv w (S u z)) -
                MvPolynomial.pderiv w (MvPolynomial.pderiv u (S u z))) +
              (MvPolynomial.pderiv z (MvPolynomial.pderiv u (S w u)) -
                MvPolynomial.pderiv u (MvPolynomial.pderiv z (S w u))) := by ring
      _ = 0 := by simp only [e1, e2]; ring
  have hdiag2 : ∀ u v w : Fin 3, linRiem S u w w v = 0 := fun u v w => by
    unfold linRiem
    have e1 := sub_eq_zero.mpr (congrArg (fun p => MvPolynomial.pderiv u (MvPolynomial.pderiv w p)) (hSs v w))
    have e2 := sub_eq_zero.mpr (congrArg (fun p => MvPolynomial.pderiv w (MvPolynomial.pderiv v p)) (hSs w u))
    calc _ = (MvPolynomial.pderiv u (MvPolynomial.pderiv w (S v w)) -
                MvPolynomial.pderiv u (MvPolynomial.pderiv w (S w v))) +
              (MvPolynomial.pderiv w (MvPolynomial.pderiv v (S w u)) -
                MvPolynomial.pderiv w (MvPolynomial.pderiv v (S u w))) := by ring
      _ = 0 := by simp only [e1, e2]; ring
  have hswap1 : ∀ u w z v : Fin 3, linRiem S v w z u = -linRiem S u w z v := fun u w z v => by
    unfold linRiem
    have e1 := sub_eq_zero.mpr (MvPolynomial.pderiv_comm v w (S u z))
    have e2 := sub_eq_zero.mpr (MvPolynomial.pderiv_comm z u (S w v))
    have e3 := sub_eq_zero.mpr (MvPolynomial.pderiv_comm v z (S w u))
    have e4 := sub_eq_zero.mpr (MvPolynomial.pderiv_comm w u (S v z))
    apply sub_eq_zero.mp
    calc _ = (MvPolynomial.pderiv v (MvPolynomial.pderiv w (S u z)) -
                MvPolynomial.pderiv w (MvPolynomial.pderiv v (S u z))) +
              (MvPolynomial.pderiv z (MvPolynomial.pderiv u (S w v)) -
                MvPolynomial.pderiv u (MvPolynomial.pderiv z (S w v))) -
              (MvPolynomial.pderiv v (MvPolynomial.pderiv z (S w u)) -
                MvPolynomial.pderiv z (MvPolynomial.pderiv v (S w u))) -
              (MvPolynomial.pderiv w (MvPolynomial.pderiv u (S v z)) -
                MvPolynomial.pderiv u (MvPolynomial.pderiv w (S v z))) := by ring
      _ = 0 := by simp only [e1, e2, e3, e4]; ring
  have hswap2 : ∀ u w z v : Fin 3, linRiem S u z w v = -linRiem S u w z v := fun u w z v => by
    unfold linRiem
    have e1 := sub_eq_zero.mpr (congrArg (fun p => MvPolynomial.pderiv u (MvPolynomial.pderiv z p)) (hSs v w))
    have e2 := sub_eq_zero.mpr (congrArg (fun p => MvPolynomial.pderiv w (MvPolynomial.pderiv v p)) (hSs z u))
    have e3 := sub_eq_zero.mpr (congrArg (fun p => MvPolynomial.pderiv u (MvPolynomial.pderiv w p)) (hSs z v))
    have e4 := sub_eq_zero.mpr (congrArg (fun p => MvPolynomial.pderiv z (MvPolynomial.pderiv v p)) (hSs u w))
    apply sub_eq_zero.mp
    calc _ = (MvPolynomial.pderiv u (MvPolynomial.pderiv z (S v w)) -
                MvPolynomial.pderiv u (MvPolynomial.pderiv z (S w v))) +
              (MvPolynomial.pderiv w (MvPolynomial.pderiv v (S z u)) -
                MvPolynomial.pderiv w (MvPolynomial.pderiv v (S u z))) -
              (MvPolynomial.pderiv u (MvPolynomial.pderiv w (S z v)) -
                MvPolynomial.pderiv u (MvPolynomial.pderiv w (S v z))) -
              (MvPolynomial.pderiv z (MvPolynomial.pderiv v (S u w)) -
                MvPolynomial.pderiv z (MvPolynomial.pderiv v (S w u))) := by ring
      _ = 0 := by simp only [e1, e2, e3, e4]; ring
  rcases pair_decomp a j with rfl | ⟨p, rfl, rfl⟩ | ⟨p, rfl, rfl⟩
  · rw [hdiag1]
    simp [leviCivita3_diag]
  · rcases pair_decomp b i with rfl | ⟨q, rfl, rfl⟩ | ⟨q, rfl, rfl⟩
    · rw [hdiag2]
      simp [leviCivita3_diag]
    · rw [hcore p q]
      simp only [leviCivita3_pos]
      rw [Finset.sum_eq_single p]
      · rw [Finset.sum_eq_single q]
        · simp
        · intro q' _ hq'; simp [hq']
        · intro h; exact (h (Finset.mem_univ q)).elim
      · intro p' _ hp'; refine Finset.sum_eq_zero fun q' _ => ?_; simp [hp']
      · intro h; exact (h (Finset.mem_univ p)).elim
    · rw [hswap2, hcore p q]
      simp only [leviCivita3_pos, leviCivita3_neg]
      rw [Finset.sum_eq_single p]
      · rw [Finset.sum_eq_single q]
        · simp
        · intro q' _ hq'; simp [hq']
        · intro h; exact (h (Finset.mem_univ q)).elim
      · intro p' _ hp'; refine Finset.sum_eq_zero fun q' _ => ?_; simp [hp']
      · intro h; exact (h (Finset.mem_univ p)).elim
  · rcases pair_decomp b i with rfl | ⟨q, rfl, rfl⟩ | ⟨q, rfl, rfl⟩
    · rw [hdiag2]
      simp [leviCivita3_diag]
    · rw [hswap1, hcore p q]
      simp only [leviCivita3_neg, leviCivita3_pos]
      rw [Finset.sum_eq_single p]
      · rw [Finset.sum_eq_single q]
        · simp
        · intro q' _ hq'; simp [hq']
        · intro h; exact (h (Finset.mem_univ q)).elim
      · intro p' _ hp'; refine Finset.sum_eq_zero fun q' _ => ?_; simp [hp']
      · intro h; exact (h (Finset.mem_univ p)).elim
    · rw [hswap1, hswap2, hcore p q]
      simp only [leviCivita3_neg]
      rw [Finset.sum_eq_single p]
      · rw [Finset.sum_eq_single q]
        · simp
        · intro q' _ hq'; simp [hq']
        · intro h; exact (h (Finset.mem_univ q)).elim
      · intro p' _ hp'; refine Finset.sum_eq_zero fun q' _ => ?_; simp [hp']
      · intro h; exact (h (Finset.mem_univ p)).elim

/-! ## 3. Polynomial Poincaré, Polynomial Saint-Venant, and Theorem C(3a) -/

private lemma pderiv_sum_X_mul_poly (f : Fin 3 → Poly3) (i : Fin 3) :
    MvPolynomial.pderiv i (∑ k : Fin 3, MvPolynomial.X k * f k) =
      f i + ∑ k : Fin 3, MvPolynomial.X k * MvPolynomial.pderiv i (f k) := by
  simp only [map_sum, MvPolynomial.pderiv_mul, MvPolynomial.pderiv_X, Fin.sum_univ_three]
  rcases fin3_or i with rfl | rfl | rfl <;> simp [Pi.single_apply] <;> ring

private lemma pderiv_quad_sym (M : PolyMat3) (hMs : ∀ i j, M i j = M j i) (i : Fin 3) :
    MvPolynomial.pderiv i (∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * M a b) =
      2 * (∑ k : Fin 3, MvPolynomial.X k * M i k) +
        ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv i (M a b) := by
  have h10 : M 1 0 = M 0 1 := hMs 1 0
  have h20 : M 2 0 = M 0 2 := hMs 2 0
  have h21 : M 2 1 = M 1 2 := hMs 2 1
  simp only [map_sum, MvPolynomial.pderiv_mul, MvPolynomial.pderiv_X, Fin.sum_univ_three]
  rcases fin3_or i with rfl | rfl | rfl <;> simp [Pi.single_apply, h10, h20, h21] <;> ring

/-- Polynomial Poincaré lemma: symmetric `L ∈ sym2Homog d` with `diffCod L = 0` is a Hessian `∇² f`. -/
private lemma poincare_cod {d : ℕ} {L : PolyMat3} (hLs : ∀ i j, L i j = L j i)
    (hLh : ∀ i j, L i j ∈ scalarHomog d) (hcod : diffCod L = 0) :
    ∃ f ∈ scalarHomog (d + 2), ∀ i j : Fin 3, MvPolynomial.pderiv i (MvPolynomial.pderiv j f) = L i j := by
  have hrel : ∀ a b c : Fin 3, MvPolynomial.pderiv a (L b c) = MvPolynomial.pderiv b (L a c) := by
    intro a b c
    have h0 : diffCod L a b c = 0 := by rw [hcod]; rfl
    exact sub_eq_zero.mp h0
  let Q : Poly3 := ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * L a b
  have hQ_mem : Q ∈ scalarHomog (d + 2) := by
    refine (scalarHomog (d + 2)).sum_mem fun a _ => (scalarHomog (d + 2)).sum_mem fun b _ => ?_
    have h1 := X_mul_mem_scalarHomog b (hLh a b)
    have h2 := X_mul_mem_scalarHomog a h1
    simpa [mul_assoc] using h2
  have hdQ : ∀ i : Fin 3, MvPolynomial.pderiv i Q =
      MvPolynomial.C ((d + 2 : ℕ) : ℝ) * ∑ b : Fin 3, MvPolynomial.X b * L i b := by
    intro i
    rw [pderiv_quad_sym L hLs i]
    have hinner : ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv i (L a b) =
        MvPolynomial.C (d : ℝ) * ∑ b : Fin 3, MvPolynomial.X b * L i b := by
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun b _ => ?_
      have heul := euler_pderiv (hLh i b)
      have hmul := congrArg (fun g => MvPolynomial.X b * g) heul
      simp only [Finset.mul_sum] at hmul
      calc ∑ a : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv i (L a b)
          = ∑ a : Fin 3, MvPolynomial.X b * (MvPolynomial.X a * MvPolynomial.pderiv a (L i b)) := by
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [hrel i a b]; ring
        _ = MvPolynomial.X b * (MvPolynomial.C (d : ℝ) * L i b) := hmul
        _ = MvPolynomial.C (d : ℝ) * (MvPolynomial.X b * L i b) := by ring
    rw [hinner]
    have hC2 : (2 : Poly3) + MvPolynomial.C (d : ℝ) = MvPolynomial.C ((d + 2 : ℕ) : ℝ) := by
      push_cast; rw [MvPolynomial.C_add, map_ofNat]; ring
    calc 2 * ∑ k : Fin 3, MvPolynomial.X k * L i k +
          MvPolynomial.C (d : ℝ) * ∑ b : Fin 3, MvPolynomial.X b * L i b
        = (2 + MvPolynomial.C (d : ℝ)) * ∑ b : Fin 3, MvPolynomial.X b * L i b := by ring
      _ = MvPolynomial.C ((d + 2 : ℕ) : ℝ) * ∑ b : Fin 3, MvPolynomial.X b * L i b := by rw [hC2]
  have hddQ : ∀ i j : Fin 3, MvPolynomial.pderiv i (MvPolynomial.pderiv j Q) =
      MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * L i j := by
    intro i j
    rw [hdQ j, pderiv_C_mul, pderiv_sum_X_mul_poly]
    have hinner : ∑ k : Fin 3, MvPolynomial.X k * MvPolynomial.pderiv i (L j k) =
        MvPolynomial.C (d : ℝ) * L i j := by
      have heul := euler_pderiv (hLh i j)
      rw [← heul]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [hLs j k, hrel i k j]
    rw [hinner, hLs j i]
    have hC1 : (1 : Poly3) + MvPolynomial.C (d : ℝ) = MvPolynomial.C ((d + 1 : ℕ) : ℝ) := by
      push_cast; rw [MvPolynomial.C_add, map_one]; ring
    calc MvPolynomial.C ((d + 2 : ℕ) : ℝ) * (L i j + MvPolynomial.C (d : ℝ) * L i j)
        = MvPolynomial.C ((d + 2 : ℕ) : ℝ) * (1 + MvPolynomial.C (d : ℝ)) * L i j := by ring
      _ = MvPolynomial.C ((d + 2 : ℕ) : ℝ) * MvPolynomial.C ((d + 1 : ℕ) : ℝ) * L i j := by rw [hC1]
      _ = MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * L i j := by rw [MvPolynomial.C_mul]
  let c : ℝ := (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ))⁻¹
  refine ⟨MvPolynomial.C c * Q, C_mul_mem_scalarHomog c hQ_mem, fun i j => ?_⟩
  rw [pderiv_C_mul, pderiv_C_mul, hddQ i j, ← mul_assoc, ← MvPolynomial.C_mul]
  have hne : (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) ≠ 0 := by positivity
  simp only [c, inv_mul_cancel₀ hne, map_one, one_mul]

/-- Polynomial Saint-Venant lemma: symmetric `S ∈ sym2Homog q` (`q ≥ 2`) with `diffDM S = 0`
equals `∂ ⊙ ω` for some `ω ∈ vecHomog (q + 1)`. -/
private lemma saint_venant {q : ℕ} (hq : 2 ≤ q) {S : PolyMat3} (hSs : ∀ i j, S i j = S j i)
    (hSh : ∀ i j, S i j ∈ scalarHomog q) (hE : diffDM S = 0) :
    ∃ ω ∈ vecHomog (q + 1), S = symGrad ω := by
  obtain ⟨d, rfl⟩ : ∃ d, q = d + 2 := ⟨q - 2, by omega⟩
  let Q : Poly3 := ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * S a b
  have hQ_mem : Q ∈ scalarHomog ((d + 2) + 2) := by
    refine (scalarHomog ((d + 2) + 2)).sum_mem fun a _ =>
      (scalarHomog ((d + 2) + 2)).sum_mem fun b _ => ?_
    have h1 := X_mul_mem_scalarHomog b (hSh a b)
    have h2 := X_mul_mem_scalarHomog a h1
    simpa [mul_assoc] using h2
  let qR : ℝ := ((d + 2 : ℕ) : ℝ)
  have hqR_ne : qR ≠ 0 := by positivity
  have hqR1_ne : qR + 1 ≠ 0 := by positivity
  let ω : Fin 3 → Poly3 := fun i =>
    MvPolynomial.C (2 / qR) * (∑ k : Fin 3, MvPolynomial.X k * S i k) -
      MvPolynomial.C (1 / (qR * (qR + 1))) * MvPolynomial.pderiv i Q
  have hω_mem : ω ∈ vecHomog ((d + 2) + 1) := by
    intro i
    refine (scalarHomog ((d + 2) + 1)).sub_mem ?_ ?_
    · refine C_mul_mem_scalarHomog _ ((scalarHomog ((d + 2) + 1)).sum_mem fun k _ => ?_)
      exact X_mul_mem_scalarHomog k (hSh i k)
    · exact C_mul_mem_scalarHomog _ (pderiv_mem_scalarHomog hQ_mem i)
  refine ⟨ω, hω_mem, ?_⟩
  funext i j
  have hriem0 : ∀ a b : Fin 3,
      MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b)) +
        MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a)) -
        MvPolynomial.pderiv a (MvPolynomial.pderiv b (S i j)) -
        MvPolynomial.pderiv i (MvPolynomial.pderiv j (S a b)) = 0 := by
    intro a b
    change linRiem S a i b j = 0
    rw [linRiem_eq_diffDM S hSs a i b j]
    simp [hE]
  have hsum_riem : ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b *
      (MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b)) +
        MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a)) -
        MvPolynomial.pderiv a (MvPolynomial.pderiv b (S i j)) -
        MvPolynomial.pderiv i (MvPolynomial.pderiv j (S a b))) = 0 :=
    Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun b _ => by rw [hriem0 a b, mul_zero]
  have heul1 : ∑ a : Fin 3, ∑ b : Fin 3,
      MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b)) =
      MvPolynomial.C ((d + 1 : ℕ) : ℝ) * ∑ b : Fin 3, MvPolynomial.X b * MvPolynomial.pderiv i (S j b) := by
    rw [Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    have h := euler_pderiv (pderiv_mem_scalarHomog (hSh j b) i)
    have hm := congrArg (fun g => MvPolynomial.X b * g) h
    simp only [Finset.mul_sum] at hm
    calc ∑ a : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b))
        = ∑ a : Fin 3, MvPolynomial.X b * (MvPolynomial.X a * MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b))) := by
            refine Finset.sum_congr rfl fun a _ => by ring
      _ = MvPolynomial.X b * (MvPolynomial.C ((d + 1 : ℕ) : ℝ) * MvPolynomial.pderiv i (S j b)) := hm
      _ = MvPolynomial.C ((d + 1 : ℕ) : ℝ) * (MvPolynomial.X b * MvPolynomial.pderiv i (S j b)) := by ring
  have heul2 : ∑ a : Fin 3, ∑ b : Fin 3,
      MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a)) =
      MvPolynomial.C ((d + 1 : ℕ) : ℝ) * ∑ a : Fin 3, MvPolynomial.X a * MvPolynomial.pderiv j (S i a) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    have h := euler_pderiv (pderiv_mem_scalarHomog (hSh i a) j)
    have hm := congrArg (fun g => MvPolynomial.X a * g) h
    simp only [Finset.mul_sum] at hm
    calc ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a))
        = ∑ b : Fin 3, MvPolynomial.X a * (MvPolynomial.X b * MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a))) := by
            refine Finset.sum_congr rfl fun b _ => by ring
      _ = MvPolynomial.X a * (MvPolynomial.C ((d + 1 : ℕ) : ℝ) * MvPolynomial.pderiv j (S i a)) := hm
      _ = MvPolynomial.C ((d + 1 : ℕ) : ℝ) * (MvPolynomial.X a * MvPolynomial.pderiv j (S i a)) := by ring
  have heul3 : ∑ a : Fin 3, ∑ b : Fin 3,
      MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv b (S i j)) =
      MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * S i j :=
    euler_double_pderiv (hSh i j)
  let T1 : Poly3 := ∑ k : Fin 3, MvPolynomial.X k * MvPolynomial.pderiv i (S j k)
  let T2 : Poly3 := ∑ k : Fin 3, MvPolynomial.X k * MvPolynomial.pderiv j (S i k)
  let D : Poly3 := ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv i (MvPolynomial.pderiv j (S a b))
  have hrel_D : MvPolynomial.C ((d + 1 : ℕ) : ℝ) * (T1 + T2) -
      MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * S i j - D = 0 := by
    have hsplit : ∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b *
        (MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b)) +
          MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a)) -
          MvPolynomial.pderiv a (MvPolynomial.pderiv b (S i j)) -
          MvPolynomial.pderiv i (MvPolynomial.pderiv j (S a b))) =
        (∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv i (S j b))) +
        (∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv b (MvPolynomial.pderiv j (S i a))) -
        (∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv a (MvPolynomial.pderiv b (S i j))) -
        D := by
      simp only [D, mul_sub, mul_add, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    rw [hsplit, heul1, heul2, heul3] at hsum_riem
    calc MvPolynomial.C ((d + 1 : ℕ) : ℝ) * (T1 + T2) -
          MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * S i j - D
        = MvPolynomial.C ((d + 1 : ℕ) : ℝ) * T1 + MvPolynomial.C ((d + 1 : ℕ) : ℝ) * T2 -
          MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * S i j - D := by ring
      _ = 0 := hsum_riem
  have hddQ : MvPolynomial.pderiv i (MvPolynomial.pderiv j Q) = 2 * S i j + 2 * T1 + 2 * T2 + D := by
    rw [pderiv_quad_sym S hSs j, map_add,
      show (2 : Poly3) = MvPolynomial.C (2 : ℝ) from (map_ofNat CPoly 2).symm,
      pderiv_C_mul, pderiv_sum_X_mul_poly, hSs j i]
    have hinner : MvPolynomial.pderiv i (∑ a : Fin 3, ∑ b : Fin 3, MvPolynomial.X a * MvPolynomial.X b * MvPolynomial.pderiv j (S a b)) =
        2 * T2 + D := by
      have hsym_d : ∀ a b : Fin 3, MvPolynomial.pderiv j (S a b) = MvPolynomial.pderiv j (S b a) :=
        fun a b => by rw [hSs a b]
      rw [pderiv_quad_sym (fun a b => MvPolynomial.pderiv j (S a b)) hsym_d i]
    rw [hinner]
    simp only [T1, map_ofNat]
    ring
  have hd_ωj : MvPolynomial.pderiv i (ω j) =
      MvPolynomial.C (2 / qR) * (S j i + T1) - MvPolynomial.C (1 / (qR * (qR + 1))) * (2 * S i j + 2 * T1 + 2 * T2 + D) := by
    simp only [ω, map_sub, pderiv_C_mul, pderiv_sum_X_mul_poly, hddQ, T1]
  have hd_ωi : MvPolynomial.pderiv j (ω i) =
      MvPolynomial.C (2 / qR) * (S i j + T2) - MvPolynomial.C (1 / (qR * (qR + 1))) * (2 * S i j + 2 * T1 + 2 * T2 + D) := by
    simp only [ω, map_sub, pderiv_C_mul, pderiv_sum_X_mul_poly, MvPolynomial.pderiv_comm j i, hddQ, T2]
  have hscaled : MvPolynomial.C (qR * (qR + 1)) * (symGrad ω i j - S i j) = 0 := by
    simp only [symGrad, hd_ωj, hd_ωi, hSs j i]
    have h1 : CPoly (qR * (qR + 1)) * (CPoly (1 / 2 : ℝ) * CPoly (2 / qR)) =
        CPoly (qR + 1) := by
      rw [← map_mul, ← map_mul]
      congr 1; field_simp [hqR_ne] <;> ring
    have h2 : CPoly (qR * (qR + 1)) * (CPoly (1 / 2 : ℝ) * CPoly (1 / (qR * (qR + 1)))) =
        CPoly (1 / 2 : ℝ) := by
      rw [← map_mul, ← map_mul]
      congr 1; field_simp [hqR_ne, hqR1_ne] <;> ring
    have hq_eq : CPoly (qR - 1) = CPoly ((d + 1 : ℕ) : ℝ) := by
      congr 1; simp only [qR]; push_cast; ring
    have hq2_eq : CPoly (qR * (qR - 1)) = CPoly (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) := by
      congr 1; simp only [qR]; push_cast; ring
    have h_alg : MvPolynomial.C (qR * (qR + 1)) *
        (MvPolynomial.C (1 / 2 : ℝ) *
          (MvPolynomial.C (2 / qR) * (S i j + T1) -
            MvPolynomial.C (1 / (qR * (qR + 1))) * (2 * S i j + 2 * T1 + 2 * T2 + D) +
            (MvPolynomial.C (2 / qR) * (S i j + T2) -
              MvPolynomial.C (1 / (qR * (qR + 1))) * (2 * S i j + 2 * T1 + 2 * T2 + D))) - S i j) =
        MvPolynomial.C ((d + 1 : ℕ) : ℝ) * (T1 + T2) -
          MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * S i j - D := by
      have hC_12_2 : MvPolynomial.C (1 / 2 : ℝ) * (2 : Poly3) = 1 := by
        rw [show (2 : Poly3) = MvPolynomial.C (2 : ℝ) from (map_ofNat CPoly 2).symm,
          ← MvPolynomial.C_mul, show (1 / 2 : ℝ) * 2 = 1 by norm_num, map_one]
      have hC_q1 : MvPolynomial.C (qR + 1) - (2 : Poly3) = MvPolynomial.C (qR - 1) := by
        rw [show (2 : Poly3) = MvPolynomial.C (2 : ℝ) from (map_ofNat CPoly 2).symm, ← map_sub]
        congr 1; ring
      have hC_qq1 : (2 : Poly3) * MvPolynomial.C (qR + 1) - 2 - MvPolynomial.C (qR * (qR + 1)) =
          -MvPolynomial.C (qR * (qR - 1)) := by
        rw [show (2 : Poly3) = MvPolynomial.C (2 : ℝ) from (map_ofNat CPoly 2).symm, ← MvPolynomial.C_mul,
          ← map_sub, ← map_sub, ← map_neg]
        congr 1; ring
      calc MvPolynomial.C (qR * (qR + 1)) *
            (MvPolynomial.C (1 / 2 : ℝ) *
              (MvPolynomial.C (2 / qR) * (S i j + T1) -
                MvPolynomial.C (1 / (qR * (qR + 1))) * (2 * S i j + 2 * T1 + 2 * T2 + D) +
                (MvPolynomial.C (2 / qR) * (S i j + T2) -
                  MvPolynomial.C (1 / (qR * (qR + 1))) * (2 * S i j + 2 * T1 + 2 * T2 + D))) - S i j)
          = (MvPolynomial.C (qR * (qR + 1)) * (MvPolynomial.C (1 / 2 : ℝ) * MvPolynomial.C (2 / qR))) *
              (2 * S i j + T1 + T2) -
            (MvPolynomial.C (qR * (qR + 1)) * (MvPolynomial.C (1 / 2 : ℝ) * MvPolynomial.C (1 / (qR * (qR + 1))))) * 2 *
              (2 * S i j + 2 * T1 + 2 * T2 + D) -
            MvPolynomial.C (qR * (qR + 1)) * S i j := by ring
        _ = MvPolynomial.C (qR + 1) * (2 * S i j + T1 + T2) -
            (MvPolynomial.C (1 / 2 : ℝ) * 2) * (2 * S i j + 2 * T1 + 2 * T2 + D) -
            MvPolynomial.C (qR * (qR + 1)) * S i j := by rw [h1, h2]
        _ = (MvPolynomial.C (qR + 1) - 2) * (T1 + T2) +
            (2 * MvPolynomial.C (qR + 1) - 2 - MvPolynomial.C (qR * (qR + 1))) * S i j - D := by
              rw [hC_12_2]; ring
        _ = MvPolynomial.C (qR - 1) * (T1 + T2) - MvPolynomial.C (qR * (qR - 1)) * S i j - D := by
              rw [hC_q1, hC_qq1]; ring
        _ = MvPolynomial.C ((d + 1 : ℕ) : ℝ) * (T1 + T2) -
            MvPolynomial.C (((d + 2 : ℕ) : ℝ) * ((d + 1 : ℕ) : ℝ)) * S i j - D := by
              rw [hq_eq, hq2_eq]
    rw [h_alg, hrel_D]
  exact (sub_eq_zero.mp (eq_zero_of_C_mul_eq_zero (mul_ne_zero hqR_ne hqR1_ne) hscaled)).symm

/-- Polynomial Killing rigidity: if `∂ ⊙ ω = 0` for `ω ∈ vecHomog m` with `m ≥ 2`, then `ω = 0`. -/
private lemma killing_eq_zero {m : ℕ} (hm : 2 ≤ m) {ω : Fin 3 → Poly3} (hω : ω ∈ vecHomog m)
    (hsg : symGrad ω = 0) : ω = 0 := by
  have hskew : ∀ i j : Fin 3, MvPolynomial.pderiv i (ω j) = -MvPolynomial.pderiv j (ω i) := by
    intro i j
    have h0 : symGrad ω i j = 0 := by rw [hsg]; rfl
    simp only [symGrad] at h0
    have hsum := eq_zero_of_C_mul_eq_zero (by norm_num : (1 / 2 : ℝ) ≠ 0) h0
    exact eq_neg_of_add_eq_zero_left hsum
  have hhess : ∀ c a b : Fin 3, MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) = 0 := by
    intro c a b
    have h1 : MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) =
        -MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) := by
      calc MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c))
          = MvPolynomial.pderiv a (-MvPolynomial.pderiv c (ω b)) := by rw [hskew b c]
        _ = -MvPolynomial.pderiv c (MvPolynomial.pderiv a (ω b)) := by
              rw [map_neg, MvPolynomial.pderiv_comm a c]
        _ = -MvPolynomial.pderiv c (-MvPolynomial.pderiv b (ω a)) := by rw [hskew a b]
        _ = MvPolynomial.pderiv b (MvPolynomial.pderiv c (ω a)) := by
              rw [map_neg, neg_neg, MvPolynomial.pderiv_comm c b]
        _ = MvPolynomial.pderiv b (-MvPolynomial.pderiv a (ω c)) := by rw [hskew c a]
        _ = -MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) := by
              rw [map_neg, MvPolynomial.pderiv_comm b a]
    have h2 : MvPolynomial.C (2 : ℝ) * MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) = 0 := by
      have : (2 : Poly3) * MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) = 0 := by
        calc (2 : Poly3) * MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c))
            = MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) +
                MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) := by ring
          _ = MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c)) +
                (-MvPolynomial.pderiv a (MvPolynomial.pderiv b (ω c))) := by nth_rw 2 [h1]
          _ = 0 := add_neg_cancel _
      simpa [map_ofNat] using this
    exact eq_zero_of_C_mul_eq_zero (by norm_num) h2
  funext c
  exact eq_zero_of_hess_eq_zero hm (hω c) (hhess c)

private lemma immersionPoly_mem_sym2Homog (K : Mat3) (hKs : K.transpose = K) {q : ℕ}
    {ω : Fin 3 → Poly3} (hω : ω ∈ vecHomog (q + 1)) {φ : Poly3} (hφ : φ ∈ scalarHomog q) :
    immersionPoly K ω φ ∈ sym2Homog q := by
  refine ⟨fun i j => ?_, fun i j => ?_⟩
  · have hKij : K i j = K j i := congrFun (congrFun hKs j) i
    simp only [immersionPoly, hKij, add_comm]
  · unfold immersionPoly
    refine (scalarHomog q).add_mem ?_ (C_mul_mem_scalarHomog _ hφ)
    exact C_mul_mem_scalarHomog _ ((scalarHomog q).add_mem
      (pderiv_mem_scalarHomog (hω j) i) (pderiv_mem_scalarHomog (hω i) j))

private def immersionMap (K : Mat3) (hKs : K.transpose = K) (q : ℕ) :
    (vecHomog (q + 1) × scalarHomog q) →ₗ[ℝ] sym2Homog q where
  toFun p := ⟨immersionPoly K p.1.1 p.2.1, immersionPoly_mem_sym2Homog K hKs p.1.2 p.2.2⟩
  map_add' p₁ p₂ := by
    apply Subtype.ext; funext i j
    simp only [immersionPoly, Submodule.coe_add, Prod.fst_add, Prod.snd_add, Pi.add_apply, map_add]
    ring
  map_smul' r p := by
    apply Subtype.ext; funext i j
    simp only [immersionPoly, Submodule.coe_smul_of_tower, Prod.smul_fst, Prod.smul_snd,
      Pi.smul_apply, RingHom.id_apply, MvPolynomial.smul_eq_C_mul, pderiv_C_mul]
    ring

private lemma immersionMap_apply (K : Mat3) (hKs : K.transpose = K) (q : ℕ)
    (ω : vecHomog (q + 1)) (φ : scalarHomog q) :
    (immersionMap K hKs q (ω, φ)).1 = immersionPoly K ω.1 φ.1 := rfl

private lemma range_immersionMap (K : Mat3) (hKs : K.transpose = K) (q : ℕ) :
    LinearMap.range (immersionMap K hKs q) = immersionSpaceQ K q := by
  apply le_antisymm
  · rintro _ ⟨⟨ω, φ⟩, rfl⟩
    exact Submodule.subset_span ⟨ω.1, ω.2, φ.1, φ.2, rfl⟩
  · rw [immersionSpaceQ, Submodule.span_le]
    rintro h ⟨ω, hω, φ, hφ, heq⟩
    exact ⟨(⟨ω, hω⟩, ⟨φ, hφ⟩), Subtype.ext heq.symm⟩

private lemma immersionMap_injective {K : Mat3} (hKs : K.transpose = K) (hK : K.det ≠ 0)
    {q : ℕ} (hq : 2 ≤ q) : Function.Injective (immersionMap K hKs q) := by
  intro p₁ p₂ h
  have hsub : immersionMap K hKs q (p₁ - p₂) = 0 := by rw [map_sub, h, sub_self]
  let ω := (p₁ - p₂).1
  let φ := (p₁ - p₂).2
  have himm0 : symGrad ω.1 + phiK K φ.1 = 0 := by
    funext i j
    have hij := congrFun (congrFun (congrArg Subtype.val hsub) i) j
    change immersionPoly K ω.1 φ.1 i j = 0 at hij
    simpa [immersionPoly, symGrad, phiK] using hij
  have hE0 : diffDM (phiK K φ.1) = 0 := by
    have h1 := congrArg diffDMLin himm0
    rw [map_add, map_zero] at h1
    change diffDM (symGrad ω.1) + diffDM (phiK K φ.1) = 0 at h1
    rw [diffDM_symGrad, zero_add] at h1
    exact h1
  rw [diffDM_phiK K hKs φ.1] at hE0
  have hdAdj0 : polyDAdjPoly K (hessPoly φ.1) = 0 := by
    funext i j
    have hij := congrFun (congrFun hE0 i) j
    simp only [Pi.smul_apply, Pi.zero_apply, MvPolynomial.smul_eq_C_mul] at hij
    exact eq_zero_of_C_mul_eq_zero (by norm_num : -(1 / 2 : ℝ) ≠ 0) hij
  have hhess0 : hessPoly φ.1 = 0 := by
    have h1 := congrArg (polyDAdjInv K) hdAdj0
    rw [polyDAdjInv_polyDAdjPoly hK] at h1
    have h0 : polyDAdjInv K 0 = 0 := (polyDAdjInvLin K).map_zero
    rw [h1, h0]
  have hφ0 : φ.1 = 0 := eq_zero_of_hess_eq_zero hq φ.2 (fun i j => by
    have := congrFun (congrFun hhess0 i) j; simpa [hessPoly] using this)
  have hsg0 : symGrad ω.1 = 0 := by
    have hphi0 : phiK K φ.1 = 0 := by funext i j; simp [phiK, hφ0]
    rw [hphi0, add_zero] at himm0
    exact himm0
  have hω0 : ω.1 = 0 := killing_eq_zero (by omega) ω.2 hsg0
  apply sub_eq_zero.mp
  exact Prod.ext (Subtype.ext hω0) (Subtype.ext hφ0)

/-- Theorem C(3a): `g_q = M_K^q` for every `q ≥ 2` and every symmetric invertible `K`,
with `dim g_q = (q + 2)(2q + 5)`. -/
theorem ma_theoremC3_ker_eq_immersions (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (q : ℕ) (hq : 2 ≤ q) :
    symbolKerQ K q = immersionSpaceQ K q ∧
    Module.finrank ℝ (symbolKerQ K q) = (q + 2) * (2 * q + 5) := by
  have heq : symbolKerQ K q = immersionSpaceQ K q := by
    rw [← range_immersionMap K hKs q]
    apply le_antisymm
    · intro h hh
      obtain ⟨d, hqd⟩ : ∃ d, q = d + 2 := ⟨q - 2, by omega⟩
      let L : PolyMat3 := polyDAdjInv K (diffDM h.1)
      have hLs : ∀ i j, L i j = L j i :=
        polyDAdjInv_sym K hKs (diffDM h.1) (diffDM_sym h.1 h.2.1)
      have hLh : ∀ i j, L i j ∈ scalarHomog d :=
        polyDAdjInv_homog K (diffDM_homog (hqd ▸ h.2.2))
      have hcod : diffCod L = 0 := hh
      obtain ⟨f, hf_mem, hf_hess⟩ := poincare_cod hLs hLh hcod
      have hf_q : f ∈ scalarHomog q := hqd.symm ▸ hf_mem
      let φ : Poly3 := (-2 : ℝ) • f
      have hφ_mem : φ ∈ scalarHomog q := (scalarHomog q).smul_mem (-2) hf_q
      let S : PolyMat3 := h.1 - phiK K φ
      have hSs : ∀ i j, S i j = S j i := by
        intro i j
        have hKij : K i j = K j i := congrFun (congrFun hKs j) i
        simp only [S, phiK, Pi.sub_apply, h.2.1 i j, hKij]
      have hSh : ∀ i j, S i j ∈ scalarHomog q := fun i j =>
        (scalarHomog q).sub_mem (h.2.2 i j) (C_mul_mem_scalarHomog _ hφ_mem)
      have hE0 : diffDM S = 0 := by
        have hsub : diffDM S = diffDM h.1 - diffDM (phiK K φ) := by
          change diffDMLin (h.1 - phiK K φ) = diffDMLin h.1 - diffDMLin (phiK K φ)
          exact map_sub diffDMLin _ _
        rw [hsub, diffDM_phiK K hKs φ]
        have hhess_φ : hessPoly φ = (-2 : ℝ) • L := by
          funext i j
          simp only [hessPoly, φ, Pi.smul_apply, MvPolynomial.smul_eq_C_mul,
            pderiv_C_mul, hf_hess i j]
        have hdAdj_smul : polyDAdjPoly K ((-2 : ℝ) • L) = (-2 : ℝ) • polyDAdjPoly K L := by
          funext i j
          simp only [polyDAdjPoly, constMulPoly, polyMulConst, polyTrace, Pi.smul_apply,
            MvPolynomial.smul_eq_C_mul, Fin.sum_univ_three]
          ring
        rw [hhess_φ, hdAdj_smul, smul_smul, show -(1 / 2 : ℝ) * -2 = 1 by norm_num, one_smul,
          polyDAdjPoly_polyDAdjInv hK, sub_self]
      obtain ⟨ω, hω_mem, hS_eq⟩ := saint_venant hq hSs hSh hE0
      refine ⟨(⟨ω, hω_mem⟩, ⟨φ, hφ_mem⟩), ?_⟩
      apply Subtype.ext
      funext i j
      change immersionPoly K ω φ i j = h.1 i j
      have hSij := congrFun (congrFun hS_eq i) j
      simp only [S, Pi.sub_apply] at hSij
      have hsum : symGrad ω i j + phiK K φ i j = h.1 i j := by
        rw [← hSij]; ring
      simpa [immersionPoly, symGrad, phiK] using hsum
    · rintro _ ⟨⟨ω, φ⟩, rfl⟩
      change diffCod (polyDAdjInv K (diffDM (immersionPoly K ω.1 φ.1))) = 0
      have himm : immersionPoly K ω.1 φ.1 = symGrad ω.1 + phiK K φ.1 := rfl
      rw [himm]
      have hE : diffDM (symGrad ω.1 + phiK K φ.1) = -(1 / 2 : ℝ) • polyDAdjPoly K (hessPoly φ.1) := by
        change diffDMLin (symGrad ω.1 + phiK K φ.1) = _
        rw [map_add]
        change diffDM (symGrad ω.1) + diffDM (phiK K φ.1) = _
        rw [diffDM_symGrad, zero_add, diffDM_phiK K hKs φ.1]
      rw [hE]
      have hinv : polyDAdjInv K (-(1 / 2 : ℝ) • polyDAdjPoly K (hessPoly φ.1)) =
          -(1 / 2 : ℝ) • hessPoly φ.1 := by
        change polyDAdjInvLin K _ = _
        rw [map_smul]
        change -(1 / 2 : ℝ) • polyDAdjInv K (polyDAdjPoly K (hessPoly φ.1)) = _
        rw [polyDAdjInv_polyDAdjPoly hK]
      rw [hinv]
      change diffCodLin (-(1 / 2 : ℝ) • hessPoly φ.1) = 0
      rw [map_smul]
      change -(1 / 2 : ℝ) • diffCod (hessPoly φ.1) = 0
      rw [diffCod_hess, smul_zero]
  refine ⟨heq, ?_⟩
  rw [heq, ← range_immersionMap K hKs q,
    LinearMap.finrank_range_of_inj (immersionMap_injective hKs hK hq),
    Module.finrank_prod, finrank_vecHomog, finrank_scalarHomog]
  change 3 * ((q + 2) * (q + 3) / 2) + (q + 1) * (q + 2) / 2 = (q + 2) * (2 * q + 5)
  have h1 : 2 * ((q + 2) * (q + 3) / 2) = (q + 2) * (q + 3) := by
    have := two_mul_card_monoIdx (q + 1)
    rw [card_monoIdx] at this
    exact this
  have h2 : 2 * ((q + 1) * (q + 2) / 2) = (q + 1) * (q + 2) := by
    have := two_mul_card_monoIdx q
    rw [card_monoIdx] at this
    exact this
  have h3 : 3 * ((q + 2) * (q + 3)) + (q + 1) * (q + 2) = 2 * ((q + 2) * (2 * q + 5)) := by ring
  omega

/-! ## 4. Theorem C(2): Rank 5 and the four algebraic left-null functionals -/

private lemma algebraicNull4_0 (K : Mat3) (C : Cod3) :
    algebraicNull4 K C 0 = C 0 1 2 + C 1 2 0 + C 2 0 1 := rfl

private lemma algebraicNull4_1 (K : Mat3) (C : Cod3) :
    algebraicNull4 K C 1 =
      (∑ c : Fin 3, ∑ a : Fin 3, K c 0 * C a c a) -
        K.trace * (∑ a : Fin 3, C a 0 a) +
        (∑ a : Fin 3, ∑ c : Fin 3, K a c * C a 0 c) := rfl

private lemma algebraicNull4_2 (K : Mat3) (C : Cod3) :
    algebraicNull4 K C 2 =
      (∑ c : Fin 3, ∑ a : Fin 3, K c 1 * C a c a) -
        K.trace * (∑ a : Fin 3, C a 1 a) +
        (∑ a : Fin 3, ∑ c : Fin 3, K a c * C a 1 c) := rfl

private lemma algebraicNull4_3 (K : Mat3) (C : Cod3) :
    algebraicNull4 K C 3 =
      (∑ c : Fin 3, ∑ a : Fin 3, K c 2 * C a c a) -
        K.trace * (∑ a : Fin 3, C a 2 a) +
        (∑ a : Fin 3, ∑ c : Fin 3, K a c * C a 2 c) := rfl

private lemma algebraicNull4_diffCod_eq_div (K : Mat3) (hKs : K.transpose = K) (L : PolyMat3)
    (hLs : ∀ i j, L i j = L j i) :
    (diffCod L 0 1 2 + diffCod L 1 2 0 + diffCod L 2 0 1 = 0) ∧
    (∀ b : Fin 3,
      (∑ c : Fin 3, ∑ a : Fin 3, MvPolynomial.C (K c b) * diffCod L a c a) -
        MvPolynomial.C K.trace * (∑ a : Fin 3, diffCod L a b a) +
        (∑ a : Fin 3, ∑ c : Fin 3, MvPolynomial.C (K a c) * diffCod L a b c) =
      ∑ a : Fin 3, MvPolynomial.pderiv a (polyDAdjPoly K L a b)) := by
  have hk10 : K 1 0 = K 0 1 := congrFun (congrFun hKs 0) 1
  have hk20 : K 2 0 = K 0 2 := congrFun (congrFun hKs 0) 2
  have hk21 : K 2 1 = K 1 2 := congrFun (congrFun hKs 1) 2
  have hl10 : L 1 0 = L 0 1 := hLs 1 0
  have hl20 : L 2 0 = L 0 2 := hLs 2 0
  have hl21 : L 2 1 = L 1 2 := hLs 2 1
  constructor
  · simp only [diffCod, hl10, hl20, hl21]; ring
  · intro b
    rcases fin3_or b with rfl | rfl | rfl <;>
      (simp only [diffCod, polyDAdjPoly, constMulPoly, polyMulConst, polyTrace,
        Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, ↓reduceIte, one_mul, zero_mul,
        add_zero, zero_add, map_add, map_sub, map_zero, pderiv_C_mul, pderiv_mul_C];
       simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_three, MvPolynomial.C_add,
        hk10, hk20, hk21, hl10, hl20, hl21];
       ring)

/-- Theorem C(2): the order-3 symbol map `τ₃` has rank `5` at every symmetric invertible `K`,
and the four algebraic functionals of Lemma 4.6 annihilate its image (evaluated at `0`) and are
linearly independent on the 9-dimensional space of `C : Cod3` antisymmetric in their first two
slots (so they span the left null space of `τ₃`). -/
theorem ma_theoremC2_rank5 (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0) :
    Module.finrank ℝ (LinearMap.range (tauQ K 3)) = 5 ∧
    (∀ h : sym2Homog 3,
      algebraicNull4 K (fun a b c => MvPolynomial.eval 0 (tauQ K 3 h a b c)) = 0) ∧
    (∀ l : Fin 4 → ℝ, (∀ C : Cod3, (∀ a b c, C b a c = -C a b c) →
      ∑ i, l i * algebraicNull4 K C i = 0) → l = 0) := by
  refine ⟨?_, ?_, ?_⟩
  · have hrn := LinearMap.finrank_range_add_finrank_ker (tauQ K 3)
    have hker : Module.finrank ℝ (LinearMap.ker (tauQ K 3)) = 55 :=
      (ma_theoremC3_ker_eq_immersions K hKs hK 3 (by norm_num)).2
    rw [finrank_sym2Homog 3, hker] at hrn
    omega
  · intro h
    let L : PolyMat3 := polyDAdjInv K (diffDM h.1)
    have hLs : ∀ i j, L i j = L j i := polyDAdjInv_sym K hKs (diffDM h.1) (diffDM_sym h.1 h.2.1)
    obtain ⟨hcyc, hB⟩ := algebraicNull4_diffCod_eq_div K hKs L hLs
    have hdiv0 : ∀ b : Fin 3, ∑ a : Fin 3, MvPolynomial.pderiv a (polyDAdjPoly K L a b) = 0 := by
      intro b
      rw [polyDAdjPoly_polyDAdjInv hK]
      exact div_diffDM h.1 h.2.1 b
    have htau : ∀ a b c : Fin 3, tauQ K 3 h a b c = diffCod L a b c := fun _ _ _ => rfl
    funext idx
    rcases fin4_or idx with rfl | rfl | rfl | rfl
    · simp only [algebraicNull4_0, htau, Pi.zero_apply]
      have := congrArg (MvPolynomial.eval 0) hcyc
      simpa [map_add] using this
    · simp only [algebraicNull4_1, htau, Pi.zero_apply]
      have h0 := hB 0; rw [hdiv0 0] at h0
      have := congrArg (MvPolynomial.eval 0) h0
      simpa [map_add, map_sub, map_sum, map_mul, MvPolynomial.eval_C] using this
    · simp only [algebraicNull4_2, htau, Pi.zero_apply]
      have h1 := hB 1; rw [hdiv0 1] at h1
      have := congrArg (MvPolynomial.eval 0) h1
      simpa [map_add, map_sub, map_sum, map_mul, MvPolynomial.eval_C] using this
    · simp only [algebraicNull4_3, htau, Pi.zero_apply]
      have h2 := hB 2; rw [hdiv0 2] at h2
      have := congrArg (MvPolynomial.eval 0) h2
      simpa [map_add, map_sub, map_sum, map_mul, MvPolynomial.eval_C] using this
  · intro l hl
    have hk10 : K 1 0 = K 0 1 := congrFun (congrFun hKs 0) 1
    have hk20 : K 2 0 = K 0 2 := congrFun (congrFun hKs 0) 2
    have hk21 : K 2 1 = K 1 2 := congrFun (congrFun hKs 1) 2
    -- Test 0: C₀ a b c = ε_{abc} gives algebraicNull4 K C₀ = ![3, 0, 0, 0]
    let C0 : Cod3 := fun a b c => leviCivita3 a b c
    have hC0_skew : ∀ a b c : Fin 3, C0 b a c = -C0 a b c := by
      intro a b c
      rcases fin3_or a with rfl | rfl | rfl <;> rcases fin3_or b with rfl | rfl | rfl <;>
        rcases fin3_or c with rfl | rfl | rfl <;> simp [C0, leviCivita3]
    have hl0_eq := hl C0 hC0_skew
    have hval0 : ∑ i : Fin 4, l i * algebraicNull4 K C0 i = 3 * l 0 := by
      simp only [Fin.sum_univ_four, algebraicNull4_0, algebraicNull4_1, algebraicNull4_2,
        algebraicNull4_3, C0, leviCivita3, Matrix.trace, Matrix.diag,
        Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, and_false, false_and, ↓reduceIte, and_true,
        hk10, hk20, hk21]
      ring
    rw [hval0] at hl0_eq
    have hl0 : l 0 = 0 := by linarith
    -- Test m+1: M = (1/2) tr(K) K - K² satisfies B(C_M(v)) = (det K) v and cyclic = 0
    let M : Mat3 := ((1 / 2 : ℝ) * K.trace) • K - K * K
    let Cvec : Vec3 → Cod3 := fun v a b c => M b c * v a - M a c * v b
    have hCvec_skew : ∀ v a b c, Cvec v b a c = -Cvec v a b c := fun v a b c => by
      simp only [Cvec]; ring
    have hCvec_val : ∀ v : Vec3,
        ∑ i : Fin 4, l i * algebraicNull4 K (Cvec v) i =
          K.det * (l 1 * v 0 + l 2 * v 1 + l 3 * v 2) := by
      intro v
      simp only [Fin.sum_univ_four, algebraicNull4_0, algebraicNull4_1, algebraicNull4_2,
        algebraicNull4_3, Cvec, M, Matrix.det_fin_three, Matrix.trace,
        Matrix.diag, Matrix.sub_apply, Matrix.smul_apply, Matrix.mul_apply, smul_eq_mul,
        Fin.sum_univ_three, hk10, hk20, hk21]
      ring
    have hl1 : l 1 = 0 := by
      have h := hl (Cvec ![1, 0, 0]) (hCvec_skew _)
      rw [hCvec_val] at h
      simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
        Matrix.tail_cons, mul_one, mul_zero, add_zero, zero_add] at h
      exact (mul_eq_zero.mp h).resolve_left hK
    have hl2 : l 2 = 0 := by
      have h := hl (Cvec ![0, 1, 0]) (hCvec_skew _)
      rw [hCvec_val] at h
      simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
        Matrix.tail_cons, mul_one, mul_zero, add_zero, zero_add] at h
      exact (mul_eq_zero.mp h).resolve_left hK
    have hl3 : l 3 = 0 := by
      have h := hl (Cvec ![0, 0, 1]) (hCvec_skew _)
      rw [hCvec_val] at h
      simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
        Matrix.tail_cons, mul_one, mul_zero, add_zero, zero_add] at h
      exact (mul_eq_zero.mp h).resolve_left hK
    funext i
    rcases fin4_or i with rfl | rfl | rfl | rfl
    · exact hl0
    · exact hl1
    · exact hl2
    · exact hl3

/-! ## 5. Flag subspaces and Theorem C(3b): Cartan's test -/

private def scalarHomogFlag (q k : ℕ) : Submodule ℝ (scalarHomog q) where
  carrier := { p : scalarHomog q | ∀ idx : Fin 3, idx.val < k → MvPolynomial.pderiv idx p.1 = 0 }
  zero_mem' := fun _ _ => by simp
  add_mem' {p₁ p₂} h₁ h₂ idx hidx := by
    change MvPolynomial.pderiv idx (p₁.1 + p₂.1) = 0
    rw [map_add, h₁ idx hidx, h₂ idx hidx, add_zero]
  smul_mem' r {p} hp idx hidx := by
    change MvPolynomial.pderiv idx (r • p.1) = 0
    rw [MvPolynomial.smul_eq_C_mul, pderiv_C_mul, hp idx hidx, mul_zero]

private def flag1Deg (q : ℕ) (b : Fin (q + 1)) : Fin 3 →₀ ℕ :=
  Finsupp.single 1 b.val + Finsupp.single 2 (q - b.val)

private lemma flag1Deg_apply0 (q : ℕ) (b : Fin (q + 1)) : flag1Deg q b 0 = 0 := by
  simp [flag1Deg, Finsupp.single_apply]

private lemma flag1Deg_apply1 (q : ℕ) (b : Fin (q + 1)) : flag1Deg q b 1 = b.val := by
  simp [flag1Deg, Finsupp.single_apply]

private lemma flag1Deg_apply2 (q : ℕ) (b : Fin (q + 1)) : flag1Deg q b 2 = q - b.val := by
  simp [flag1Deg, Finsupp.single_apply]

private lemma flag1Deg_degree (q : ℕ) (b : Fin (q + 1)) : Finsupp.degree (flag1Deg q b) = q := by
  rw [finsupp_deg3, flag1Deg_apply0, flag1Deg_apply1, flag1Deg_apply2]
  omega

private lemma flag1Deg_injective (q : ℕ) : Function.Injective (flag1Deg q) := by
  intro b₁ b₂ h
  have h1 := congrArg (fun f : Fin 3 →₀ ℕ => f 1) h
  rw [flag1Deg_apply1, flag1Deg_apply1] at h1
  exact Fin.ext h1

private def scalarHomogFlag1Equiv (q : ℕ) :
    scalarHomogFlag q 1 ≃ₗ[ℝ] (Fin (q + 1) → ℝ) where
  toFun p b := p.1.1.coeff (flag1Deg q b)
  map_add' _ _ := by funext b; simp [MvPolynomial.coeff_add]
  map_smul' _ _ := by funext b; simp [MvPolynomial.coeff_smul]
  invFun c :=
    ⟨⟨∑ b : Fin (q + 1), MvPolynomial.monomial (flag1Deg q b) (c b),
      (scalarHomog q).sum_mem fun b _ => MvPolynomial.isHomogeneous_monomial (c b) (flag1Deg_degree q b)⟩,
      fun idx hidx => by
        have hidx0 : idx = 0 := Fin.ext (by omega)
        subst hidx0
        rw [pderiv_eq_zero_iff]
        intro d hd0
        simp only [MvPolynomial.coeff_sum, MvPolynomial.coeff_monomial]
        refine Finset.sum_eq_zero fun b _ => ?_
        have hne : flag1Deg q b ≠ d := by
          intro heq
          have := congrArg (fun f : Fin 3 →₀ ℕ => f 0) heq
          rw [flag1Deg_apply0] at this
          exact hd0 this.symm
        exact if_neg hne⟩
  left_inv p := by
    apply Subtype.ext; apply Subtype.ext; apply MvPolynomial.ext; intro d
    simp only [MvPolynomial.coeff_sum, MvPolynomial.coeff_monomial]
    by_cases h0 : d 0 = 0
    · by_cases hd : Finsupp.degree d = q
      · rw [finsupp_deg3] at hd
        let b₀ : Fin (q + 1) := ⟨d 1, by omega⟩
        have hdeq : flag1Deg q b₀ = d := by
          ext i
          rcases fin3_or i with rfl | rfl | rfl
          · rw [flag1Deg_apply0, h0]
          · rw [flag1Deg_apply1]
          · rw [flag1Deg_apply2]; dsimp [b₀]; omega
        rw [Finset.sum_eq_single b₀]
        · rw [if_pos hdeq, hdeq]
        · intro b _ hb
          have hne : flag1Deg q b ≠ d := fun heq => hb (flag1Deg_injective q (heq.trans hdeq.symm))
          exact if_neg hne
        · intro h; exact (h (Finset.mem_univ b₀)).elim
      · have hp0 : p.1.1.coeff d = 0 := MvPolynomial.IsHomogeneous.coeff_eq_zero p.1.2 hd
        rw [hp0]
        refine Finset.sum_eq_zero fun b _ => ?_
        have hne : flag1Deg q b ≠ d := fun heq => hd (by rw [← heq, flag1Deg_degree])
        exact if_neg hne
    · have hp0 : p.1.1.coeff d = 0 := (pderiv_eq_zero_iff 0 p.1.1).mp (p.2 0 (by omega)) d h0
      rw [hp0]
      refine Finset.sum_eq_zero fun b _ => ?_
      have hne : flag1Deg q b ≠ d := by
        intro heq
        have := congrArg (fun f : Fin 3 →₀ ℕ => f 0) heq
        rw [flag1Deg_apply0] at this
        exact h0 this.symm
      exact if_neg hne
  right_inv c := by
    funext b
    simp only [MvPolynomial.coeff_sum, MvPolynomial.coeff_monomial]
    rw [Finset.sum_eq_single b]
    · simp
    · intro b' _ hb'
      exact if_neg (fun heq => hb' (flag1Deg_injective q heq))
    · intro h; exact (h (Finset.mem_univ b)).elim

private def scalarHomogFlag2Equiv (q : ℕ) :
    scalarHomogFlag q 2 ≃ₗ[ℝ] ℝ where
  toFun p := p.1.1.coeff (Finsupp.single 2 q)
  map_add' _ _ := by simp [MvPolynomial.coeff_add]
  map_smul' _ _ := by simp [MvPolynomial.coeff_smul]
  invFun c :=
    ⟨⟨MvPolynomial.monomial (Finsupp.single 2 q) c,
      MvPolynomial.isHomogeneous_monomial c (by rw [finsupp_deg3]; simp [Finsupp.single_apply])⟩,
      fun idx hidx => by
        rw [pderiv_eq_zero_iff]
        intro d hd
        rw [MvPolynomial.coeff_monomial]
        have hne : Finsupp.single 2 q ≠ d := by
          intro heq
          have := congrArg (fun f : Fin 3 →₀ ℕ => f idx) heq
          have h2 : idx ≠ 2 := by intro h; subst h; simp at hidx
          simp [Finsupp.single_apply, Ne.symm h2] at this
          exact hd this.symm
        simp [hne]⟩
  left_inv p := by
    apply Subtype.ext; apply Subtype.ext; apply MvPolynomial.ext; intro d
    rw [MvPolynomial.coeff_monomial]
    by_cases h : Finsupp.single 2 q = d
    · simp [h]
    · simp only [h, ↓reduceIte]
      by_cases h0 : d 0 ≠ 0
      · exact ((pderiv_eq_zero_iff 0 p.1.1).mp (p.2 0 (by omega)) d h0).symm
      · by_cases h1 : d 1 ≠ 0
        · exact ((pderiv_eq_zero_iff 1 p.1.1).mp (p.2 1 (by omega)) d h1).symm
        · push_neg at h0 h1
          have hdeg : Finsupp.degree d ≠ q := by
            intro hdg
            rw [finsupp_deg3] at hdg
            apply h; ext i
            rcases fin3_or i with rfl | rfl | rfl <;> simp [Finsupp.single_apply, h0, h1] <;> omega
          exact (MvPolynomial.IsHomogeneous.coeff_eq_zero p.1.2 hdeg).symm
  right_inv c := by simp [MvPolynomial.coeff_monomial]

private lemma finrank_scalarHomogFlag1 (q : ℕ) :
    Module.finrank ℝ (scalarHomogFlag q 1) = q + 1 := by
  rw [(scalarHomogFlag1Equiv q).finrank_eq, Module.finrank_pi, Fintype.card_fin]

private lemma finrank_scalarHomogFlag2 (q : ℕ) :
    Module.finrank ℝ (scalarHomogFlag q 2) = 1 := by
  rw [(scalarHomogFlag2Equiv q).finrank_eq, Module.finrank_self]

private def symbolKerFlagEquiv (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (k : ℕ) :
    ((Fin 3 → scalarHomogFlag 4 k) × scalarHomogFlag 3 k) ≃ₗ[ℝ] symbolKerFlag K 3 k := by
  let ψ : ((Fin 3 → scalarHomogFlag 4 k) × scalarHomogFlag 3 k) →ₗ[ℝ] symbolKerFlag K 3 k :=
    { toFun := fun p =>
        let ω : vecHomog 4 := ⟨fun i => (p.1 i).1.1, fun i => (p.1 i).1.2⟩
        let φ : scalarHomog 3 := p.2.1
        ⟨immersionMap K hKs 3 (ω, φ),
          ⟨by
            rw [(ma_theoremC3_ker_eq_immersions K hKs hK 3 (by norm_num)).1,
              ← range_immersionMap K hKs 3]
            exact ⟨(ω, φ), rfl⟩,
           fun idx hidx i j => by
            change MvPolynomial.pderiv idx (immersionPoly K (fun m => (p.1 m).1.1) p.2.1.1 i j) = 0
            simp only [immersionPoly, map_add, pderiv_C_mul, MvPolynomial.pderiv_comm idx i,
              MvPolynomial.pderiv_comm idx j, (p.1 j).2 idx hidx, (p.1 i).2 idx hidx,
              p.2.2 idx hidx, map_zero, add_zero, mul_zero]⟩⟩
      map_add' p₁ p₂ := by
        apply Subtype.ext; apply Subtype.ext; funext i j
        dsimp only
        simp only [immersionMap, LinearMap.coe_mk, AddHom.coe_mk, immersionPoly,
          Submodule.coe_add, Prod.fst_add, Prod.snd_add, Pi.add_apply, map_add]
        ring
      map_smul' r p := by
        apply Subtype.ext; apply Subtype.ext; funext i j
        dsimp only
        simp only [immersionMap, LinearMap.coe_mk, AddHom.coe_mk, immersionPoly,
          Submodule.coe_smul_of_tower, Prod.smul_fst, Prod.smul_snd,
          Pi.smul_apply, RingHom.id_apply, MvPolynomial.smul_eq_C_mul, pderiv_C_mul]
        ring }
  refine LinearEquiv.ofBijective ψ ⟨?_, ?_⟩
  · intro p₁ p₂ h
    have hinj := immersionMap_injective hKs hK (q := 3) (by norm_num)
    have hval := congrArg Subtype.val h
    have heq := hinj hval
    have h1 := congrArg Prod.fst heq
    have h2 := congrArg Prod.snd heq
    apply Prod.ext
    · funext i
      apply Subtype.ext; apply Subtype.ext
      exact congrFun (congrArg Subtype.val h1) i
    · apply Subtype.ext
      exact h2
  · intro y
    have hy_ker : y.1 ∈ immersionSpaceQ K 3 := by
      rw [← (ma_theoremC3_ker_eq_immersions K hKs hK 3 (by norm_num)).1]
      exact y.2.1
    rw [← range_immersionMap K hKs 3] at hy_ker
    obtain ⟨⟨ω, φ⟩, hωφ⟩ := hy_ker
    have hzero : ∀ idx : Fin 3, idx.val < k →
        (∀ i : Fin 3, MvPolynomial.pderiv idx (ω.1 i) = 0) ∧ MvPolynomial.pderiv idx φ.1 = 0 := by
      intro idx hidx
      let dω : vecHomog 3 := ⟨fun i => MvPolynomial.pderiv idx (ω.1 i),
        fun i => pderiv_mem_scalarHomog (ω.2 i) idx⟩
      let dφ : scalarHomog 2 := ⟨MvPolynomial.pderiv idx φ.1, pderiv_mem_scalarHomog φ.2 idx⟩
      have himm0 : immersionMap K hKs 2 (dω, dφ) = 0 := by
        apply Subtype.ext; funext i j
        change immersionPoly K dω.1 dφ.1 i j = 0
        have hy0 := y.2.2 idx hidx i j
        rw [← hωφ] at hy0
        change MvPolynomial.pderiv idx (immersionPoly K ω.1 φ.1 i j) = 0 at hy0
        simpa only [immersionPoly, dω, dφ, map_add, pderiv_C_mul,
          MvPolynomial.pderiv_comm idx i, MvPolynomial.pderiv_comm idx j] using hy0
      have hinj2 := immersionMap_injective hKs hK (q := 2) (by norm_num)
      have hpair : (dω, dφ) = (0 : vecHomog 3 × scalarHomog 2) := hinj2 (by rw [himm0, map_zero])
      exact ⟨fun i => congrFun (congrArg Subtype.val (congrArg Prod.fst hpair)) i,
        congrArg Subtype.val (congrArg Prod.snd hpair)⟩
    refine ⟨(fun i => ⟨⟨ω.1 i, ω.2 i⟩, fun idx hidx => (hzero idx hidx).1 i⟩,
      ⟨φ, fun idx hidx => (hzero idx hidx).2⟩), ?_⟩
    apply Subtype.ext
    exact hωφ

/-- Theorem C(3b): Cartan's test numbers at `q = 3, 4`:
`dim g₃ = 55`, `dim g_{3,1} = 19`, `dim g_{3,2} = 4`, `rank τ₄ = 12`, `dim g₄ = 78 = 55 + 19 + 4`. -/
theorem ma_theoremC3_cartan_test (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0) :
    Module.finrank ℝ (symbolKerQ K 3) = 55 ∧
    Module.finrank ℝ (symbolKerFlag K 3 1) = 19 ∧
    Module.finrank ℝ (symbolKerFlag K 3 2) = 4 ∧
    Module.finrank ℝ (LinearMap.range (tauQ K 4)) = 12 ∧
    Module.finrank ℝ (symbolKerQ K 4) = 78 := by
  have hg3 : Module.finrank ℝ (symbolKerQ K 3) = 55 :=
    (ma_theoremC3_ker_eq_immersions K hKs hK 3 (by norm_num)).2
  have hg4 : Module.finrank ℝ (symbolKerQ K 4) = 78 :=
    (ma_theoremC3_ker_eq_immersions K hKs hK 4 (by norm_num)).2
  have htau4 : Module.finrank ℝ (LinearMap.range (tauQ K 4)) = 12 := by
    have hrn := LinearMap.finrank_range_add_finrank_ker (tauQ K 4)
    have hker : Module.finrank ℝ (LinearMap.ker (tauQ K 4)) = 78 := hg4
    rw [finrank_sym2Homog 4, hker] at hrn
    omega
  have hg31 : Module.finrank ℝ (symbolKerFlag K 3 1) = 19 := by
    let e1 : ((Fin 3 × Fin 5) ⊕ Fin 4 → ℝ) ≃ₗ[ℝ]
        ((Fin 3 → scalarHomogFlag 4 1) × scalarHomogFlag 3 1) :=
      { toFun := fun f =>
          (fun i => (scalarHomogFlag1Equiv 4).symm (fun j => f (Sum.inl (i, j))),
           (scalarHomogFlag1Equiv 3).symm (fun k => f (Sum.inr k)))
        invFun := fun p s =>
          match s with
          | Sum.inl (i, j) => scalarHomogFlag1Equiv 4 (p.1 i) j
          | Sum.inr k => scalarHomogFlag1Equiv 3 p.2 k
        map_add' := fun f₁ f₂ => by
          apply Prod.ext
          · funext i
            exact (scalarHomogFlag1Equiv 4).symm.map_add
              (fun j => f₁ (Sum.inl (i, j))) (fun j => f₂ (Sum.inl (i, j)))
          · exact (scalarHomogFlag1Equiv 3).symm.map_add
              (fun k => f₁ (Sum.inr k)) (fun k => f₂ (Sum.inr k))
        map_smul' := fun r f => by
          apply Prod.ext
          · funext i
            exact (scalarHomogFlag1Equiv 4).symm.map_smul r (fun j => f (Sum.inl (i, j)))
          · exact (scalarHomogFlag1Equiv 3).symm.map_smul r (fun k => f (Sum.inr k))
        left_inv := fun f => by
          funext s
          cases s with
          | inl ij =>
            exact congrFun ((scalarHomogFlag1Equiv 4).apply_symm_apply
              (fun j => f (Sum.inl (ij.1, j)))) ij.2
          | inr k =>
            exact congrFun ((scalarHomogFlag1Equiv 3).apply_symm_apply
              (fun k => f (Sum.inr k))) k
        right_inv := fun p => by
          apply Prod.ext
          · funext i; exact (scalarHomogFlag1Equiv 4).symm_apply_apply (p.1 i)
          · exact (scalarHomogFlag1Equiv 3).symm_apply_apply p.2 }
    rw [← (e1.trans (symbolKerFlagEquiv K hKs hK 1)).finrank_eq, Module.finrank_pi,
      Fintype.card_sum, Fintype.card_prod, Fintype.card_fin, Fintype.card_fin, Fintype.card_fin]
  have hg32 : Module.finrank ℝ (symbolKerFlag K 3 2) = 4 := by
    let e2 : (Fin 3 ⊕ Fin 1 → ℝ) ≃ₗ[ℝ]
        ((Fin 3 → scalarHomogFlag 4 2) × scalarHomogFlag 3 2) :=
      { toFun := fun f =>
          (fun i => (scalarHomogFlag2Equiv 4).symm (f (Sum.inl i)),
           (scalarHomogFlag2Equiv 3).symm (f (Sum.inr 0)))
        invFun := fun p s =>
          match s with
          | Sum.inl i => scalarHomogFlag2Equiv 4 (p.1 i)
          | Sum.inr _ => scalarHomogFlag2Equiv 3 p.2
        map_add' := fun f₁ f₂ => by
          apply Prod.ext
          · funext i; exact (scalarHomogFlag2Equiv 4).symm.map_add _ _
          · exact (scalarHomogFlag2Equiv 3).symm.map_add _ _
        map_smul' := fun r f => by
          apply Prod.ext
          · funext i; exact (scalarHomogFlag2Equiv 4).symm.map_smul _ _
          · exact (scalarHomogFlag2Equiv 3).symm.map_smul _ _
        left_inv := fun f => by
          funext s
          cases s with
          | inl i => exact (scalarHomogFlag2Equiv 4).apply_symm_apply _
          | inr u => fin_cases u; exact (scalarHomogFlag2Equiv 3).apply_symm_apply _
        right_inv := fun p => by
          apply Prod.ext
          · funext i; exact (scalarHomogFlag2Equiv 4).symm_apply_apply (p.1 i)
          · exact (scalarHomogFlag2Equiv 3).symm_apply_apply p.2 }
    rw [← (e2.trans (symbolKerFlagEquiv K hKs hK 2)).finrank_eq, Module.finrank_pi,
      Fintype.card_sum, Fintype.card_fin, Fintype.card_fin]
  exact ⟨hg3, hg31, hg32, htau4, hg4⟩

end

end KS.Challenge
