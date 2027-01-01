import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Order.Interval.Finset.Nat
import Mathlib.RingTheory.MvPolynomial.Basic
import Mathlib.RingTheory.MvPolynomial.Homogeneous
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved `T2-S3Scalar` & `T2-S3TT`: scalar & TT harmonic counts and exact harmonic `finrank` on `S³` (`KS.Spectra.S3`)

Targets:
- `Challenge/S3ScalarHarmonics.lean` (`T2-S3Scalar`: counting identities, `finrank ℝ P_k(ℝ⁴) = C(k+3, 3)`,
  and exact harmonic polynomial `finrank ℝ (ker Δ|_{P_k}) = (k+1)²`).
- `Challenge/S3TTHarmonics.lean` (`T2-S3TT`: chiral split `2(n² - 4)`, positivity threshold `n ≥ 3`,
  York balance, first values, and shell partial sum).
-/

namespace KS.Challenge

/-! ## Part 1: Scalar counting identities -/

/-- Closed-form binomial count for homogeneous polynomials of degree `k` in 4 variables:
`6 * C(k + 3, 3) = (k + 3)(k + 2)(k + 1)` and `C(k + 3, 3) = (k + 3)(k + 2)(k + 1) / 6`. -/
theorem ks_homog_poly_count_four (k : ℕ) :
    6 * Nat.choose (k + 3) 3 = (k + 3) * (k + 2) * (k + 1) ∧
      Nat.choose (k + 3) 3 = (k + 3) * (k + 2) * (k + 1) / 6 := by
  have h6 : 6 * Nat.choose (k + 3) 3 = (k + 3) * (k + 2) * (k + 1) := by
    induction k with
    | zero => decide
    | succ k ih =>
      have hc2 : 2 * Nat.choose (k + 3) 2 = (k + 3) * (k + 2) := by
        have h := Nat.choose_two_right (k + 3)
        have hdvd : 2 ∣ (k + 3) * (k + 2) := by
          rcases Nat.even_or_odd (k + 3) with ⟨m, hm⟩ | ⟨m, hm⟩
          · exact ⟨m * (k + 2), by rw [hm]; ring⟩
          · refine ⟨(k + 3) * m, ?_⟩
            have h2 : k + 2 = 2 * m := by omega
            rw [h2]
            ring
        have hsub : k + 3 - 1 = k + 2 := by omega
        rw [hsub] at h
        rw [h, Nat.mul_div_cancel' hdvd]
      have hrec : Nat.choose (k + 1 + 3) 3 = Nat.choose (k + 3) 2 + Nat.choose (k + 3) 3 := by
        rw [show k + 1 + 3 = (k + 3) + 1 by omega, Nat.choose_succ_succ]
      rw [hrec]
      nlinarith [ih, hc2]
  refine ⟨h6, ?_⟩
  omega

/-- Canon MA §2.6 & Backlog Item 1: scalar harmonic counting identity at level `n ≥ 1`,
`C(n + 2, 3) = n² + C(n, 3)` and `C(n + 2, 3) - C(n, 3) = n²`. -/
theorem ks_s3_scalar_count_identity (n : ℕ) (hn : 1 ≤ n) :
    Nat.choose (n + 2) 3 = n ^ 2 + Nat.choose n 3 ∧
      Nat.choose (n + 2) 3 - Nat.choose n 3 = n ^ 2 := by
  have hadd : Nat.choose (n + 2) 3 = n ^ 2 + Nat.choose n 3 := by
    obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
    have h1 := (ks_homog_poly_count_four k).1
    have h2 : 6 * Nat.choose (k + 1) 3 = (k + 1) * k * (k - 1) := by
      cases k with
      | zero => decide
      | succ k' =>
        cases k' with
        | zero => decide
        | succ k'' =>
          have := (ks_homog_poly_count_four k'').1
          have hsub : k'' + 1 + 1 - 1 = k'' + 1 := by omega
          rw [hsub]
          have hstep : k'' + 1 + 1 + 1 = k'' + 3 := by omega
          rw [hstep]
          nlinarith
    have hsum : 6 * Nat.choose (k + 1 + 2) 3 = 6 * ((k + 1) ^ 2 + Nat.choose (k + 1) 3) := by
      rw [show k + 1 + 2 = k + 3 by omega, h1, Nat.mul_add 6, h2]
      cases k with
      | zero => norm_num
      | succ k' =>
        have hsub : k' + 1 - 1 = k' := by omega
        rw [hsub]
        ring
    omega
  exact ⟨hadd, by omega⟩

/-- Canon MA §2.6 / Remark 34j.5: eigenvalue relation `(ℓ + 1)² - 1 = ℓ(ℓ + 2)` at `n = ℓ + 1`. -/
theorem ks_s3_scalar_eigenvalue (ℓ : ℕ) :
    (ℓ + 1) ^ 2 - 1 = ℓ * (ℓ + 2) := by
  have h : (ℓ + 1) ^ 2 = ℓ * (ℓ + 2) + 1 := by ring
  omega

/-! ## Part 2: `finrank` of homogeneous and harmonic degree-`k` polynomials in 4 variables -/

private def deg4Triples (k : ℕ) : Finset (Σ _a : ℕ, Σ _b : ℕ, ℕ) :=
  (Finset.range (k + 1)).sigma fun a =>
    (Finset.range (k + 1 - a)).sigma fun b =>
      Finset.range (k + 1 - a - b)

private lemma mem_deg4Triples {k : ℕ} {t : Σ _a : ℕ, Σ _b : ℕ, ℕ} :
    t ∈ deg4Triples k ↔ t.1 + t.2.1 + t.2.2 ≤ k := by
  simp only [deg4Triples, Finset.mem_sigma, Finset.mem_range]
  omega

private lemma sum_range_sub_eq_choose2 (m : ℕ) :
    ∑ b ∈ Finset.range (m + 1), (m + 1 - b) = Nat.choose (m + 2) 2 := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ']
    have hshift : ∑ x ∈ Finset.range (m + 1), (m + 1 + 1 - (x + 1)) =
        ∑ x ∈ Finset.range (m + 1), (m + 1 - x) :=
      Finset.sum_congr rfl fun x _ => by omega
    rw [hshift, ih]
    have hc : Nat.choose (m + 1 + 2) 2 = Nat.choose (m + 2) 1 + Nat.choose (m + 2) 2 := by
      rw [show m + 1 + 2 = (m + 2) + 1 by omega, Nat.choose_succ_succ]
    rw [hc, Nat.choose_one_right]
    omega

private lemma sum_choose2_eq_choose3 (k : ℕ) :
    ∑ a ∈ Finset.range (k + 1), Nat.choose (k - a + 2) 2 = Nat.choose (k + 3) 3 := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ']
    have hshift : ∑ x ∈ Finset.range (k + 1), Nat.choose (k + 1 - (x + 1) + 2) 2 =
        ∑ x ∈ Finset.range (k + 1), Nat.choose (k - x + 2) 2 :=
      Finset.sum_congr rfl fun x _ => by congr 1; omega
    rw [hshift, ih]
    have hc : Nat.choose (k + 1 + 3) 3 = Nat.choose (k + 3) 2 + Nat.choose (k + 3) 3 := by
      rw [show k + 1 + 3 = (k + 3) + 1 by omega, Nat.choose_succ_succ]
    rw [hc]
    simp only [Nat.sub_zero, show k + 1 + 2 = k + 3 by omega]
    omega

private lemma card_deg4Triples (k : ℕ) :
    (deg4Triples k).card = Nat.choose (k + 3) 3 := by
  rw [deg4Triples, Finset.card_sigma]
  trans ∑ a ∈ Finset.range (k + 1), Nat.choose (k - a + 2) 2
  · refine Finset.sum_congr rfl fun a ha => ?_
    rw [Finset.mem_range] at ha
    rw [Finset.card_sigma]
    simp only [Finset.card_range]
    have h1 : k + 1 - a = (k - a) + 1 := by omega
    rw [h1, sum_range_sub_eq_choose2 (k - a)]
  · exact sum_choose2_eq_choose3 k

private noncomputable def toMonom4 (k : ℕ) (t : Σ _a : ℕ, Σ _b : ℕ, ℕ) : Fin 4 →₀ ℕ :=
  Finsupp.equivFunOnFinite.symm fun
    | ⟨0, _⟩ => t.1
    | ⟨1, _⟩ => t.2.1
    | ⟨2, _⟩ => t.2.2
    | ⟨3, _⟩ => k - t.1 - t.2.1 - t.2.2

private lemma toMonom4_apply_0 (k : ℕ) (t : Σ _a : ℕ, Σ _b : ℕ, ℕ) : toMonom4 k t 0 = t.1 := rfl
private lemma toMonom4_apply_1 (k : ℕ) (t : Σ _a : ℕ, Σ _b : ℕ, ℕ) : toMonom4 k t 1 = t.2.1 := rfl
private lemma toMonom4_apply_2 (k : ℕ) (t : Σ _a : ℕ, Σ _b : ℕ, ℕ) : toMonom4 k t 2 = t.2.2 := rfl
private lemma toMonom4_apply_3 (k : ℕ) (t : Σ _a : ℕ, Σ _b : ℕ, ℕ) :
    toMonom4 k t 3 = k - t.1 - t.2.1 - t.2.2 := rfl

private lemma finsupp_degree_fin4 (d : Fin 4 →₀ ℕ) :
    d.degree = d 0 + d 1 + d 2 + d 3 := by
  rw [Finsupp.degree_eq_sum, Fin.sum_univ_four]

private lemma finsupp_degree_add_single (d : Fin 4 →₀ ℕ) (i : Fin 4) :
    (d + Finsupp.single i 1).degree = d.degree + 1 := by
  rw [finsupp_degree_fin4, finsupp_degree_fin4]
  fin_cases i <;> simp <;> omega

private lemma toMonom4_degree {k : ℕ} {t : Σ _a : ℕ, Σ _b : ℕ, ℕ} (ht : t ∈ deg4Triples k) :
    (toMonom4 k t).degree = k := by
  rw [mem_deg4Triples] at ht
  rw [finsupp_degree_fin4, toMonom4_apply_0, toMonom4_apply_1, toMonom4_apply_2, toMonom4_apply_3]
  omega

private lemma toMonom4_inj {k : ℕ} {t₁ t₂ : Σ _a : ℕ, Σ _b : ℕ, ℕ}
    (h : toMonom4 k t₁ = toMonom4 k t₂) : t₁ = t₂ := by
  rcases t₁ with ⟨a₁, ⟨b₁, c₁⟩⟩
  rcases t₂ with ⟨a₂, ⟨b₂, c₂⟩⟩
  have h0 : a₁ = a₂ := by simpa [toMonom4_apply_0] using congrFun (congrArg DFunLike.coe h) 0
  have h1 : b₁ = b₂ := by simpa [toMonom4_apply_1] using congrFun (congrArg DFunLike.coe h) 1
  have h2 : c₁ = c₂ := by simpa [toMonom4_apply_2] using congrFun (congrArg DFunLike.coe h) 2
  subst h0; subst h1; subst h2; rfl

private lemma toMonom4_surj {k : ℕ} {d : Fin 4 →₀ ℕ} (hd : d.degree = k) :
    ∃ t ∈ deg4Triples k, toMonom4 k t = d := by
  rw [finsupp_degree_fin4] at hd
  refine ⟨⟨d 0, ⟨d 1, d 2⟩⟩, mem_deg4Triples.mpr (by dsimp only; omega), ?_⟩
  ext i
  fin_cases i
  · exact toMonom4_apply_0 k _
  · exact toMonom4_apply_1 k _
  · exact toMonom4_apply_2 k _
  · change k - d 0 - d 1 - d 2 = d 3; omega

private noncomputable def homog4Equiv (k : ℕ) :
    MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k ≃ₗ[ℝ] (↥(deg4Triples k) → ℝ) where
  toFun p t := p.1.coeff (toMonom4 k t.1)
  map_add' p q := by
    ext t
    exact MvPolynomial.coeff_add (toMonom4 k t.1) p.1 q.1
  map_smul' c p := by
    ext t
    exact MvPolynomial.coeff_smul (toMonom4 k t.1) c p.1
  invFun c :=
    ⟨∑ t : ↥(deg4Triples k), MvPolynomial.monomial (toMonom4 k t.1) (c t), by
      rw [MvPolynomial.mem_homogeneousSubmodule]
      refine MvPolynomial.IsHomogeneous.sum _ _ k fun t _ => ?_
      exact MvPolynomial.isHomogeneous_monomial (c t) (toMonom4_degree t.2)⟩
  left_inv p := by
    apply Subtype.ext
    apply MvPolynomial.ext
    intro d
    dsimp only
    rw [MvPolynomial.coeff_sum]
    by_cases hd : d.degree = k
    · obtain ⟨t₀, ht₀, hmon⟩ := toMonom4_surj hd
      rw [Finset.sum_eq_single (⟨t₀, ht₀⟩ : ↥(deg4Triples k))]
      · simp [MvPolynomial.coeff_monomial, hmon]
      · intro t _ hne
        rw [MvPolynomial.coeff_monomial]
        by_cases heq : toMonom4 k t.1 = d
        · exact absurd (Subtype.ext (toMonom4_inj (heq.trans hmon.symm))) hne
        · simp [heq]
      · intro hnot; exact absurd (Finset.mem_univ _) hnot
    · have hzero : ∀ t : ↥(deg4Triples k),
          (MvPolynomial.monomial (toMonom4 k t.1) (p.1.coeff (toMonom4 k t.1))).coeff d = 0 := by
        intro t
        rw [MvPolynomial.coeff_monomial]
        by_cases heq : toMonom4 k t.1 = d
        · exact absurd (heq ▸ toMonom4_degree t.2) hd
        · simp [heq]
      rw [Finset.sum_eq_zero (fun t _ => hzero t)]
      exact (p.2.coeff_eq_zero hd).symm
  right_inv c := by
    ext t
    dsimp only
    rw [MvPolynomial.coeff_sum]
    rw [Finset.sum_eq_single t]
    · simp [MvPolynomial.coeff_monomial]
    · intro u _ hne
      rw [MvPolynomial.coeff_monomial]
      by_cases heq : toMonom4 k u.1 = toMonom4 k t.1
      · exact absurd (Subtype.ext (toMonom4_inj heq)) hne
      · simp [heq]
    · intro hnot; exact absurd (Finset.mem_univ _) hnot

/-- Vector-space dimension of homogeneous polynomials of degree `k` in 4 variables over `ℝ`:
`finrank ℝ (homogeneousSubmodule (Fin 4) ℝ k) = C(k + 3, 3)`. -/
theorem ks_homog_poly_finrank_four (k : ℕ) :
    Module.finrank ℝ (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k) = Nat.choose (k + 3) 3 := by
  rw [(homog4Equiv k).finrank_eq, Module.finrank_pi, Fintype.card_coe, card_deg4Triples]

private noncomputable def laplacian4Map :
    MvPolynomial (Fin 4) ℝ →ₗ[ℝ] MvPolynomial (Fin 4) ℝ :=
  ∑ i : Fin 4, (MvPolynomial.pderiv i).toLinearMap.comp (MvPolynomial.pderiv i).toLinearMap

private lemma isHomogeneous_pderiv {n : ℕ} {p : MvPolynomial (Fin 4) ℝ}
    (hp : p.IsHomogeneous (n + 1)) (i : Fin 4) :
    (MvPolynomial.pderiv i p).IsHomogeneous n := by
  intro d hd
  rw [MvPolynomial.coeff_pderiv] at hd
  have hne : p.coeff (d + Finsupp.single i 1) ≠ 0 := by
    intro h0
    simp [h0] at hd
  have hdeg := hp hne
  change (Finsupp.weight (fun _ => 1)) (d + Finsupp.single i 1) = n + 1 at hdeg
  change (Finsupp.weight (fun _ => 1)) d = n
  rw [← Finsupp.degree_eq_weight_one] at hdeg ⊢
  rw [finsupp_degree_add_single] at hdeg
  omega

private lemma pderiv_eq_zero_of_homog_zero {p : MvPolynomial (Fin 4) ℝ}
    (hp : p.IsHomogeneous 0) (i : Fin 4) :
    MvPolynomial.pderiv i p = 0 := by
  apply MvPolynomial.ext
  intro d
  rw [MvPolynomial.coeff_pderiv]
  change p.coeff (d + Finsupp.single i 1) * ((d i : ℝ) + 1) = 0
  have hdeg : (d + Finsupp.single i 1).degree ≠ 0 := by
    rw [finsupp_degree_add_single]; omega
  rw [hp.coeff_eq_zero hdeg, zero_mul]

private lemma isHomogeneous_laplacian4 {m : ℕ} {p : MvPolynomial (Fin 4) ℝ}
    (hp : p.IsHomogeneous (m + 2)) :
    (laplacian4Map p).IsHomogeneous m := by
  rw [laplacian4Map, LinearMap.sum_apply]
  refine MvPolynomial.IsHomogeneous.sum _ _ m fun i _ => ?_
  exact isHomogeneous_pderiv (isHomogeneous_pderiv hp i) i

private def monomFact (d : Fin 4 →₀ ℕ) : ℝ :=
  ∏ i : Fin 4, ((d i).factorial : ℝ)

private lemma monomFact_pos (d : Fin 4 →₀ ℕ) : 0 < monomFact d :=
  Finset.prod_pos fun i _ => Nat.cast_pos.mpr (Nat.factorial_pos (d i))

private lemma monomFact_add_single (d : Fin 4 →₀ ℕ) (i : Fin 4) :
    monomFact (d + Finsupp.single i 1) = monomFact d * ((d i : ℝ) + 1) := by
  unfold monomFact
  rw [Fin.prod_univ_four, Fin.prod_univ_four]
  fin_cases i <;> (simp [Nat.factorial_succ]; ring)

private def bumpTriple (i : Fin 4) (t : Σ _a : ℕ, Σ _b : ℕ, ℕ) : Σ _a : ℕ, Σ _b : ℕ, ℕ :=
  match i with
  | ⟨0, _⟩ => ⟨t.1 + 1, ⟨t.2.1, t.2.2⟩⟩
  | ⟨1, _⟩ => ⟨t.1, ⟨t.2.1 + 1, t.2.2⟩⟩
  | ⟨2, _⟩ => ⟨t.1, ⟨t.2.1, t.2.2 + 1⟩⟩
  | ⟨3, _⟩ => t

private def unbumpTriple (i : Fin 4) (u : Σ _a : ℕ, Σ _b : ℕ, ℕ) : Σ _a : ℕ, Σ _b : ℕ, ℕ :=
  match i with
  | ⟨0, _⟩ => ⟨u.1 - 1, ⟨u.2.1, u.2.2⟩⟩
  | ⟨1, _⟩ => ⟨u.1, ⟨u.2.1 - 1, u.2.2⟩⟩
  | ⟨2, _⟩ => ⟨u.1, ⟨u.2.1, u.2.2 - 1⟩⟩
  | ⟨3, _⟩ => u

private lemma toMonom4_bumpTriple {m : ℕ} {i : Fin 4} {t : Σ _a : ℕ, Σ _b : ℕ, ℕ}
    (ht : t ∈ deg4Triples m) :
    toMonom4 (m + 1) (bumpTriple i t) = toMonom4 m t + Finsupp.single i 1 := by
  rw [mem_deg4Triples] at ht
  ext j
  fin_cases i <;> fin_cases j <;>
    simp [bumpTriple, toMonom4_apply_0, toMonom4_apply_1, toMonom4_apply_2, toMonom4_apply_3] <;>
    omega

private noncomputable def fischer4 (n : ℕ) (p q : MvPolynomial (Fin 4) ℝ) : ℝ :=
  ∑ t ∈ deg4Triples n, monomFact (toMonom4 n t) * p.coeff (toMonom4 n t) * q.coeff (toMonom4 n t)

private lemma fischer4_add_left (n : ℕ) (p₁ p₂ q : MvPolynomial (Fin 4) ℝ) :
    fischer4 n (p₁ + p₂) q = fischer4 n p₁ q + fischer4 n p₂ q := by
  unfold fischer4
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [MvPolynomial.coeff_add]
  ring

private lemma fischer4_sum_left {ι : Type*} (s : Finset ι) (n : ℕ)
    (f : ι → MvPolynomial (Fin 4) ℝ) (q : MvPolynomial (Fin 4) ℝ) :
    fischer4 n (∑ i ∈ s, f i) q = ∑ i ∈ s, fischer4 n (f i) q := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [fischer4]
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, fischer4_add_left, ih, Finset.sum_insert ha]

private lemma fischer4_add_right (n : ℕ) (p q₁ q₂ : MvPolynomial (Fin 4) ℝ) :
    fischer4 n p (q₁ + q₂) = fischer4 n p q₁ + fischer4 n p q₂ := by
  unfold fischer4
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [MvPolynomial.coeff_add]
  ring

private lemma fischer4_sum_right {ι : Type*} (s : Finset ι) (n : ℕ)
    (p : MvPolynomial (Fin 4) ℝ) (f : ι → MvPolynomial (Fin 4) ℝ) :
    fischer4 n p (∑ i ∈ s, f i) = ∑ i ∈ s, fischer4 n p (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [fischer4]
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, fischer4_add_right, ih, Finset.sum_insert ha]

private lemma fischer4_self_eq_zero {n : ℕ} {p : MvPolynomial (Fin 4) ℝ}
    (hp : p.IsHomogeneous n) (h : fischer4 n p p = 0) : p = 0 := by
  have hnonneg : ∀ t ∈ deg4Triples n,
      0 ≤ monomFact (toMonom4 n t) * p.coeff (toMonom4 n t) * p.coeff (toMonom4 n t) := by
    intro t _
    have hpos := monomFact_pos (toMonom4 n t)
    nlinarith [sq_nonneg (p.coeff (toMonom4 n t))]
  have hall := (Finset.sum_eq_zero_iff_of_nonneg hnonneg).mp h
  apply MvPolynomial.ext
  intro d
  change p.coeff d = 0
  by_cases hd : d.degree = n
  · obtain ⟨t, ht, hmon⟩ := toMonom4_surj hd
    have h0 := hall t ht
    rw [hmon] at h0
    have hpos := monomFact_pos d
    have hsq : p.coeff d * p.coeff d = 0 := by
      have h1 : monomFact d * (p.coeff d * p.coeff d) = 0 := by linarith
      exact (mul_eq_zero.mp h1).resolve_left hpos.ne'
    exact mul_self_eq_zero.mp hsq
  · exact hp.coeff_eq_zero hd

private lemma fischer4_pderiv_eq_mul_X (m : ℕ) (i : Fin 4) (p q : MvPolynomial (Fin 4) ℝ) :
    fischer4 m (MvPolynomial.pderiv i p) q = fischer4 (m + 1) p (MvPolynomial.X i * q) := by
  classical
  unfold fischer4
  have hrhs :
      ∑ u ∈ deg4Triples (m + 1),
          monomFact (toMonom4 (m + 1) u) * p.coeff (toMonom4 (m + 1) u) *
            (MvPolynomial.X i * q).coeff (toMonom4 (m + 1) u) =
      ∑ u ∈ (deg4Triples (m + 1)).filter (fun u => toMonom4 (m + 1) u i ≠ 0),
          monomFact (toMonom4 (m + 1) u) * p.coeff (toMonom4 (m + 1) u) *
            (MvPolynomial.X i * q).coeff (toMonom4 (m + 1) u) := by
    rw [Finset.sum_filter]
    refine Finset.sum_congr rfl fun u _ => ?_
    by_cases h0 : toMonom4 (m + 1) u i ≠ 0
    · simp [h0]
    · simp only [h0, ite_false]
      rw [MvPolynomial.coeff_X_mul']
      have hnot : i ∉ (toMonom4 (m + 1) u).support := by
        rw [Finsupp.mem_support_iff]; exact h0
      simp [hnot]
  rw [hrhs]
  refine Finset.sum_nbij' (bumpTriple i) (unbumpTriple i) ?_ ?_ ?_ ?_ ?_
  · intro t ht
    rw [Finset.mem_filter]
    have hmon := toMonom4_bumpTriple (i := i) ht
    rw [mem_deg4Triples] at ht
    refine ⟨mem_deg4Triples.mpr ?_, ?_⟩
    · fin_cases i <;> simp [bumpTriple] <;> omega
    · rw [hmon]; simp
  · intro u hu
    rw [Finset.mem_filter, mem_deg4Triples] at hu
    rcases hu with ⟨hu_le, hu_ne⟩
    rw [mem_deg4Triples]
    fin_cases i <;>
      simp [unbumpTriple, toMonom4_apply_0, toMonom4_apply_1, toMonom4_apply_2,
        toMonom4_apply_3] at hu_ne ⊢ <;> omega
  · intro t ht
    rw [mem_deg4Triples] at ht
    rcases t with ⟨a, ⟨b, c⟩⟩
    fin_cases i <;> simp [bumpTriple, unbumpTriple]
  · intro u hu
    rw [Finset.mem_filter, mem_deg4Triples] at hu
    rcases hu with ⟨hu_le, hu_ne⟩
    rcases u with ⟨a, ⟨b, c⟩⟩
    fin_cases i <;>
      simp [bumpTriple, unbumpTriple, toMonom4_apply_0, toMonom4_apply_1, toMonom4_apply_2,
        toMonom4_apply_3] at hu_ne ⊢ <;> omega
  · intro t ht
    have hmon := toMonom4_bumpTriple (i := i) ht
    rw [hmon, MvPolynomial.coeff_pderiv, monomFact_add_single]
    have hX : (MvPolynomial.X i * q).coeff (toMonom4 m t + Finsupp.single i 1) =
        q.coeff (toMonom4 m t) := by
      rw [add_comm]
      exact MvPolynomial.coeff_X_mul (toMonom4 m t) i q
    rw [hX]
    ring

private noncomputable def rSq4 : MvPolynomial (Fin 4) ℝ :=
  ∑ i : Fin 4, (MvPolynomial.X i : MvPolynomial (Fin 4) ℝ) ^ 2

private lemma rSq4_isHomogeneous : rSq4.IsHomogeneous 2 := by
  refine MvPolynomial.IsHomogeneous.sum _ _ 2 fun i _ => ?_
  exact MvPolynomial.isHomogeneous_X_pow i 2

private lemma rSq4_ne_zero : rSq4 ≠ 0 := by
  have h1 : rSq4.coeff (Finsupp.single (0 : Fin 4) 2) = 1 := by
    rw [rSq4, MvPolynomial.coeff_sum, Fin.sum_univ_four]
    simp [MvPolynomial.coeff_single_X_pow]
  intro h
  rw [h] at h1
  have h0 : (0 : MvPolynomial (Fin 4) ℝ).coeff (Finsupp.single (0 : Fin 4) 2) = 0 := rfl
  rw [h0] at h1
  norm_num at h1

private lemma fischer4_laplacian4 (m : ℕ) (p q : MvPolynomial (Fin 4) ℝ) :
    fischer4 m (laplacian4Map p) q = fischer4 (m + 2) p (rSq4 * q) := by
  rw [laplacian4Map, LinearMap.sum_apply, fischer4_sum_left, rSq4, Finset.sum_mul,
    fischer4_sum_right]
  refine Finset.sum_congr rfl fun i _ => ?_
  change fischer4 m (MvPolynomial.pderiv i (MvPolynomial.pderiv i p)) q =
    fischer4 (m + 2) p ((MvPolynomial.X i) ^ 2 * q)
  rw [fischer4_pderiv_eq_mul_X m i (MvPolynomial.pderiv i p) q,
      fischer4_pderiv_eq_mul_X (m + 1) i p (MvPolynomial.X i * q)]
  have hsq : (MvPolynomial.X i : MvPolynomial (Fin 4) ℝ) * (MvPolynomial.X i * q) =
      (MvPolynomial.X i) ^ 2 * q := by ring
  rw [hsq]

private noncomputable def laplacian4Step (m : ℕ) :
    MvPolynomial.homogeneousSubmodule (Fin 4) ℝ (m + 2) →ₗ[ℝ]
      MvPolynomial.homogeneousSubmodule (Fin 4) ℝ m where
  toFun p := ⟨laplacian4Map p.1, isHomogeneous_laplacian4 p.2⟩
  map_add' p q := by apply Subtype.ext; exact laplacian4Map.map_add p.1 q.1
  map_smul' c p := by apply Subtype.ext; exact laplacian4Map.map_smul c p.1

private noncomputable def mulRSq4Step (m : ℕ) :
    MvPolynomial.homogeneousSubmodule (Fin 4) ℝ m →ₗ[ℝ]
      MvPolynomial.homogeneousSubmodule (Fin 4) ℝ (m + 2) where
  toFun q := ⟨rSq4 * q.1, by
    have h := rSq4_isHomogeneous.mul q.2
    rwa [add_comm] at h⟩
  map_add' p q := by apply Subtype.ext; exact mul_add rSq4 p.1 q.1
  map_smul' c p := by
    apply Subtype.ext
    change rSq4 * (c • p.1) = c • (rSq4 * p.1)
    simp

private lemma laplacian4Step_surjective (m : ℕ) :
    Function.Surjective (laplacian4Step m) := by
  have : Module.Finite ℝ (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ m) :=
    Module.Finite.equiv (homog4Equiv m).symm
  have hinj : Function.Injective ((laplacian4Step m).comp (mulRSq4Step m)) := by
    intro q₁ q₂ hq
    apply sub_eq_zero.mp
    set q := q₁ - q₂
    have hq0 : laplacian4Map (rSq4 * q.1) = 0 := by
      have hsub : ((laplacian4Step m).comp (mulRSq4Step m)) q = 0 := by
        rw [map_sub, hq, sub_self]
      exact congrArg Subtype.val hsub
    have hfish : fischer4 (m + 2) (rSq4 * q.1) (rSq4 * q.1) = 0 := by
      rw [← fischer4_laplacian4 m (rSq4 * q.1) q.1, hq0]
      simp [fischer4]
    have hmul0 : rSq4 * q.1 = 0 :=
      fischer4_self_eq_zero (by have h := rSq4_isHomogeneous.mul q.2; rwa [add_comm] at h) hfish
    have hqval : q.1 = 0 := (mul_eq_zero.mp hmul0).resolve_left rSq4_ne_zero
    exact Subtype.ext hqval
  have hsurj : Function.Surjective ((laplacian4Step m).comp (mulRSq4Step m)) :=
    (LinearMap.injective_iff_surjective_of_finrank_eq_finrank rfl).mp hinj
  intro y
  obtain ⟨q, hq⟩ := hsurj y
  exact ⟨mulRSq4Step m q, hq⟩

/-- Canon MA §2.6 (stretch goal, exact harmonic `finrank`): the space of harmonic homogeneous
polynomials of degree `k` in 4 variables over `ℝ` (`ker Δ` restricted to `P_k(ℝ⁴)`) has real
dimension `(k + 1)²` (i.e. `n²` at level `n = k + 1`). -/
theorem ks_harmonic_poly_finrank_four (k : ℕ) :
    Module.finrank ℝ
      (Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k).subtype
        (LinearMap.ker
          (∑ i : Fin 4,
            (MvPolynomial.pderiv i).toLinearMap.comp (MvPolynomial.pderiv i).toLinearMap))) =
      (k + 1) ^ 2 := by
  change Module.finrank ℝ
    (Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ k).subtype
      (LinearMap.ker laplacian4Map)) = (k + 1) ^ 2
  match k with
  | 0 =>
    have htop : Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ 0).subtype
        (LinearMap.ker laplacian4Map) = ⊤ := by
      rw [eq_top_iff]
      intro p _
      rw [Submodule.mem_comap, LinearMap.mem_ker, laplacian4Map, LinearMap.sum_apply]
      refine Finset.sum_eq_zero fun i _ => ?_
      change MvPolynomial.pderiv i (MvPolynomial.pderiv i p.1) = 0
      rw [pderiv_eq_zero_of_homog_zero p.2 i, map_zero]
    rw [htop, finrank_top, ks_homog_poly_finrank_four 0]
    decide
  | 1 =>
    have htop : Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ 1).subtype
        (LinearMap.ker laplacian4Map) = ⊤ := by
      rw [eq_top_iff]
      intro p _
      rw [Submodule.mem_comap, LinearMap.mem_ker, laplacian4Map, LinearMap.sum_apply]
      refine Finset.sum_eq_zero fun i _ => ?_
      change MvPolynomial.pderiv i (MvPolynomial.pderiv i p.1) = 0
      exact pderiv_eq_zero_of_homog_zero (isHomogeneous_pderiv p.2 i) i
    rw [htop, finrank_top, ks_homog_poly_finrank_four 1]
    decide
  | m + 2 =>
    have : Module.Finite ℝ (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ (m + 2)) :=
      Module.Finite.equiv (homog4Equiv (m + 2)).symm
    have hker :
        Submodule.comap (MvPolynomial.homogeneousSubmodule (Fin 4) ℝ (m + 2)).subtype
          (LinearMap.ker laplacian4Map) = LinearMap.ker (laplacian4Step m) := by
      ext p
      simp only [Submodule.mem_comap, LinearMap.mem_ker, Submodule.coe_subtype]
      exact ⟨fun h => Subtype.ext h, fun h => congrArg Subtype.val h⟩
    rw [hker]
    have hrn := LinearMap.finrank_range_add_finrank_ker (laplacian4Step m)
    have hrange : LinearMap.range (laplacian4Step m) = ⊤ :=
      LinearMap.range_eq_top.mpr (laplacian4Step_surjective m)
    rw [hrange, finrank_top, ks_homog_poly_finrank_four m,
      ks_homog_poly_finrank_four (m + 2)] at hrn
    have hcount := (ks_s3_scalar_count_identity (m + 3) (by omega)).1
    have h1 : m + 3 + 2 = m + 2 + 3 := by omega
    have hsq : (m + 2 + 1) ^ 2 = (m + 3) ^ 2 := by ring
    rw [h1] at hcount
    rw [hsq]
    omega

/-! ## Part 3: TT harmonic counting identities (`T2-S3TT`) -/

/-- Canon MA §2.6: chiral `SO(4)` spin-2 representation dimension identity
`((n+1)/2, (n-3)/2) ⊕ ((n-3)/2, (n+1)/2)` has dimension `2(n² - 4)` for `n ≥ 2`. -/
theorem ks_s3_tt_count_chiral_split (n : ℕ) (hn : 2 ≤ n) :
    (n + 2) * (n - 2) + (n - 2) * (n + 2) = 2 * (n ^ 2 - 4) := by
  obtain ⟨k, rfl⟩ : ∃ k, n = k + 2 := ⟨n - 2, by omega⟩
  have h1 : k + 2 - 2 = k := by omega
  have h2 : (k + 2) ^ 2 - 4 = k ^ 2 + 4 * k := by
    have : (k + 2) ^ 2 = k ^ 2 + 4 * k + 4 := by ring
    omega
  rw [h1, h2]
  ring

/-- Canon MA §2.6: TT modes have strictly positive multiplicity iff `n ≥ 3` (none at `n = 2`). -/
theorem ks_s3_tt_pos_iff (n : ℕ) (hn : 2 ≤ n) :
    0 < 2 * (n ^ 2 - 4) ↔ 3 ≤ n := by
  constructor
  · intro h
    by_contra hlt
    have heq : n = 2 := by omega
    subst heq
    norm_num at h
  · intro h3
    have h9 : 9 ≤ n ^ 2 := by nlinarith
    omega

/-- Level-by-level York decomposition balance on `S³` for `n ≥ 3`: trace scalar `n²`, longitudinal
scalar `n²`, transverse vector `2(n² - 1)`, and TT `2(n² - 4)` sum to `6n² - 10`
(equivalently `+ 10 = 6n²`, with conformal-Killing deficit `10 = dim SO(4, 1)`). -/
theorem ks_s3_tt_york_balance (n : ℕ) (hn : 3 ≤ n) :
    n ^ 2 + n ^ 2 + 2 * (n ^ 2 - 1) + 2 * (n ^ 2 - 4) + 10 = 6 * n ^ 2 := by
  have h9 : 9 ≤ n ^ 2 := by nlinarith
  omega

/-- Canon MA §2.6: first three TT eigenvalues `μ_n = n² - 3 = 6, 13, 22` and multiplicities
`d_TT(n) = 2(n² - 4) = 10, 24, 42` for `n = 3, 4, 5`. -/
theorem ks_s3_tt_first_values :
    3 ^ 2 - 3 = 6 ∧ 4 ^ 2 - 3 = 13 ∧ 5 ^ 2 - 3 = 22 ∧
      2 * (3 ^ 2 - 4) = 10 ∧ 2 * (4 ^ 2 - 4) = 24 ∧ 2 * (5 ^ 2 - 4) = 42 := by
  norm_num

/-- Canon M4 §1: closed-form partial sum of the four-way shell identity `n(n² - 4)` over `3 ≤ n ≤ N`,
cleared of division: `∑_{n=3}^N 4 n(n² - 4) = (N - 2)(N - 1)(N + 2)(N + 3)` for every `N ≥ 2`. -/
theorem ks_s3_tt_shell_sum (N : ℕ) (hN : 2 ≤ N) :
    ∑ n ∈ Finset.Icc 3 N, 4 * (n * (n ^ 2 - 4)) = (N - 2) * (N - 1) * (N + 2) * (N + 3) := by
  obtain ⟨m, rfl⟩ : ∃ m, N = m + 2 := ⟨N - 2, by omega⟩
  clear hN
  induction m with
  | zero =>
    simp
  | succ m ih =>
    have hsplit : Finset.Icc 3 (m + 1 + 2) = insert (m + 3) (Finset.Icc 3 (m + 2)) := by
      ext x
      simp only [Finset.mem_Icc, Finset.mem_insert]
      omega
    have hnot : m + 3 ∉ Finset.Icc 3 (m + 2) := by
      simp only [Finset.mem_Icc]; omega
    rw [hsplit, Finset.sum_insert hnot, ih]
    have hsub1 : m + 2 - 2 = m := by omega
    have hsub2 : m + 2 - 1 = m + 1 := by omega
    have hsub3 : m + 1 + 2 - 2 = m + 1 := by omega
    have hsub4 : m + 1 + 2 - 1 = m + 2 := by omega
    have hsub5 : (m + 3) ^ 2 - 4 = m ^ 2 + 6 * m + 5 := by
      have : (m + 3) ^ 2 = m ^ 2 + 6 * m + 5 + 4 := by ring
      omega
    rw [hsub1, hsub2, hsub3, hsub4, hsub5]
    ring

end KS.Challenge
