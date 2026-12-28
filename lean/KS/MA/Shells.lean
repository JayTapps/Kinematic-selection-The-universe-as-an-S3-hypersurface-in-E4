import KS.Defs.MA
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved MA §7 — Shells, Möbius Chart Flow, Lorentz Model, and Theorem 7.8 (`KS.MA.Shells`)

Targets:
- `Challenge/MALemma73.lean` (`T3-MA-Lem73`: `ma_lemma73_unit_normal`, `ma_lemma73_chart_flow`);
- `Challenge/MAProp76.lean` (`T3-MA-Prop76`: `ma_prop76_hyperboloid`, `ma_prop76_metric`,
  `ma_prop76_conformal_factor`, `ma_prop76_timelike_curve`, `ma_prop76_nesting_iff`);
- `Challenge/MAProp71.lean` (`T3-MA-Prop71`: `ma_prop71_prefactor_identity`,
  `ma_prop71_stationary_iff`, `ma_prop71_constant_ratio_family`);
- `Challenge/MATheorem78.lean` (`T3-MA-Thm78`: `ma_theorem78_round_shell_metric`,
  `ma_theorem78_not_in_hyperplane`, `ma_theorem78_curve_unit_speed`, `ma_theorem78_metric_ru`).
-/

namespace KS.Challenge

open KS.Defs

/-! ## Lemma 7.3 (`T3-MA-Lem73`) -/

/-- Lemma 7.3 (preliminary): for `u₃ > 0`, `E > 0` and `n̂` lies on the unit 2-sphere `S²`. -/
theorem ma_lemma73_unit_normal (u₁ u₂ u₃ p q : ℝ) (hu₃ : 0 < u₃) :
    0 < mobiusE u₁ u₂ u₃ p q ∧
    dotProduct (mobiusN u₁ u₂ u₃ p q) (mobiusN u₁ u₂ u₃ p q) = 1 := by
  have hE : 0 < mobiusE u₁ u₂ u₃ p q := by
    unfold mobiusE
    have hnum : 0 < (p - u₁) ^ 2 + (q - u₂) ^ 2 + u₃ ^ 2 := by
      nlinarith [sq_nonneg (p - u₁), sq_nonneg (q - u₂), sq_pos_of_pos hu₃]
    exact div_pos hnum (by linarith)
  refine ⟨hE, ?_⟩
  have hEne : mobiusE u₁ u₂ u₃ p q ≠ 0 := hE.ne'
  simp only [mobiusN, dotProduct, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
  field_simp [hEne]
  unfold mobiusE
  field_simp [hu₃.ne']
  ring

/-- Lemma 7.3 (the chart flow): `E'(r) / E(r) = -W(r) · n̂(r)` identically. -/
theorem ma_lemma73_chart_flow (u₁ u₂ u₃ : ℝ → ℝ) (p q r : ℝ)
    (hu₁ : DifferentiableAt ℝ u₁ r) (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r)
    (hu₃ : 0 < u₃ r) :
    deriv (fun s => mobiusE (u₁ s) (u₂ s) (u₃ s) p q) r / mobiusE (u₁ r) (u₂ r) (u₃ r) p q =
      -dotProduct (chartW u₁ u₂ u₃ r) (mobiusN (u₁ r) (u₂ r) (u₃ r) p q) := by
  have hd1 : HasDerivAt u₁ (deriv u₁ r) r := hu₁.hasDerivAt
  have hd2 : HasDerivAt u₂ (deriv u₂ r) r := hu₂.hasDerivAt
  have hd3 : HasDerivAt u₃ (deriv u₃ r) r := hu₃d.hasDerivAt
  have hp1 : HasDerivAt (fun s => (p - u₁ s) ^ 2) (2 * (p - u₁ r) ^ 1 * (0 - deriv u₁ r)) r :=
    ((hasDerivAt_const r p).sub hd1).pow 2
  have hp2 : HasDerivAt (fun s => (q - u₂ s) ^ 2) (2 * (q - u₂ r) ^ 1 * (0 - deriv u₂ r)) r :=
    ((hasDerivAt_const r q).sub hd2).pow 2
  have hp3 : HasDerivAt (fun s => u₃ s ^ 2) (2 * u₃ r ^ 1 * deriv u₃ r) r := hd3.pow 2
  have hnum : HasDerivAt (fun s => (p - u₁ s) ^ 2 + (q - u₂ s) ^ 2 + u₃ s ^ 2)
      (2 * (p - u₁ r) ^ 1 * (0 - deriv u₁ r) + 2 * (q - u₂ r) ^ 1 * (0 - deriv u₂ r) +
        2 * u₃ r ^ 1 * deriv u₃ r) r := (hp1.add hp2).add hp3
  have hden : HasDerivAt (fun s => 2 * u₃ s) (2 * deriv u₃ r) r := hd3.const_mul 2
  have hE_deriv : HasDerivAt (fun s => mobiusE (u₁ s) (u₂ s) (u₃ s) p q)
      (((2 * (p - u₁ r) ^ 1 * (0 - deriv u₁ r) + 2 * (q - u₂ r) ^ 1 * (0 - deriv u₂ r) +
          2 * u₃ r ^ 1 * deriv u₃ r) * (2 * u₃ r) -
        ((p - u₁ r) ^ 2 + (q - u₂ r) ^ 2 + u₃ r ^ 2) * (2 * deriv u₃ r)) /
        (2 * u₃ r) ^ 2) r := hnum.div hden (by linarith)
  have hEpos := (ma_lemma73_unit_normal (u₁ r) (u₂ r) (u₃ r) p q hu₃).1
  rw [hE_deriv.deriv]
  simp only [chartW, mobiusN, dotProduct, Fin.sum_univ_three, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
  have hEne : mobiusE (u₁ r) (u₂ r) (u₃ r) p q ≠ 0 := hEpos.ne'
  field_simp [hEne, hu₃.ne']
  unfold mobiusE
  field_simp [hu₃.ne']
  ring

/-! ## Proposition 7.6 (`T3-MA-Prop76`) -/

/-- Proposition 7.6(1): `𝒬(V) = 1` for every `u₃ ≠ 0`. -/
theorem ma_prop76_hyperboloid (u₁ u₂ u₃ : ℝ) (hu₃ : u₃ ≠ 0) :
    lorentzQ (lorentzV u₁ u₂ u₃) = 1 := by
  simp only [lorentzQ, lorentzV, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.cons_val_three, Matrix.tail_cons, Matrix.head_cons]
  field_simp [hu₃]
  ring

private lemma hasDerivAt_lorentzV (u₁ u₂ u₃ : ℝ → ℝ) (r : ℝ)
    (hu₁ : DifferentiableAt ℝ u₁ r) (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r)
    (hu₃ : u₃ r ≠ 0) :
    HasDerivAt (fun s => lorentzV (u₁ s) (u₂ s) (u₃ s) 0)
      (-deriv u₃ r / (2 * u₃ r ^ 2)) r ∧
    HasDerivAt (fun s => lorentzV (u₁ s) (u₂ s) (u₃ s) 1)
      ((-deriv u₁ r * u₃ r + u₁ r * deriv u₃ r) / (2 * u₃ r ^ 2)) r ∧
    HasDerivAt (fun s => lorentzV (u₁ s) (u₂ s) (u₃ s) 2)
      ((-deriv u₂ r * u₃ r + u₂ r * deriv u₃ r) / (2 * u₃ r ^ 2)) r ∧
    HasDerivAt (fun s => lorentzV (u₁ s) (u₂ s) (u₃ s) 3)
      (((2 * u₁ r * deriv u₁ r + 2 * u₂ r * deriv u₂ r + 2 * u₃ r * deriv u₃ r) * u₃ r -
          (u₁ r ^ 2 + u₂ r ^ 2 + u₃ r ^ 2) * deriv u₃ r) / (2 * u₃ r ^ 2)) r := by
  have hd1 := hu₁.hasDerivAt
  have hd2 := hu₂.hasDerivAt
  have hd3 := hu₃d.hasDerivAt
  have hden : HasDerivAt (fun s => 2 * u₃ s) (2 * deriv u₃ r) r := hd3.const_mul 2
  have h2ne : 2 * u₃ r ≠ 0 := mul_ne_zero two_ne_zero hu₃
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h := (hasDerivAt_const r (1 : ℝ)).div hden h2ne
    convert h using 1
    · funext s; simp [lorentzV]
    · field_simp [hu₃]; ring
  · have h := hd1.neg.div hden h2ne
    convert h using 1
    · funext s; simp [lorentzV]
    · simp only [Pi.neg_apply]; field_simp [hu₃]; ring
  · have h := hd2.neg.div hden h2ne
    convert h using 1
    · funext s; simp [lorentzV]
    · simp only [Pi.neg_apply]; field_simp [hu₃]; ring
  · have hnum := ((hd1.pow 2).add (hd2.pow 2)).add (hd3.pow 2)
    have h := hnum.div hden h2ne
    convert h using 1
    · funext s; simp [lorentzV]
    · simp only [Pi.add_apply, Pi.pow_apply]; field_simp [hu₃]; ring

/-- Proposition 7.6(2): `-𝒬(V') = (u₁'² + u₂'² + u₃'²) / u₃² = ‖W‖²`. -/
theorem ma_prop76_metric (u₁ u₂ u₃ : ℝ → ℝ) (r : ℝ)
    (hu₁ : DifferentiableAt ℝ u₁ r) (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r)
    (hu₃ : u₃ r ≠ 0) :
    -lorentzQ (fun i => deriv (fun s => lorentzV (u₁ s) (u₂ s) (u₃ s) i) r) =
      dotProduct (chartW u₁ u₂ u₃ r) (chartW u₁ u₂ u₃ r) := by
  obtain ⟨h0, h1, h2, h3⟩ := hasDerivAt_lorentzV u₁ u₂ u₃ r hu₁ hu₂ hu₃d hu₃
  simp only [lorentzQ, chartW, dotProduct, Fin.sum_univ_three, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
  rw [h0.deriv, h1.deriv, h2.deriv, h3.deriv]
  field_simp [hu₃]
  ring

/-- Proposition 7.6(3): `E = (1/2) ℬ(V, N)` with `𝒬(N) = 0`. -/
theorem ma_prop76_conformal_factor (u₁ u₂ u₃ p q : ℝ) (hu₃ : u₃ ≠ 0) :
    lorentzQ (lorentzN p q) = 0 ∧
    mobiusE u₁ u₂ u₃ p q = (1 / 2 : ℝ) * lorentzB (lorentzV u₁ u₂ u₃) (lorentzN p q) := by
  constructor
  · simp [lorentzQ, lorentzN]
  · simp only [mobiusE, lorentzB, lorentzQ, lorentzV, lorentzN, Pi.add_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.cons_val_three,
      Matrix.tail_cons, Matrix.head_cons]
    field_simp [hu₃]
    ring

/-- Proposition 7.6(4): with `𝒴 = Φ V`, `𝒬(𝒴') = Φ'² - Φ² ‖W‖²` and `ℬ(𝒴', V) = Φ'`. -/
theorem ma_prop76_timelike_curve (Φ u₁ u₂ u₃ : ℝ → ℝ) (r : ℝ)
    (hΦ : DifferentiableAt ℝ Φ r) (hu₁ : DifferentiableAt ℝ u₁ r)
    (hu₂ : DifferentiableAt ℝ u₂ r) (hu₃d : DifferentiableAt ℝ u₃ r) (hu₃ : u₃ r ≠ 0) :
    let Y' : Fin 4 → ℝ := fun i => deriv (fun s => Φ s * lorentzV (u₁ s) (u₂ s) (u₃ s) i) r
    lorentzQ Y' = deriv Φ r ^ 2 - Φ r ^ 2 * dotProduct (chartW u₁ u₂ u₃ r) (chartW u₁ u₂ u₃ r) ∧
    lorentzB Y' (lorentzV (u₁ r) (u₂ r) (u₃ r)) = deriv Φ r := by
  obtain ⟨hv0, hv1, hv2, hv3⟩ := hasDerivAt_lorentzV u₁ u₂ u₃ r hu₁ hu₂ hu₃d hu₃
  have hΦ' := hΦ.hasDerivAt
  have hy0 : HasDerivAt (fun s => Φ s * lorentzV (u₁ s) (u₂ s) (u₃ s) 0) _ r := hΦ'.mul hv0
  have hy1 : HasDerivAt (fun s => Φ s * lorentzV (u₁ s) (u₂ s) (u₃ s) 1) _ r := hΦ'.mul hv1
  have hy2 : HasDerivAt (fun s => Φ s * lorentzV (u₁ s) (u₂ s) (u₃ s) 2) _ r := hΦ'.mul hv2
  have hy3 : HasDerivAt (fun s => Φ s * lorentzV (u₁ s) (u₂ s) (u₃ s) 3) _ r := hΦ'.mul hv3
  constructor
  · simp only [lorentzQ, chartW, dotProduct, Fin.sum_univ_three, Matrix.cons_val_zero,
      Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
    rw [hy0.deriv, hy1.deriv, hy2.deriv, hy3.deriv]
    simp only [lorentzV, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.cons_val_three, Matrix.tail_cons, Matrix.head_cons]
    field_simp [hu₃]
    ring
  · simp only [lorentzB, lorentzQ, Pi.add_apply]
    rw [hy0.deriv, hy1.deriv, hy2.deriv, hy3.deriv]
    simp only [lorentzV, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.cons_val_three, Matrix.tail_cons, Matrix.head_cons]
    field_simp [hu₃]
    ring

/-- Proposition 7.6 (nesting criterion): for `Φ > 0`, `H = Φ' + Φ (W · n̂) > 0` for every unit `n̂ ∈ S²`
iff `Φ' > Φ √(W · W)` iff `Φ' > 0` and `Φ'² - Φ² (W · W) > 0`. -/
theorem ma_prop76_nesting_iff (Φ Φ' : ℝ) (W : Fin 3 → ℝ) (hΦ : 0 < Φ) :
    (∀ n : Fin 3 → ℝ, dotProduct n n = 1 → 0 < Φ' + Φ * dotProduct W n) ↔
      Φ * Real.sqrt (dotProduct W W) < Φ' ∧
      (0 < Φ' ∧ 0 < Φ' ^ 2 - Φ ^ 2 * dotProduct W W) := by
  have hWnn : 0 ≤ dotProduct W W := by
    simp only [dotProduct, Fin.sum_univ_three]
    nlinarith [sq_nonneg (W 0), sq_nonneg (W 1), sq_nonneg (W 2)]
  have hsqW : Real.sqrt (dotProduct W W) ^ 2 = dotProduct W W := Real.sq_sqrt hWnn
  have hsqrt_nn : 0 ≤ Real.sqrt (dotProduct W W) := Real.sqrt_nonneg _
  have hequiv : Φ * Real.sqrt (dotProduct W W) < Φ' ↔
      (0 < Φ' ∧ 0 < Φ' ^ 2 - Φ ^ 2 * dotProduct W W) := by
    constructor
    · intro hlt
      have h0 : 0 ≤ Φ * Real.sqrt (dotProduct W W) := mul_nonneg hΦ.le hsqrt_nn
      refine ⟨by linarith, ?_⟩
      have hsq : (Φ * Real.sqrt (dotProduct W W)) ^ 2 < Φ' ^ 2 := by nlinarith
      have hcalc : (Φ * Real.sqrt (dotProduct W W)) ^ 2 = Φ ^ 2 * dotProduct W W := by
        rw [mul_pow, hsqW]
      linarith
    · rintro ⟨hpos, hdiff⟩
      have hcalc : (Φ * Real.sqrt (dotProduct W W)) ^ 2 = Φ ^ 2 * dotProduct W W := by
        rw [mul_pow, hsqW]
      have h0 : 0 ≤ Φ * Real.sqrt (dotProduct W W) := mul_nonneg hΦ.le hsqrt_nn
      nlinarith
  constructor
  · intro hall
    have hlt : Φ * Real.sqrt (dotProduct W W) < Φ' := by
      by_cases hW0 : dotProduct W W = 0
      · have h1 : dotProduct (![1, 0, 0] : Fin 3 → ℝ) ![1, 0, 0] = 1 := by
          simp [dotProduct, Fin.sum_univ_three]
        have hW_zero : W = 0 := by
          funext i
          simp only [Pi.zero_apply]
          simp only [dotProduct, Fin.sum_univ_three] at hW0
          have hi : i = 0 ∨ i = 1 ∨ i = 2 := by fin_cases i <;> simp
          rcases hi with rfl | rfl | rfl <;>
            nlinarith [sq_nonneg (W 0), sq_nonneg (W 1), sq_nonneg (W 2)]
        have hpos := hall ![1, 0, 0] h1
        rw [hW_zero, zero_dotProduct, mul_zero, add_zero] at hpos
        rw [hW0, Real.sqrt_zero, mul_zero]
        exact hpos
      · have hWpos : 0 < dotProduct W W := lt_of_le_of_ne hWnn (Ne.symm hW0)
        set s : ℝ := Real.sqrt (dotProduct W W) with hs_def
        have hspos : 0 < s := Real.sqrt_pos.mpr hWpos
        have hsq_s : s ^ 2 = dotProduct W W := hsqW
        let n : Fin 3 → ℝ := -s⁻¹ • W
        have hn1 : dotProduct n n = 1 := by
          have hsum : W 0 * W 0 + W 1 * W 1 + W 2 * W 2 = s ^ 2 := by
            rw [hsq_s]; simp [dotProduct, Fin.sum_univ_three]
          simp only [n, dotProduct, Pi.smul_apply, smul_eq_mul, Fin.sum_univ_three]
          have hfact : -s⁻¹ * W 0 * (-s⁻¹ * W 0) + -s⁻¹ * W 1 * (-s⁻¹ * W 1) +
              -s⁻¹ * W 2 * (-s⁻¹ * W 2) = (s⁻¹) ^ 2 * (W 0 * W 0 + W 1 * W 1 + W 2 * W 2) := by
            ring
          rw [hfact, hsum]
          field_simp [hspos.ne']
        have hWn : dotProduct W n = -s := by
          have hsum : W 0 * W 0 + W 1 * W 1 + W 2 * W 2 = s ^ 2 := by
            rw [hsq_s]; simp [dotProduct, Fin.sum_univ_three]
          simp only [n, dotProduct, Pi.smul_apply, smul_eq_mul, Fin.sum_univ_three]
          have hfact : W 0 * (-s⁻¹ * W 0) + W 1 * (-s⁻¹ * W 1) + W 2 * (-s⁻¹ * W 2) =
              -s⁻¹ * (W 0 * W 0 + W 1 * W 1 + W 2 * W 2) := by ring
          rw [hfact, hsum]
          field_simp [hspos.ne']
        have hpos := hall n hn1
        rw [hWn] at hpos
        linarith
    exact ⟨hlt, hequiv.mp hlt⟩
  · rintro ⟨hlt, _⟩ n hn
    have hcs : dotProduct W n ^ 2 ≤ dotProduct W W * dotProduct n n := by
      simp only [dotProduct, Fin.sum_univ_three]
      nlinarith [sq_nonneg (W 0 * n 1 - W 1 * n 0),
        sq_nonneg (W 0 * n 2 - W 2 * n 0),
        sq_nonneg (W 1 * n 2 - W 2 * n 1)]
    rw [hn, mul_one, ← hsqW] at hcs
    have hlow : -Real.sqrt (dotProduct W W) ≤ dotProduct W n := by nlinarith
    nlinarith

/-! ## Proposition 7.1 (`T3-MA-Prop71`) -/

private lemma prop71_diff_data {A Φ : ℝ → ℝ} {a b r : ℝ} (hr : r ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b)) :
    DifferentiableAt ℝ A r ∧
    DifferentiableAt ℝ (deriv A) r ∧
    DifferentiableAt ℝ Φ r ∧
    DifferentiableAt ℝ (deriv Φ) r ∧
    DifferentiableAt ℝ (deriv (deriv Φ)) r := by
  have hnhds := isOpen_Ioo.mem_nhds hr
  have hAd : DifferentiableAt ℝ A r :=
    (hA.differentiableOn (by norm_num) r hr).differentiableAt hnhds
  have hA1 : ContDiffOn ℝ 1 (deriv A) (Set.Ioo a b) :=
    hA.deriv_of_isOpen isOpen_Ioo (by norm_num)
  have hA'd : DifferentiableAt ℝ (deriv A) r :=
    (hA1.differentiableOn (by norm_num) r hr).differentiableAt hnhds
  have hΦd : DifferentiableAt ℝ Φ r :=
    (hΦ.differentiableOn (by norm_num) r hr).differentiableAt hnhds
  have hΦ1 : ContDiffOn ℝ 2 (deriv Φ) (Set.Ioo a b) :=
    hΦ.deriv_of_isOpen isOpen_Ioo (by norm_num)
  have hΦ'd : DifferentiableAt ℝ (deriv Φ) r :=
    (hΦ1.differentiableOn (by norm_num) r hr).differentiableAt hnhds
  have hΦ2 : ContDiffOn ℝ 1 (deriv (deriv Φ)) (Set.Ioo a b) :=
    hΦ1.deriv_of_isOpen isOpen_Ioo (by norm_num)
  have hΦ''d : DifferentiableAt ℝ (deriv (deriv Φ)) r :=
    (hΦ2.differentiableOn (by norm_num) r hr).differentiableAt hnhds
  exact ⟨hAd, hA'd, hΦd, hΦ'd, hΦ''d⟩

private lemma hasDerivAt_sqrt_comp {f : ℝ → ℝ} {f' r : ℝ}
    (hf : HasDerivAt f f' r) (hpos : 0 < f r) :
    HasDerivAt (fun s => Real.sqrt (f s)) (f' / (2 * Real.sqrt (f r))) r := by
  have hrpow : HasDerivAt (fun s => (f s) ^ (1 / 2 : ℝ))
      ((1 / 2 : ℝ) * (f r) ^ ((1 / 2 : ℝ) - 1) * f') r :=
    (Real.hasDerivAt_rpow_const (Or.inl hpos.ne')).comp r hf
  convert hrpow using 1
  · funext s; exact Real.sqrt_eq_rpow (f s)
  · have h1 : (f r) ^ ((1 / 2 : ℝ) - 1) = (Real.sqrt (f r))⁻¹ := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_neg hpos.le]; congr 1; norm_num
    rw [h1]; ring

private lemma hasDerivAt_shellQ {A Φ : ℝ → ℝ} {a b r : ℝ} (hr : r ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : 0 < A r ∧ 0 < Φ r) :
    HasDerivAt (shellQ A Φ)
      ((2 * deriv Φ r / Φ r) * (shellP A Φ r - shellQ A Φ r)) r := by
  obtain ⟨hAd, _, hΦd, hΦ'd, _⟩ := prop71_diff_data hr hA hΦ
  have h1 := (hAd.hasDerivAt.pow 2).sub (hΦ'd.hasDerivAt.pow 2)
  have h2 := (hAd.hasDerivAt.pow 2).mul (hΦd.hasDerivAt.pow 2)
  have hden : A r ^ 2 * Φ r ^ 2 ≠ 0 :=
    mul_ne_zero (pow_ne_zero 2 hpos.1.ne') (pow_ne_zero 2 hpos.2.ne')
  have hq := h1.div h2 hden
  convert hq using 1
  · funext s; simp [shellQ]
  · simp only [shellQ, shellP, Pi.mul_apply, Pi.sub_apply, Pi.pow_apply]
    field_simp [hpos.1.ne', hpos.2.ne']
    ring

private lemma hasDerivAt_kappaSph {A Φ : ℝ → ℝ} {a b r : ℝ} (hr : r ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : 0 < A r ∧ 0 < Φ r ∧ 0 < shellQ A Φ r) :
    HasDerivAt (kappaSph A Φ)
      ((deriv Φ r / Φ r) * (kappaMer A Φ r - kappaSph A Φ r)) r := by
  have hQ := hasDerivAt_shellQ hr hA hΦ ⟨hpos.1, hpos.2.1⟩
  have hsqrt := hasDerivAt_sqrt_comp hQ hpos.2.2
  change HasDerivAt (fun s => Real.sqrt (shellQ A Φ s)) _ r
  convert hsqrt using 1
  simp only [kappaSph, kappaMer]
  have hs : Real.sqrt (shellQ A Φ r) ≠ 0 := (Real.sqrt_pos.mpr hpos.2.2).ne'
  have hsq : Real.sqrt (shellQ A Φ r) ^ 2 = shellQ A Φ r := Real.sq_sqrt hpos.2.2.le
  set sQ : ℝ := Real.sqrt (shellQ A Φ r)
  rw [← hsq]
  field_simp [hpos.2.1.ne', hs] <;> ring

private lemma differentiableAt_shellP {A Φ : ℝ → ℝ} {a b r : ℝ} (hr : r ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : 0 < A r ∧ 0 < Φ r) :
    DifferentiableAt ℝ (shellP A Φ) r := by
  obtain ⟨hAd, hA'd, hΦd, hΦ'd, hΦ''d⟩ := prop71_diff_data hr hA hΦ
  have hnum : DifferentiableAt ℝ (fun s => deriv A s * deriv Φ s - A s * deriv (deriv Φ) s) r :=
    (hA'd.mul hΦ'd).sub (hAd.mul hΦ''d)
  have hden : DifferentiableAt ℝ (fun s => A s ^ 3 * Φ s) r := (hAd.pow 3).mul hΦd
  have hne : A r ^ 3 * Φ r ≠ 0 := mul_ne_zero (pow_ne_zero 3 hpos.1.ne') hpos.2.ne'
  exact hnum.div hden hne

/-- Proposition 7.1(1): on the positive branch (`A, Φ, Q, P > 0`),
`𝒟(r) = (1 / κ_mer(r)) * ∂_r ln(κ_mer(r) / κ_sph(r))`. -/
theorem ma_prop71_prefactor_identity (A Φ : ℝ → ℝ) (a b r : ℝ) (hr : r ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : ∀ s ∈ Set.Ioo a b, 0 < A s ∧ 0 < Φ s ∧ 0 < shellQ A Φ s ∧ 0 < shellP A Φ s) :
    shellPrefactorD A Φ r =
      (1 / kappaMer A Φ r) * deriv (fun s => Real.log (kappaMer A Φ s / kappaSph A Φ s)) r := by
  have hrp := hpos r hr
  have hQpos := hrp.2.2.1
  have hPpos := hrp.2.2.2
  have hApos := hrp.1
  have hΦpos := hrp.2.1
  have hsQ_pos : 0 < Real.sqrt (shellQ A Φ r) := Real.sqrt_pos.mpr hQpos
  have hks_d := hasDerivAt_kappaSph hr hA hΦ ⟨hApos, hΦpos, hQpos⟩
  have hPd : DifferentiableAt ℝ (shellP A Φ) r := differentiableAt_shellP hr hA hΦ ⟨hApos, hΦpos⟩
  have hQ_d := hasDerivAt_shellQ hr hA hΦ ⟨hApos, hΦpos⟩
  -- Differentiate f(s) = √Q(s) / P(s) = 1 / κ_mer(s)
  have hf_d : HasDerivAt (fun s => Real.sqrt (shellQ A Φ s) / shellP A Φ s)
      ((deriv (kappaSph A Φ) r * shellP A Φ r - Real.sqrt (shellQ A Φ r) * deriv (shellP A Φ) r) /
        shellP A Φ r ^ 2) r := by
    have h1 : HasDerivAt (fun s => Real.sqrt (shellQ A Φ s)) (deriv (kappaSph A Φ) r) r := by
      rw [hks_d.deriv]; exact hks_d
    exact h1.div hPd.hasDerivAt hPpos.ne'
  -- Differentiate ratio R(s) = κ_mer(s) / κ_sph(s) = P(s) / Q(s)
  have hratio_eq : (fun s => kappaMer A Φ s / kappaSph A Φ s) =ᶠ[nhds r]
      (fun s => shellP A Φ s / shellQ A Φ s) := by
    filter_upwards [isOpen_Ioo.mem_nhds hr] with s hs
    have hsq : Real.sqrt (shellQ A Φ s) * Real.sqrt (shellQ A Φ s) = shellQ A Φ s :=
      Real.mul_self_sqrt (hpos s hs).2.2.1.le
    simp only [kappaMer, kappaSph, div_div, hsq]
  have hratio_d : HasDerivAt (fun s => shellP A Φ s / shellQ A Φ s)
      ((deriv (shellP A Φ) r * shellQ A Φ r - shellP A Φ r * deriv (shellQ A Φ) r) /
        shellQ A Φ r ^ 2) r :=
    hPd.hasDerivAt.div hQ_d.differentiableAt.hasDerivAt hQpos.ne'
  have hlog_d : HasDerivAt (fun s => Real.log (shellP A Φ s / shellQ A Φ s))
      (((deriv (shellP A Φ) r * shellQ A Φ r - shellP A Φ r * deriv (shellQ A Φ) r) /
        shellQ A Φ r ^ 2) / (shellP A Φ r / shellQ A Φ r)) r :=
    hratio_d.log (div_pos hPpos hQpos).ne'
  have hlog_eq : deriv (fun s => Real.log (kappaMer A Φ s / kappaSph A Φ s)) r =
      deriv (fun s => Real.log (shellP A Φ s / shellQ A Φ s)) r :=
    Filter.EventuallyEq.deriv_eq (hratio_eq.mono fun s hs => congrArg Real.log hs)
  rw [hlog_eq, hlog_d.deriv]
  unfold shellPrefactorD
  rw [hf_d.deriv, hks_d.deriv, hQ_d.deriv]
  -- Simplify √(A² - Φ'²) = A * Φ * √Q
  have hdiff_eq : A r ^ 2 - deriv Φ r ^ 2 = (A r * Φ r) ^ 2 * shellQ A Φ r := by
    unfold shellQ
    field_simp [hApos.ne', hΦpos.ne']
  have hsqrt_diff : Real.sqrt (A r ^ 2 - deriv Φ r ^ 2) = A r * Φ r * Real.sqrt (shellQ A Φ r) := by
    rw [hdiff_eq, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (mul_pos hApos hΦpos).le]
  rw [hsqrt_diff]
  simp only [kappaMer, kappaSph]
  have hsqQ : Real.sqrt (shellQ A Φ r) ^ 2 = shellQ A Φ r := Real.sq_sqrt hQpos.le
  set sQ : ℝ := Real.sqrt (shellQ A Φ r)
  rw [← hsqQ]
  field_simp [hApos.ne', hΦpos.ne', hPpos.ne', hsQ_pos.ne'] <;> ring

/-- Proposition 7.1(2): `𝒟(r₀) = 0` iff the ratio `κ_mer / κ_sph` is stationary at `r₀`. -/
theorem ma_prop71_stationary_iff (A Φ : ℝ → ℝ) (a b r₀ : ℝ) (hr₀ : r₀ ∈ Set.Ioo a b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : ∀ s ∈ Set.Ioo a b, 0 < A s ∧ 0 < Φ s ∧ 0 < shellQ A Φ s ∧ 0 < shellP A Φ s) :
    shellPrefactorD A Φ r₀ = 0 ↔
      deriv (fun s => kappaMer A Φ s / kappaSph A Φ s) r₀ = 0 := by
  rw [ma_prop71_prefactor_identity A Φ a b r₀ hr₀ hA hΦ hpos]
  have hrp := hpos r₀ hr₀
  have hkm : 0 < kappaMer A Φ r₀ := div_pos hrp.2.2.2 (Real.sqrt_pos.mpr hrp.2.2.1)
  have hks : 0 < kappaSph A Φ r₀ := Real.sqrt_pos.mpr hrp.2.2.1
  have hrat_pos : 0 < kappaMer A Φ r₀ / kappaSph A Φ r₀ := div_pos hkm hks
  have hrat_eq : (fun s => kappaMer A Φ s / kappaSph A Φ s) =ᶠ[nhds r₀]
      (fun s => shellP A Φ s / shellQ A Φ s) := by
    filter_upwards [isOpen_Ioo.mem_nhds hr₀] with s hs
    have hsq : Real.sqrt (shellQ A Φ s) * Real.sqrt (shellQ A Φ s) = shellQ A Φ s :=
      Real.mul_self_sqrt (hpos s hs).2.2.1.le
    simp only [kappaMer, kappaSph, div_div, hsq]
  have hPd := differentiableAt_shellP hr₀ hA hΦ ⟨hrp.1, hrp.2.1⟩
  have hQd := (hasDerivAt_shellQ hr₀ hA hΦ ⟨hrp.1, hrp.2.1⟩).differentiableAt
  have hrat_diff : DifferentiableAt ℝ (fun s => kappaMer A Φ s / kappaSph A Φ s) r₀ :=
    (hPd.div hQd hrp.2.2.1.ne').congr_of_eventuallyEq hrat_eq
  have hlog_d : HasDerivAt (fun s => Real.log (kappaMer A Φ s / kappaSph A Φ s))
      (deriv (fun s => kappaMer A Φ s / kappaSph A Φ s) r₀ /
        (kappaMer A Φ r₀ / kappaSph A Φ r₀)) r₀ :=
    hrat_diff.hasDerivAt.log hrat_pos.ne'
  rw [hlog_d.deriv]
  have hinv_ne : (1 / kappaMer A Φ r₀) ≠ 0 := one_div_ne_zero hkm.ne'
  constructor
  · intro h0
    have h1 := (mul_eq_zero.mp h0).resolve_left hinv_ne
    exact (div_eq_zero_iff.mp h1).resolve_right hrat_pos.ne'
  · intro h0
    rw [h0, zero_div, mul_zero]

/-- Proposition 7.1(3): on an open interval `Ioo a b` of the positive branch,
`𝒟 ≡ 0` iff `Φ'² = A² (1 - C₀² Φ^{2c})` for constants `c > 0, C₀ > 0`. -/
theorem ma_prop71_constant_ratio_family (A Φ : ℝ → ℝ) (a b : ℝ) (hab : a < b)
    (hA : ContDiffOn ℝ 2 A (Set.Ioo a b)) (hΦ : ContDiffOn ℝ 3 Φ (Set.Ioo a b))
    (hpos : ∀ s ∈ Set.Ioo a b, 0 < A s ∧ 0 < Φ s ∧ 0 < shellQ A Φ s ∧ 0 < shellP A Φ s) :
    (∀ s ∈ Set.Ioo a b, shellPrefactorD A Φ s = 0) ↔
      ∃ c C₀ : ℝ, 0 < c ∧ 0 < C₀ ∧
        ∀ s ∈ Set.Ioo a b, deriv Φ s ^ 2 = A s ^ 2 * (1 - C₀ ^ 2 * (Φ s) ^ (2 * c)) := by
  have hmid : (a + b) / 2 ∈ Set.Ioo a b := ⟨by linarith, by linarith⟩
  constructor
  · intro hD
    have hrat_diffOn : DifferentiableOn ℝ (fun s => kappaMer A Φ s / kappaSph A Φ s) (Set.Ioo a b) := by
      intro s hs
      have hsp := hpos s hs
      have hPd := differentiableAt_shellP hs hA hΦ ⟨hsp.1, hsp.2.1⟩
      have hQd := (hasDerivAt_shellQ hs hA hΦ ⟨hsp.1, hsp.2.1⟩).differentiableAt
      have heq : (fun t => kappaMer A Φ t / kappaSph A Φ t) =ᶠ[nhds s]
          (fun t => shellP A Φ t / shellQ A Φ t) := by
        filter_upwards [isOpen_Ioo.mem_nhds hs] with t ht
        have hsq : Real.sqrt (shellQ A Φ t) * Real.sqrt (shellQ A Φ t) = shellQ A Φ t :=
          Real.mul_self_sqrt (hpos t ht).2.2.1.le
        simp only [kappaMer, kappaSph, div_div, hsq]
      exact ((hPd.div hQd hsp.2.2.1.ne').congr_of_eventuallyEq heq).differentiableWithinAt
    have hrat_d0 : (Set.Ioo a b).EqOn (deriv (fun s => kappaMer A Φ s / kappaSph A Φ s)) 0 :=
      fun s hs => (ma_prop71_stationary_iff A Φ a b s hs hA hΦ hpos).mp (hD s hs)
    obtain ⟨c, hc_eq⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero isPreconnected_Ioo hrat_diffOn hrat_d0
    have hc_pos : 0 < c := by
      rw [← hc_eq _ hmid]
      have hm := hpos _ hmid
      exact div_pos (div_pos hm.2.2.2 (Real.sqrt_pos.mpr hm.2.2.1)) (Real.sqrt_pos.mpr hm.2.2.1)
    let g : ℝ → ℝ := fun s => kappaSph A Φ s * (Φ s) ^ (1 - c)
    have hg_d : ∀ s ∈ Set.Ioo a b, HasDerivAt g 0 s := by
      intro s hs
      have hsp := hpos s hs
      have hks_d := hasDerivAt_kappaSph hs hA hΦ ⟨hsp.1, hsp.2.1, hsp.2.2.1⟩
      obtain ⟨_, _, hΦd, _, _⟩ := prop71_diff_data hs hA hΦ
      have hrpow_d : HasDerivAt (fun t => (Φ t) ^ (1 - c))
          ((1 - c) * (Φ s) ^ (1 - c - 1) * deriv Φ s) s :=
        (Real.hasDerivAt_rpow_const (Or.inl hsp.2.1.ne')).comp s hΦd.hasDerivAt
      have hprod := hks_d.mul hrpow_d
      convert hprod using 1
      have hkm_eq : kappaMer A Φ s = c * kappaSph A Φ s := by
        have h1 := hc_eq s hs
        have hks_ne : kappaSph A Φ s ≠ 0 := (Real.sqrt_pos.mpr hsp.2.2.1).ne'
        exact (div_eq_iff hks_ne).mp h1
      have hrpow_rel : (Φ s) ^ (1 - c) = Φ s * (Φ s) ^ (1 - c - 1) := by
        have h1 : (1 - c : ℝ) = 1 + (1 - c - 1) := by ring
        conv_lhs => rw [h1, Real.rpow_add hsp.2.1, Real.rpow_one]
      rw [hkm_eq, hrpow_rel]
      field_simp [hsp.2.1.ne']
      ring
    have hg_diffOn : DifferentiableOn ℝ g (Set.Ioo a b) :=
      fun s hs => (hg_d s hs).differentiableAt.differentiableWithinAt
    have hg_d0 : (Set.Ioo a b).EqOn (deriv g) 0 := fun s hs => (hg_d s hs).deriv
    obtain ⟨C₀, hC₀_eq⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero isPreconnected_Ioo hg_diffOn hg_d0
    have hC₀_pos : 0 < C₀ := by
      rw [← hC₀_eq _ hmid]
      have hm := hpos _ hmid
      exact mul_pos (Real.sqrt_pos.mpr hm.2.2.1) (Real.rpow_pos_of_pos hm.2.1 _)
    refine ⟨c, C₀, hc_pos, hC₀_pos, ?_⟩
    intro s hs
    have hsp := hpos s hs
    have hgs : kappaSph A Φ s * (Φ s) ^ (1 - c) = C₀ := hC₀_eq s hs
    have hsq : shellQ A Φ s * (Φ s) ^ (2 - 2 * c) = C₀ ^ 2 := by
      have h1 := congrArg (fun x : ℝ => x ^ 2) hgs
      rw [mul_pow, kappaSph, Real.sq_sqrt hsp.2.2.1.le, ← Real.rpow_natCast ((Φ s) ^ (1 - c)) 2,
        ← Real.rpow_mul hsp.2.1.le] at h1
      have hexp : (1 - c) * (2 : ℕ) = 2 - 2 * c := by push_cast; ring
      rw [hexp] at h1
      exact h1
    have hpow_mul : (Φ s) ^ (2 - 2 * c) * (Φ s) ^ (2 * c) = Φ s ^ 2 := by
      rw [← Real.rpow_add hsp.2.1]
      have : (2 - 2 * c) + 2 * c = (2 : ℕ) := by push_cast; ring
      rw [this, Real.rpow_natCast]
    have hQeq : shellQ A Φ s * Φ s ^ 2 = C₀ ^ 2 * (Φ s) ^ (2 * c) := by
      calc shellQ A Φ s * Φ s ^ 2
          = shellQ A Φ s * ((Φ s) ^ (2 - 2 * c) * (Φ s) ^ (2 * c)) := by rw [hpow_mul]
        _ = (shellQ A Φ s * (Φ s) ^ (2 - 2 * c)) * (Φ s) ^ (2 * c) := by ring
        _ = C₀ ^ 2 * (Φ s) ^ (2 * c) := by rw [hsq]
    have hQdef : shellQ A Φ s * (A s ^ 2 * Φ s ^ 2) = A s ^ 2 - deriv Φ s ^ 2 := by
      unfold shellQ
      have hne : A s ^ 2 * Φ s ^ 2 ≠ 0 :=
        mul_ne_zero (pow_ne_zero 2 hsp.1.ne') (pow_ne_zero 2 hsp.2.1.ne')
      exact div_mul_cancel₀ _ hne
    nlinarith
  · rintro ⟨c, C₀, hc_pos, hC₀_pos, hfam⟩
    have hP_eq_of_ne : ∀ s ∈ Set.Ioo a b, deriv Φ s ≠ 0 → shellP A Φ s = c * shellQ A Φ s := by
      intro s hs hdΦ_ne
      have hsp := hpos s hs
      obtain ⟨hAd, _, hΦd, hΦ'd, _⟩ := prop71_diff_data hs hA hΦ
      have hEq : (fun t => deriv Φ t ^ 2) =ᶠ[nhds s]
          (fun t => A t ^ 2 * (1 - C₀ ^ 2 * (Φ t) ^ (2 * c))) := by
        filter_upwards [isOpen_Ioo.mem_nhds hs] with t ht using hfam t ht
      have hL : HasDerivAt (fun t => deriv Φ t ^ 2) (2 * deriv Φ s * deriv (deriv Φ) s) s := by
        convert hΦ'd.hasDerivAt.mul hΦ'd.hasDerivAt using 1
        · funext t; simp only [Pi.mul_apply]; ring
        · ring
      have hrpow_d : HasDerivAt (fun t => (Φ t) ^ (2 * c))
          (2 * c * (Φ s) ^ (2 * c - 1) * deriv Φ s) s :=
        (Real.hasDerivAt_rpow_const (Or.inl hsp.2.1.ne')).comp s hΦd.hasDerivAt
      have hA2 : HasDerivAt (fun t => A t ^ 2) (2 * A s * deriv A s) s := by
        convert hAd.hasDerivAt.mul hAd.hasDerivAt using 1
        · funext t; simp only [Pi.mul_apply]; ring
        · ring
      have hR : HasDerivAt (fun t => A t ^ 2 * (1 - C₀ ^ 2 * (Φ t) ^ (2 * c)))
          ((2 * A s * deriv A s) * (1 - C₀ ^ 2 * (Φ s) ^ (2 * c)) +
            A s ^ 2 * (0 - C₀ ^ 2 * (2 * c * (Φ s) ^ (2 * c - 1) * deriv Φ s))) s :=
        hA2.mul ((hasDerivAt_const s (1 : ℝ)).sub (hrpow_d.const_mul (C₀ ^ 2)))
      have hderiv_eq : 2 * deriv Φ s * deriv (deriv Φ) s =
          (2 * A s * deriv A s) * (1 - C₀ ^ 2 * (Φ s) ^ (2 * c)) +
            A s ^ 2 * (0 - C₀ ^ 2 * (2 * c * (Φ s) ^ (2 * c - 1) * deriv Φ s)) := by
        have h1 := hEq.deriv_eq
        rw [hL.deriv, hR.deriv] at h1
        exact h1
      have hΦs := hfam s hs
      have hpow_rel : Φ s * (Φ s) ^ (2 * c - 1) = (Φ s) ^ (2 * c) := by
        have h1 : (2 * c : ℝ) = 1 + (2 * c - 1) := by ring
        conv_rhs => rw [h1, Real.rpow_add hsp.2.1, Real.rpow_one]
      have hQ_val : shellQ A Φ s = C₀ ^ 2 * (Φ s) ^ (2 * c) / Φ s ^ 2 := by
        unfold shellQ
        rw [hΦs]
        field_simp [hsp.1.ne', hsp.2.1.ne']
        ring
      rw [hQ_val]
      unfold shellP
      have h5 : (Φ s) ^ (2 * c - 1) = (Φ s) ^ (2 * c) / Φ s :=
        eq_div_of_mul_eq hsp.2.1.ne' (by rw [mul_comm]; exact hpow_rel)
      have h6 : 1 - C₀ ^ 2 * (Φ s) ^ (2 * c) = deriv Φ s ^ 2 / A s ^ 2 :=
        eq_div_of_mul_eq (pow_ne_zero 2 hsp.1.ne') (by rw [mul_comm]; exact hΦs.symm)
      rw [h5, h6] at hderiv_eq
      have hmul : A s ^ 2 * Φ s * (2 * deriv Φ s * deriv (deriv Φ) s) =
          2 * A s * deriv A s * deriv Φ s ^ 2 * Φ s -
            2 * c * A s ^ 4 * C₀ ^ 2 * (Φ s) ^ (2 * c) * deriv Φ s := by
        rw [hderiv_eq]
        field_simp [hsp.1.ne', hsp.2.1.ne'] <;> ring
      have hclear : A s * (2 * deriv Φ s * (deriv A s * deriv Φ s * Φ s - A s * deriv (deriv Φ) s * Φ s -
          c * A s ^ 3 * C₀ ^ 2 * (Φ s) ^ (2 * c))) = 0 := by
        calc A s * (2 * deriv Φ s * (deriv A s * deriv Φ s * Φ s - A s * deriv (deriv Φ) s * Φ s -
              c * A s ^ 3 * C₀ ^ 2 * (Φ s) ^ (2 * c)))
            = (2 * A s * deriv A s * deriv Φ s ^ 2 * Φ s -
                2 * c * A s ^ 4 * C₀ ^ 2 * (Φ s) ^ (2 * c) * deriv Φ s) -
              A s ^ 2 * Φ s * (2 * deriv Φ s * deriv (deriv Φ) s) := by ring
          _ = 0 := by rw [← hmul, sub_self]
      have hkey : 2 * deriv Φ s * (deriv A s * deriv Φ s * Φ s - A s * deriv (deriv Φ) s * Φ s -
          c * A s ^ 3 * C₀ ^ 2 * (Φ s) ^ (2 * c)) = 0 :=
        (mul_eq_zero.mp hclear).resolve_left hsp.1.ne'
      have hfac : deriv A s * deriv Φ s * Φ s - A s * deriv (deriv Φ) s * Φ s =
          c * A s ^ 3 * C₀ ^ 2 * (Φ s) ^ (2 * c) :=
        sub_eq_zero.mp ((mul_eq_zero.mp hkey).resolve_left (mul_ne_zero two_ne_zero hdΦ_ne))
      rw [← mul_div_assoc, div_eq_div_iff (mul_ne_zero (pow_ne_zero 3 hsp.1.ne') hsp.2.1.ne')
        (pow_ne_zero 2 hsp.2.1.ne')]
      calc (deriv A s * deriv Φ s - A s * deriv (deriv Φ) s) * Φ s ^ 2
          = (deriv A s * deriv Φ s * Φ s - A s * deriv (deriv Φ) s * Φ s) * Φ s := by ring
        _ = (c * A s ^ 3 * C₀ ^ 2 * (Φ s) ^ (2 * c)) * Φ s := by rw [hfac]
        _ = c * (C₀ ^ 2 * (Φ s) ^ (2 * c)) * (A s ^ 3 * Φ s) := by ring
    have hP_eq_all : ∀ s ∈ Set.Ioo a b, shellP A Φ s = c * shellQ A Φ s := by
      intro s hs
      by_cases hdΦ : deriv Φ s = 0
      · have hsp := hpos s hs
        have hΦ''_neg : deriv (deriv Φ) s < 0 := by
          have hP := hsp.2.2.2
          unfold shellP at hP
          rw [hdΦ, mul_zero, zero_sub] at hP
          have hden : 0 < A s ^ 3 * Φ s := mul_pos (pow_pos hsp.1 3) hsp.2.1
          have hnum : 0 < -(A s * deriv (deriv Φ) s) := by
            have := (div_pos_iff_of_pos_right hden).mp hP
            linarith
          nlinarith
        obtain ⟨_, _, _, hΦ'd, _⟩ := prop71_diff_data hs hA hΦ
        have hev_ne : ∀ᶠ t in nhdsWithin s (Set.Ioi s), deriv Φ t ≠ 0 := by
          have hslope : Filter.Tendsto (slope (deriv Φ) s) (nhdsWithin s (Set.Ioi s))
              (nhds (deriv (deriv Φ) s)) :=
            (hasDerivAt_iff_tendsto_slope.mp hΦ'd.hasDerivAt).mono_left (nhdsGT_le_nhdsNE s)
          have hlt0 := hslope.eventually (gt_mem_nhds hΦ''_neg)
          filter_upwards [hlt0] with t ht
          intro h0
          simp only [slope, vsub_eq_sub, smul_eq_mul, hdΦ, h0, sub_self, mul_zero] at ht
          exact lt_irrefl 0 ht
        have hPd := differentiableAt_shellP hs hA hΦ ⟨hsp.1, hsp.2.1⟩
        have hQd := (hasDerivAt_shellQ hs hA hΦ ⟨hsp.1, hsp.2.1⟩).differentiableAt
        have hcont : ContinuousAt (fun t => shellP A Φ t - c * shellQ A Φ t) s :=
          hPd.continuousAt.sub (hQd.continuousAt.const_mul c)
        have hev_zero : ∀ᶠ t in nhdsWithin s (Set.Ioi s), shellP A Φ t - c * shellQ A Φ t = 0 := by
          filter_upwards [hev_ne, nhdsWithin_le_nhds (isOpen_Ioo.mem_nhds hs)] with t htne htI
          rw [hP_eq_of_ne t htI htne, sub_self]
        have hlim0 : Filter.Tendsto (fun t => shellP A Φ t - c * shellQ A Φ t)
            (nhdsWithin s (Set.Ioi s)) (nhds 0) :=
          tendsto_const_nhds.congr' (hev_zero.mono fun t ht => ht.symm)
        have hlim_val : Filter.Tendsto (fun t => shellP A Φ t - c * shellQ A Φ t)
            (nhdsWithin s (Set.Ioi s)) (nhds (shellP A Φ s - c * shellQ A Φ s)) :=
          hcont.tendsto.mono_left nhdsWithin_le_nhds
        have hsub0 : shellP A Φ s - c * shellQ A Φ s = 0 :=
          tendsto_nhds_unique hlim_val hlim0
        linarith
      · exact hP_eq_of_ne s hs hdΦ
    intro s hs
    rw [ma_prop71_stationary_iff A Φ a b s hs hA hΦ hpos]
    have hev_c : (fun t => kappaMer A Φ t / kappaSph A Φ t) =ᶠ[nhds s] (fun _ => c) := by
      filter_upwards [isOpen_Ioo.mem_nhds hs] with t ht
      have hsq : Real.sqrt (shellQ A Φ t) * Real.sqrt (shellQ A Φ t) = shellQ A Φ t :=
        Real.mul_self_sqrt (hpos t ht).2.2.1.le
      simp only [kappaMer, kappaSph, div_div, hsq, hP_eq_all t ht]
      exact mul_div_cancel_right₀ c (hpos t ht).2.2.1.ne'
    rw [hev_c.deriv_eq, deriv_const]

/-! ## Theorem 7.8 (`T3-MA-Thm78`) -/

private lemma hasDerivAt_embed78_u (f g : ℝ → ℝ) (r u φ : ℝ) (hu : u ^ 2 < 1)
    (hf : DifferentiableAt ℝ f u) (hg : DifferentiableAt ℝ g u) :
    HasDerivAt (fun s => embed78 f g r s φ 0)
      (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.cos φ) u ∧
    HasDerivAt (fun s => embed78 f g r s φ 1)
      (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.sin φ) u ∧
    HasDerivAt (fun s => embed78 f g r s φ 2) (r * deriv f u) u ∧
    HasDerivAt (fun s => embed78 f g r s φ 3) (r * deriv g u) u := by
  have h1u : 0 < 1 - u ^ 2 := by linarith
  have hsq_d : HasDerivAt (fun s => Real.sqrt (1 - s ^ 2)) (-u / Real.sqrt (1 - u ^ 2)) u := by
    have hinner : HasDerivAt (fun s => 1 - s ^ 2) (-(2 * u)) u := by
      convert (hasDerivAt_const u (1 : ℝ)).sub ((hasDerivAt_id u).mul (hasDerivAt_id u)) using 1
      · funext s; simp only [Pi.sub_apply, Pi.mul_apply, Pi.pow_apply, id_eq]; ring
      · simp only [id_eq]; ring
    have hcomp := hasDerivAt_sqrt_comp hinner h1u
    convert hcomp using 1
    field_simp [(Real.sqrt_pos.mpr h1u).ne']
  refine ⟨?_, ?_, ?_, ?_⟩
  · convert (hsq_d.const_mul r).mul_const (Real.cos φ) using 1
    funext s; simp [embed78]
  · convert (hsq_d.const_mul r).mul_const (Real.sin φ) using 1
    funext s; simp [embed78]
  · convert hf.hasDerivAt.const_mul r using 1
    funext s; simp [embed78]
  · convert (hasDerivAt_const u (Real.sqrt (1 - r ^ 2))).add (hg.hasDerivAt.const_mul r) using 1
    · funext s; simp [embed78]
    · ring

private lemma hasDerivAt_embed78_φ (f g : ℝ → ℝ) (r u φ : ℝ) :
    HasDerivAt (fun t => embed78 f g r u t 0) (-(r * Real.sqrt (1 - u ^ 2) * Real.sin φ)) φ ∧
    HasDerivAt (fun t => embed78 f g r u t 1) (r * Real.sqrt (1 - u ^ 2) * Real.cos φ) φ ∧
    HasDerivAt (fun t => embed78 f g r u t 2) 0 φ ∧
    HasDerivAt (fun t => embed78 f g r u t 3) 0 φ := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h := (Real.hasDerivAt_cos φ).const_mul (r * Real.sqrt (1 - u ^ 2))
    convert h using 1
    · funext t; simp [embed78, mul_assoc]
    · ring
  · have h := (Real.hasDerivAt_sin φ).const_mul (r * Real.sqrt (1 - u ^ 2))
    convert h using 1
    funext t; simp [embed78, mul_assoc]
  · convert hasDerivAt_const φ (r * f u) using 1
    funext t; simp [embed78]
  · convert hasDerivAt_const φ (Real.sqrt (1 - r ^ 2) + r * g u) using 1
    funext t; simp [embed78]

/-- Theorem 7.8(1): for a unit-speed plane curve `(f, g)` (`f'² + g'² = 1`), on every shell `r = const`
with `|u| < 1`, the induced shell metric components are
`g_{uu} = r² / (1 - u²)`, `g_{uφ} = 0`, `g_{φφ} = r² (1 - u²)`. -/
theorem ma_theorem78_round_shell_metric (f g : ℝ → ℝ) (r u φ : ℝ)
    (hu : u ^ 2 < 1)
    (hf : DifferentiableAt ℝ f u) (hg : DifferentiableAt ℝ g u)
    (hspeed : deriv f u ^ 2 + deriv g u ^ 2 = 1) :
    let Xu : Fin 4 → ℝ := fun i => deriv (fun s => embed78 f g r s φ i) u
    let Xφ : Fin 4 → ℝ := fun i => deriv (fun t => embed78 f g r u t i) φ
    dotProduct Xu Xu = r ^ 2 / (1 - u ^ 2) ∧
    dotProduct Xu Xφ = 0 ∧
    dotProduct Xφ Xφ = r ^ 2 * (1 - u ^ 2) := by
  obtain ⟨hu0, hu1, hu2, hu3⟩ := hasDerivAt_embed78_u f g r u φ hu hf hg
  obtain ⟨hφ0, hφ1, hφ2, hφ3⟩ := hasDerivAt_embed78_φ f g r u φ
  have h1u : 0 < 1 - u ^ 2 := by linarith
  have hsq : Real.sqrt (1 - u ^ 2) ^ 2 = 1 - u ^ 2 := Real.sq_sqrt h1u.le
  have hsc : Real.sin φ ^ 2 + Real.cos φ ^ 2 = 1 := Real.sin_sq_add_cos_sq φ
  refine ⟨?_, ?_, ?_⟩
  · simp only [dotProduct, Fin.sum_univ_four]
    rw [hu0.deriv, hu1.deriv, hu2.deriv, hu3.deriv]
    have hfactor : r * (-u / Real.sqrt (1 - u ^ 2)) * Real.cos φ *
          (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.cos φ) +
        r * (-u / Real.sqrt (1 - u ^ 2)) * Real.sin φ *
          (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.sin φ) +
        r * deriv f u * (r * deriv f u) + r * deriv g u * (r * deriv g u) =
        r ^ 2 * (u ^ 2 / Real.sqrt (1 - u ^ 2) ^ 2 * (Real.sin φ ^ 2 + Real.cos φ ^ 2) +
          (deriv f u ^ 2 + deriv g u ^ 2)) := by ring
    rw [hfactor, hsq, hsc, hspeed]
    field_simp [h1u.ne']
    ring
  · simp only [dotProduct, Fin.sum_univ_four]
    rw [hu0.deriv, hu1.deriv, hu2.deriv, hu3.deriv, hφ0.deriv, hφ1.deriv, hφ2.deriv, hφ3.deriv]
    ring
  · simp only [dotProduct, Fin.sum_univ_four]
    rw [hφ0.deriv, hφ1.deriv, hφ2.deriv, hφ3.deriv]
    have hfactor : -(r * Real.sqrt (1 - u ^ 2) * Real.sin φ) *
          -(r * Real.sqrt (1 - u ^ 2) * Real.sin φ) +
        r * Real.sqrt (1 - u ^ 2) * Real.cos φ *
          (r * Real.sqrt (1 - u ^ 2) * Real.cos φ) + 0 * 0 + 0 * 0 =
        r ^ 2 * Real.sqrt (1 - u ^ 2) ^ 2 * (Real.sin φ ^ 2 + Real.cos φ ^ 2) := by ring
    rw [hfactor, hsq, hsc, mul_one]

/-- Theorem 7.8(2): if `(f, g)` is not contained in a straight line on `I ⊆ (-1, 1)` (i.e., no nonzero
`(a₂, a₃)` makes `a₂ f(u) + a₃ g(u)` constant on `I`), then for `r ≠ 0` the shell `r = const` lies in
no affine 3-plane `a · X = c` of `E⁴`. -/
theorem ma_theorem78_not_in_hyperplane (f g : ℝ → ℝ) (r : ℝ) (hr : r ≠ 0)
    (I : Set ℝ) (hne : I.Nonempty) (hI : ∀ u ∈ I, u ^ 2 < 1)
    (hnotline : ∀ a₂ a₃ c₀ : ℝ, (∀ u ∈ I, a₂ * f u + a₃ * g u = c₀) → a₂ = 0 ∧ a₃ = 0) :
    ∀ (a : Fin 4 → ℝ) (c : ℝ),
      (∀ u ∈ I, ∀ φ : ℝ, dotProduct a (embed78 f g r u φ) = c) → a = 0 := by
  intro a c hall
  obtain ⟨u₀, hu₀⟩ := hne
  have hs0 : 0 < Real.sqrt (1 - u₀ ^ 2) := Real.sqrt_pos.mpr (by linarith [hI u₀ hu₀])
  have h0 := hall u₀ hu₀ 0
  have hpi := hall u₀ hu₀ Real.pi
  have hpi2 := hall u₀ hu₀ (Real.pi / 2)
  have hmpi2 := hall u₀ hu₀ (-(Real.pi / 2))
  simp only [dotProduct, embed78, Fin.sum_univ_four, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two, Matrix.cons_val_three, Matrix.tail_cons, Matrix.head_cons,
    Real.cos_zero, Real.sin_zero, Real.cos_pi, Real.sin_pi, Real.cos_pi_div_two,
    Real.sin_pi_div_two, Real.cos_neg, Real.sin_neg] at h0 hpi hpi2 hmpi2
  have ha0 : a 0 = 0 := by
    have hprod : a 0 * (r * Real.sqrt (1 - u₀ ^ 2)) = 0 := by linarith
    exact (mul_eq_zero.mp hprod).resolve_right (mul_ne_zero hr hs0.ne')
  have ha1 : a 1 = 0 := by
    have hprod : a 1 * (r * Real.sqrt (1 - u₀ ^ 2)) = 0 := by linarith
    exact (mul_eq_zero.mp hprod).resolve_right (mul_ne_zero hr hs0.ne')
  have hline : ∀ u ∈ I, a 2 * f u + a 3 * g u = (c - a 3 * Real.sqrt (1 - r ^ 2)) / r := by
    intro u hu
    have h := hall u hu 0
    simp only [dotProduct, embed78, Fin.sum_univ_four, Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_two, Matrix.cons_val_three, Matrix.tail_cons, Matrix.head_cons,
      Real.cos_zero, Real.sin_zero, ha0, ha1, zero_mul, zero_add] at h
    field_simp [hr]
    linarith
  obtain ⟨ha2, ha3⟩ := hnotline (a 2) (a 3) ((c - a 3 * Real.sqrt (1 - r ^ 2)) / r) hline
  funext i
  fin_cases i <;> assumption

/-- Theorem 7.8(3), unit-speed rational curve: for every `ω, u : ℝ`,
`f' = (1 - ω² u²) / (1 + ω² u²)` and `g' = -2 ω u / (1 + ω² u²)` satisfy `f'² + g'² = 1`. -/
theorem ma_theorem78_curve_unit_speed (ω u : ℝ) :
    ((1 - ω ^ 2 * u ^ 2) / (1 + ω ^ 2 * u ^ 2)) ^ 2 +
      (-2 * ω * u / (1 + ω ^ 2 * u ^ 2)) ^ 2 = 1 := by
  have hpos : 1 + ω ^ 2 * u ^ 2 ≠ 0 := by positivity
  field_simp [hpos]
  ring

/-- Theorem 7.8(3), `g_{ru}` off-diagonal shell-orthogonality formula:
`∂_r X · ∂_u X = r (f f' + g g' - u) - (r² / √(1 - r²)) g'`. -/
theorem ma_theorem78_metric_ru (f g : ℝ → ℝ) (r u φ : ℝ)
    (hr : r ^ 2 < 1) (hu : u ^ 2 < 1)
    (hf : DifferentiableAt ℝ f u) (hg : DifferentiableAt ℝ g u) :
    let Xr : Fin 4 → ℝ := fun i => deriv (fun s => embed78 f g s u φ i) r
    let Xu : Fin 4 → ℝ := fun i => deriv (fun t => embed78 f g r t φ i) u
    dotProduct Xr Xu =
      r * (f u * deriv f u + g u * deriv g u - u) - (r ^ 2 / Real.sqrt (1 - r ^ 2)) * deriv g u := by
  obtain ⟨hu0, hu1, hu2, hu3⟩ := hasDerivAt_embed78_u f g r u φ hu hf hg
  have h1r : 0 < 1 - r ^ 2 := by linarith
  have h1u : 0 < 1 - u ^ 2 := by linarith
  have hr0 : HasDerivAt (fun s => embed78 f g s u φ 0) (Real.sqrt (1 - u ^ 2) * Real.cos φ) r := by
    have h := (hasDerivAt_id r).mul_const (Real.sqrt (1 - u ^ 2) * Real.cos φ)
    convert h using 1
    · funext s; simp [embed78, mul_assoc]
    · ring
  have hr1 : HasDerivAt (fun s => embed78 f g s u φ 1) (Real.sqrt (1 - u ^ 2) * Real.sin φ) r := by
    have h := (hasDerivAt_id r).mul_const (Real.sqrt (1 - u ^ 2) * Real.sin φ)
    convert h using 1
    · funext s; simp [embed78, mul_assoc]
    · ring
  have hr2 : HasDerivAt (fun s => embed78 f g s u φ 2) (f u) r := by
    convert (hasDerivAt_id r).mul_const (f u) using 1
    · funext s; simp [embed78]
    · ring
  have hr3 : HasDerivAt (fun s => embed78 f g s u φ 3) (-r / Real.sqrt (1 - r ^ 2) + g u) r := by
    have hinner : HasDerivAt (fun s => 1 - s ^ 2) (-(2 * r)) r := by
      convert (hasDerivAt_const r (1 : ℝ)).sub ((hasDerivAt_id r).mul (hasDerivAt_id r)) using 1
      · funext s; simp only [Pi.sub_apply, Pi.mul_apply, Pi.pow_apply, id_eq]; ring
      · simp only [id_eq]; ring
    have hsq_d : HasDerivAt (fun s => Real.sqrt (1 - s ^ 2)) (-r / Real.sqrt (1 - r ^ 2)) r := by
      have hcomp := hasDerivAt_sqrt_comp hinner h1r
      convert hcomp using 1
      field_simp [(Real.sqrt_pos.mpr h1r).ne']
    convert hsq_d.add ((hasDerivAt_id r).mul_const (g u)) using 1
    · funext s; simp [embed78]
    · ring
  have hsc : Real.sin φ ^ 2 + Real.cos φ ^ 2 = 1 := Real.sin_sq_add_cos_sq φ
  simp only [dotProduct, Fin.sum_univ_four]
  rw [hr0.deriv, hr1.deriv, hr2.deriv, hr3.deriv, hu0.deriv, hu1.deriv, hu2.deriv, hu3.deriv]
  have hfactor : Real.sqrt (1 - u ^ 2) * Real.cos φ * (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.cos φ) +
      Real.sqrt (1 - u ^ 2) * Real.sin φ * (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.sin φ) =
      -(r * u * (Real.sin φ ^ 2 + Real.cos φ ^ 2)) := by
    field_simp [(Real.sqrt_pos.mpr h1u).ne']
    ring
  have hgoal : Real.sqrt (1 - u ^ 2) * Real.cos φ * (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.cos φ) +
      Real.sqrt (1 - u ^ 2) * Real.sin φ * (r * (-u / Real.sqrt (1 - u ^ 2)) * Real.sin φ) +
      f u * (r * deriv f u) + (-r / Real.sqrt (1 - r ^ 2) + g u) * (r * deriv g u) =
      -(r * u * (Real.sin φ ^ 2 + Real.cos φ ^ 2)) +
      f u * (r * deriv f u) + (-r / Real.sqrt (1 - r ^ 2) + g u) * (r * deriv g u) := by
    rw [hfactor]
  rw [hgoal, hsc]
  ring

end KS.Challenge
