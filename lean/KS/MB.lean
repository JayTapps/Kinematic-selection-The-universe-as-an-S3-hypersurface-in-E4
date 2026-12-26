import KS.Defs.MB
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Proved MB Tier-1 & Tier-2 Theorems (`KS.MB`)

Unified machine-checked zero-`sorry` proof module matching all 13 active MB (v5.2) challenges
(28 headline theorems across §§3–8):
- Tier-1 Matrix Algebra: `MBProp515`, `MBProp518`, `MBCor520a`, `MBTheorem32`, `MBProp81` (11 theorems).
- Tier-2 Homogeneous Table: `MBHomogeneousTable`, `MBExample49`, `MBExample411`, `MBBianchiIX` (9 theorems).
- Tier-2 Explicit Families: `MBExample54`, `MBExample62`, `MBTheorem520`, `MBProp521` (8 theorems).

Consolidated into a single Lean module so `lake env leanchecker KS Audit` replays the entire MB
proof layer within the 7 GB memory limit of private GitHub-hosted runners (`lean4#16659`).
-/

namespace KS.Challenge

open KS.Defs

/-! ## Helpers -/

private lemma su2_XYZ_pos_of_P_pos {A B C : ℝ}
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hP1 : 0 < su2P1 A B C) (hP2 : 0 < su2P2 A B C) (hP3 : 0 < su2P3 A B C) :
    0 < su2X A B C ∧ 0 < su2Y A B C ∧ 0 < su2Z A B C := by
  have hXY : 0 < su2X A B C * su2Y A B C := by
    have : 2 * (su2X A B C * su2Y A B C) = su2P1 A B C + su2P2 A B C := by
      simp [su2X, su2Y, su2P1, su2P2]; ring
    linarith
  have hYZ : 0 < su2Y A B C * su2Z A B C := by
    have : 2 * (su2Y A B C * su2Z A B C) = su2P2 A B C + su2P3 A B C := by
      simp [su2Y, su2Z, su2P2, su2P3]; ring
    linarith
  have hZX : 0 < su2Z A B C * su2X A B C := by
    have : 2 * (su2Z A B C * su2X A B C) = su2P3 A B C + su2P1 A B C := by
      simp [su2Z, su2X, su2P3, su2P1]; ring
    linarith
  have hsum : 0 < su2X A B C + su2Y A B C + su2Z A B C := by
    have : su2X A B C + su2Y A B C + su2Z A B C = A + B + C := by
      simp [su2X, su2Y, su2Z]; ring
    linarith
  refine ⟨?_, ?_, ?_⟩
  · by_contra hle; push Not at hle
    have hY : su2Y A B C ≤ 0 := by nlinarith
    have hZ : su2Z A B C ≤ 0 := by nlinarith
    linarith
  · by_contra hle; push Not at hle
    have hX : su2X A B C ≤ 0 := by nlinarith
    have hZ : su2Z A B C ≤ 0 := by nlinarith
    linarith
  · by_contra hle; push Not at hle
    have hX : su2X A B C ≤ 0 := by nlinarith
    have hY : su2Y A B C ≤ 0 := by nlinarith
    linarith

/-! ## 1. MB Proposition 5.15 (`Challenge/MBProp515.lean`) -/

theorem mb_prop515_diagonal_eigenvalues (l₁ l₂ l₃ : ℝ) :
    symMatS (Matrix.diagonal ![l₁, l₂, l₃]) =
      Matrix.diagonal ![
        (1 / 2 : ℝ) * (l₁ * l₂ + l₁ * l₃ - l₂ * l₃),
        (1 / 2 : ℝ) * (l₂ * l₁ + l₂ * l₃ - l₁ * l₃),
        (1 / 2 : ℝ) * (l₃ * l₁ + l₃ * l₂ - l₁ * l₂)] ∧
    (1 / 2 : ℝ) * (l₁ * l₂ + l₁ * l₃ - l₂ * l₃) -
      (1 / 2 : ℝ) * (l₂ * l₁ + l₂ * l₃ - l₁ * l₃) = l₃ * (l₁ - l₂) := by
  refine ⟨?_, by ring⟩
  unfold symMatS sigma2
  rw [diag_adjugate_fin3]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.trace, Matrix.diag, Fin.sum_univ_three] <;> ring

theorem mb_prop515_double_eigenvalue (Q : MBMat3) (ψ mu : ℝ) (hQ : Q.transpose * Q = 1) :
    let L := Q * Matrix.diagonal ![ψ, ψ, mu] * Q.transpose
    symMatS L = ψ • L - ((1 / 2 : ℝ) * ψ ^ 2) • (1 : MBMat3) := by
  intro L
  have hdet2 : Q.det * Q.det = 1 := by
    have h := congrArg Matrix.det hQ
    simpa [Matrix.det_mul, Matrix.det_transpose, Matrix.det_one] using h
  have hQdet : Q.det ≠ 0 := by
    intro h0; rw [h0, mul_zero] at hdet2; norm_num at hdet2
  have hQinv : Q * Q⁻¹ = 1 := Matrix.mul_nonsing_inv Q (isUnit_iff_ne_zero.mpr hQdet)
  have hQT_eq_inv : Q.transpose = Q⁻¹ := by
    calc
      Q.transpose = Q.transpose * (Q * Q⁻¹) := by rw [hQinv, Matrix.mul_one]
      _ = (Q.transpose * Q) * Q⁻¹ := by rw [Matrix.mul_assoc]
      _ = Q⁻¹ := by rw [hQ, Matrix.one_mul]
  have hQ' : Q * Q.transpose = 1 := by rw [hQT_eq_inv, hQinv]
  set v0 : ℝ := Q 0 2
  set v1 : ℝ := Q 1 2
  set v2 : ℝ := Q 2 2
  set t : ℝ := mu - ψ
  have hv : v0 ^ 2 + v1 ^ 2 + v2 ^ 2 = 1 := by
    have h22 : (Q.transpose * Q) 2 2 = 1 := by rw [hQ]; simp
    simpa [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three, v0, v1, v2, sq] using h22
  have hv0 : v1 ^ 2 + v2 ^ 2 = 1 - v0 ^ 2 := by linarith
  have hv1 : v0 ^ 2 + v2 ^ 2 = 1 - v1 ^ 2 := by linarith
  have hv2 : v0 ^ 2 + v1 ^ 2 = 1 - v2 ^ 2 := by linarith
  have hL_entry : ∀ i j : Fin 3,
      L i j = ψ * (1 : MBMat3) i j + t * (Q i 2 * Q j 2) := by
    intro i j
    have hij : (Q * Q.transpose) i j = (1 : MBMat3) i j := by rw [hQ']
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three] at hij
    rw [← hij]
    show (Q * Matrix.diagonal ![ψ, ψ, mu] * Q.transpose) i j = _
    simp [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three, Matrix.diagonal_apply, t]
    ring
  set M : MBMat3 :=
    ![![ψ + t * v0 * v0, t * v0 * v1, t * v0 * v2],
      ![t * v1 * v0, ψ + t * v1 * v1, t * v1 * v2],
      ![t * v2 * v0, t * v2 * v1, ψ + t * v2 * v2]]
  have hLM : L = M := by
    ext i j
    rw [hL_entry i j]
    fin_cases i <;> fin_cases j <;> simp [M, v0, v1, v2] <;> ring
  rw [hLM]
  have hadj : M.adjugate =
      ![![ψ ^ 2 + ψ * t * (1 - v0 ^ 2), -(ψ * t * v0 * v1), -(ψ * t * v0 * v2)],
        ![-(ψ * t * v1 * v0), ψ ^ 2 + ψ * t * (1 - v1 ^ 2), -(ψ * t * v1 * v2)],
        ![-(ψ * t * v2 * v0), -(ψ * t * v2 * v1), ψ ^ 2 + ψ * t * (1 - v2 ^ 2)]] := by
    ext i j
    rw [Matrix.adjugate_fin_three M]
    fin_cases i <;> fin_cases j <;> simp [M]
    · rw [← hv0]; ring
    · ring
    · ring
    · ring
    · rw [← hv1]; ring
    · ring
    · ring
    · ring
    · rw [← hv2]; ring
  have hsig2 : sigma2 M = 3 * ψ ^ 2 + 2 * ψ * t := by
    unfold sigma2
    rw [hadj]
    simp [Matrix.trace, Matrix.diag, Fin.sum_univ_three]
    have hv' : v0 ^ 2 = 1 - v1 ^ 2 - v2 ^ 2 := by linarith
    rw [hv']; ring
  unfold symMatS
  ext i j
  simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.neg_apply, Matrix.smul_apply,
    Matrix.one_apply, smul_eq_mul]
  rw [hadj, hsig2]
  fin_cases i <;> fin_cases j <;> simp [M] <;> ring

/-! ## 2. MB Proposition 5.18 (`Challenge/MBProp518.lean`) -/

theorem mb_prop518_einstein_density (g G : MBMat3) (hg : g.det ≠ 0) :
    (-(g⁻¹ * G)).det * g.det = (-G).det := by
  have hginv : g * g⁻¹ = 1 := Matrix.mul_nonsing_inv g (isUnit_iff_ne_zero.mpr hg)
  have hdet_inv : g⁻¹.det * g.det = 1 := by
    have h := congrArg Matrix.det hginv
    rw [Matrix.det_mul, Matrix.det_one] at h
    linarith [mul_comm g.det g⁻¹.det]
  rw [Matrix.det_neg, Matrix.det_neg, Matrix.det_mul, Fintype.card_fin]
  calc
    (-1 : ℝ) ^ 3 * (g⁻¹.det * G.det) * g.det
        = (-1 : ℝ) ^ 3 * G.det * (g⁻¹.det * g.det) := by ring
    _ = (-1 : ℝ) ^ 3 * G.det := by rw [hdet_inv, mul_one]

theorem mb_prop518_myers_cubic_eq (K : MBMat3) :
    myersCubic K = -2 * K.det := by
  simp only [myersCubic, Matrix.det_fin_three, Matrix.trace, Matrix.diag, Fin.sum_univ_three,
    Matrix.mul_apply]
  ring

theorem mb_prop518_myers_density_eq (M : MBMat3) (hdet : 0 < M.det) :
    myersDensity (-M) (kTildeMB M) = 4 * Real.sqrt M.det := by
  have hMinv : M * M⁻¹ = 1 := Matrix.mul_nonsing_inv M (isUnit_iff_ne_zero.mpr hdet.ne')
  have hdet_inv : M⁻¹.det = M.det⁻¹ := by
    have h := congrArg Matrix.det hMinv
    rw [Matrix.det_mul, Matrix.det_one] at h
    exact eq_inv_of_mul_eq_one_right h
  have hsq : Real.sqrt M.det ^ 2 = M.det := Real.sq_sqrt hdet.le
  have hdetK : (kTildeMB M).det = Real.sqrt M.det := by
    unfold kTildeMB
    rw [Matrix.det_smul, Fintype.card_fin, hdet_inv]
    have hne : M.det ≠ 0 := hdet.ne'
    calc
      Real.sqrt M.det ^ 3 * M.det⁻¹
          = Real.sqrt M.det * (Real.sqrt M.det ^ 2) * M.det⁻¹ := by ring
      _ = Real.sqrt M.det * M.det * M.det⁻¹ := by rw [hsq]
      _ = Real.sqrt M.det := by field_simp [hne]
  have hmul : (-M) * kTildeMB M = (-Real.sqrt M.det) • (1 : MBMat3) := by
    unfold kTildeMB
    rw [Matrix.neg_mul, Matrix.mul_smul, hMinv, neg_smul]
  have htr : ((-M) * kTildeMB M).trace = -3 * Real.sqrt M.det := by
    rw [hmul, Matrix.trace_smul, Matrix.trace_one]
    simp [Fintype.card_fin]
    ring
  unfold myersDensity
  rw [mb_prop518_myers_cubic_eq, hdetK, htr]
  ring

/-! ## 3. MB Corollary 5.20a (`Challenge/MBCor520a.lean`) -/

theorem mb_cor520a_af_deficit (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hP1 : 0 < su2P1 A B C) (hP2 : 0 < su2P2 A B C) (hP3 : 0 < su2P3 A B C) :
    su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C =
      A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) ∧
    A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) =
      (3 / 2 : ℝ) * A * B * C * frobNormSq (traceFree (su2M A B C)) ∧
    0 ≤ su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C ∧
    (su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C = 0 ↔ A = B ∧ B = C) := by
  have hABC : 0 < A * B * C := by positivity
  have hdet_pos : 0 < (su2M A B C).det := by
    simp [su2M, Matrix.det_diagonal, Fin.prod_univ_three]
    positivity
  have hsqrt_det_ne : Real.sqrt (su2M A B C).det ≠ 0 := (Real.sqrt_pos.mpr hdet_pos).ne'
  have hsq_ABC : Real.sqrt (A * B * C) ^ 2 = A * B * C := Real.sq_sqrt hABC.le
  have h1 :
      su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C =
        A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) := by
    unfold su2W1 su2W2 su2W3
    have hmul :
        Real.sqrt (A * B * C) * sigma2 (su2M A B C) / Real.sqrt (su2M A B C).det *
            (Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det) =
          Real.sqrt (A * B * C) ^ 2 * sigma2 (su2M A B C) := by
      field_simp [hsqrt_det_ne]
    calc
      (Real.sqrt (A * B * C) * (su2M A B C).trace) ^ 2 -
          3 * (Real.sqrt (A * B * C) * sigma2 (su2M A B C) / Real.sqrt (su2M A B C).det) *
            (Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det)
          = Real.sqrt (A * B * C) ^ 2 * (su2M A B C).trace ^ 2 -
              3 * (Real.sqrt (A * B * C) * sigma2 (su2M A B C) / Real.sqrt (su2M A B C).det *
                (Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det)) := by ring
      _ = Real.sqrt (A * B * C) ^ 2 * (su2M A B C).trace ^ 2 -
            3 * (Real.sqrt (A * B * C) ^ 2 * sigma2 (su2M A B C)) := by rw [hmul]
      _ = A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) := by rw [hsq_ABC]; ring
  set a := su2P1 A B C / (A * B * C)
  set b := su2P2 A B C / (A * B * C)
  set c := su2P3 A B C / (A * B * C)
  have hM_eq : su2M A B C = Matrix.diagonal ![a, b, c] := rfl
  have htr_val : (su2M A B C).trace = a + b + c := by
    simp [hM_eq, Matrix.trace, Matrix.diag, Fin.sum_univ_three]
  have hsig_val : sigma2 (su2M A B C) = b * c + a * c + a * b := by
    unfold sigma2
    rw [hM_eq, diag_adjugate_fin3]
    simp [Matrix.trace, Matrix.diag, Fin.sum_univ_three]
  have hfrob_val :
      frobNormSq (traceFree (su2M A B C)) =
        (a - (1 / 3 : ℝ) * (a + b + c)) ^ 2 +
        (b - (1 / 3 : ℝ) * (a + b + c)) ^ 2 +
        (c - (1 / 3 : ℝ) * (a + b + c)) ^ 2 := by
    simp [frobNormSq, traceFree, hM_eq, htr_val, Fin.sum_univ_three]
  have h2 :
      A * B * C * ((su2M A B C).trace ^ 2 - 3 * sigma2 (su2M A B C)) =
        (3 / 2 : ℝ) * A * B * C * frobNormSq (traceFree (su2M A B C)) := by
    rw [htr_val, hsig_val, hfrob_val]
    ring
  have hsq_sum :
      frobNormSq (traceFree (su2M A B C)) =
        (1 / 3 : ℝ) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) := by
    rw [hfrob_val]; ring
  have hnonneg : 0 ≤ su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C := by
    rw [h1, h2, hsq_sum]
    positivity
  have hXYZ := su2_XYZ_pos_of_P_pos hA hB hC hP1 hP2 hP3
  have hiff : su2W2 A B C ^ 2 - 3 * su2W1 A B C * su2W3 A B C = 0 ↔ A = B ∧ B = C := by
    rw [h1, h2, hsq_sum]
    constructor
    · intro h0
      have hfac0 :
          ((1 / 2 : ℝ) * (A * B * C)) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) = 0 := by
        linarith
      have hss : (a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2 = 0 :=
        (mul_eq_zero.mp hfac0).resolve_left (by positivity)
      have hab_sq : (a - b) ^ 2 = 0 := by
        linarith [sq_nonneg (a - b), sq_nonneg (b - c), sq_nonneg (c - a)]
      have hbc_sq : (b - c) ^ 2 = 0 := by
        linarith [sq_nonneg (a - b), sq_nonneg (b - c), sq_nonneg (c - a)]
      have hab : a = b := sub_eq_zero.mp (sq_eq_zero_iff.mp hab_sq)
      have hbc : b = c := sub_eq_zero.mp (sq_eq_zero_iff.mp hbc_sq)
      have hP12 : su2P1 A B C = su2P2 A B C := by
        have := congrArg (· * (A * B * C)) hab
        simpa [a, b, div_mul_cancel₀ _ hABC.ne'] using this
      have hP23 : su2P2 A B C = su2P3 A B C := by
        have := congrArg (· * (A * B * C)) hbc
        simpa [b, c, div_mul_cancel₀ _ hABC.ne'] using this
      have hdiff1 : su2P1 A B C - su2P2 A B C = 2 * su2Z A B C * (su2X A B C - su2Y A B C) := by
        simp [su2P1, su2P2, su2X, su2Y, su2Z]; ring
      have hdiff2 : su2P2 A B C - su2P3 A B C = 2 * su2X A B C * (su2Y A B C - su2Z A B C) := by
        simp [su2P2, su2P3, su2X, su2Y, su2Z]; ring
      have hZ0 : (2 * su2Z A B C) * (su2X A B C - su2Y A B C) = 0 := by linarith
      have hX0 : (2 * su2X A B C) * (su2Y A B C - su2Z A B C) = 0 := by linarith
      have hXYeq : su2X A B C = su2Y A B C :=
        sub_eq_zero.mp ((mul_eq_zero.mp hZ0).resolve_left (by linarith [hXYZ.2.2]))
      have hYZeq : su2Y A B C = su2Z A B C :=
        sub_eq_zero.mp ((mul_eq_zero.mp hX0).resolve_left (by linarith [hXYZ.1]))
      simp only [su2X, su2Y, su2Z] at hXYeq hYZeq
      constructor <;> linarith
    · rintro ⟨rfl, rfl⟩
      have hab : a = b := by simp [a, b, su2P1, su2P2]
      have hbc : b = c := by simp [b, c, su2P2, su2P3]
      rw [hab, hbc]; ring
  exact ⟨h1, h2, hnonneg, hiff⟩

/-! ## 4. MB Theorem 3.2 Pointwise Core & Corollary 3.3(2) (`Challenge/MBTheorem32.lean`) -/

theorem mb_theorem32_farthest_point_core (Q : MBMat3) (k₁ k₂ k₃ R : ℝ)
    (hR : 0 < R) (hQ : Q.transpose * Q = 1)
    (hquad : ∀ v : Fin 3 → ℝ,
      R⁻¹ * (∑ i : Fin 3, v i ^ 2) ≤
        ∑ i : Fin 3, ∑ j : Fin 3,
          v i * (Q * Matrix.diagonal ![k₁, k₂, k₃] * Q.transpose) i j * v j) :
    let K := Q * Matrix.diagonal ![k₁, k₂, k₃] * Q.transpose
    R⁻¹ ≤ k₁ ∧ R⁻¹ ≤ k₂ ∧ R⁻¹ ≤ k₃ ∧
      (R ^ 3)⁻¹ ≤ K.det ∧ (R ^ 6)⁻¹ ≤ K.adjugate.det ∧ 0 < K.adjugate.det := by
  intro K
  set d : Fin 3 → ℝ := ![k₁, k₂, k₃]
  have hcol : ∀ a : Fin 3, R⁻¹ ≤ d a := by
    intro a
    have hq := hquad (fun i => Q i a)
    have hnorm : (∑ i : Fin 3, (Q i a) ^ 2) = 1 := by
      have h1 : (Q.transpose * Q) a a = 1 := by rw [hQ]; simp
      rw [← h1]
      simp [Matrix.mul_apply, sq]
    have hform :
        (∑ i : Fin 3, ∑ j : Fin 3, Q i a * K i j * Q j a) = d a := by
      have hdiag : (Q.transpose * K * Q) a a = d a := by
        have : Q.transpose * K * Q = Matrix.diagonal d := by
          show Q.transpose * (Q * Matrix.diagonal d * Q.transpose) * Q = Matrix.diagonal d
          calc
            Q.transpose * (Q * Matrix.diagonal d * Q.transpose) * Q
                = (Q.transpose * Q) * Matrix.diagonal d * (Q.transpose * Q) := by
                  simp [Matrix.mul_assoc]
            _ = Matrix.diagonal d := by rw [hQ, Matrix.one_mul, Matrix.mul_one]
        rw [this, Matrix.diagonal_apply_eq]
      rw [← hdiag]
      simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three]
      ring
    rw [hnorm, mul_one, hform] at hq
    exact hq
  have hk1 : R⁻¹ ≤ k₁ := hcol 0
  have hk2 : R⁻¹ ≤ k₂ := hcol 1
  have hk3 : R⁻¹ ≤ k₃ := hcol 2
  have hdet2 : Q.det * Q.det = 1 := by
    have h := congrArg Matrix.det hQ
    simpa [Matrix.det_mul, Matrix.det_transpose, Matrix.det_one] using h
  have hKdet : K.det = k₁ * k₂ * k₃ := by
    show (Q * Matrix.diagonal d * Q.transpose).det = k₁ * k₂ * k₃
    rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, Matrix.det_diagonal]
    simp [d, Fin.prod_univ_three]
    calc
      Q.det * (k₁ * k₂ * k₃) * Q.det = (Q.det * Q.det) * (k₁ * k₂ * k₃) := by ring
      _ = k₁ * k₂ * k₃ := by rw [hdet2, one_mul]
  have hRinv : 0 < R⁻¹ := inv_pos.mpr hR
  have hdet_lb : (R ^ 3)⁻¹ ≤ K.det := by
    rw [hKdet, ← inv_pow]
    have h12 : R⁻¹ * R⁻¹ ≤ k₁ * k₂ := mul_le_mul hk1 hk2 hRinv.le (le_trans hRinv.le hk1)
    have h123 : R⁻¹ * R⁻¹ * R⁻¹ ≤ k₁ * k₂ * k₃ :=
      mul_le_mul h12 hk3 hRinv.le (mul_nonneg (le_trans hRinv.le hk1) (le_trans hRinv.le hk2))
    linarith [show R⁻¹ ^ 3 = R⁻¹ * R⁻¹ * R⁻¹ by ring]
  have hadj_det : K.adjugate.det = K.det ^ 2 := by
    rw [Matrix.det_adjugate, Fintype.card_fin]
  have hR3pos : 0 < (R ^ 3)⁻¹ := by positivity
  have hadj_lb : (R ^ 6)⁻¹ ≤ K.adjugate.det := by
    rw [hadj_det]
    have hsq : ((R ^ 3)⁻¹) ^ 2 ≤ K.det ^ 2 := pow_le_pow_left₀ hR3pos.le hdet_lb 2
    have heq : ((R ^ 3)⁻¹) ^ 2 = (R ^ 6)⁻¹ := by
      rw [inv_pow, ← pow_mul]
    linarith
  have hadj_pos : 0 < K.adjugate.det := lt_of_lt_of_le (by positivity) hadj_lb
  exact ⟨hk1, hk2, hk3, hdet_lb, hadj_lb, hadj_pos⟩

theorem mb_theorem32_sphere_equality (R : ℝ) (hR : 0 < R) :
    (R⁻¹ • (1 : MBMat3)).adjugate.det = (R ^ 6)⁻¹ := by
  rw [Matrix.det_adjugate, Fintype.card_fin, Matrix.det_smul, Fintype.card_fin, Matrix.det_one,
    mul_one, ← pow_mul, inv_pow]

theorem mb_cor33_jung_bound (R d : ℝ) (hR : 0 < R) (hd : 0 < d)
    (hjung : R ≤ d * Real.sqrt (2 / 5)) :
    125 / (8 * d ^ 6) ≤ (R ^ 6)⁻¹ := by
  have hpow : R ^ 6 ≤ (d * Real.sqrt (2 / 5)) ^ 6 := pow_le_pow_left₀ hR.le hjung 6
  have hsq : Real.sqrt (2 / 5 : ℝ) ^ 2 = 2 / 5 := Real.sq_sqrt (by norm_num)
  have hrhs : (d * Real.sqrt (2 / 5)) ^ 6 = 8 * d ^ 6 / 125 := by
    calc
      (d * Real.sqrt (2 / 5)) ^ 6 = d ^ 6 * (Real.sqrt (2 / 5) ^ 2) ^ 3 := by ring
      _ = d ^ 6 * (2 / 5 : ℝ) ^ 3 := by rw [hsq]
      _ = 8 * d ^ 6 / 125 := by ring
  rw [hrhs] at hpow
  have hR6 : 0 < R ^ 6 := by positivity
  have hd6 : 0 < 8 * d ^ 6 := by positivity
  rw [div_le_iff₀ hd6]
  have hmul : 125 * R ^ 6 ≤ 8 * d ^ 6 := by linarith
  have hinv : (R ^ 6)⁻¹ * (8 * d ^ 6) = 8 * d ^ 6 / R ^ 6 := by rw [div_eq_inv_mul]
  rw [hinv, le_div_iff₀ hR6]
  linarith

/-! ## 5. MB Proposition 8.1 (`Challenge/MBProp81.lean`) -/

private lemma hasDerivAt_steiner_term (k a : ℝ) (h : 1 + a * k ≠ 0) :
    HasDerivAt (fun t : ℝ => k / (1 + t * k)) (-(k ^ 2 / (1 + a * k) ^ 2)) a := by
  have h1 : HasDerivAt (fun t : ℝ => 1 + t * k) k a := by
    rw [hasDerivAt_const_add_iff]
    simpa using (hasDerivAt_id a).mul_const k
  have h2 := (hasDerivAt_const a k).div h1 h
  exact h2.congr_deriv (by ring)

private lemma hasDerivAt_steiner_term2 (k : ℝ) :
    HasDerivAt (fun t : ℝ => -(k ^ 2 / (1 + t * k) ^ 2)) (2 * k ^ 3) 0 := by
  have h1 : HasDerivAt (fun t : ℝ => 1 + t * k) k 0 := by
    rw [hasDerivAt_const_add_iff]
    simpa using (hasDerivAt_id (0 : ℝ)).mul_const k
  have h2 : HasDerivAt (fun t : ℝ => (1 + t * k) ^ 2) (2 * k) 0 := by
    have hfn :
        (fun t : ℝ => (1 + t * k) ^ 2) =
          (fun t : ℝ => 1 + t * k) * (fun t : ℝ => 1 + t * k) := by
      funext t; simp [sq]
    rw [hfn]
    exact (h1.mul h1).congr_deriv (by ring)
  have h3 := ((hasDerivAt_const (0 : ℝ) (k ^ 2)).div h2 (by norm_num)).neg
  exact h3.congr_deriv (by ring)

theorem mb_prop81_steiner_derivs (k₁ k₂ k₃ : ℝ) :
    parallelMeanCurv k₁ k₂ k₃ 0 = powerSum k₁ k₂ k₃ 1 ∧
    HasDerivAt (parallelMeanCurv k₁ k₂ k₃) (-powerSum k₁ k₂ k₃ 2) 0 ∧
    HasDerivAt
      (fun a =>
        -(k₁ ^ 2 / (1 + a * k₁) ^ 2) - k₂ ^ 2 / (1 + a * k₂) ^ 2 - k₃ ^ 2 / (1 + a * k₃) ^ 2)
      (2 * powerSum k₁ k₂ k₃ 3) 0 ∧
    (∀ a : ℝ, 1 + a * k₁ ≠ 0 → 1 + a * k₂ ≠ 0 → 1 + a * k₃ ≠ 0 →
      HasDerivAt (parallelMeanCurv k₁ k₂ k₃)
        (-(k₁ ^ 2 / (1 + a * k₁) ^ 2) - k₂ ^ 2 / (1 + a * k₂) ^ 2 - k₃ ^ 2 / (1 + a * k₃) ^ 2) a) := by
  have hall :
      ∀ a : ℝ, 1 + a * k₁ ≠ 0 → 1 + a * k₂ ≠ 0 → 1 + a * k₃ ≠ 0 →
        HasDerivAt (parallelMeanCurv k₁ k₂ k₃)
          (-(k₁ ^ 2 / (1 + a * k₁) ^ 2) - k₂ ^ 2 / (1 + a * k₂) ^ 2 - k₃ ^ 2 / (1 + a * k₃) ^ 2) a := by
    intro a h1 h2 h3
    have hd := ((hasDerivAt_steiner_term k₁ a h1).add (hasDerivAt_steiner_term k₂ a h2)).add
      (hasDerivAt_steiner_term k₃ a h3)
    have hfn :
        parallelMeanCurv k₁ k₂ k₃ =
          ((fun t : ℝ => k₁ / (1 + t * k₁)) + (fun t : ℝ => k₂ / (1 + t * k₂))) +
            (fun t : ℝ => k₃ / (1 + t * k₃)) := by
      funext t; rfl
    rw [hfn]
    exact hd.congr_deriv (by ring)
  refine ⟨?_, ?_, ?_, hall⟩
  · simp [parallelMeanCurv, powerSum]
  · exact (hall 0 (by norm_num) (by norm_num) (by norm_num)).congr_deriv (by simp [powerSum]; ring)
  · have h2 := ((hasDerivAt_steiner_term2 k₁).add (hasDerivAt_steiner_term2 k₂)).add
      (hasDerivAt_steiner_term2 k₃)
    have hfn :
        (fun a : ℝ =>
          -(k₁ ^ 2 / (1 + a * k₁) ^ 2) - k₂ ^ 2 / (1 + a * k₂) ^ 2 - k₃ ^ 2 / (1 + a * k₃) ^ 2) =
        ((fun t : ℝ => -(k₁ ^ 2 / (1 + t * k₁) ^ 2)) +
          (fun t : ℝ => -(k₂ ^ 2 / (1 + t * k₂) ^ 2))) +
          (fun t : ℝ => -(k₃ ^ 2 / (1 + t * k₃) ^ 2)) := by
      funext a; simp only [Pi.add_apply]; ring
    rw [hfn]
    exact h2.congr_deriv (by simp [powerSum]; ring)

theorem mb_prop81_newton_identities (k₁ k₂ k₃ : ℝ) :
    k₁ + k₂ + k₃ = powerSum k₁ k₂ k₃ 1 ∧
    2 * (k₁ * k₂ + k₁ * k₃ + k₂ * k₃) = powerSum k₁ k₂ k₃ 1 ^ 2 - powerSum k₁ k₂ k₃ 2 ∧
    6 * (k₁ * k₂ * k₃) =
      powerSum k₁ k₂ k₃ 1 ^ 3 - 3 * powerSum k₁ k₂ k₃ 1 * powerSum k₁ k₂ k₃ 2 +
        2 * powerSum k₁ k₂ k₃ 3 := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [powerSum] <;> ring

/-! ## 6. MB Homogeneous Table (`Challenge/MBHomogeneousTable.lean`) -/

theorem mb_milnor_ric_and_M (l₁ l₂ l₃ : ℝ) :
    let lam : Fin 3 → ℝ := ![l₁, l₂, l₃]
    let μ₁ := milnorMu lam 0
    let μ₂ := milnorMu lam 1
    let μ₃ := milnorMu lam 2
    milnorRic lam = Matrix.diagonal ![2 * μ₂ * μ₃, 2 * μ₃ * μ₁, 2 * μ₁ * μ₂] ∧
    milnorM lam = Matrix.diagonal ![μ₁ * l₁ - μ₂ * μ₃, μ₂ * l₂ - μ₃ * μ₁, μ₃ * l₃ - μ₁ * μ₂] := by
  intro lam μ₁ μ₂ μ₃
  exact ⟨milnorRic_eq_diag lam, milnorM_eq_diag lam⟩

theorem mb_thurston_table_rows :
    milnorM ![1, 1, 1] = ((1 / 4 : ℝ)) • (1 : MBMat3) ∧
    (milnorM ![1, 1, 1]).det = 1 / 64 ∧
    milnorM ![1, 1, -1] = Matrix.diagonal ![(1 / 4 : ℝ), 1 / 4, -7 / 4] ∧
    (milnorM ![1, 1, -1]).det = -7 / 64 ∧
    milnorM ![1, 0, 0] = Matrix.diagonal ![(-3 / 4 : ℝ), 1 / 4, 1 / 4] ∧
    (milnorM ![1, 0, 0]).det = -3 / 64 := by
  have hS3 : milnorM ![1, 1, 1] = ((1 / 4 : ℝ)) • (1 : MBMat3) := by
    rw [milnorM_eq_diag]; ext i j; fin_cases i <;> fin_cases j <;> simp [milnorMu] <;> norm_num
  have hSL2 : milnorM ![1, 1, -1] = Matrix.diagonal ![(1 / 4 : ℝ), 1 / 4, -7 / 4] := by
    rw [milnorM_eq_diag]; ext i j; fin_cases i <;> fin_cases j <;> simp [milnorMu] <;> norm_num
  have hNil : milnorM ![1, 0, 0] = Matrix.diagonal ![(-3 / 4 : ℝ), 1 / 4, 1 / 4] := by
    rw [milnorM_eq_diag]; ext i j; fin_cases i <;> fin_cases j <;> simp [milnorMu] <;> norm_num
  refine ⟨hS3, ?_, hSL2, ?_, hNil, ?_⟩
  · rw [hS3, Matrix.det_smul, Fintype.card_fin, Matrix.det_one]; norm_num
  · rw [hSL2, Matrix.det_diagonal, Fin.prod_univ_three]; norm_num
  · rw [hNil, Matrix.det_diagonal, Fin.prod_univ_three]; norm_num

theorem mb_e2_and_e11_closed_forms (l₁ l₂ : ℝ) :
    (milnorRic ![l₁, l₂, 0]).trace = -(l₁ - l₂) ^ 2 / 2 ∧
    (milnorM ![l₁, l₂, 0]).det =
      -(l₁ - l₂) ^ 4 * (3 * l₁ + l₂) * (l₁ + 3 * l₂) / 64 ∧
    (0 < l₁ → 0 < l₂ → l₁ ≠ l₂ → (milnorM ![l₁, l₂, 0]).det < 0) ∧
    (0 < l₁ → l₂ < 0 →
      (0 < (milnorM ![l₁, l₂, 0]).det ↔ -3 * l₁ < l₂ ∧ l₂ < -l₁ / 3)) := by
  have hR : (milnorRic ![l₁, l₂, 0]).trace = -(l₁ - l₂) ^ 2 / 2 := by
    rw [milnorRic_eq_diag]
    simp [milnorMu, Matrix.trace, Matrix.diag, Fin.sum_univ_three]
    ring
  have hdet : (milnorM ![l₁, l₂, 0]).det =
      -(l₁ - l₂) ^ 4 * (3 * l₁ + l₂) * (l₁ + 3 * l₂) / 64 := by
    rw [milnorM_eq_diag, Matrix.det_diagonal, Fin.prod_univ_three]
    simp [milnorMu]
    ring
  refine ⟨hR, hdet, ?_, ?_⟩
  · intro h1 h2 hne
    rw [hdet]
    have h4 : 0 < (l₁ - l₂) ^ 4 := by
      have hsq : 0 < (l₁ - l₂) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
      nlinarith
    have ha : 0 < 3 * l₁ + l₂ := by linarith
    have hb : 0 < l₁ + 3 * l₂ := by linarith
    have hp : 0 < (l₁ - l₂) ^ 4 * (3 * l₁ + l₂) * (l₁ + 3 * l₂) := by positivity
    linarith
  · intro h1 h2
    rw [hdet]
    have h4 : 0 < (l₁ - l₂) ^ 4 := by
      have hd : 0 < l₁ - l₂ := by linarith
      positivity
    constructor
    · intro hpos
      have hnum_neg : (l₁ - l₂) ^ 4 * ((3 * l₁ + l₂) * (l₁ + 3 * l₂)) < 0 := by linarith
      have hneg : (3 * l₁ + l₂) * (l₁ + 3 * l₂) < 0 := by
        by_contra hge
        push Not at hge
        exact not_lt_of_ge (mul_nonneg h4.le hge) hnum_neg
      have hgt : l₁ + 3 * l₂ < 3 * l₁ + l₂ := by linarith
      have ha : 0 < 3 * l₁ + l₂ := by nlinarith
      have hb : l₁ + 3 * l₂ < 0 := by nlinarith
      constructor <;> linarith
    · rintro ⟨ha, hb⟩
      have hpa : 0 < 3 * l₁ + l₂ := by linarith
      have hpb : l₁ + 3 * l₂ < 0 := by linarith
      have hprod : (3 * l₁ + l₂) * (l₁ + 3 * l₂) < 0 := by nlinarith
      have hnum_neg : (l₁ - l₂) ^ 4 * ((3 * l₁ + l₂) * (l₁ + 3 * l₂)) < 0 :=
        mul_neg_of_pos_of_neg h4 hprod
      linarith

theorem mb_cor46_unimodular_rank_le_one (l₁ l₂ l₃ : ℝ)
    (hm1 : milnorM ![l₁, l₂, l₃] 0 0 = 0)
    (hm2 : milnorM ![l₁, l₂, l₃] 1 1 = 0) :
    milnorM ![l₁, l₂, l₃] 2 2 = 0 := by
  have hM := milnorM_eq_diag ![l₁, l₂, l₃]
  set μ₁ := milnorMu ![l₁, l₂, l₃] 0
  set μ₂ := milnorMu ![l₁, l₂, l₃] 1
  set μ₃ := milnorMu ![l₁, l₂, l₃] 2
  have hm1' : μ₁ * l₁ - μ₂ * μ₃ = 0 := by simpa [hM, μ₁, μ₂, μ₃] using hm1
  have hm2' : μ₂ * l₂ - μ₃ * μ₁ = 0 := by simpa [hM, μ₁, μ₂, μ₃] using hm2
  rw [hM]; simp only [Matrix.diagonal_apply_eq]
  change μ₃ * l₃ - μ₁ * μ₂ = 0
  have hl1 : l₁ = μ₂ + μ₃ := by simp [μ₂, μ₃, milnorMu]; ring
  have hl2 : l₂ = μ₁ + μ₃ := by simp [μ₁, μ₃, milnorMu]; ring
  have hl3 : l₃ = μ₁ + μ₂ := by simp [μ₁, μ₂, milnorMu]; ring
  rw [hl1] at hm1'
  rw [hl2] at hm2'
  rw [hl3]
  have hsum : μ₁ * μ₂ = 0 := by linarith
  have hdiff : μ₃ * (μ₁ - μ₂) = 0 := by linarith
  rcases mul_eq_zero.mp hsum with h1 | h2
  · rw [h1] at hdiff ⊢
    rcases mul_eq_zero.mp hdiff with h3 | h2'
    · rw [h3]; ring
    · have : μ₂ = 0 := by linarith
      rw [this]; ring
  · rw [h2] at hdiff ⊢
    rcases mul_eq_zero.mp hdiff with h3 | h1'
    · rw [h3]; ring
    · have : μ₁ = 0 := by linarith
      rw [this]; ring

/-! ## 7. MB Example 4.9 (`Challenge/MBExample49.lean`) -/

theorem mb_example49_sol :
    let lam : Fin 3 → ℝ := ![1, -1, 0]
    let M := milnorM lam
    let K := kTildeMB M
    milnorRic lam = Matrix.diagonal ![0, 0, -2] ∧
    M = Matrix.diagonal ![-1, -1, 1] ∧
    M.det = 1 ∧
    K = Matrix.diagonal ![-1, -1, 1] ∧
    milnorCodNormSq lam K = 16 ∧
    (∀ i j k : Fin 3, milnorCod lam K i j k = 0 ∨ |milnorCod lam K i j k| = 2) := by
  intro lam M K
  have hRic : milnorRic lam = Matrix.diagonal ![0, 0, -2] := by
    rw [milnorRic_eq_diag]
    ext i j; fin_cases i <;> fin_cases j <;> simp [lam, milnorMu]
  have hM : M = Matrix.diagonal ![-1, -1, 1] := by
    show milnorM lam = Matrix.diagonal ![-1, -1, 1]
    rw [milnorM_eq_diag]
    ext i j; fin_cases i <;> fin_cases j <;> simp [lam, milnorMu]
  have hdet : M.det = 1 := by
    rw [hM, Matrix.det_diagonal, Fin.prod_univ_three]; norm_num
  have hM2 : M * M = 1 := by
    rw [hM]; ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_three]
  have hMinv : M⁻¹ = M := by
    have h1 : M * M⁻¹ = 1 := Matrix.mul_nonsing_inv M (isUnit_iff_ne_zero.mpr (by rw [hdet]; norm_num))
    have h2 := congrArg (fun X => M * X) h1
    rw [← Matrix.mul_assoc, hM2, Matrix.one_mul, Matrix.mul_one] at h2
    exact h2
  have hK : K = Matrix.diagonal ![-1, -1, 1] := by
    show Real.sqrt M.det • M⁻¹ = Matrix.diagonal ![-1, -1, 1]
    rw [hdet, Real.sqrt_one, one_smul, hMinv, hM]
  have hnorm : milnorCodNormSq lam K = 16 := by
    rw [hK, milnorCodNormSq_diagonal]
    simp [lam, milnorMu]
    norm_num
  have hmod : ∀ i j k : Fin 3, milnorCod lam K i j k = 0 ∨ |milnorCod lam K i j k| = 2 := by
    rw [hK]
    intro i j k
    rw [milnorCod_diagonal]
    fin_cases i <;> fin_cases j <;> fin_cases k <;> simp [lam, milnorMu, lc3] <;> norm_num
  exact ⟨hRic, hM, hdet, hK, hnorm, hmod⟩

/-! ## 8. MB Example 4.11 (`Challenge/MBExample411.lean`) -/

theorem mb_example411_berger_M (r : ℝ) (hr : 0 < r) :
    milnorM (bergerLam r) = Matrix.diagonal ![r ^ 2 / 4, r ^ 2 / 4, 1 - 3 * r ^ 2 / 4] ∧
    (milnorM (bergerLam r)).det = r ^ 4 * (4 - 3 * r ^ 2) / 64 ∧
    (0 < (milnorM (bergerLam r)).det ↔ r < 2 / Real.sqrt 3) := by
  have hrne : r ≠ 0 := hr.ne'
  have hM : milnorM (bergerLam r) = Matrix.diagonal ![r ^ 2 / 4, r ^ 2 / 4, 1 - 3 * r ^ 2 / 4] := by
    rw [milnorM_eq_diag]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [bergerLam, milnorMu] <;> field_simp [hrne] <;> ring
  have hdet : (milnorM (bergerLam r)).det = r ^ 4 * (4 - 3 * r ^ 2) / 64 := by
    rw [hM, Matrix.det_diagonal, Fin.prod_univ_three]
    simp; ring
  have hiff : 0 < (milnorM (bergerLam r)).det ↔ r < 2 / Real.sqrt 3 := by
    rw [hdet]
    have hr4 : 0 < r ^ 4 := by positivity
    have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    have hs3pos : 0 < Real.sqrt 3 := by positivity
    have hprod_pos : 0 < r * Real.sqrt 3 := mul_pos hr hs3pos
    constructor
    · intro hpos
      have hnum : 0 < r ^ 4 * (4 - 3 * r ^ 2) := by linarith
      have h4 : 3 * r ^ 2 < 4 := by
        by_contra hle; push Not at hle
        exact not_lt_of_ge (mul_nonpos_of_nonneg_of_nonpos hr4.le (by linarith)) hnum
      rw [lt_div_iff₀ hs3pos]
      have hsq : (r * Real.sqrt 3) ^ 2 < 2 ^ 2 := by
        calc
          (r * Real.sqrt 3) ^ 2 = r ^ 2 * Real.sqrt 3 ^ 2 := by ring
          _ = 3 * r ^ 2 := by rw [hsq3]; ring
          _ < 4 := h4
          _ = 2 ^ 2 := by norm_num
      nlinarith
    · intro hlt
      rw [lt_div_iff₀ hs3pos] at hlt
      have h4 : 0 < 4 - 3 * r ^ 2 := by
        have hsq : (r * Real.sqrt 3) ^ 2 < 4 := by nlinarith
        have heq : (r * Real.sqrt 3) ^ 2 = 3 * r ^ 2 := by
          calc
            (r * Real.sqrt 3) ^ 2 = r ^ 2 * Real.sqrt 3 ^ 2 := by ring
            _ = 3 * r ^ 2 := by rw [hsq3]; ring
        linarith
      positivity
  exact ⟨hM, hdet, hiff⟩

theorem mb_example411_berger_codazzi (r : ℝ) (hr : 0 < r) :
    let M := milnorM (bergerLam r)
    milnorCod (bergerLam r) M.adjugate 0 1 2 = -(r ^ 3 * (r ^ 2 - 1)) / 4 ∧
    milnorCod (bergerLam r) M.adjugate 0 2 1 = -(r ^ 3 * (r ^ 2 - 1)) / 8 ∧
    milnorCod (bergerLam r) M.adjugate 1 2 0 = (r ^ 3 * (r ^ 2 - 1)) / 8 ∧
    (milnorCodNormSq (bergerLam r) M.adjugate = 0 ↔ r = 1) := by
  intro M
  have hrne : r ≠ 0 := hr.ne'
  have hM : M = Matrix.diagonal ![r ^ 2 / 4, r ^ 2 / 4, 1 - 3 * r ^ 2 / 4] :=
    (mb_example411_berger_M r hr).1
  have hadj : M.adjugate =
      Matrix.diagonal ![
        (r ^ 2 / 4) * (1 - 3 * r ^ 2 / 4),
        (r ^ 2 / 4) * (1 - 3 * r ^ 2 / 4),
        (r ^ 2 / 4) * (r ^ 2 / 4)] := by
    rw [hM, diag_adjugate_fin3]
  have hc012 : milnorCod (bergerLam r) M.adjugate 0 1 2 = -(r ^ 3 * (r ^ 2 - 1)) / 4 := by
    rw [hadj, milnorCod_diagonal]
    simp [bergerLam, milnorMu, lc3]
    field_simp [hrne]; ring
  have hc021 : milnorCod (bergerLam r) M.adjugate 0 2 1 = -(r ^ 3 * (r ^ 2 - 1)) / 8 := by
    rw [hadj, milnorCod_diagonal]
    simp [bergerLam, milnorMu, lc3]
    field_simp [hrne]; ring
  have hc120 : milnorCod (bergerLam r) M.adjugate 1 2 0 = (r ^ 3 * (r ^ 2 - 1)) / 8 := by
    rw [hadj, milnorCod_diagonal]
    simp [bergerLam, milnorMu, lc3]
    field_simp [hrne]; ring
  have hnorm : milnorCodNormSq (bergerLam r) M.adjugate = 3 * r ^ 6 * (r ^ 2 - 1) ^ 2 / 16 := by
    rw [hadj, milnorCodNormSq_diagonal]
    simp [bergerLam, milnorMu]
    field_simp [hrne]; ring
  have hiff : milnorCodNormSq (bergerLam r) M.adjugate = 0 ↔ r = 1 := by
    rw [hnorm]
    constructor
    · intro h0
      have hnum : (3 * r ^ 6) * (r ^ 2 - 1) ^ 2 = 0 := by linarith
      have hsq : (r ^ 2 - 1) ^ 2 = 0 := (mul_eq_zero.mp hnum).resolve_left (by positivity)
      have hr2 : r ^ 2 = 1 := by nlinarith
      nlinarith
    · intro h1; rw [h1]; norm_num
  exact ⟨hc012, hc021, hc120, hiff⟩

/-! ## 9. MB §5.7 Bridge & Bianchi IX Convexity Threshold (`Challenge/MBBianchiIX.lean`) -/

theorem mb_su2_milnor_bridge (A B C : ℝ) (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) :
    milnorM (su2Lam A B C) = su2M A B C := by
  set s1 := Real.sqrt (A / (B * C))
  set s2 := Real.sqrt (B / (A * C))
  set s3 := Real.sqrt (C / (A * B))
  have hs1 : 0 < s1 := Real.sqrt_pos.mpr (by positivity)
  have hs2 : 0 < s2 := Real.sqrt_pos.mpr (by positivity)
  have hs3 : 0 < s3 := Real.sqrt_pos.mpr (by positivity)
  have hs1_sq : s1 ^ 2 = A / (B * C) := Real.sq_sqrt (by positivity)
  have hs2_sq : s2 ^ 2 = B / (A * C) := Real.sq_sqrt (by positivity)
  have hs3_sq : s3 ^ 2 = C / (A * B) := Real.sq_sqrt (by positivity)
  have hs12 : s1 * s2 = 1 / C := by
    have hsq : (s1 * s2) ^ 2 = (1 / C) ^ 2 := by
      calc
        (s1 * s2) ^ 2 = s1 ^ 2 * s2 ^ 2 := by ring
        _ = (A / (B * C)) * (B / (A * C)) := by rw [hs1_sq, hs2_sq]
        _ = (1 / C) ^ 2 := by field_simp [hA.ne', hB.ne', hC.ne']
    nlinarith [mul_pos hs1 hs2, show 0 < 1 / C by positivity]
  have hs23 : s2 * s3 = 1 / A := by
    have hsq : (s2 * s3) ^ 2 = (1 / A) ^ 2 := by
      calc
        (s2 * s3) ^ 2 = s2 ^ 2 * s3 ^ 2 := by ring
        _ = (B / (A * C)) * (C / (A * B)) := by rw [hs2_sq, hs3_sq]
        _ = (1 / A) ^ 2 := by field_simp [hA.ne', hB.ne', hC.ne']
    nlinarith [mul_pos hs2 hs3, show 0 < 1 / A by positivity]
  have hs31 : s3 * s1 = 1 / B := by
    have hsq : (s3 * s1) ^ 2 = (1 / B) ^ 2 := by
      calc
        (s3 * s1) ^ 2 = s3 ^ 2 * s1 ^ 2 := by ring
        _ = (C / (A * B)) * (A / (B * C)) := by rw [hs3_sq, hs1_sq]
        _ = (1 / B) ^ 2 := by field_simp [hA.ne', hB.ne', hC.ne']
    nlinarith [mul_pos hs3 hs1, show 0 < 1 / B by positivity]
  show milnorM ![2 * s1, 2 * s2, 2 * s3] = su2M A B C
  rw [milnorM_eq_diag]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [su2M, su2P1, su2P2, su2P3, milnorMu]
  · have hstep :
        (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s1) * (2 * s1) -
          (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s2) *
            (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s3) =
          -3 * s1 ^ 2 + s2 ^ 2 + s3 ^ 2 + 2 * (s1 * s2) + 2 * (s3 * s1) - 2 * (s2 * s3) := by ring
    rw [hstep, hs1_sq, hs2_sq, hs3_sq, hs12, hs31, hs23]
    field_simp [hA.ne', hB.ne', hC.ne']; ring
  · have hstep :
        (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s2) * (2 * s2) -
          (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s3) *
            (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s1) =
          -3 * s2 ^ 2 + s3 ^ 2 + s1 ^ 2 + 2 * (s2 * s3) + 2 * (s1 * s2) - 2 * (s3 * s1) := by ring
    rw [hstep, hs1_sq, hs2_sq, hs3_sq, hs12, hs31, hs23]
    field_simp [hA.ne', hB.ne', hC.ne']; ring
  · have hstep :
        (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s3) * (2 * s3) -
          (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s1) *
            (2⁻¹ * (2 * s1 + 2 * s2 + 2 * s3) - 2 * s2) =
          -3 * s3 ^ 2 + s1 ^ 2 + s2 ^ 2 + 2 * (s3 * s1) + 2 * (s2 * s3) - 2 * (s1 * s2) := by ring
    rw [hstep, hs1_sq, hs2_sq, hs3_sq, hs12, hs31, hs23]
    field_simp [hA.ne', hB.ne', hC.ne']; ring

theorem mb_bianchi_ix_convexity_threshold (e : ℝ) (he : |e| < 1) :
    (0 < su2M (1 + e) 1 (1 - e) 0 0 ∧
     0 < su2M (1 + e) 1 (1 - e) 1 1 ∧
     0 < su2M (1 + e) 1 (1 - e) 2 2) ↔
      |e| < (Real.sqrt 2 - 1) / 2 := by
  have he_lo : -1 < e := (abs_lt.mp he).1
  have he_hi : e < 1 := (abs_lt.mp he).2
  have hprod : 0 < (1 + e) * 1 * (1 - e) := by nlinarith
  have hP1 : su2P1 (1 + e) 1 (1 - e) = 1 - 4 * e - 4 * e ^ 2 := by simp [su2P1]; ring
  have hP2 : su2P2 (1 + e) 1 (1 - e) = 1 + 4 * e ^ 2 := by simp [su2P2]; ring
  have hP3 : su2P3 (1 + e) 1 (1 - e) = 1 + 4 * e - 4 * e ^ 2 := by simp [su2P3]; ring
  have hm0 : su2M (1 + e) 1 (1 - e) 0 0 = (1 - 4 * e - 4 * e ^ 2) / ((1 + e) * 1 * (1 - e)) := by
    simp [su2M, hP1]
  have hm1 : su2M (1 + e) 1 (1 - e) 1 1 = (1 + 4 * e ^ 2) / ((1 + e) * 1 * (1 - e)) := by
    simp [su2M, hP2]
  have hm2 : su2M (1 + e) 1 (1 - e) 2 2 = (1 + 4 * e - 4 * e ^ 2) / ((1 + e) * 1 * (1 - e)) := by
    simp [su2M, hP3]
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs2pos : 0 < Real.sqrt 2 := by positivity
  rw [hm0, hm1, hm2, div_pos_iff_of_pos_right hprod, div_pos_iff_of_pos_right hprod,
    div_pos_iff_of_pos_right hprod, abs_lt]
  constructor
  · rintro ⟨h1, _, h3⟩
    have hlt1 : (2 * e + 1) ^ 2 < Real.sqrt 2 ^ 2 := by rw [hsq2]; linarith
    have hlt3 : (2 * e - 1) ^ 2 < Real.sqrt 2 ^ 2 := by rw [hsq2]; linarith
    constructor <;> nlinarith
  · rintro ⟨hlo, hhi⟩
    have h1 : 0 < 1 - 4 * e - 4 * e ^ 2 := by
      have : (2 * e + 1) ^ 2 < Real.sqrt 2 ^ 2 := by nlinarith
      rw [hsq2] at this; linarith
    have h2 : 0 < 1 + 4 * e ^ 2 := by nlinarith [sq_nonneg e]
    have h3 : 0 < 1 + 4 * e - 4 * e ^ 2 := by
      have : (2 * e - 1) ^ 2 < Real.sqrt 2 ^ 2 := by nlinarith
      rw [hsq2] at this; linarith
    exact ⟨h1, h2, h3⟩

/-! ## Explicit-Family Helpers -/

private lemma berger_4_sub_3r2_pos {r : ℝ} (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    0 < 4 - 3 * r ^ 2 := by
  have hs3 : 0 < Real.sqrt 3 := by positivity
  have hprod : 0 < r * Real.sqrt 3 := mul_pos hr0 hs3
  have hlt : r * Real.sqrt 3 < 2 := (lt_div_iff₀ hs3).mp hr1
  have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hsq : (r * Real.sqrt 3) ^ 2 < 4 := by nlinarith
  have heq : (r * Real.sqrt 3) ^ 2 = 3 * r ^ 2 := by
    calc
      (r * Real.sqrt 3) ^ 2 = r ^ 2 * Real.sqrt 3 ^ 2 := by ring
      _ = 3 * r ^ 2 := by rw [hsq3]; ring
  linarith

private lemma su2M_det (A B C : ℝ) :
    (su2M A B C).det = su2P1 A B C * su2P2 A B C * su2P3 A B C / (A * B * C) ^ 3 := by
  simp [su2M, Matrix.det_diagonal, Fin.prod_univ_three]
  ring

/-! ## 10. MB Example 5.4 (`Challenge/MBExample54.lean`) -/

theorem mb_example54_berger_J_formula (r : ℝ) (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    16 * Real.pi ^ 2 * r * Real.sqrt (milnorM (bergerLam r)).det = bergerJ r := by
  have h4 : 0 < 4 - 3 * r ^ 2 := berger_4_sub_3r2_pos hr0 hr1
  have hdet := (mb_example411_berger_M r hr0).2.1
  rw [hdet]
  unfold bergerJ
  have hfac : r ^ 4 * (4 - 3 * r ^ 2) / 64 = (r ^ 2 / 8) ^ 2 * (4 - 3 * r ^ 2) := by ring
  rw [hfac, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
  ring

theorem mb_example54_berger_J_max (r : ℝ) (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    bergerJ r ≤ 2 * Real.pi ^ 2 ∧ (bergerJ r = 2 * Real.pi ^ 2 ↔ r = 1) := by
  have h4 : 0 < 4 - 3 * r ^ 2 := berger_4_sub_3r2_pos hr0 hr1
  have hpi : 0 < 2 * Real.pi ^ 2 := by positivity
  have hsq : (r ^ 3 * Real.sqrt (4 - 3 * r ^ 2)) ^ 2 = r ^ 6 * (4 - 3 * r ^ 2) := by
    rw [mul_pow, Real.sq_sqrt h4.le]; ring
  have hid : 1 - r ^ 6 * (4 - 3 * r ^ 2) = (r ^ 2 - 1) ^ 2 * (3 * r ^ 4 + 2 * r ^ 2 + 1) := by ring
  have hfac_pos : 0 < 3 * r ^ 4 + 2 * r ^ 2 + 1 := by positivity
  have hle1 : r ^ 3 * Real.sqrt (4 - 3 * r ^ 2) ≤ 1 := by
    have hnonneg : 0 ≤ r ^ 3 * Real.sqrt (4 - 3 * r ^ 2) := by positivity
    have hle_sq : (r ^ 3 * Real.sqrt (4 - 3 * r ^ 2)) ^ 2 ≤ 1 ^ 2 := by
      have hrem : 0 ≤ (r ^ 2 - 1) ^ 2 * (3 * r ^ 4 + 2 * r ^ 2 + 1) := by positivity
      linarith
    nlinarith only [hnonneg, hle_sq]
  constructor
  · unfold bergerJ
    calc
      2 * Real.pi ^ 2 * r ^ 3 * Real.sqrt (4 - 3 * r ^ 2)
          = (2 * Real.pi ^ 2) * (r ^ 3 * Real.sqrt (4 - 3 * r ^ 2)) := by ring
      _ ≤ (2 * Real.pi ^ 2) * 1 := mul_le_mul_of_nonneg_left hle1 hpi.le
      _ = 2 * Real.pi ^ 2 := mul_one _
  · constructor
    · intro heq
      have hmul_eq : (2 * Real.pi ^ 2) * (r ^ 3 * Real.sqrt (4 - 3 * r ^ 2)) = (2 * Real.pi ^ 2) * 1 := by
        unfold bergerJ at heq
        linarith
      have h1 : r ^ 3 * Real.sqrt (4 - 3 * r ^ 2) = 1 := mul_left_cancel₀ hpi.ne' hmul_eq
      have hsq1 : r ^ 6 * (4 - 3 * r ^ 2) = 1 := by
        rw [← hsq, h1]; ring
      have hzero : (r ^ 2 - 1) ^ 2 * (3 * r ^ 4 + 2 * r ^ 2 + 1) = 0 := by linarith
      have hsq0 : (r ^ 2 - 1) ^ 2 = 0 := (mul_eq_zero.mp hzero).resolve_right hfac_pos.ne'
      have hr2 : r ^ 2 - 1 = 0 := sq_eq_zero_iff.mp hsq0
      have hfac1 : (r - 1) * (r + 1) = 0 := by linarith
      exact sub_eq_zero.mp ((mul_eq_zero.mp hfac1).resolve_right (by linarith))
    · intro h1
      rw [h1]; unfold bergerJ; norm_num

theorem mb_example54_berger_J_critical (r : ℝ) (hr0 : 0 < r) (hr1 : r < 2 / Real.sqrt 3) :
    HasDerivAt (fun x => bergerJ x ^ 2) (96 * Real.pi ^ 4 * r ^ 5 * (1 - r ^ 2)) r ∧
    (96 * Real.pi ^ 4 * r ^ 5 * (1 - r ^ 2) = 0 ↔ r = 1) := by
  have h4 : 0 < 4 - 3 * r ^ 2 := berger_4_sub_3r2_pos hr0 hr1
  have hpoly :
      HasDerivAt (fun x : ℝ => 4 * Real.pi ^ 4 * x ^ 6 * (4 - 3 * x ^ 2))
        (96 * Real.pi ^ 4 * r ^ 5 * (1 - r ^ 2)) r := by
    have h6 : HasDerivAt (fun x : ℝ => x ^ 6) (6 * r ^ 5) r :=
      (hasDerivAt_pow 6 r).congr_deriv (by push_cast; ring)
    have h2 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * r) r :=
      (hasDerivAt_pow 2 r).congr_deriv (by push_cast; ring)
    have hA : HasDerivAt (fun x : ℝ => 4 * Real.pi ^ 4 * x ^ 6) (4 * Real.pi ^ 4 * (6 * r ^ 5)) r :=
      h6.const_mul (4 * Real.pi ^ 4)
    have hB : HasDerivAt (fun x : ℝ => 4 - 3 * x ^ 2) (0 - 3 * (2 * r)) r :=
      (hasDerivAt_const r (4 : ℝ)).sub (h2.const_mul 3)
    exact (hA.mul hB).congr_deriv (by ring)
  have hloc : (fun x : ℝ => bergerJ x ^ 2) =ᶠ[nhds r]
      (fun x : ℝ => 4 * Real.pi ^ 4 * x ^ 6 * (4 - 3 * x ^ 2)) := by
    have hopen : IsOpen {x : ℝ | 0 < 4 - 3 * x ^ 2} :=
      isOpen_lt continuous_const (continuous_const.sub (continuous_const.mul (continuous_id.pow 2)))
    filter_upwards [hopen.mem_nhds h4] with x hx
    unfold bergerJ
    have hsqx : Real.sqrt (4 - 3 * x ^ 2) ^ 2 = 4 - 3 * x ^ 2 := Real.sq_sqrt hx.le
    calc
      (2 * Real.pi ^ 2 * x ^ 3 * Real.sqrt (4 - 3 * x ^ 2)) ^ 2
          = 4 * Real.pi ^ 4 * x ^ 6 * Real.sqrt (4 - 3 * x ^ 2) ^ 2 := by ring
      _ = 4 * Real.pi ^ 4 * x ^ 6 * (4 - 3 * x ^ 2) := by rw [hsqx]
  refine ⟨hpoly.congr_of_eventuallyEq hloc, ?_⟩
  constructor
  · intro h0
    have hpi4 : 0 < 96 * Real.pi ^ 4 * r ^ 5 := by positivity
    have h1 : 1 - r ^ 2 = 0 := (mul_eq_zero.mp h0).resolve_left hpi4.ne'
    have hfac1 : (r - 1) * (r + 1) = 0 := by linarith
    exact sub_eq_zero.mp ((mul_eq_zero.mp hfac1).resolve_right (by linarith))
  · intro h1; rw [h1]; ring

/-! ## 11. MB Example 6.2 (`Challenge/MBExample62.lean`) -/

theorem mb_example62_curvatures (ε χ : ℝ) (hε0 : 0 ≤ ε) (hε1 : ε < 1) :
    1 - ε ≤ radGraphR ε χ ∧
    0 < radGraphR ε χ ∧
    0 < radGraphKSph ε χ ∧
    (Real.sin χ ≠ 0 →
      radGraphR ε χ - radGraphR' ε χ * (Real.cos χ / Real.sin χ) =
        1 - ε + 6 * ε * Real.cos χ ^ 2) ∧
    radGraphR ε χ ^ 2 + 2 * radGraphR' ε χ ^ 2 - radGraphR ε χ * radGraphR'' ε χ =
      radGraphN ε (Real.cos χ ^ 2) ∧
    radGraphN ε 0 = (1 - ε) * (1 - 5 * ε) ∧
    radGraphN ε 1 = (1 + ε) * (1 + 5 * ε) := by
  have hcos_ge : -1 ≤ Real.cos (2 * χ) := Real.neg_one_le_cos (2 * χ)
  have hR_ge : 1 - ε ≤ radGraphR ε χ := by
    unfold radGraphR; nlinarith
  have hR_pos : 0 < radGraphR ε χ := by linarith
  have hA_pos : 0 < radGraphA ε χ := by
    unfold radGraphA
    exact Real.sqrt_pos.mpr (by nlinarith [sq_nonneg (radGraphR' ε χ)])
  have hksph_pos : 0 < radGraphKSph ε χ := by
    unfold radGraphKSph
    have hnum : 0 < 1 - ε + 6 * ε * Real.cos χ ^ 2 := by
      nlinarith [sq_nonneg (Real.cos χ)]
    positivity
  have hcot : Real.sin χ ≠ 0 →
      radGraphR ε χ - radGraphR' ε χ * (Real.cos χ / Real.sin χ) =
        1 - ε + 6 * ε * Real.cos χ ^ 2 := by
    intro hsin
    unfold radGraphR radGraphR'
    rw [Real.cos_two_mul, Real.sin_two_mul]
    field_simp [hsin]
    ring
  have hN_trig :
      radGraphR ε χ ^ 2 + 2 * radGraphR' ε χ ^ 2 - radGraphR ε χ * radGraphR'' ε χ =
        radGraphN ε (Real.cos χ ^ 2) := by
    unfold radGraphR radGraphR' radGraphR'' radGraphN
    rw [Real.cos_two_mul, Real.sin_two_mul]
    have hsc : Real.sin χ ^ 2 = 1 - Real.cos χ ^ 2 := by linarith [Real.sin_sq_add_cos_sq χ]
    calc
      (1 + ε * (2 * Real.cos χ ^ 2 - 1)) ^ 2 +
          2 * (-2 * ε * (2 * Real.sin χ * Real.cos χ)) ^ 2 -
          (1 + ε * (2 * Real.cos χ ^ 2 - 1)) * (-4 * ε * (2 * Real.cos χ ^ 2 - 1))
          = (1 + ε * (2 * Real.cos χ ^ 2 - 1)) ^ 2 +
              32 * ε ^ 2 * Real.sin χ ^ 2 * Real.cos χ ^ 2 +
              4 * ε * (1 + ε * (2 * Real.cos χ ^ 2 - 1)) * (2 * Real.cos χ ^ 2 - 1) := by ring
      _ = (1 + ε * (2 * Real.cos χ ^ 2 - 1)) ^ 2 +
            32 * ε ^ 2 * (1 - Real.cos χ ^ 2) * Real.cos χ ^ 2 +
            4 * ε * (1 + ε * (2 * Real.cos χ ^ 2 - 1)) * (2 * Real.cos χ ^ 2 - 1) := by rw [hsc]
      _ = 1 - 6 * ε + 5 * ε ^ 2 + 12 * ε * (1 + ε) * Real.cos χ ^ 2 -
            12 * ε ^ 2 * (Real.cos χ ^ 2) ^ 2 := by ring
  refine ⟨hR_ge, hR_pos, hksph_pos, hcot, hN_trig, ?_, ?_⟩
  · simp [radGraphN]; ring
  · simp [radGraphN]; ring

theorem mb_example62_indefinite_iff (ε : ℝ) (hε0 : 0 ≤ ε) (hε1 : ε < 1) :
    (ε < 1 / 5 → ∀ z ∈ Set.Icc (0 : ℝ) 1, 0 < radGraphN ε z) ∧
    (∀ z : ℝ, radGraphN (1 / 5) z = (12 / 25 : ℝ) * z * (6 - z)) ∧
    (1 / 5 < ε →
      0 < radGraphZStar ε ∧ radGraphZStar ε < 1 ∧
      radGraphN ε (radGraphZStar ε) = 0 ∧
      (∀ z ∈ Set.Icc (0 : ℝ) 1,
        (radGraphN ε z < 0 ↔ z < radGraphZStar ε) ∧
        (radGraphN ε z = 0 ↔ z = radGraphZStar ε) ∧
        (0 < radGraphN ε z ↔ radGraphZStar ε < z))) ∧
    ((∃ χ : ℝ, radGraphKMer ε χ < 0) ↔ 1 / 5 < ε) := by
  have hconv : ε < 1 / 5 → ∀ z ∈ Set.Icc (0 : ℝ) 1, 0 < radGraphN ε z := by
    intro hlt z hz
    rcases hz with ⟨hz0, hz1⟩
    unfold radGraphN
    -- Rewrite as (1 - ε)(1 - 5ε) + 12 ε z (1 + ε(1 - z)) > 0!
    have hrew :
        1 - 6 * ε + 5 * ε ^ 2 + 12 * ε * (1 + ε) * z - 12 * ε ^ 2 * z ^ 2 =
          (1 - ε) * (1 - 5 * ε) + 12 * ε * z * (1 + ε * (1 - z)) := by ring
    rw [hrew]
    have h1 : 0 < (1 - ε) * (1 - 5 * ε) := by nlinarith
    have h2 : 0 ≤ 12 * ε * z * (1 + ε * (1 - z)) := by
      have h3 : 0 ≤ 1 + ε * (1 - z) := by nlinarith
      positivity
    linarith
  have h15 : ∀ z : ℝ, radGraphN (1 / 5) z = (12 / 25 : ℝ) * z * (6 - z) := by
    intro z; unfold radGraphN; ring
  have hgt :
      1 / 5 < ε →
        0 < radGraphZStar ε ∧ radGraphZStar ε < 1 ∧
        radGraphN ε (radGraphZStar ε) = 0 ∧
        (∀ z ∈ Set.Icc (0 : ℝ) 1,
          (radGraphN ε z < 0 ↔ z < radGraphZStar ε) ∧
          (radGraphN ε z = 0 ↔ z = radGraphZStar ε) ∧
          (0 < radGraphN ε z ↔ radGraphZStar ε < z)) := by
    intro h5
    have hεp : 0 < ε := by linarith
    set s := Real.sqrt (3 * (1 + 2 * ε ^ 2))
    have hs_pos : 0 < s := Real.sqrt_pos.mpr (by positivity)
    have hs_sq : s ^ 2 = 3 * (1 + 2 * ε ^ 2) := Real.sq_sqrt (by positivity)
    set z1 := radGraphZStar ε
    set z2 := (3 * (1 + ε) + 2 * s) / (6 * ε)
    have hz1_def : z1 = (3 * (1 + ε) - 2 * s) / (6 * ε) := rfl
    have h2s_lt : 2 * s < 3 * (1 + ε) := by
      have hsq : (2 * s) ^ 2 < (3 * (1 + ε)) ^ 2 := by
        have : (2 * s) ^ 2 = 4 * s ^ 2 := by ring
        rw [this, hs_sq]; nlinarith
      nlinarith
    have hz1_pos : 0 < z1 := by
      rw [hz1_def]; exact div_pos (by linarith) (by linarith)
    have h3_lt_2s : 3 * (1 - ε) < 2 * s := by
      have hsq : (3 * (1 - ε)) ^ 2 < (2 * s) ^ 2 := by
        have : (2 * s) ^ 2 = 4 * s ^ 2 := by ring
        rw [this, hs_sq]; nlinarith
      nlinarith
    have hz1_lt1 : z1 < 1 := by
      rw [hz1_def, div_lt_one (by linarith)]
      linarith
    have hz2_gt1 : 1 < z2 := by
      rw [show (1 : ℝ) < (3 * (1 + ε) + 2 * s) / (6 * ε) ↔ 6 * ε < 3 * (1 + ε) + 2 * s from
        (lt_div_iff₀ (by linarith)).trans (by rw [one_mul])]
      linarith
    have hfac : ∀ z : ℝ, radGraphN ε z = -12 * ε ^ 2 * (z - z1) * (z - z2) := by
      intro z
      unfold radGraphN
      rw [hz1_def]
      have hne : (6 * ε) ≠ 0 := by linarith
      have hmul :
          -12 * ε ^ 2 * (z - (3 * (1 + ε) - 2 * s) / (6 * ε)) *
              (z - (3 * (1 + ε) + 2 * s) / (6 * ε)) =
            -12 * ε ^ 2 * z ^ 2 + 12 * ε * (1 + ε) * z -
              ((3 * (1 + ε)) ^ 2 - 4 * s ^ 2) / 3 := by
        field_simp [hne]; ring
      rw [hmul, hs_sq]
      ring
    have hroot : radGraphN ε z1 = 0 := by rw [hfac]; ring
    have hsigns : ∀ z ∈ Set.Icc (0 : ℝ) 1,
        (radGraphN ε z < 0 ↔ z < z1) ∧
        (radGraphN ε z = 0 ↔ z = z1) ∧
        (0 < radGraphN ε z ↔ z1 < z) := by
      intro z hz
      have hfac_pos : 0 < -12 * ε ^ 2 * (z - z2) := by
        have : z - z2 < 0 := by linarith [hz.2]
        nlinarith [sq_pos_of_pos hεp]
      have hN : radGraphN ε z = (-12 * ε ^ 2 * (z - z2)) * (z - z1) := by
        rw [hfac]; ring
      rw [hN]
      refine ⟨?_, ?_, ?_⟩
      · constructor <;> intro h <;> nlinarith
      · constructor <;> intro h <;> nlinarith
      · constructor <;> intro h <;> nlinarith
    exact ⟨hz1_pos, hz1_lt1, hroot, hsigns⟩
  have hiff : (∃ χ : ℝ, radGraphKMer ε χ < 0) ↔ 1 / 5 < ε := by
    constructor
    · rintro ⟨χ, hneg⟩
      have hc := mb_example62_curvatures ε χ hε0 hε1
      have hA_pos : 0 < radGraphA ε χ := by
        unfold radGraphA
        exact Real.sqrt_pos.mpr (by nlinarith [hc.2.1, sq_nonneg (radGraphR' ε χ)])
      have hN_neg : radGraphN ε (Real.cos χ ^ 2) < 0 := by
        unfold radGraphKMer at hneg
        rw [hc.2.2.2.2.1] at hneg
        have hA3 : 0 < radGraphA ε χ ^ 3 := by positivity
        by_contra hge
        push Not at hge
        exact not_lt_of_ge (div_nonneg hge hA3.le) hneg
      by_contra hle; push Not at hle
      have hzmem : Real.cos χ ^ 2 ∈ Set.Icc (0 : ℝ) 1 :=
        ⟨sq_nonneg _, by nlinarith [Real.sin_sq_add_cos_sq χ, sq_nonneg (Real.sin χ)]⟩
      rcases lt_or_eq_of_le hle with hlt | heq
      · linarith [hconv hlt (Real.cos χ ^ 2) hzmem]
      · rw [heq, h15] at hN_neg
        have hz0 : 0 ≤ Real.cos χ ^ 2 := hzmem.1
        have hz1 : Real.cos χ ^ 2 ≤ 1 := hzmem.2
        nlinarith
    · intro h5
      refine ⟨Real.pi / 2, ?_⟩
      have hc := mb_example62_curvatures ε (Real.pi / 2) hε0 hε1
      have hA_pos : 0 < radGraphA ε (Real.pi / 2) := by
        unfold radGraphA
        exact Real.sqrt_pos.mpr (by nlinarith [hc.2.1, sq_nonneg (radGraphR' ε (Real.pi / 2))])
      unfold radGraphKMer
      rw [hc.2.2.2.2.1, Real.cos_pi_div_two]
      have hN0 : radGraphN ε (0 ^ 2) < 0 := by
        rw [zero_pow (by norm_num), hc.2.2.2.2.2.1]
        nlinarith
      exact div_neg_of_neg_of_pos hN0 (by positivity)
  exact ⟨hconv, h15, hgt, hiff⟩

/-! ## 12. MB Theorem 5.20 (`Challenge/MBTheorem520.lean`) -/

private lemma su2P_ordered_pos {A B C : ℝ} (hC : 0 < C) (hCB : C ≤ B) (hBA : B ≤ A) :
    0 < su2P2 A B C ∧ 0 < su2P3 A B C := by
  have hP2_id : su2P2 A B C = (A - B + C) ^ 2 + 4 * (A - B) * (B - C) := by
    simp [su2P2]; ring
  have hP3_id : su2P3 A B C = C * (2 * A + 2 * B - 3 * C) + (A - B) ^ 2 := by
    simp [su2P3]; ring
  constructor
  · rw [hP2_id]
    have h1 : 0 < A - B + C := by linarith
    have h2 : 0 ≤ 4 * (A - B) * (B - C) := by nlinarith
    nlinarith
  · rw [hP3_id]
    have h1 : 0 < 2 * A + 2 * B - 3 * C := by linarith
    nlinarith [sq_nonneg (A - B)]

private lemma su2_at_most_one_neg {A B C : ℝ} (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) :
    (0 < su2P2 A B C ∧ 0 < su2P3 A B C) ∨
    (0 < su2P1 A B C ∧ 0 < su2P3 A B C) ∨
    (0 < su2P1 A B C ∧ 0 < su2P2 A B C) := by
  -- Symmetric in (A, B, C): find the largest element; the other two P_i are strictly positive.
  by_cases hAB : B ≤ A
  · by_cases hCA : C ≤ A
    · left
      by_cases hCB : C ≤ B
      · exact su2P_ordered_pos hC hCB hAB
      · push Not at hCB
        have h := su2P_ordered_pos hB hCB.le hCA
        have h2 : su2P2 A C B = su2P3 A B C := by simp [su2P2, su2P3]; ring
        have h3 : su2P3 A C B = su2P2 A B C := by simp [su2P2, su2P3]; ring
        rw [h2, h3] at h
        exact ⟨h.2, h.1⟩
    · push Not at hCA
      right; right
      have h := su2P_ordered_pos hB hAB hCA.le
      have h2 : su2P2 C A B = su2P1 A B C := by simp [su2P2, su2P1]
      have h3 : su2P3 C A B = su2P2 A B C := by simp [su2P3, su2P2]
      rw [h2, h3] at h
      exact h
  · push Not at hAB
    by_cases hCB : C ≤ B
    · right; left
      by_cases hCA : C ≤ A
      · have h := su2P_ordered_pos hC hCA hAB.le
        have h2 : su2P2 B A C = su2P1 A B C := by simp [su2P2, su2P1]; ring
        have h3 : su2P3 B A C = su2P3 A B C := by simp [su2P3]; ring
        rw [h2, h3] at h
        exact h
      · push Not at hCA
        have h := su2P_ordered_pos hA hCA.le hCB
        have h2 : su2P2 B C A = su2P3 A B C := by simp [su2P2, su2P3]
        have h3 : su2P3 B C A = su2P1 A B C := by simp [su2P3, su2P1]
        rw [h2, h3] at h
        exact ⟨h.2, h.1⟩
    · push Not at hCB
      right; right
      have h := su2P_ordered_pos hA hAB.le hCB.le
      have h2 : su2P2 C B A = su2P2 A B C := by simp [su2P2]; ring
      have h3 : su2P3 C B A = su2P1 A B C := by simp [su2P3, su2P1]; ring
      rw [h2, h3] at h
      exact ⟨h.2, h.1⟩

theorem mb_theorem520_no_indefinite_branch (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) :
    (C ≤ B → B ≤ A → 0 < su2P2 A B C ∧ 0 < su2P3 A B C) ∧
    (0 < (su2M A B C).det → 0 < su2P1 A B C ∧ 0 < su2P2 A B C ∧ 0 < su2P3 A B C) := by
  refine ⟨fun hCB hBA => su2P_ordered_pos hC hCB hBA, ?_⟩
  intro hdet
  have hABC : 0 < A * B * C := by positivity
  have hprod : 0 < su2P1 A B C * su2P2 A B C * su2P3 A B C := by
    rw [su2M_det] at hdet
    have h3 : 0 < (A * B * C) ^ 3 := by positivity
    exact (div_pos_iff_of_pos_right h3).mp hdet
  rcases su2_at_most_one_neg hA hB hC with ⟨h2, h3⟩ | ⟨h1, h3⟩ | ⟨h1, h2⟩
  · refine ⟨?_, h2, h3⟩
    by_contra hle; push Not at hle
    have : su2P1 A B C * (su2P2 A B C * su2P3 A B C) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg hle (mul_pos h2 h3).le
    linarith [mul_assoc (su2P1 A B C) (su2P2 A B C) (su2P3 A B C)]
  · refine ⟨h1, ?_, h3⟩
    by_contra hle; push Not at hle
    have : su2P2 A B C * (su2P1 A B C * su2P3 A B C) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg hle (mul_pos h1 h3).le
    linarith [show su2P1 A B C * su2P2 A B C * su2P3 A B C =
      su2P2 A B C * (su2P1 A B C * su2P3 A B C) by ring]
  · refine ⟨h1, h2, ?_⟩
    by_contra hle; push Not at hle
    have : (su2P1 A B C * su2P2 A B C) * su2P3 A B C ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos (mul_pos h1 h2).le hle
    linarith

theorem mb_theorem520_J_le_two_pi_sq (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hdet : 0 < (su2M A B C).det) :
    let P1 := su2P1 A B C
    let P2 := su2P2 A B C
    let P3 := su2P3 A B C
    let S := su2S A B C
    (su2J A B C / (2 * Real.pi ^ 2)) ^ 2 =
      512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) /
        ((S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2) ∧
    su2J A B C ≤ 2 * Real.pi ^ 2 ∧
    (su2J A B C = 2 * Real.pi ^ 2 ↔ A = B ∧ B = C) := by
  intro P1 P2 P3 S
  have hP := (mb_theorem520_no_indefinite_branch A B C hA hB hC).2 hdet
  rcases hP with ⟨hP1, hP2, hP3⟩
  have hXYZ := su2_XYZ_pos_of_P_pos hA hB hC hP1 hP2 hP3
  have hABC : 0 < A * B * C := by positivity
  have hpi : 0 < 2 * Real.pi ^ 2 := by positivity
  have hdet_eq : (su2M A B C).det = P1 * P2 * P3 / (A * B * C) ^ 3 := su2M_det A B C
  have hJsq : (su2J A B C / (2 * Real.pi ^ 2)) ^ 2 = P1 * P2 * P3 / (A * B * C) ^ 2 := by
    unfold su2J
    have hdiv :
        2 * Real.pi ^ 2 * Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det / (2 * Real.pi ^ 2) =
          Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det := by
      field_simp [hpi.ne']
    rw [hdiv, mul_pow, Real.sq_sqrt hABC.le, Real.sq_sqrt hdet.le, hdet_eq]
    field_simp [hABC.ne']
  have hSP1 : 0 < S + P1 := by simp only [S, su2S]; linarith
  have hSP2 : 0 < S + P2 := by simp only [S, su2S]; linarith
  have hSP3 : 0 < S + P3 := by simp only [S, su2S]; linarith
  have hpoly_id :
      512 * (P1 + P2) * (P2 + P3) * (P3 + P1) * (A * B * C) ^ 2 =
        (S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2 := by
    have h12 : P1 + P2 = 2 * su2X A B C * su2Y A B C := by
      simp only [P1, P2, su2P1, su2P2, su2X, su2Y]; ring
    have h23 : P2 + P3 = 2 * su2Y A B C * su2Z A B C := by
      simp only [P2, P3, su2P2, su2P3, su2Y, su2Z]; ring
    have h31 : P3 + P1 = 2 * su2Z A B C * su2X A B C := by
      simp only [P3, P1, su2P3, su2P1, su2Z, su2X]; ring
    have hs1 : S + P1 = 4 * A * su2X A B C := by
      simp only [S, su2S, P1, P2, P3, su2P1, su2P2, su2P3, su2X]; ring
    have hs2 : S + P2 = 4 * B * su2Y A B C := by
      simp only [S, su2S, P1, P2, P3, su2P1, su2P2, su2P3, su2Y]; ring
    have hs3 : S + P3 = 4 * C * su2Z A B C := by
      simp only [S, su2S, P1, P2, P3, su2P1, su2P2, su2P3, su2Z]; ring
    rw [h12, h23, h31, hs1, hs2, hs3]
    ring
  have hrat :
      (su2J A B C / (2 * Real.pi ^ 2)) ^ 2 =
        512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) /
          ((S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2) := by
    rw [hJsq]
    have hden1 : (A * B * C) ^ 2 ≠ 0 := by positivity
    have hden2 : (S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2 ≠ 0 := by positivity
    rw [div_eq_div_iff hden1 hden2]
    calc
      P1 * P2 * P3 * ((S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2)
          = P1 * P2 * P3 * (512 * (P1 + P2) * (P2 + P3) * (P3 + P1) * (A * B * C) ^ 2) := by
            rw [hpoly_id]
      _ = 512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) * (A * B * C) ^ 2 := by ring
  -- AM-GM bounds:
  have ham1 : 4 * (P1 + P2) * (P1 + P3) ≤ (S + P1) ^ 2 := by
    have : (S + P1) ^ 2 - 4 * (P1 + P2) * (P1 + P3) = (P2 - P3) ^ 2 := by
      simp only [S, su2S]; ring
    linarith [sq_nonneg (P2 - P3)]
  have ham2 : 4 * (P2 + P3) * (P2 + P1) ≤ (S + P2) ^ 2 := by
    have : (S + P2) ^ 2 - 4 * (P2 + P3) * (P2 + P1) = (P3 - P1) ^ 2 := by
      simp only [S, su2S]; ring
    linarith [sq_nonneg (P3 - P1)]
  have ham3 : 4 * (P3 + P1) * (P3 + P2) ≤ (S + P3) ^ 2 := by
    have : (S + P3) ^ 2 - 4 * (P3 + P1) * (P3 + P2) = (P1 - P2) ^ 2 := by
      simp only [S, su2S]; ring
    linarith [sq_nonneg (P1 - P2)]
  have ham_prod1 :
      64 * (P1 + P2) ^ 2 * (P2 + P3) ^ 2 * (P3 + P1) ^ 2 ≤
        (S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2 := by
    have h12 :
        (4 * (P1 + P2) * (P1 + P3)) * (4 * (P2 + P3) * (P2 + P1)) ≤ (S + P1) ^ 2 * (S + P2) ^ 2 :=
      mul_le_mul ham1 ham2 (by positivity) (by positivity)
    have h123 :
        (4 * (P1 + P2) * (P1 + P3)) * (4 * (P2 + P3) * (P2 + P1)) * (4 * (P3 + P1) * (P3 + P2)) ≤
          (S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2 :=
      mul_le_mul h12 ham3 (by positivity) (by positivity)
    linarith [show (4 * (P1 + P2) * (P1 + P3)) * (4 * (P2 + P3) * (P2 + P1)) *
        (4 * (P3 + P1) * (P3 + P2)) =
        64 * (P1 + P2) ^ 2 * (P2 + P3) ^ 2 * (P3 + P1) ^ 2 by ring]
  have ham_prod2 : 8 * P1 * P2 * P3 ≤ (P1 + P2) * (P2 + P3) * (P3 + P1) := by
    have : (P1 + P2) * (P2 + P3) * (P3 + P1) - 8 * P1 * P2 * P3 =
        P1 * (P2 - P3) ^ 2 + P2 * (P3 - P1) ^ 2 + P3 * (P1 - P2) ^ 2 := by ring
    have hnn : 0 ≤ P1 * (P2 - P3) ^ 2 + P2 * (P3 - P1) ^ 2 + P3 * (P1 - P2) ^ 2 := by positivity
    linarith
  have hnum_le_den :
      512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) ≤
        (S + P1) ^ 2 * (S + P2) ^ 2 * (S + P3) ^ 2 := by
    have hmul :
        512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) ≤
          64 * (P1 + P2) ^ 2 * (P2 + P3) ^ 2 * (P3 + P1) ^ 2 := by
      have hpos : 0 ≤ 64 * (P1 + P2) * (P2 + P3) * (P3 + P1) := by positivity
      have := mul_le_mul_of_nonneg_left ham_prod2 hpos
      linarith
    linarith
  have hJ_nonneg : 0 ≤ su2J A B C := by unfold su2J; positivity
  have hJ_le : su2J A B C ≤ 2 * Real.pi ^ 2 := by
    have hsq_le : (su2J A B C / (2 * Real.pi ^ 2)) ^ 2 ≤ 1 := by
      rw [hrat, div_le_one (by positivity)]
      exact hnum_le_den
    have hdiv_le : su2J A B C / (2 * Real.pi ^ 2) ≤ 1 := by
      have hnn : 0 ≤ su2J A B C / (2 * Real.pi ^ 2) := div_nonneg hJ_nonneg hpi.le
      nlinarith only [hsq_le, hnn]
    exact (div_le_one hpi).mp hdiv_le
  have hiff : su2J A B C = 2 * Real.pi ^ 2 ↔ A = B ∧ B = C := by
    constructor
    · intro heq
      have h1 : (su2J A B C / (2 * Real.pi ^ 2)) ^ 2 = 1 := by
        rw [heq, div_self hpi.ne']; norm_num
      rw [hrat, div_eq_one_iff_eq (by positivity)] at h1
      have hmul_eq :
          512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) =
            64 * (P1 + P2) ^ 2 * (P2 + P3) ^ 2 * (P3 + P1) ^ 2 := by
        have hle_mid :
            512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) ≤
              64 * (P1 + P2) ^ 2 * (P2 + P3) ^ 2 * (P3 + P1) ^ 2 := by
          have := mul_le_mul_of_nonneg_left ham_prod2
            (show 0 ≤ 64 * (P1 + P2) * (P2 + P3) * (P3 + P1) by positivity)
          linarith
        linarith
      have hpos_fac : 0 < 64 * (P1 + P2) * (P2 + P3) * (P3 + P1) := by positivity
      have hprod0 :
          (64 * (P1 + P2) * (P2 + P3) * (P3 + P1)) *
              ((P1 + P2) * (P2 + P3) * (P3 + P1) - 8 * P1 * P2 * P3) = 0 := by
        linarith [hmul_eq]
      have ham2_eq : (P1 + P2) * (P2 + P3) * (P3 + P1) - 8 * P1 * P2 * P3 = 0 :=
        (mul_eq_zero.mp hprod0).resolve_left hpos_fac.ne'
      have hsum_sq : P1 * (P2 - P3) ^ 2 + P2 * (P3 - P1) ^ 2 + P3 * (P1 - P2) ^ 2 = 0 := by
        linarith [show (P1 + P2) * (P2 + P3) * (P3 + P1) - 8 * P1 * P2 * P3 =
          P1 * (P2 - P3) ^ 2 + P2 * (P3 - P1) ^ 2 + P3 * (P1 - P2) ^ 2 by ring]
      have ht1 : 0 ≤ P1 * (P2 - P3) ^ 2 := by positivity
      have ht2 : 0 ≤ P2 * (P3 - P1) ^ 2 := by positivity
      have ht3 : 0 ≤ P3 * (P1 - P2) ^ 2 := by positivity
      have hP12 : P1 = P2 := by
        have h0 : P3 * (P1 - P2) ^ 2 = 0 := by linarith
        exact sub_eq_zero.mp (sq_eq_zero_iff.mp ((mul_eq_zero.mp h0).resolve_left hP3.ne'))
      have hP23 : P2 = P3 := by
        have h0 : P1 * (P2 - P3) ^ 2 = 0 := by linarith
        exact sub_eq_zero.mp (sq_eq_zero_iff.mp ((mul_eq_zero.mp h0).resolve_left hP1.ne'))
      have hd1 : P1 - P2 = 2 * su2Z A B C * (su2X A B C - su2Y A B C) := by
        simp [P1, P2, su2P1, su2P2, su2X, su2Y, su2Z]; ring
      have hd2 : P2 - P3 = 2 * su2X A B C * (su2Y A B C - su2Z A B C) := by
        simp [P2, P3, su2P2, su2P3, su2X, su2Y, su2Z]; ring
      have hZ0 : (2 * su2Z A B C) * (su2X A B C - su2Y A B C) = 0 := by linarith
      have hX0 : (2 * su2X A B C) * (su2Y A B C - su2Z A B C) = 0 := by linarith
      have hXYeq : su2X A B C = su2Y A B C :=
        sub_eq_zero.mp ((mul_eq_zero.mp hZ0).resolve_left (by linarith [hXYZ.2.2]))
      have hYZeq : su2Y A B C = su2Z A B C :=
        sub_eq_zero.mp ((mul_eq_zero.mp hX0).resolve_left (by linarith [hXYZ.1]))
      simp only [su2X, su2Y, su2Z] at hXYeq hYZeq
      constructor <;> linarith
    · rintro ⟨rfl, rfl⟩
      unfold su2J
      have hP_eq : su2P1 A A A = A ^ 2 ∧ su2P2 A A A = A ^ 2 ∧ su2P3 A A A = A ^ 2 := by
        refine ⟨?_, ?_, ?_⟩ <;> simp [su2P1, su2P2, su2P3] <;> ring
      have hdet_A : (su2M A A A).det = (A ^ 3)⁻¹ := by
        rw [su2M_det, hP_eq.1, hP_eq.2.1, hP_eq.2.2]
        field_simp [hA.ne']
      rw [hdet_A]
      have hprod_sqrt : Real.sqrt (A * A * A) * Real.sqrt (A ^ 3)⁻¹ = 1 := by
        rw [← Real.sqrt_mul (by positivity)]
        have : A * A * A * (A ^ 3)⁻¹ = 1 := by field_simp [hA.ne']
        rw [this, Real.sqrt_one]
      calc
        2 * Real.pi ^ 2 * Real.sqrt (A * A * A) * Real.sqrt (A ^ 3)⁻¹
            = 2 * Real.pi ^ 2 * (Real.sqrt (A * A * A) * Real.sqrt (A ^ 3)⁻¹) := by ring
        _ = 2 * Real.pi ^ 2 := by rw [hprod_sqrt, mul_one]
  exact ⟨hrat, hJ_le, hiff⟩

/-! ## 13. MB Proposition 5.21 (`Challenge/MBProp521.lean`) -/

theorem mb_prop521_chern_simons_range (A B C : ℝ)
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hdet : 0 < (su2M A B C).det) :
    0 < su2X A B C ∧ 0 < su2Y A B C ∧ 0 < su2Z A B C ∧
    -4 < su2CSPont A B C ∧ su2CSPont A B C ≤ -2 ∧
    (su2CSPont A B C = -2 ↔ A = B ∧ B = C) ∧
    (¬ (A = B ∧ B = C) → -2 < su2CSNorm A B C ∧ su2CSNorm A B C < -1) := by
  have hP := (mb_theorem520_no_indefinite_branch A B C hA hB hC).2 hdet
  rcases hP with ⟨hP1, hP2, hP3⟩
  have hXYZ := su2_XYZ_pos_of_P_pos hA hB hC hP1 hP2 hP3
  rcases hXYZ with ⟨hX, hY, hZ⟩
  have hABC : 0 < A * B * C := by positivity
  have hYZ : su2Y A B C * su2Z A B C = A ^ 2 - (B - C) ^ 2 := by simp [su2Y, su2Z]; ring
  have hZX : su2Z A B C * su2X A B C = B ^ 2 - (C - A) ^ 2 := by simp [su2Z, su2X]; ring
  have hXY : su2X A B C * su2Y A B C = C ^ 2 - (A - B) ^ 2 := by simp [su2X, su2Y]; ring
  have hle1 : su2Y A B C * su2Z A B C ≤ A ^ 2 := by rw [hYZ]; linarith [sq_nonneg (B - C)]
  have hle2 : su2Z A B C * su2X A B C ≤ B ^ 2 := by rw [hZX]; linarith [sq_nonneg (C - A)]
  have hle3 : su2X A B C * su2Y A B C ≤ C ^ 2 := by rw [hXY]; linarith [sq_nonneg (A - B)]
  have hsq_le : (su2X A B C * su2Y A B C * su2Z A B C) ^ 2 ≤ (A * B * C) ^ 2 := by
    have h12 :
        (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) ≤ A ^ 2 * B ^ 2 :=
      mul_le_mul hle1 hle2 (by positivity) (by positivity)
    have h123 :
        (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) * (su2X A B C * su2Y A B C) ≤
          A ^ 2 * B ^ 2 * C ^ 2 :=
      mul_le_mul h12 hle3 (by positivity) (by positivity)
    linarith [show (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) *
        (su2X A B C * su2Y A B C) = (su2X A B C * su2Y A B C * su2Z A B C) ^ 2 by ring,
      show A ^ 2 * B ^ 2 * C ^ 2 = (A * B * C) ^ 2 by ring]
  have hschur : su2X A B C * su2Y A B C * su2Z A B C ≤ A * B * C := by
    have hpos : 0 < su2X A B C * su2Y A B C * su2Z A B C := mul_pos (mul_pos hX hY) hZ
    nlinarith only [hsq_le, hpos, hABC]
  have hgt : -4 < su2CSPont A B C := by
    unfold su2CSPont
    have : 0 < 2 * su2X A B C * su2Y A B C * su2Z A B C / (A * B * C) := by positivity
    linarith
  have hle : su2CSPont A B C ≤ -2 := by
    unfold su2CSPont
    have : 2 * su2X A B C * su2Y A B C * su2Z A B C / (A * B * C) ≤ 2 := by
      rw [div_le_iff₀ hABC]; linarith
    linarith
  have hiff : su2CSPont A B C = -2 ↔ A = B ∧ B = C := by
    unfold su2CSPont
    constructor
    · intro heq
      have hrat : su2X A B C * su2Y A B C * su2Z A B C = A * B * C := by
        have hdiv : 2 * su2X A B C * su2Y A B C * su2Z A B C / (A * B * C) = 2 := by linarith
        have := (div_eq_iff hABC.ne').mp hdiv
        linarith
      have hsq_eq : (su2X A B C * su2Y A B C * su2Z A B C) ^ 2 = (A * B * C) ^ 2 := by
        rw [hrat]
      have hBC : B = C := by
        by_contra hne
        have hlt1 : su2Y A B C * su2Z A B C < A ^ 2 := by
          rw [hYZ]; linarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]
        have h12 : (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) < A ^ 2 * B ^ 2 :=
          lt_of_lt_of_le (mul_lt_mul_of_pos_right hlt1 (mul_pos hZ hX))
            (mul_le_mul_of_nonneg_left hle2 (by positivity))
        have h123 :
            (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) * (su2X A B C * su2Y A B C) <
              A ^ 2 * B ^ 2 * C ^ 2 :=
          lt_of_lt_of_le (mul_lt_mul_of_pos_right h12 (mul_pos hX hY))
            (mul_le_mul_of_nonneg_left hle3 (by positivity))
        linarith [show (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) *
            (su2X A B C * su2Y A B C) = (su2X A B C * su2Y A B C * su2Z A B C) ^ 2 by ring,
          show A ^ 2 * B ^ 2 * C ^ 2 = (A * B * C) ^ 2 by ring]
      have hAB : A = B := by
        by_contra hne
        have hlt3 : su2X A B C * su2Y A B C < C ^ 2 := by
          rw [hXY]; linarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]
        have h12 : (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) ≤ A ^ 2 * B ^ 2 :=
          mul_le_mul hle1 hle2 (by positivity) (by positivity)
        have h123 :
            (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) * (su2X A B C * su2Y A B C) <
              A ^ 2 * B ^ 2 * C ^ 2 :=
          lt_of_le_of_lt (mul_le_mul_of_nonneg_right h12 (mul_pos hX hY).le)
            (mul_lt_mul_of_pos_left hlt3 (by positivity))
        linarith [show (su2Y A B C * su2Z A B C) * (su2Z A B C * su2X A B C) *
            (su2X A B C * su2Y A B C) = (su2X A B C * su2Y A B C * su2Z A B C) ^ 2 by ring,
          show A ^ 2 * B ^ 2 * C ^ 2 = (A * B * C) ^ 2 by ring]
      exact ⟨hAB, hBC⟩
    · rintro ⟨rfl, rfl⟩
      simp only [su2X, su2Y, su2Z]
      field_simp [hA.ne']; ring
  have hnorm : ¬ (A = B ∧ B = C) → -2 < su2CSNorm A B C ∧ su2CSNorm A B C < -1 := by
    intro hne
    have hlt : su2CSPont A B C < -2 := lt_of_le_of_ne hle (mt hiff.mp hne)
    unfold su2CSNorm
    constructor <;> linarith
  exact ⟨hX, hY, hZ, hgt, hle, hiff, hnorm⟩

end KS.Challenge
