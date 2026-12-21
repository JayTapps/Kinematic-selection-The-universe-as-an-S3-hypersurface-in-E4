import Mathlib.Data.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Span.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.RingTheory.MvPolynomial.Homogeneous
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
# KS Definitions for MA (v6.1) — Unified Module (`KS.Defs.MA`)

Consolidates all pointwise definitions needed by the MA (v6.1) Lean 4 challenge files (`G-21`):
- **§4.1** Principal symbol (`Lemma 4.1`, `Theorem B`, `Corollary 4.2`);
- **§4.2** Prolonged symbol and Cartan's test (`Theorem C(2)–(3)`);
- **§7** Shell prefactor, Möbius chart flow, Lorentz model, and Theorem 7.8 embedding (`Prop 7.1`, `Lemma 7.3`, `Prop 7.6`, `Theorem 7.8`);
- **§8** Polynomial forms `𝒯`, `ℛ`, dual tensor `W`, and Rivertz polynomials (`Prop 8.1`, `Prop 8.2`, `Theorem 8.6`);
- **§9** Chiral splitting `𝔰𝔬(4) = 𝔰𝔲(2)_+ ⊕ 𝔰𝔲(2)_-` (`Theorem 9.1`, `Corollary 9.2`, `Prop 9.3`).

Kept in a single `.olean` module so `leanchecker KS` replays at most one Mathlib import environment in memory
(rather than spawning 5–11 parallel `finalizeImport` tasks on the 16 GB GitHub Actions runner).
-/

namespace KS.Defs

noncomputable section

/-! ## §4.1 Principal Symbol (`MASymbol`) -/

/-!
# KS Definitions: Principal Symbol of the Realizability Operator (MA §4.1)

Pointwise finite-dimensional definitions in a `g`-orthonormal frame at a point `p ∈ Σ` for
`MA §4.1` (`Lemma 4.1`, `Theorem B`, `Corollary 4.2`).

Every definition here is purely algebraic on `ℝ³` (`Vec3 = Fin 3 → ℝ`) and `3×3` real matrices
(`Mat3 = Matrix (Fin 3) (Fin 3) ℝ`), matching MA (4.1) verbatim.
-/



/-- Vectors / covectors in an orthonormal frame of `T_p Σ^3`. -/
abbrev Vec3 := Fin 3 → ℝ

/-- `3×3` real matrices representing endomorphisms / `(0,2)`-tensors in an orthonormal frame. -/
abbrev Mat3 := Matrix (Fin 3) (Fin 3) ℝ

/-- Components of `Λ² T*_p Σ ⊗ T*_p Σ` (`C_{abc}` antisymmetric in `a, b`). -/
abbrev Cod3 := Fin 3 → Fin 3 → Fin 3 → ℝ

/-- The 6-dimensional subspace of symmetric `3×3` real matrices. -/
def sym3Submodule : Submodule ℝ Mat3 where
  carrier := { M : Mat3 | M.transpose = M }
  zero_mem' := Matrix.transpose_zero
  add_mem' {A B} hA hB := by
    change (A + B).transpose = A + B
    rw [Matrix.transpose_add, hA, hB]
  smul_mem' c {A} hA := by
    change (c • A).transpose = c • A
    rw [Matrix.transpose_smul, hA]

/-- Outer product `u ⊗ v` as a `3×3` matrix `(u ⊗ v)_{ij} = u_i v_j`. -/
def outer3 (u v : Vec3) : Mat3 :=
  Matrix.of fun i j => u i * v j

/-- Symmetric product `ξ ⊙ v = (1/2)(ξ ⊗ v + v ⊗ ξ)` (MA §4.1). -/
def symProd (ξ v : Vec3) : Mat3 :=
  (1 / 2 : ℝ) • (outer3 ξ v + outer3 v ξ)

/-- Orthogonal projection `P = I - ξ ⊗ ξ` onto `ξ^⊥` (for unit `ξ`, MA §4.1). -/
def projPerp (ξ : Vec3) : Mat3 :=
  (1 : Mat3) - outer3 ξ ξ

/-- Two-dimensional adjugate `adj₂ Y = (tr Y) P - Y` on `Sym²(ξ^⊥)` (MA §4.1). -/
def adj2 (ξ : Vec3) (Y : Mat3) : Mat3 :=
  Y.trace • projPerp ξ - Y

/-- Compression `Q_ξ = P K P` of `K` to `ξ^⊥` (MA §4.1). -/
def compQ (K : Mat3) (ξ : Vec3) : Mat3 :=
  projPerp ξ * K * projPerp ξ

/-- First Newton tensor `T₁ = (tr K) I - K` (MA §2.2, §4.1). -/
def firstNewton (K : Mat3) : Mat3 :=
  K.trace • (1 : Mat3) - K

/-- Polynomial formula for the derivative of the `3×3` adjugate (MA Lemma 4.1(2)):
`D adj_K(X) = K X + X K - (tr K) X - (tr X) K + ((tr K)(tr X) - tr(K X)) I`. -/
def dAdjPoly (K X : Mat3) : Mat3 :=
  K * X + X * K - K.trace • X - X.trace • K +
    (K.trace * X.trace - (K * X).trace) • (1 : Mat3)

/-- Explicit inverse `(D adj_K)⁻¹(Y) = (det K)⁻¹ ((1/2) tr(K Y) K - K Y K)` for invertible `K`
(MA §2.4, (2.4) & §4.1). -/
def dAdjInv (K Y : Mat3) : Mat3 :=
  (1 / K.det) • (((1 / 2 : ℝ) * (K * Y).trace) • K - K * Y * K)

/-- Formal principal symbol of the linearised Ricci tensor at covector `ξ` (MA §4.1, proof of Lemma 4.1(1)). -/
def sigma2Ric (ξ : Vec3) (h : Mat3) : Mat3 :=
  (1 / 2 : ℝ) •
    (outer3 ξ (h.mulVec ξ) + outer3 (h.mulVec ξ) ξ -
      (dotProduct ξ ξ) • h - h.trace • outer3 ξ ξ)

/-- Formal principal symbol of the linearised scalar curvature at covector `ξ`. -/
def sigma2Scalar (ξ : Vec3) (h : Mat3) : ℝ :=
  dotProduct ξ (h.mulVec ξ) - dotProduct ξ ξ * h.trace

/-- Formal principal symbol `σ₂(D 𝕄)(ξ) h = -σ₂(D G)(ξ) h` (MA §4.1). -/
def sigma2DM (ξ : Vec3) (h : Mat3) : Mat3 :=
  -(sigma2Ric ξ h - ((1 / 2 : ℝ) * sigma2Scalar ξ h) • (1 : Mat3))

/-- Formal principal symbol of the Codazzi operator `(ξ ∧ L)_{abc} = ξ_a L_{bc} - ξ_b L_{ac}` (MA (4.1)). -/
def codSymbol (ξ : Vec3) (L : Mat3) : Cod3 :=
  fun a b c => ξ a * L b c - ξ b * L a c

/-- Principal symbol `σ(ξ) = σ(Cod)(ξ) ∘ (D adj_K)⁻¹ ∘ σ₂(D 𝕄)(ξ)` of `F` at `(K, ξ)` (MA (4.1)). -/
def symbolF (K : Mat3) (ξ : Vec3) (h : Mat3) : Cod3 :=
  codSymbol ξ (dAdjInv K (sigma2DM ξ h))

/-- `symProd ξ v` is symmetric. -/
lemma symProd_mem_sym3 (ξ v : Vec3) : symProd ξ v ∈ sym3Submodule := by
  change (symProd ξ v).transpose = symProd ξ v
  ext i j
  simp [symProd, outer3]
  ring

/-- `compQ K ξ` is symmetric whenever `K` is symmetric. -/
lemma compQ_mem_sym3 {K : Mat3} (hK : K.transpose = K) (ξ : Vec3) :
    compQ K ξ ∈ sym3Submodule := by
  change (compQ K ξ).transpose = compQ K ξ
  have hP : (projPerp ξ).transpose = projPerp ξ := by
    ext i j
    simp [projPerp, outer3, Matrix.one_apply, eq_comm, mul_comm]
  simp only [compQ, Matrix.transpose_mul, hP, hK, Matrix.mul_assoc]

private lemma mulVec_smul_left (r : ℝ) (A : Mat3) (ξ : Vec3) :
    (r • A).mulVec ξ = r • A.mulVec ξ := by
  funext i
  simp only [Matrix.mulVec, dotProduct, Matrix.smul_apply, Pi.smul_apply, smul_eq_mul]
  rw [Finset.mul_sum]; congr 1; ext j; ring

private lemma outer3_add_left (u₁ u₂ v : Vec3) :
    outer3 (u₁ + u₂) v = outer3 u₁ v + outer3 u₂ v := by
  ext i j; simp [outer3, add_mul]

private lemma outer3_add_right (u v₁ v₂ : Vec3) :
    outer3 u (v₁ + v₂) = outer3 u v₁ + outer3 u v₂ := by
  ext i j; simp [outer3, mul_add]

private lemma outer3_smul_left (r : ℝ) (u v : Vec3) :
    outer3 (r • u) v = r • outer3 u v := by
  ext i j; simp [outer3, mul_assoc]

private lemma outer3_smul_right (r : ℝ) (u v : Vec3) :
    outer3 u (r • v) = r • outer3 u v := by
  ext i j; simp [outer3]; ring

private lemma sigma2Ric_add (ξ : Vec3) (h₁ h₂ : Mat3) :
    sigma2Ric ξ (h₁ + h₂) = sigma2Ric ξ h₁ + sigma2Ric ξ h₂ := by
  simp only [sigma2Ric, Matrix.add_mulVec, Matrix.trace_add, outer3_add_left, outer3_add_right,
    smul_add, add_smul]
  ext i j; simp; ring

private lemma sigma2Ric_smul (ξ : Vec3) (r : ℝ) (h : Mat3) :
    sigma2Ric ξ (r • h) = r • sigma2Ric ξ h := by
  simp only [sigma2Ric, mulVec_smul_left, Matrix.trace_smul, outer3_smul_left, outer3_smul_right]
  ext i j; simp [smul_eq_mul]; ring

private lemma sigma2Scalar_add (ξ : Vec3) (h₁ h₂ : Mat3) :
    sigma2Scalar ξ (h₁ + h₂) = sigma2Scalar ξ h₁ + sigma2Scalar ξ h₂ := by
  simp only [sigma2Scalar, Matrix.add_mulVec, dotProduct_add, Matrix.trace_add]
  ring

private lemma sigma2Scalar_smul (ξ : Vec3) (r : ℝ) (h : Mat3) :
    sigma2Scalar ξ (r • h) = r * sigma2Scalar ξ h := by
  simp only [sigma2Scalar, mulVec_smul_left, dotProduct_smul, Matrix.trace_smul, smul_eq_mul]
  ring

/-- `sigma2DM ξ` as an `ℝ`-linear map `Mat3 →ₗ[ℝ] Mat3`. -/
def sigma2DMLin (ξ : Vec3) : Mat3 →ₗ[ℝ] Mat3 where
  toFun := sigma2DM ξ
  map_add' h₁ h₂ := by
    simp only [sigma2DM, sigma2Ric_add, sigma2Scalar_add]
    ext i j; simp; ring
  map_smul' r h := by
    simp only [sigma2DM, sigma2Ric_smul, sigma2Scalar_smul, RingHom.id_apply]
    ext i j; simp [smul_eq_mul]; ring

/-- `dAdjInv K` as an `ℝ`-linear map `Mat3 →ₗ[ℝ] Mat3`. -/
def dAdjInvLin (K : Mat3) : Mat3 →ₗ[ℝ] Mat3 where
  toFun := dAdjInv K
  map_add' Y₁ Y₂ := by
    simp only [dAdjInv, Matrix.mul_add, Matrix.trace_add, Matrix.add_mul]
    ext i j; simp; ring
  map_smul' r Y := by
    simp only [dAdjInv, Matrix.mul_smul, Matrix.trace_smul, Matrix.smul_mul, RingHom.id_apply]
    ext i j; simp [smul_eq_mul]; ring

/-- `codSymbol ξ` as an `ℝ`-linear map `Mat3 →ₗ[ℝ] Cod3`. -/
def codSymbolLin (ξ : Vec3) : Mat3 →ₗ[ℝ] Cod3 where
  toFun := codSymbol ξ
  map_add' L₁ L₂ := by
    funext a b c
    simp only [codSymbol, Pi.add_apply, Matrix.add_apply]
    ring
  map_smul' r L := by
    funext a b c
    simp only [codSymbol, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul, RingHom.id_apply]
    ring

/-- `symbolF K ξ` as an `ℝ`-linear map from `sym3Submodule` to `Cod3`. -/
def symbolFLin (K : Mat3) (ξ : Vec3) : sym3Submodule →ₗ[ℝ] Cod3 :=
  ((codSymbolLin ξ).comp ((dAdjInvLin K).comp (sigma2DMLin ξ))).comp sym3Submodule.subtype

/-- The subspace `{ξ ⊙ v : v ∈ ℝ³} ⊆ sym3Submodule` of pure-gauge symbol directions. -/
def gaugeSubspace (ξ : Vec3) : Submodule ℝ sym3Submodule :=
  Submodule.span ℝ { h : sym3Submodule | ∃ v : Vec3, h.1 = symProd ξ v }

/-- The 2-dimensional space `TT_ξ = {h ∈ Sym² : h ξ = 0, tr h = 0}` (MA §2.6, Theorem B(2)). -/
def TTAt (ξ : Vec3) : Submodule ℝ sym3Submodule where
  carrier := { h : sym3Submodule | h.1.mulVec ξ = 0 ∧ h.1.trace = 0 }
  zero_mem' := ⟨Matrix.zero_mulVec ξ, Matrix.trace_zero (Fin 3) ℝ⟩
  add_mem' {h₁ h₂} h1 h2 := by
    refine ⟨?_, ?_⟩
    · change (h₁.1 + h₂.1).mulVec ξ = 0
      rw [Matrix.add_mulVec, h1.1, h2.1, add_zero]
    · change (h₁.1 + h₂.1).trace = 0
      rw [Matrix.trace_add, h1.2, h2.2, add_zero]
  smul_mem' r {h} hh := by
    refine ⟨?_, ?_⟩
    · funext i
      have hi := congr_fun hh.1 i
      simp only [Matrix.mulVec, dotProduct, Submodule.coe_smul_of_tower, Matrix.smul_apply,
        smul_eq_mul, Pi.zero_apply] at hi ⊢
      calc ∑ j : Fin 3, r * h.1 i j * ξ j
          = r * ∑ j : Fin 3, h.1 i j * ξ j := by rw [Finset.mul_sum]; congr 1; ext j; ring
        _ = r * 0 := by rw [hi]
        _ = 0 := mul_zero r
    · change (r • h.1).trace = 0
      rw [Matrix.trace_smul, hh.2, smul_zero]

/-- The complement slice `S_ξ = {h ∈ Sym² : h ξ = 0, ⟨h, Q_ξ⟩ = 0}` (MA Corollary 4.2(2)). -/
def sliceS (K : Mat3) (ξ : Vec3) : Submodule ℝ sym3Submodule where
  carrier := { h : sym3Submodule | h.1.mulVec ξ = 0 ∧ (h.1 * compQ K ξ).trace = 0 }
  zero_mem' := by
    refine ⟨Matrix.zero_mulVec ξ, ?_⟩
    simp
  add_mem' {h₁ h₂} h1 h2 := by
    refine ⟨?_, ?_⟩
    · change (h₁.1 + h₂.1).mulVec ξ = 0
      rw [Matrix.add_mulVec, h1.1, h2.1, add_zero]
    · change ((h₁.1 + h₂.1) * compQ K ξ).trace = 0
      rw [Matrix.add_mul, Matrix.trace_add, h1.2, h2.2, add_zero]
  smul_mem' r {h} hh := by
    refine ⟨?_, ?_⟩
    · funext i
      have hi := congr_fun hh.1 i
      simp only [Matrix.mulVec, dotProduct, Submodule.coe_smul_of_tower, Matrix.smul_apply,
        smul_eq_mul, Pi.zero_apply] at hi ⊢
      calc ∑ j : Fin 3, r * h.1 i j * ξ j
          = r * ∑ j : Fin 3, h.1 i j * ξ j := by rw [Finset.mul_sum]; congr 1; ext j; ring
        _ = r * 0 := by rw [hi]
        _ = 0 := mul_zero r
    · change ((r • h.1) * compQ K ξ).trace = 0
      rw [Matrix.smul_mul, Matrix.trace_smul, hh.2, smul_zero]

/-! ### Sanity examples -/

/-- Round sphere sanity check: `T₁(I) = 2 I`. -/
example : firstNewton (1 : Mat3) = (2 : ℝ) • (1 : Mat3) := by
  ext i j
  fin_cases i <;> fin_cases j <;> (simp [firstNewton, Matrix.trace, Fin.sum_univ_three]; try norm_num)

/-- MA §4.1 counterexample: `K = diag(2, 3, -3)` has `T₁ = diag(0, -1, 5)`, so `e₁ᵀ T₁ e₁ = 0`. -/
example :
    dotProduct ![1, 0, 0] ((firstNewton (Matrix.diagonal ![2, 3, -3])).mulVec ![1, 0, 0]) = 0 := by
  simp [firstNewton, Matrix.trace, dotProduct, Matrix.mulVec, Fin.sum_univ_three]

/-! ## §4.2 Prolonged Symbol and Cartan Test (`MASymbolProlong`) -/

/-!
# KS Definitions: Prolonged Symbol and Cartan Test Spaces (MA §4.2)

Pointwise polynomial-tensor definitions for `MA §4.2` (`Theorem C(2)` and `Theorem C(3)`):
homogeneous symmetric 2-tensors of degree `q` in 3 variables, the constant-coefficient
third-order operator `τ_q = Cod_∂ ∘ A_K⁻¹ ∘ E`, its kernel `g_q`, flag subspaces `g_{q,k}`,
the linearised immersion symbols `M_K^q = {∂ ⊙ ω + φ K}`, and the four algebraic / fifteen
prolonged left-null functionals.
-/



/-- `3`-variable real polynomials. -/
abbrev Poly3 := MvPolynomial (Fin 3) ℝ

/-- `3×3` matrices of `3`-variable polynomials. -/
abbrev PolyMat3 := Fin 3 → Fin 3 → Poly3

/-- `Λ² ⊗ T*`-valued polynomials (`C_{abc}`). -/
abbrev PolyCod3 := Fin 3 → Fin 3 → Fin 3 → Poly3

/-- Homogeneous scalar polynomials of degree `q` in `3` variables. -/
def scalarHomog (q : ℕ) : Submodule ℝ Poly3 :=
  MvPolynomial.homogeneousSubmodule (Fin 3) ℝ q

/-- Homogeneous symmetric `2`-tensor polynomials of degree `q` in `3` variables. -/
def sym2Homog (q : ℕ) : Submodule ℝ PolyMat3 where
  carrier := { h : PolyMat3 | (∀ i j, h i j = h j i) ∧ ∀ i j, h i j ∈ scalarHomog q }
  zero_mem' := ⟨fun _ _ => rfl, fun _ _ => (scalarHomog q).zero_mem⟩
  add_mem' {h₁ h₂} hh₁ hh₂ :=
    ⟨fun i j => by simp [hh₁.1 i j, hh₂.1 i j], fun i j => (scalarHomog q).add_mem (hh₁.2 i j) (hh₂.2 i j)⟩
  smul_mem' r {h} hh :=
    ⟨fun i j => by simp [hh.1 i j], fun i j => (scalarHomog q).smul_mem r (hh.2 i j)⟩

/-- Homogeneous `1`-form polynomials of degree `q` in `3` variables. -/
def vecHomog (q : ℕ) : Submodule ℝ (Fin 3 → Poly3) where
  carrier := { ω | ∀ i, ω i ∈ scalarHomog q }
  zero_mem' := fun _ => (scalarHomog q).zero_mem
  add_mem' {ω₁ ω₂} h₁ h₂ := fun i => (scalarHomog q).add_mem (h₁ i) (h₂ i)
  smul_mem' r {ω} h := fun i => (scalarHomog q).smul_mem r (h i)

/-- Trace of a polynomial `3×3` matrix. -/
def polyTrace (M : PolyMat3) : Poly3 :=
  ∑ i : Fin 3, M i i

/-- Product of a constant `3×3` matrix with a polynomial `3×3` matrix. -/
def constMulPoly (A : Mat3) (M : PolyMat3) : PolyMat3 :=
  fun i j => ∑ k : Fin 3, MvPolynomial.C (A i k) * M k j

/-- Product of a polynomial `3×3` matrix with a constant `3×3` matrix. -/
def polyMulConst (M : PolyMat3) (A : Mat3) : PolyMat3 :=
  fun i j => ∑ k : Fin 3, M i k * MvPolynomial.C (A k j)

/-- Constant-coefficient linearised Ricci operator `σ₂(Ric)(∂)` on `PolyMat3`. -/
def diffRic (h : PolyMat3) : PolyMat3 :=
  fun i j =>
    MvPolynomial.C (1 / 2 : ℝ) *
      ((∑ k : Fin 3, MvPolynomial.pderiv i (MvPolynomial.pderiv k (h k j))) +
       (∑ k : Fin 3, MvPolynomial.pderiv j (MvPolynomial.pderiv k (h i k))) -
       (∑ k : Fin 3, MvPolynomial.pderiv k (MvPolynomial.pderiv k (h i j))) -
       MvPolynomial.pderiv i (MvPolynomial.pderiv j (polyTrace h)))

/-- Constant-coefficient linearised scalar curvature operator `σ₂(R)(∂)` on `PolyMat3`. -/
def diffScalar (h : PolyMat3) : Poly3 :=
  (∑ i : Fin 3, ∑ j : Fin 3, MvPolynomial.pderiv i (MvPolynomial.pderiv j (h i j))) -
    (∑ k : Fin 3, MvPolynomial.pderiv k (MvPolynomial.pderiv k (polyTrace h)))

/-- Constant-coefficient linearised negative Einstein operator `E = σ₂(D 𝕄)(∂)` (MA §4.2). -/
def diffDM (h : PolyMat3) : PolyMat3 :=
  fun i j =>
    -(diffRic h i j -
      (if i = j then (1 : Poly3) else 0) * (MvPolynomial.C (1 / 2 : ℝ) * diffScalar h))

/-- Pointwise inverse `A_K⁻¹ = (D adj_K)⁻¹` lifted to `PolyMat3`. -/
def polyDAdjInv (K : Mat3) (Y : PolyMat3) : PolyMat3 :=
  let KY := constMulPoly K Y
  let KYK := polyMulConst KY K
  let trKY := polyTrace KY
  fun i j =>
    MvPolynomial.C (1 / K.det) *
      (MvPolynomial.C ((1 / 2 : ℝ) * K i j) * trKY - KYK i j)

/-- Constant-coefficient Codazzi operator `(Cod_∂ L)_{abc} = ∂_a L_{bc} - ∂_b L_{ac}`. -/
def diffCod (L : PolyMat3) : PolyCod3 :=
  fun a b c => MvPolynomial.pderiv a (L b c) - MvPolynomial.pderiv b (L a c)

/-- Constant-coefficient symbol operator `τ = Cod_∂ ∘ A_K⁻¹ ∘ E` on `PolyMat3` (MA §4.2). -/
def tauOp (K : Mat3) (h : PolyMat3) : PolyCod3 :=
  diffCod (polyDAdjInv K (diffDM h))

/-- `ℝ`-linearity of `MvPolynomial.pderiv` on scalar multiples. -/
private lemma pderiv_smul_real (idx : Fin 3) (r : ℝ) (p : Poly3) :
    MvPolynomial.pderiv idx (r • p) = r • MvPolynomial.pderiv idx p := by
  rw [Algebra.smul_def, Derivation.leibniz, Derivation.map_algebraMap, smul_zero, add_zero,
    smul_eq_mul, ← Algebra.smul_def]

private lemma polyTrace_add (M₁ M₂ : PolyMat3) :
    polyTrace (M₁ + M₂) = polyTrace M₁ + polyTrace M₂ := by
  simp only [polyTrace, Pi.add_apply, Finset.sum_add_distrib]

private lemma polyTrace_smul (r : ℝ) (M : PolyMat3) :
    polyTrace (r • M) = r • polyTrace M := by
  simp only [polyTrace, Pi.smul_apply, ← Finset.smul_sum]

private lemma diffRic_add (h₁ h₂ : PolyMat3) (i j : Fin 3) :
    diffRic (h₁ + h₂) i j = diffRic h₁ i j + diffRic h₂ i j := by
  simp only [diffRic, polyTrace_add, Pi.add_apply, map_add, Finset.sum_add_distrib]
  ring

private lemma diffRic_smul (r : ℝ) (h : PolyMat3) (i j : Fin 3) :
    diffRic (r • h) i j = r • diffRic h i j := by
  simp only [diffRic, polyTrace_smul, Pi.smul_apply, pderiv_smul_real, ← Finset.smul_sum]
  simp only [Algebra.smul_def]
  ring

private lemma diffScalar_add (h₁ h₂ : PolyMat3) :
    diffScalar (h₁ + h₂) = diffScalar h₁ + diffScalar h₂ := by
  simp only [diffScalar, polyTrace_add, Pi.add_apply, map_add, Finset.sum_add_distrib]
  ring

private lemma diffScalar_smul (r : ℝ) (h : PolyMat3) :
    diffScalar (r • h) = r • diffScalar h := by
  simp only [diffScalar, polyTrace_smul, Pi.smul_apply, pderiv_smul_real, ← Finset.smul_sum]
  simp only [Algebra.smul_def]
  ring

/-- `diffDM` as an `ℝ`-linear map `PolyMat3 →ₗ[ℝ] PolyMat3`. -/
def diffDMLin : PolyMat3 →ₗ[ℝ] PolyMat3 where
  toFun := diffDM
  map_add' h₁ h₂ := by
    funext i j
    simp only [diffDM, diffRic_add, diffScalar_add, Pi.add_apply]
    ring
  map_smul' r h := by
    funext i j
    simp only [diffDM, diffRic_smul, diffScalar_smul, Pi.smul_apply, RingHom.id_apply]
    simp only [Algebra.smul_def]
    ring

private lemma constMulPoly_add (A : Mat3) (M₁ M₂ : PolyMat3) :
    constMulPoly A (M₁ + M₂) = constMulPoly A M₁ + constMulPoly A M₂ := by
  funext i j
  simp only [constMulPoly, Pi.add_apply, mul_add, Finset.sum_add_distrib]

private lemma constMulPoly_smul (A : Mat3) (r : ℝ) (M : PolyMat3) :
    constMulPoly A (r • M) = r • constMulPoly A M := by
  funext i j
  simp only [constMulPoly, Pi.smul_apply, mul_smul_comm, ← Finset.smul_sum]

private lemma polyMulConst_add (M₁ M₂ : PolyMat3) (A : Mat3) :
    polyMulConst (M₁ + M₂) A = polyMulConst M₁ A + polyMulConst M₂ A := by
  funext i j
  simp only [polyMulConst, Pi.add_apply, add_mul, Finset.sum_add_distrib]

private lemma polyMulConst_smul (r : ℝ) (M : PolyMat3) (A : Mat3) :
    polyMulConst (r • M) A = r • polyMulConst M A := by
  funext i j
  simp only [polyMulConst, Pi.smul_apply, smul_mul_assoc, ← Finset.smul_sum]

/-- `polyDAdjInv K` as an `ℝ`-linear map `PolyMat3 →ₗ[ℝ] PolyMat3`. -/
def polyDAdjInvLin (K : Mat3) : PolyMat3 →ₗ[ℝ] PolyMat3 where
  toFun := polyDAdjInv K
  map_add' Y₁ Y₂ := by
    funext i j
    simp only [polyDAdjInv, constMulPoly_add, polyMulConst_add, polyTrace_add, Pi.add_apply]
    ring
  map_smul' r Y := by
    funext i j
    simp only [polyDAdjInv, constMulPoly_smul, polyMulConst_smul, polyTrace_smul, Pi.smul_apply,
      RingHom.id_apply]
    simp only [Algebra.smul_def]
    ring

/-- `diffCod` as an `ℝ`-linear map `PolyMat3 →ₗ[ℝ] PolyCod3`. -/
def diffCodLin : PolyMat3 →ₗ[ℝ] PolyCod3 where
  toFun := diffCod
  map_add' L₁ L₂ := by
    funext a b c
    simp only [diffCod, Pi.add_apply, map_add]
    ring
  map_smul' r L := by
    funext a b c
    simp only [diffCod, Pi.smul_apply, pderiv_smul_real, RingHom.id_apply]
    simp only [Algebra.smul_def]
    ring

/-- `tauOp K` as an `ℝ`-linear map `sym2Homog q →ₗ[ℝ] PolyCod3`. -/
def tauQ (K : Mat3) (q : ℕ) : sym2Homog q →ₗ[ℝ] PolyCod3 :=
  (diffCodLin.comp ((polyDAdjInvLin K).comp diffDMLin)).comp (sym2Homog q).subtype

/-- Symbol kernel `g_q = ker τ_q` (MA Theorem C(3)). -/
def symbolKerQ (K : Mat3) (q : ℕ) : Submodule ℝ (sym2Homog q) :=
  LinearMap.ker (tauQ K q)

/-- Flag subspace `g_{q,k}` of `g_q` independent of the first `k` coordinates (MA Theorem C(3)). -/
def symbolKerFlag (K : Mat3) (q k : ℕ) : Submodule ℝ (sym2Homog q) :=
  symbolKerQ K q ⊓
    { carrier := { h : sym2Homog q | ∀ (idx : Fin 3), idx.val < k → ∀ i j, MvPolynomial.pderiv idx (h.1 i j) = 0 }
      zero_mem' := fun _ _ _ _ => by simp
      add_mem' := fun {h₁ h₂} hh₁ hh₂ idx hidx i j => by
        change MvPolynomial.pderiv idx (h₁.1 i j + h₂.1 i j) = 0
        rw [map_add, hh₁ idx hidx i j, hh₂ idx hidx i j, add_zero]
      smul_mem' := fun r {h} hh idx hidx i j => by
        change MvPolynomial.pderiv idx (r • h.1 i j) = 0
        rw [pderiv_smul_real, hh idx hidx i j, smul_zero] }

/-- Linearised immersion map `(ω, φ) ↦ ∂ ⊙ ω + φ K` from `vecHomog (q+1) × scalarHomog q`
into `PolyMat3` (MA §4.2, proof of Theorem C(3)). -/
def immersionPoly (K : Mat3) (ω : Fin 3 → Poly3) (φ : Poly3) : PolyMat3 :=
  fun i j =>
    MvPolynomial.C (1 / 2 : ℝ) * (MvPolynomial.pderiv i (ω j) + MvPolynomial.pderiv j (ω i)) +
      MvPolynomial.C (K i j) * φ

/-- The subspace `M_K^q ⊆ sym2Homog q` of linearised immersion symbols of degree `q`. -/
def immersionSpaceQ (K : Mat3) (q : ℕ) : Submodule ℝ (sym2Homog q) :=
  Submodule.span ℝ
    { h : sym2Homog q | ∃ ω ∈ vecHomog (q + 1), ∃ φ ∈ scalarHomog q, h.1 = immersionPoly K ω φ }

/-- The four algebraic left-null functionals on `Cod3` from MA Lemma 4.6(1)-(2):
cyclic identity (`idx = 0`) and `B_b(C)` for `b = 0, 1, 2`. -/
def algebraicNull4 (K : Mat3) (C : Cod3) : Fin 4 → ℝ
  | ⟨0, _⟩ => C 0 1 2 + C 1 2 0 + C 2 0 1
  | ⟨1, _⟩ =>
      (∑ c : Fin 3, ∑ a : Fin 3, K c 0 * C a c a) -
        K.trace * (∑ a : Fin 3, C a 0 a) +
        (∑ a : Fin 3, ∑ c : Fin 3, K a c * C a 0 c)
  | ⟨2, _⟩ =>
      (∑ c : Fin 3, ∑ a : Fin 3, K c 1 * C a c a) -
        K.trace * (∑ a : Fin 3, C a 1 a) +
        (∑ a : Fin 3, ∑ c : Fin 3, K a c * C a 1 c)
  | ⟨3, _⟩ =>
      (∑ c : Fin 3, ∑ a : Fin 3, K c 2 * C a c a) -
        K.trace * (∑ a : Fin 3, C a 2 a) +
        (∑ a : Fin 3, ∑ c : Fin 3, K a c * C a 2 c)

/-! ### Sanity examples -/

/-- `algebraicNull4` vanishes identically on `0 : Cod3`. -/
example (K : Mat3) : algebraicNull4 K 0 = 0 := by
  ext i
  fin_cases i <;> simp [algebraicNull4]

/-! ## §7 Shells, Möbius Chart Flow, Lorentz Model, and Theorem 7.8 (`MAShells`) -/

/-!
# KS Definitions: Shell Metrics, Möbius Chart Flow, Lorentz Model, and Theorem 7.8 Embedding (MA §7)

Definitions for the pure 1D calculus / Euclidean-algebra results of `MA §7`:
- `Proposition 7.1` (curvature-ratio invariant prefactor `𝒟`);
- `Lemma 7.3` (Möbius chart flow `E'/E = -W · n̂`);
- `Proposition 7.6` (Lorentz model of a shell and nesting criterion);
- `Theorem 7.8` (explicit hypersurface `X(r, u, φ)` with intrinsically round non-round shells).
-/



/-- Tangential sectional curvature `Q = (A² - Φ'²) / (A² Φ²)` of a shell base (MA §7.1). -/
def shellQ (A Φ : ℝ → ℝ) (r : ℝ) : ℝ :=
  (A r ^ 2 - deriv Φ r ^ 2) / (A r ^ 2 * Φ r ^ 2)

/-- Radial sectional curvature `P = (A' Φ' - A Φ'') / (A³ Φ)` of a shell base (MA §7.1). -/
def shellP (A Φ : ℝ → ℝ) (r : ℝ) : ℝ :=
  (deriv A r * deriv Φ r - A r * deriv (deriv Φ) r) / (A r ^ 3 * Φ r)

/-- Spherical principal curvature `κ_sph = √Q` on the positive branch (MA §7.1). -/
def kappaSph (A Φ : ℝ → ℝ) (r : ℝ) : ℝ :=
  Real.sqrt (shellQ A Φ r)

/-- Meridional principal curvature `κ_mer = P / √Q` on the positive branch (MA §7.1). -/
def kappaMer (A Φ : ℝ → ℝ) (r : ℝ) : ℝ :=
  shellP A Φ r / Real.sqrt (shellQ A Φ r)

/-- The prefactor `𝒟` of MA Theorem F and Proposition 7.1. -/
def shellPrefactorD (A Φ : ℝ → ℝ) (r : ℝ) : ℝ :=
  -deriv (fun s => Real.sqrt (shellQ A Φ s) / shellP A Φ s) r +
    (deriv Φ r / Φ r) * (Real.sqrt (shellQ A Φ r) / shellP A Φ r) -
    A r * deriv Φ r / Real.sqrt (A r ^ 2 - deriv Φ r ^ 2)

/-- Möbius chart conformal factor `E = ((p - u₁)² + (q - u₂)² + u₃²) / (2 u₃)` (MA §7.3). -/
def mobiusE (u₁ u₂ u₃ p q : ℝ) : ℝ :=
  ((p - u₁) ^ 2 + (q - u₂) ^ 2 + u₃ ^ 2) / (2 * u₃)

/-- Unit sphere normal `n̂ = ((p - u₁)/E, (q - u₂)/E, 1 - u₃/E)` in the Möbius chart (MA §7.3). -/
def mobiusN (u₁ u₂ u₃ p q : ℝ) : Fin 3 → ℝ :=
  let E := mobiusE u₁ u₂ u₃ p q
  ![(p - u₁) / E, (q - u₂) / E, 1 - u₃ / E]

/-- Chart drift velocity `W = (u₁'/u₃, u₂'/u₃, u₃'/u₃)` (MA §7.3). -/
def chartW (u₁ u₂ u₃ : ℝ → ℝ) (r : ℝ) : Fin 3 → ℝ :=
  ![deriv u₁ r / u₃ r, deriv u₂ r / u₃ r, deriv u₃ r / u₃ r]

/-- Lorentz-model vector `V = (1 / (2 u₃)) (1, -u₁, -u₂, u₁² + u₂² + u₃²)` (MA Proposition 7.6). -/
def lorentzV (u₁ u₂ u₃ : ℝ) : Fin 4 → ℝ :=
  ![1 / (2 * u₃), -u₁ / (2 * u₃), -u₂ / (2 * u₃), (u₁ ^ 2 + u₂ ^ 2 + u₃ ^ 2) / (2 * u₃)]

/-- Quadratic form `𝒬(V) = 4 (V₀ V₃ - V₁² - V₂²)` of signature `(1, 3)` (MA Proposition 7.6). -/
def lorentzQ (V : Fin 4 → ℝ) : ℝ :=
  4 * (V 0 * V 3 - V 1 ^ 2 - V 2 ^ 2)

/-- Polarisation `ℬ(X, Y) = (1/2)(𝒬(X + Y) - 𝒬(X) - 𝒬(Y))` of `𝒬` (MA Proposition 7.6). -/
def lorentzB (X Y : Fin 4 → ℝ) : ℝ :=
  (1 / 2 : ℝ) * (lorentzQ (X + Y) - lorentzQ X - lorentzQ Y)

/-- Null vector `N = (1, -p, -q, p² + q²)` (MA Proposition 7.6(3)). -/
def lorentzN (p q : ℝ) : Fin 4 → ℝ :=
  ![1, -p, -q, p ^ 2 + q ^ 2]

/-- Explicit `E⁴` immersion of MA Theorem 7.8:
`X(r, u, φ) = (r √(1 - u²) cos φ, r √(1 - u²) sin φ, r f(u), √(1 - r²) + r g(u))`. -/
def embed78 (f g : ℝ → ℝ) (r u φ : ℝ) : Fin 4 → ℝ :=
  ![r * Real.sqrt (1 - u ^ 2) * Real.cos φ,
    r * Real.sqrt (1 - u ^ 2) * Real.sin φ,
    r * f u,
    Real.sqrt (1 - r ^ 2) + r * g u]

/-! ### Sanity examples -/

/-- At `(u₁, u₂, u₃) = (0, 0, 1)`, `𝒬(V) = 1`. -/
example : lorentzQ (lorentzV 0 0 1) = 1 := by
  simp [lorentzQ, lorentzV]
  norm_num

/-- Null vector `N(p, q)` satisfies `𝒬(N) = 0`. -/
example (p q : ℝ) : lorentzQ (lorentzN p q) = 0 := by
  simp [lorentzQ, lorentzN]

/-- At `u₁ = u₂ = 0, u₃ = 1, p = q = 0`, `mobiusE = 1/2` and `mobiusN = (0, 0, -1)`. -/
example : mobiusE 0 0 1 0 0 = 1 / 2 ∧ mobiusN 0 0 1 0 0 = ![0, 0, -1] := by
  constructor
  · simp [mobiusE]
  · ext i
    fin_cases i
    · simp [mobiusN, mobiusE]
    · simp [mobiusN, mobiusE]
    · simp [mobiusN, mobiusE]; norm_num

/-! ## §8 Polynomial Forms, Degenerate Locus, and Rivertz Polynomials (`MAPolyForms`) -/

/-!
# KS Definitions: Polynomial Forms `𝒯`, `ℛ`, Dual Tensor `W`, and Rivertz Polynomials (MA §8)

Pointwise definitions in an orthonormal frame at `p ∈ Σ` for `MA §8`:
- `Proposition 8.1` (`ℙ = adj 𝕄`, `𝒯`, `ℛ`, `F` on `det 𝕄 > 0`, dual symmetric tensor `W^{cd}`);
- `Proposition 8.2` (rank classification at `det 𝕄 = 0`);
- `Theorem 8.6` (Rivertz's polynomials `r₁, r₂` on the generic 3-jet `(R, S)` modulo second Bianchi).
-/



/-- Covariant first-derivative jet `∇_a 𝕄` (`a ∈ Fin 3`) in an orthonormal frame. -/
abbrev JetM := Fin 3 → Mat3

/-- `K̃(M) = √(det M) • M⁻¹` (MA §3, Theorem A(2)). -/
def kTilde (M : Mat3) : Mat3 :=
  Real.sqrt M.det • M⁻¹

/-- `ℙ = adj 𝕄` (MA §8.1). -/
def polyP (M : Mat3) : Mat3 :=
  M.adjugate

/-- Jacobi's formula for `∂_a det 𝕄 = tr(ℙ · ∇_a 𝕄)` (MA §8.1). -/
def dDetM (M : Mat3) (dM : JetM) (a : Fin 3) : ℝ :=
  (polyP M * dM a).trace

/-- Polynomial covariant derivative `∇_a ℙ = D adj_𝕄(∇_a 𝕄)` (MA Lemma 4.1(2) & §8.1). -/
def dPolyP (M : Mat3) (dM : JetM) (a : Fin 3) : Mat3 :=
  dAdjPoly M (dM a)

/-- First polynomial form `𝒯(M, dM)_{abc} = 2 (det M) (∇_a ℙ_{bc} - ∇_b ℙ_{ac}) - (∂_a det M · ℙ_{bc} - ∂_b det M · ℙ_{ac})`
(MA Proposition 8.1). -/
def polyT (M : Mat3) (dM : JetM) : Cod3 :=
  fun a b c =>
    2 * M.det * (dPolyP M dM a b c - dPolyP M dM b a c) -
      (dDetM M dM a * polyP M b c - dDetM M dM b * polyP M a c)

/-- Second polynomial form `ℛ(M, dM)_{ab}^d = (1/2)(∂_a det M · δ_b^d - ∂_b det M · δ_a^d)
- ((∇_a M) ℙ)^d_b + ((∇_b M) ℙ)^d_a` (MA Proposition 8.1). -/
def polyR (M : Mat3) (dM : JetM) : Cod3 :=
  fun a b d =>
    (1 / 2 : ℝ) *
        (dDetM M dM a * (if b = d then 1 else 0) -
          dDetM M dM b * (if a = d then 1 else 0)) -
      (dM a * polyP M) d b +
      (dM b * polyP M) d a

/-- Pointwise Codazzi tensor `F_{abc} = (∇_a K̃)_{bc} - (∇_b K̃)_{ac}` on `det M > 0`,
computed via `∇_a K̃ = (D adj_{K̃})⁻¹(∇_a M)` (MA §4.1 & §8.1). -/
def codKTilde (M : Mat3) (dM : JetM) : Cod3 :=
  fun a b c =>
    dAdjInv (kTilde M) (dM a) b c - dAdjInv (kTilde M) (dM b) a c

/-- Contracted Bianchi identity `∇^a 𝕄_{ab} = 0` in an orthonormal frame (MA Proposition 8.1(5)). -/
def divFreeM (dM : JetM) : Prop :=
  ∀ b : Fin 3, ∑ a : Fin 3, dM a a b = 0

/-- 3D Levi-Civita symbol `ε_{abc}` on `Fin 3`. -/
def leviCivita3 (a b c : Fin 3) : ℝ :=
  if a = 0 ∧ b = 1 ∧ c = 2 then 1
  else if a = 1 ∧ b = 2 ∧ c = 0 then 1
  else if a = 2 ∧ b = 0 ∧ c = 1 then 1
  else if a = 0 ∧ b = 2 ∧ c = 1 then -1
  else if a = 2 ∧ b = 1 ∧ c = 0 then -1
  else if a = 1 ∧ b = 0 ∧ c = 2 then -1
  else 0

/-- Dual symmetric tensor `W^{cd} = (1/2) ∑_{a,b} ε^{cab} ℛ_{ab}^d` (MA §8.1, after Prop 8.1). -/
def dualW (M : Mat3) (dM : JetM) : Mat3 :=
  Matrix.of fun c d =>
    (1 / 2 : ℝ) * ∑ a : Fin 3, ∑ b : Fin 3, leviCivita3 c a b * polyR M dM a b d

/-! ### 3-jet `(R, S)` and Rivertz's polynomials `r₁, r₂` (MA §8.4, Theorem 8.6; `test_640`) -/

/-- Algebraic curvature tensor `R_{ijkl}` and its covariant derivative `S_{ijklm}` at a point
in an orthonormal frame, satisfying curvature symmetries and the second Bianchi identity. -/
structure CurvJet3 where
  R : Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℝ
  S : Fin 3 → Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℝ
  R_skew1 : ∀ i j k l, R j i k l = -R i j k l
  R_skew2 : ∀ i j k l, R i j l k = -R i j k l
  R_pair : ∀ i j k l, R k l i j = R i j k l
  S_skew1 : ∀ i j k l m, S j i k l m = -S i j k l m
  S_skew2 : ∀ i j k l m, S i j l k m = -S i j k l m
  S_pair : ∀ i j k l m, S k l i j m = S i j k l m
  S_bianchi2 : ∀ i j k l m, S i j k l m + S i j l m k + S i j m k l = 0

/-- Negative Einstein endomorphism `𝕄 = -(Ric - (1/2) R_scal I)` of a `CurvJet3`. -/
def jetM (J : CurvJet3) : Mat3 :=
  let Ric : Mat3 := Matrix.of fun j l => ∑ i : Fin 3, J.R i j i l;
  ((1 / 2 : ℝ) * Ric.trace) • (1 : Mat3) - Ric

/-- Covariant derivative `∇_m 𝕄` of a `CurvJet3`. -/
def jetDM (J : CurvJet3) : JetM :=
  fun m =>
    let dRic : Mat3 := Matrix.of fun j l => ∑ i : Fin 3, J.S i j i l m;
    ((1 / 2 : ℝ) * dRic.trace) • (1 : Mat3) - dRic

/-- Tensor `W` evaluated on a `CurvJet3`. -/
def jetW (J : CurvJet3) : Mat3 :=
  dualW (jetM J) (jetDM J)

/-- Frame relabelling of a `CurvJet3` by a permutation `σ : Equiv.Perm (Fin 3)` (MA §8.4). -/
def relabelJet (σ : Equiv.Perm (Fin 3)) (J : CurvJet3) : CurvJet3 where
  R i j k l := J.R (σ i) (σ j) (σ k) (σ l)
  S i j k l m := J.S (σ i) (σ j) (σ k) (σ l) (σ m)
  R_skew1 _ _ _ _ := J.R_skew1 _ _ _ _
  R_skew2 _ _ _ _ := J.R_skew2 _ _ _ _
  R_pair _ _ _ _ := J.R_pair _ _ _ _
  S_skew1 _ _ _ _ _ := J.S_skew1 _ _ _ _ _
  S_skew2 _ _ _ _ _ := J.S_skew2 _ _ _ _ _
  S_pair _ _ _ _ _ := J.S_pair _ _ _ _ _
  S_bianchi2 _ _ _ _ _ := J.S_bianchi2 _ _ _ _ _

/-- Rivertz's first polynomial `r₁` (Agaoka–Hashinaga 2022 introduction; MA §8.4, `test_640`). -/
def rivertzR1 (J : CurvJet3) : ℝ :=
  let R1212 := J.R 0 1 0 1
  let R1213 := J.R 0 1 0 2
  let R1223 := J.R 0 1 1 2
  let R1313 := J.R 0 2 0 2
  let R1323 := J.R 0 2 1 2
  let R2323 := J.R 1 2 1 2
  (R1213 * R2323 - R1223 * R1323) * J.S 0 1 0 1 0 -
  (R1213 * R1323 - R1223 * R1313) * J.S 0 1 0 1 1 -
  (R1212 * R2323 - R1223 ^ 2) * J.S 0 1 0 2 0 +
  (R1212 * R1323 - R1213 * R1223) * J.S 0 1 0 2 1 +
  (R1212 * R1323 - R1213 * R1223) * J.S 0 1 1 2 0 -
  (R1212 * R1313 - R1213 ^ 2) * J.S 0 1 1 2 1

/-- Rivertz's second polynomial `r₂` (Agaoka–Hashinaga 2022 introduction; MA §8.4, `test_640`). -/
def rivertzR2 (J : CurvJet3) : ℝ :=
  let R1212 := J.R 0 1 0 1
  let R1213 := J.R 0 1 0 2
  let R1223 := J.R 0 1 1 2
  let R1313 := J.R 0 2 0 2
  let R1323 := J.R 0 2 1 2
  let R2323 := J.R 1 2 1 2
  (R1313 * R2323 - R1323 ^ 2) * J.S 0 1 0 1 0 -
  2 * (R1213 * R1323 - R1223 * R1313) * J.S 0 1 0 1 2 -
  (R1212 * R1313 - R1213 ^ 2) * J.S 0 1 1 2 2 -
  (R1212 * R2323 - R1223 ^ 2) * J.S 0 2 0 2 0 +
  2 * (R1212 * R1323 - R1213 * R1223) * J.S 0 2 0 2 1 -
  (R1212 * R1313 - R1213 ^ 2) * J.S 0 2 1 2 1

/-! ### Sanity examples -/

/-- Round sphere (`𝕄 = I, ∇𝕄 = 0`): `𝒯`, `ℛ`, and `W` all vanish. -/
example : polyT (1 : Mat3) 0 = 0 ∧ polyR (1 : Mat3) 0 = 0 ∧ dualW (1 : Mat3) 0 = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · funext a b c; simp [polyT, dPolyP, dAdjPoly, dDetM, polyP]
  · funext a b d; simp [polyR, dDetM, polyP]
  · ext c d; simp [dualW, polyR, dDetM, polyP]

/-- MA §8.2 rank-2 non-realizable example: `𝕄 = diag(-1, -2, 0)` has `ℙ = diag(0, 0, 2)`. -/
example : polyP (Matrix.diagonal ![-1, -2, 0]) = Matrix.diagonal ![0, 0, 2] := by
  have h0 : (Finset.univ : Finset (Fin 3)).erase 0 = {1, 2} := by decide
  have h1 : (Finset.univ : Finset (Fin 3)).erase 1 = {0, 2} := by decide
  have h2 : (Finset.univ : Finset (Fin 3)).erase 2 = {0, 1} := by decide
  ext i j
  fin_cases i <;> fin_cases j <;> norm_num [polyP, h0, h1, h2]

/-! ## §9 Chiral Splitting (`MAChiral`) -/

/-!
# KS Definitions: Chiral Splitting `𝔰𝔬(4) = 𝔰𝔲(2)_+ ⊕ 𝔰𝔲(2)_-` (MA §9)

Pointwise adapted-frame Lie-algebra and curvature definitions for `MA §9`:
- `Theorem 9.1` (Gauss and Codazzi as chiral flatness `[A^+, A^-] = 0`, `F_{A^±} = 𝒢 ± 𝒞`);
- `Corollary 9.2` (for `K = K̃`, `𝒢 = 0` so `F_{A^±} = ±F`);
- `Proposition 9.3` (normal reversal `N ↦ -N` conjugates `Ω ↦ R Ω R`, `R = diag(1, 1, 1, -1)`,
  swapping `A^+` and `A^-`).

Conventions match `MA §9` and `test_343` (`*M_{ab} = (1/2) ε_{abcd} M_{cd}`, `P_±(M) = (M ± *M)/2`).
-/



/-- `4×4` real matrices for `𝔰𝔬(4)` and `O(4)` in an adapted orthonormal frame `(e₁, e₂, e₃, N)`. -/
abbrev Mat4 := Matrix (Fin 4) (Fin 4) ℝ

/-- Skew-symmetric `4×4` matrices `𝔰𝔬(4)`. -/
def isSO4 (M : Mat4) : Prop :=
  M.transpose = -M

/-- Matrix commutator `[A, B] = A B - B A` on `Mat4`. -/
def comm4 (A B : Mat4) : Mat4 :=
  A * B - B * A

/-- 4D Levi-Civita symbol `ε_{abcd}` via permutation sign on `Fin 4`. -/
def leviCivita4 (a b c d : Fin 4) : ℝ :=
  if a = b ∨ a = c ∨ a = d ∨ b = c ∨ b = d ∨ c = d then 0
  else
    let inv (x y : Fin 4) : ℕ := if y < x then 1 else 0
    let s := inv a b + inv a c + inv a d + inv b c + inv b d + inv c d
    if s % 2 = 0 then 1 else -1

/-- 4D Hodge star on `Mat4`: `(*M)_{ab} = (1/2) ∑_{c,d} ε_{abcd} M_{cd}` (`test_343`). -/
def hodge4 (M : Mat4) : Mat4 :=
  Matrix.of fun a b =>
    (1 / 2 : ℝ) * ∑ c : Fin 4, ∑ d : Fin 4, leviCivita4 a b c d * M c d

/-- Self-dual projection `P_+(M) = (1/2)(M + *M)` onto `𝔰𝔲(2)_+`. -/
def projPlus (M : Mat4) : Mat4 :=
  (1 / 2 : ℝ) • (M + hodge4 M)

/-- Anti-self-dual projection `P_-(M) = (1/2)(M - *M)` onto `𝔰𝔲(2)_-`. -/
def projMinus (M : Mat4) : Mat4 :=
  (1 / 2 : ℝ) • (M - hodge4 M)

/-- Adapted-frame `𝔰𝔬(4)` block assembly from a `3×3` skew matrix `ω` and a `3`-vector `k`:
`Ω = [[ω, -k], [kᵀ, 0]]` (`test_343`, MA §9). -/
def so4Block (ω : Mat3) (k : Vec3) : Mat4 :=
  Matrix.of fun a b =>
    match a.val, b.val with
    | i, j =>
      if hi : i < 3 then
        if hj : j < 3 then ω ⟨i, hi⟩ ⟨j, hj⟩
        else -k ⟨i, hi⟩
      else
        if hj : j < 3 then k ⟨j, hj⟩
        else 0

/-- Adapted-frame `𝔰𝔬(4)` connection `1`-form `Ω_a` built from tangential Levi-Civita `1`-form
`ω_a ∈ 𝔰𝔬(3)` and symmetric shape operator `K` (`k^i_a = K_{ia}`). -/
def adaptedOmega (ω : Fin 3 → Mat3) (K : Mat3) (a : Fin 3) : Mat4 :=
  so4Block (ω a) (fun i => K i a)

/-- Self-dual and anti-self-dual chiral connections `A^+_a = P_+(Ω_a)` and `A^-_a = P_-(Ω_a)`. -/
def chiralAPlus (ω : Fin 3 → Mat3) (K : Mat3) (a : Fin 3) : Mat4 :=
  projPlus (adaptedOmega ω K a)

def chiralAMinus (ω : Fin 3 → Mat3) (K : Mat3) (a : Fin 3) : Mat4 :=
  projMinus (adaptedOmega ω K a)

/-- `𝔰𝔲(2)` 3-vector label `(M_{12}, M_{20}, M_{01})` extracted from the tangential block of a
projected element `M ∈ 𝔰𝔲(2)_±`. Orientation: with `ε_{0123} = +1` on the adapted frame `(e₁, e₂, e₃, N)`,
`su2Label (projPlus (adaptedOmega ω K a)) = (1/2)(Γ - K e_a)` and `su2Label (projMinus …) = (1/2)(Γ + K e_a)`,
where `Γ^i = (1/2) ε^{ijk} ω_{jk}`. So `projPlus` here is MA §9's `A^-` and `projMinus` is MA's `A^+`, each label
carrying a factor `1/2`; MA's Proposition 9.4 notes that the other orientation exchanges the two. -/
def su2Label (M : Mat4) : Vec3 :=
  ![M 1 2, M 2 0, M 0 1]

/-- Pointwise exterior curvature 2-form `F_A(a, b) = dA_{ab} + [A_a, A_b]` for any `Mat4`-valued
1-form `A` with prescribed exterior-derivative 2-form `dA` (`dA a b = -dA b a`). -/
def curv2Form (A : Fin 3 → Mat4) (dA : Fin 3 → Fin 3 → Mat4) (a b : Fin 3) : Mat4 :=
  dA a b + comm4 (A a) (A b)

/-- Pointwise Gauss residual block `R_{ab} - (k_a ⊗ k_b - k_b ⊗ k_a)` in `𝔰𝔬(3)` from
tangential curvature `R2 a b = dω_{ab} + [ω_a, ω_b]` and shape operator `K`. -/
def gaussResidual (R2 : Fin 3 → Fin 3 → Mat3) (K : Mat3) (a b : Fin 3) : Mat3 :=
  R2 a b - (outer3 (fun i => K i a) (fun j => K j b) - outer3 (fun i => K i b) (fun j => K j a))

/-- Pointwise Codazzi residual vector `(d_ω K)_{ab} = (dK)_{ab} + ω_a k_b - ω_b k_a` in `ℝ³`. -/
def codazziResidual (ω : Fin 3 → Mat3) (dK : Fin 3 → Fin 3 → Vec3) (K : Mat3) (a b : Fin 3) : Vec3 :=
  dK a b + (ω a).mulVec (fun i => K i b) - (ω b).mulVec (fun i => K i a)

/-- Normal-reversal reflection matrix `R = diag(1, 1, 1, -1)` (MA Proposition 9.3). -/
def normalFlipR : Mat4 :=
  Matrix.diagonal ![1, 1, 1, -1]

/-! ### Sanity examples -/

/-- `R = diag(1, 1, 1, -1)` is an involution: `R * R = 1`. -/
example : normalFlipR * normalFlipR = (1 : Mat4) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [normalFlipR, Matrix.mul_apply, Fin.sum_univ_four]

/-- `P_+(M) + P_-(M) = M` for every `4×4` matrix `M`. -/
example (M : Mat4) : projPlus M + projMinus M = M := by
  ext i j
  simp [projPlus, projMinus]
  ring

end

end KS.Defs
