import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# KS Definitions for MB (v5.2) — Unified Module (`KS.Defs.MB`)

Pointwise, algebraic, and explicit-family definitions needed by the MB (v5.2) Lean 4 challenge
files (`G-41`):
- **§3, §5.5–5.7, §8** Matrix invariants (`sigma1`, `sigma2`, `traceFree`, `frobNormSq`),
  the conformal Codazzi matrix `S(L) = -adj L + (1/2) σ₂(L) I` (`symMatS`),
  Myers's cubic `𝒥(K)` and density `Q(G, K̃)` (`myersCubic`, `myersDensity`, `kTildeMB`),
  and Steiner parallel-hypersurface mean curvature (`parallelMeanCurv`, `powerSum`).
- **§4.2–4.4** Milnor's orthonormal frame for a unimodular 3D Lie algebra with structure constants
  `(λ₁, λ₂, λ₃)` (`lc3`, `milnorMu`, `milnorStruct`, `milnorConn`, `milnorRic`, `milnorM`,
  `milnorCod`, `milnorCodNormSq`), the Berger family `(1/r, 1/r, r)` (`bergerLam`, `bergerJ`).
- **§5.7, §7** Left-invariant metrics `g = diag(A, B, C)` in the unit-`S³` Milnor coframe on
  `SU(2)` (`su2Lam`, `su2X`, `su2Y`, `su2Z`, `su2P1`, `su2P2`, `su2P3`, `su2M`,
  `su2W1`, `su2W2`, `su2W3`, `su2J`, `su2CSPont`, `su2CSNorm`).
- **§6.1** Radial-graph family `r(χ) = 1 + ε cos(2χ)` (`radGraphR`, `radGraphR'`, `radGraphR''`,
  `radGraphA`, `radGraphKMer`, `radGraphKSph`, `radGraphN`, `radGraphZStar`); the inverse-trig
  fold-birth limit functions for Theorem 6.4 (`radGraphBeta`, `radGraphG`, `radGraphX0`,
  `radGraphDeltaBeta`, `radGraphExcess`) live in `KS/Defs/MBFoldBirth.lean`.

All imports are targeted Mathlib modules (no root `import Mathlib`) so `leanchecker KS Audit`
replays quickly within runner stack limits. Every definition carries a concrete sanity example.
-/

namespace KS.Defs

noncomputable section

abbrev MBMat3 := Matrix (Fin 3) (Fin 3) ℝ

/-! ## §1. Symmetric 3×3 Matrix Invariants, `S(L)`, Myers's Density, and Parallel Hypersurfaces -/

/-- First elementary symmetric invariant `σ₁(A) = tr A`. -/
def sigma1 (A : MBMat3) : ℝ :=
  A.trace

/-- Second elementary symmetric invariant `σ₂(A) = tr(adj A)`. -/
def sigma2 (A : MBMat3) : ℝ :=
  A.adjugate.trace

/-- Conformal Codazzi matrix `S(L) = -adj L + (1/2) σ₂(L) I` (MB §5.5–§5.6, Proposition 5.15). -/
def symMatS (L : MBMat3) : MBMat3 :=
  -L.adjugate + ((1 / 2 : ℝ) * sigma2 L) • (1 : MBMat3)

/-- Myers's cubic invariant `𝒥(K) = (1/3)(3 tr(K) tr(K²) - 2 tr(K³) - (tr K)³)`
(MB §5.7, Proposition 5.18; Myers 1987). -/
def myersCubic (K : MBMat3) : ℝ :=
  (1 / 3 : ℝ) * (3 * K.trace * (K * K).trace - 2 * (K * K * K).trace - K.trace ^ 3)

/-- Myers's boundary-term density `Q(G, K) = 𝒥(K) - 2 tr(G K)` in an orthonormal frame
(MB §5.7, Proposition 5.18). -/
def myersDensity (G K : MBMat3) : ℝ :=
  myersCubic K - 2 * (G * K).trace

/-- Gauss solution `K̃(M) = √(det M) • M⁻¹` on `det M > 0` (MB §2.1, §5.7). -/
def kTildeMB (M : MBMat3) : MBMat3 :=
  Real.sqrt M.det • M⁻¹

/-- Trace-free part `M^tf = M - (1/3)(tr M) I` of a `3×3` matrix (MB Corollary 5.20a). -/
def traceFree (M : MBMat3) : MBMat3 :=
  M - ((1 / 3 : ℝ) * M.trace) • (1 : MBMat3)

/-- Squared Frobenius norm `‖A‖² = ∑_{i,j} A_{ij}²` of a `3×3` matrix. -/
def frobNormSq (A : MBMat3) : ℝ :=
  ∑ i : Fin 3, ∑ j : Fin 3, (A i j) ^ 2

/-- Mean curvature `H(a) = ∑_i k_i / (1 + a k_i)` of the parallel hypersurface at offset `a`
(MB §8, Proposition 8.1). -/
def parallelMeanCurv (k₁ k₂ k₃ a : ℝ) : ℝ :=
  k₁ / (1 + a * k₁) + k₂ / (1 + a * k₂) + k₃ / (1 + a * k₃)

/-- Power sum `p_n(k₁, k₂, k₃) = k₁ⁿ + k₂ⁿ + k₃ⁿ` (MB §8, Proposition 8.1). -/
def powerSum (k₁ k₂ k₃ : ℝ) (n : ℕ) : ℝ :=
  k₁ ^ n + k₂ ^ n + k₃ ^ n

/-! ### Sanity examples & basic 3×3 helper for §1 -/

/-- Explicit adjugate of a `3×3` diagonal matrix. -/
theorem diag_adjugate_fin3 (a b c : ℝ) :
    (Matrix.diagonal ![a, b, c]).adjugate = Matrix.diagonal ![b * c, a * c, a * b] := by
  ext i j
  rw [Matrix.adjugate_fin_three]
  fin_cases i <;> fin_cases j <;> simp

/-- Sanity (`S(I) = (1/2) I`): on `L = I`, `adj I = I` and `σ₂(I) = 3`, so `S(I) = (1/2) I`. -/
example : symMatS (1 : MBMat3) = ((1 / 2 : ℝ)) • (1 : MBMat3) := by
  have hadj : (1 : MBMat3).adjugate = 1 := Matrix.adjugate_one
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [symMatS, sigma2, hadj, Matrix.trace, Matrix.diag] <;> norm_num

/-- Sanity (`Q(-I, I) = 4`): on the unit round sphere `M = I, G = -I, K̃ = I`,
`𝒥(I) = -2` and `-2 tr((-I) I) = 6`, giving `Q(-I, I) = 4 = 4 √(det I)`. -/
example : myersDensity (-(1 : MBMat3)) (1 : MBMat3) = 4 := by
  simp [myersDensity, myersCubic, Matrix.trace, Matrix.diag]
  norm_num

/-- Sanity (`parallelMeanCurv` at `a = 0` on the unit sphere `k = (1, 1, 1)`): `H(0) = 3`. -/
example : parallelMeanCurv 1 1 1 0 = 3 := by
  norm_num [parallelMeanCurv]

/-! ## §2. Milnor Orthonormal Frame for Unimodular 3D Lie Algebras & Berger Family -/

/-- 3D Levi-Civita symbol `ε_{ijk} ∈ {-1, 0, 1}` on `Fin 3`. -/
def lc3 : Fin 3 → Fin 3 → Fin 3 → ℝ
  | 0, 1, 2 => 1
  | 1, 2, 0 => 1
  | 2, 0, 1 => 1
  | 0, 2, 1 => -1
  | 2, 1, 0 => -1
  | 1, 0, 2 => -1
  | _, _, _ => 0

/-- Milnor parameters `μ_i = (1/2)(λ₁ + λ₂ + λ₃) - λ_i` (Milnor 1976; MB §4.2–§4.3). -/
def milnorMu (lam : Fin 3 → ℝ) (i : Fin 3) : ℝ :=
  (1 / 2 : ℝ) * (lam 0 + lam 1 + lam 2) - lam i

/-- Structure constants `c_{ij}^k = ⟨[e_i, e_j], e_k⟩ = ε_{ijk} λ_k` in a Milnor orthonormal frame
(MB §4.2, `test_346`). -/
def milnorStruct (lam : Fin 3 → ℝ) (i j k : Fin 3) : ℝ :=
  lc3 i j k * lam k

/-- Koszul Levi-Civita connection coefficients
`Γ_{ijk} = ⟨∇_{e_i} e_j, e_k⟩ = (1/2)(c_{ijk} - c_{jki} + c_{kij})`
in a Milnor orthonormal frame (`test_346`). -/
def milnorConn (lam : Fin 3 → ℝ) (i j k : Fin 3) : ℝ :=
  (1 / 2 : ℝ) * (milnorStruct lam i j k - milnorStruct lam j k i + milnorStruct lam k i j)

/-- Riemann curvature components `R(e_i, e_j) e_l` projected onto `e_q` in the Milnor frame (`test_346`). -/
def milnorRiem (lam : Fin 3 → ℝ) (i j l q : Fin 3) : ℝ :=
  ∑ m : Fin 3,
    (milnorConn lam j l m * milnorConn lam i m q -
     milnorConn lam i l m * milnorConn lam j m q -
     milnorStruct lam i j m * milnorConn lam m l q)

/-- Ricci tensor `Ric_{ab} = ∑_c R(e_c, e_b, e_a, e_c)` of a unimodular Milnor frame (`test_346`). -/
def milnorRic (lam : Fin 3 → ℝ) : MBMat3 :=
  Matrix.of fun a b => ∑ c : Fin 3, milnorRiem lam c b a c

/-- Negative Einstein endomorphism `𝕄 = (1/2) R I - Ric` of a unimodular Milnor frame (MB §4.2). -/
def milnorM (lam : Fin 3 → ℝ) : MBMat3 :=
  ((1 / 2 : ℝ) * (milnorRic lam).trace) • (1 : MBMat3) - milnorRic lam

/-- Covariant derivative `(∇_i K)_{jk}` of a constant symmetric tensor `K` in the Milnor frame (`test_346`). -/
def milnorCovDeriv (lam : Fin 3 → ℝ) (K : MBMat3) (i j k : Fin 3) : ℝ :=
  -∑ m : Fin 3, (milnorConn lam i j m * K m k + milnorConn lam i k m * K j m)

/-- Codazzi tensor `(Cod K)_{ijk} = (∇_i K)_{jk} - (∇_j K)_{ik}` in the Milnor frame (MB §4.3–§4.4). -/
def milnorCod (lam : Fin 3 → ℝ) (K : MBMat3) (i j k : Fin 3) : ℝ :=
  milnorCovDeriv lam K i j k - milnorCovDeriv lam K j i k

/-- Invariant squared norm `|Cod K|² = ∑_{i,j,k} (Cod K)_{ijk}²` in an orthonormal Milnor frame. -/
def milnorCodNormSq (lam : Fin 3 → ℝ) (K : MBMat3) : ℝ :=
  ∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Fin 3, (milnorCod lam K i j k) ^ 2

/-- Berger sphere Milnor constants `(1/r, 1/r, r)` (MB Example 4.11). -/
def bergerLam (r : ℝ) : Fin 3 → ℝ :=
  ![1 / r, 1 / r, r]

/-- Total absolute curvature `J(r) = 2 π² r³ √(4 - 3 r²)` on the Berger family (MB Example 5.4). -/
def bergerJ (r : ℝ) : ℝ :=
  2 * Real.pi ^ 2 * r ^ 3 * Real.sqrt (4 - 3 * r ^ 2)

/-! ### Closed-form Milnor frame reductions (derived bottom-up from Koszul) -/

/-- Koszul connection reduction: `Γ_{ijk} = ε_{ijk} μ_i` in a Milnor orthonormal frame. -/
theorem milnorConn_eq (lam : Fin 3 → ℝ) (i j k : Fin 3) :
    milnorConn lam i j k = lc3 i j k * milnorMu lam i := by
  fin_cases i <;> fin_cases j <;> fin_cases k <;>
    simp [milnorConn, milnorStruct, milnorMu, lc3] <;> ring

private lemma lc3_self_outer : ∀ c m : Fin 3, lc3 c m c = 0
  | 0, 0 | 0, 1 | 0, 2 | 1, 0 | 1, 1 | 1, 2 | 2, 0 | 2, 1 | 2, 2 => rfl

private lemma milnorRic_entry (lam : Fin 3 → ℝ) (a b : Fin 3) :
    milnorRic lam a b =
      ∑ c : Fin 3, ∑ m : Fin 3,
        (-((lc3 c a m * milnorMu lam c) * (lc3 b m c * milnorMu lam b)) -
          (lc3 c b m * lam m) * (lc3 m a c * milnorMu lam m)) := by
  simp only [milnorRic, Matrix.of_apply, milnorRiem, milnorConn_eq, milnorStruct,
    lc3_self_outer, zero_mul, mul_zero, zero_sub]

private lemma milnorRic_diag0 (lam : Fin 3 → ℝ) :
    milnorRic lam 0 0 = 2 * milnorMu lam 1 * milnorMu lam 2 := by
  simp only [milnorRic_entry, Fin.sum_univ_three, lc3, milnorMu]; ring

private lemma milnorRic_diag1 (lam : Fin 3 → ℝ) :
    milnorRic lam 1 1 = 2 * milnorMu lam 2 * milnorMu lam 0 := by
  simp only [milnorRic_entry, Fin.sum_univ_three, lc3, milnorMu]; ring

private lemma milnorRic_diag2 (lam : Fin 3 → ℝ) :
    milnorRic lam 2 2 = 2 * milnorMu lam 0 * milnorMu lam 1 := by
  simp only [milnorRic_entry, Fin.sum_univ_three, lc3, milnorMu]; ring

private lemma milnorRic_offdiag (lam : Fin 3 → ℝ) :
    ∀ a b : Fin 3, a ≠ b → milnorRic lam a b = 0
  | 0, 0, h | 1, 1, h | 2, 2, h => absurd rfl h
  | 0, 1, _ | 0, 2, _ | 1, 0, _ | 1, 2, _ | 2, 0, _ | 2, 1, _ => by
      simp only [milnorRic_entry, Fin.sum_univ_three, lc3]; ring

/-- Milnor Ricci diagonalization: `Ric = diag(2 μ₁ μ₂, 2 μ₂ μ₀, 2 μ₀ μ₁)` from the Koszul curvature. -/
theorem milnorRic_eq_diag (lam : Fin 3 → ℝ) :
    milnorRic lam =
      Matrix.diagonal ![
        2 * milnorMu lam 1 * milnorMu lam 2,
        2 * milnorMu lam 2 * milnorMu lam 0,
        2 * milnorMu lam 0 * milnorMu lam 1] := by
  ext a b
  by_cases hab : a = b
  · subst hab
    match a with
    | 0 => simpa using milnorRic_diag0 lam
    | 1 => simpa using milnorRic_diag1 lam
    | 2 => simpa using milnorRic_diag2 lam
  · rw [milnorRic_offdiag lam a b hab, Matrix.diagonal_apply_ne _ hab]

/-- Milnor negative-Einstein diagonalization: `𝕄 = diag(μ_i λ_i - μ_j μ_k)`. -/
theorem milnorM_eq_diag (lam : Fin 3 → ℝ) :
    milnorM lam =
      Matrix.diagonal ![
        milnorMu lam 0 * lam 0 - milnorMu lam 1 * milnorMu lam 2,
        milnorMu lam 1 * lam 1 - milnorMu lam 2 * milnorMu lam 0,
        milnorMu lam 2 * lam 2 - milnorMu lam 0 * milnorMu lam 1] := by
  have htr :
      (milnorRic lam).trace =
        2 * milnorMu lam 1 * milnorMu lam 2 +
        2 * milnorMu lam 2 * milnorMu lam 0 +
        2 * milnorMu lam 0 * milnorMu lam 1 := by
    rw [milnorRic_eq_diag]
    simp [Matrix.trace, Matrix.diag, Fin.sum_univ_three]
  rw [milnorM, htr, milnorRic_eq_diag]
  ext a b
  fin_cases a <;> fin_cases b <;> simp [milnorMu] <;> ring

/-- Codazzi tensor of a diagonal constant matrix in a Milnor orthonormal frame. -/
theorem milnorCod_diagonal (lam d : Fin 3 → ℝ) (i j k : Fin 3) :
    milnorCod lam (Matrix.diagonal d) i j k =
      lc3 i j k * (milnorMu lam i * (d j - d k) + milnorMu lam j * (d i - d k)) := by
  fin_cases i <;> fin_cases j <;> fin_cases k <;>
    simp [milnorCod, milnorCovDeriv, milnorConn_eq, lc3, Fin.sum_univ_three] <;> ring

/-- Squared Codazzi norm of a diagonal constant matrix in a Milnor orthonormal frame. -/
theorem milnorCodNormSq_diagonal (lam d : Fin 3 → ℝ) :
    milnorCodNormSq lam (Matrix.diagonal d) =
      2 * ((milnorMu lam 0 * (d 1 - d 2) + milnorMu lam 1 * (d 0 - d 2)) ^ 2 +
           (milnorMu lam 0 * (d 2 - d 1) + milnorMu lam 2 * (d 0 - d 1)) ^ 2 +
           (milnorMu lam 1 * (d 2 - d 0) + milnorMu lam 2 * (d 1 - d 0)) ^ 2) := by
  simp only [milnorCodNormSq, Fin.sum_univ_three, milnorCod_diagonal, lc3]
  ring

/-! ### Sanity examples for §2 -/

/-- Sanity (`S³`, Milnor `(1, 1, 1)`): `𝕄 = (1/4) I` (radius-2 round 3-sphere, MB Table 1). -/
example : milnorM ![1, 1, 1] = ((1 / 4 : ℝ)) • (1 : MBMat3) := by
  rw [milnorM_eq_diag]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [milnorMu] <;> norm_num

/-- Sanity (`bergerJ 1 = 2 π²`): the round sphere `r = 1` attains `J = 2 π²`. -/
example : bergerJ 1 = 2 * Real.pi ^ 2 := by
  simp [bergerJ]
  norm_num

/-! ## §3. Left-Invariant Metrics `diag(A, B, C)` on Unit `SU(2)` (MB §5.7, §7) -/

/-- Milnor orthonormal-frame structure constants for `g = A θ₁² + B θ₂² + C θ₃²` in the unit-`S³`
coframe (`[e_j, e_k] = 2 e_i` at `A = B = C = 1`; MB §5.7, `test_351` P5). -/
def su2Lam (A B C : ℝ) : Fin 3 → ℝ :=
  ![2 * Real.sqrt (A / (B * C)), 2 * Real.sqrt (B / (A * C)), 2 * Real.sqrt (C / (A * B))]

/-- Linear combination `X = B + C - A` (MB §5.7). -/
def su2X (A B C : ℝ) : ℝ := B + C - A

/-- Linear combination `Y = C + A - B` (MB §5.7). -/
def su2Y (A B C : ℝ) : ℝ := C + A - B

/-- Linear combination `Z = A + B - C` (MB §5.7). -/
def su2Z (A B C : ℝ) : ℝ := A + B - C

/-- Numerator `P₁ = 2 A (B + C) + (B - C)² - 3 A²` of `𝕄₁₁ = P₁ / (A B C)` (MB §5.7). -/
def su2P1 (A B C : ℝ) : ℝ := 2 * A * (B + C) + (B - C) ^ 2 - 3 * A ^ 2

/-- Numerator `P₂ = 2 B (C + A) + (C - A)² - 3 B²` of `𝕄₂₂ = P₂ / (A B C)` (MB §5.7). -/
def su2P2 (A B C : ℝ) : ℝ := 2 * B * (C + A) + (C - A) ^ 2 - 3 * B ^ 2

/-- Numerator `P₃ = 2 C (A + B) + (A - B)² - 3 C²` of `𝕄₃₃ = P₃ / (A B C)` (MB §5.7). -/
def su2P3 (A B C : ℝ) : ℝ := 2 * C * (A + B) + (A - B) ^ 2 - 3 * C ^ 2

/-- Sum `S = P₁ + P₂ + P₃` (MB Theorem 5.20). -/
def su2S (A B C : ℝ) : ℝ := su2P1 A B C + su2P2 A B C + su2P3 A B C

/-- Closed-form `𝕄 = diag(P₁, P₂, P₃) / (A B C)` for `g = diag(A, B, C)` on `SU(2)` (MB §5.7). -/
def su2M (A B C : ℝ) : MBMat3 :=
  Matrix.diagonal ![su2P1 A B C / (A * B * C), su2P2 A B C / (A * B * C), su2P3 A B C / (A * B * C)]

/-- Normalized quermassintegral `w₁ = √(A B C) σ₂(𝕄) / √(det 𝕄)` (MB Corollary 5.20a). -/
def su2W1 (A B C : ℝ) : ℝ :=
  Real.sqrt (A * B * C) * sigma2 (su2M A B C) / Real.sqrt (su2M A B C).det

/-- Normalized quermassintegral `w₂ = √(A B C) tr(𝕄)` (MB Corollary 5.20a). -/
def su2W2 (A B C : ℝ) : ℝ :=
  Real.sqrt (A * B * C) * (su2M A B C).trace

/-- Normalized quermassintegral `w₃ = √(A B C) √(det 𝕄)` (MB Corollary 5.20a). -/
def su2W3 (A B C : ℝ) : ℝ :=
  Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det

/-- Total absolute curvature `J(A, B, C) = 2 π² √(A B C) √(det 𝕄)` on `SU(2)` (MB Theorem 5.20). -/
def su2J (A B C : ℝ) : ℝ :=
  2 * Real.pi ^ 2 * Real.sqrt (A * B * C) * Real.sqrt (su2M A B C).det

/-- Pontryagin-normalised Chern–Simons invariant `CS_Pont = -4 + 2 X Y Z / (A B C)` (MB Prop 5.21). -/
def su2CSPont (A B C : ℝ) : ℝ :=
  -4 + 2 * su2X A B C * su2Y A B C * su2Z A B C / (A * B * C)

/-- Normalized Chern–Simons invariant `(1/2) CS_Pont` (integer on conformal immersions in `E⁴`;
MB Proposition 5.21). -/
def su2CSNorm (A B C : ℝ) : ℝ :=
  su2CSPont A B C / 2

/-! ### Sanity examples for §3 -/

/-- Sanity (unit round `S³`, `A = B = C = 1`): `𝕄 = I`, `J = 2 π²`, `CS_Pont = -2`. -/
example : su2M 1 1 1 = 1 ∧ su2J 1 1 1 = 2 * Real.pi ^ 2 ∧ su2CSPont 1 1 1 = -2 := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp [su2M, su2P1, su2P2, su2P3] <;> norm_num
  · simp [su2J, su2M, su2P1, su2P2, su2P3, Matrix.det_diagonal, Fin.prod_univ_three]
    norm_num
  · norm_num [su2CSPont, su2X, su2Y, su2Z]

/-! ## §4. Radial-Graph Family `r(χ) = 1 + ε cos(2χ)` (MB Example 6.2 & Theorem 6.4) -/

/-- Radial profile `r(χ) = 1 + ε cos(2χ)` (MB Example 6.2). -/
def radGraphR (ε χ : ℝ) : ℝ :=
  1 + ε * Real.cos (2 * χ)

/-- First derivative `r'(χ) = -2 ε sin(2χ)` of the radial profile. -/
def radGraphR' (ε χ : ℝ) : ℝ :=
  -2 * ε * Real.sin (2 * χ)

/-- Second derivative `r''(χ) = -4 ε cos(2χ)` of the radial profile. -/
def radGraphR'' (ε χ : ℝ) : ℝ :=
  -4 * ε * Real.cos (2 * χ)

/-- Arclength speed `A(χ) = √(r(χ)² + r'(χ)²)` along a meridian (MB Example 6.2). -/
def radGraphA (ε χ : ℝ) : ℝ :=
  Real.sqrt (radGraphR ε χ ^ 2 + radGraphR' ε χ ^ 2)

/-- Meridional principal curvature `k_mer = (r² + 2 r'² - r r'') / A³` (MB Example 6.2). -/
def radGraphKMer (ε χ : ℝ) : ℝ :=
  (radGraphR ε χ ^ 2 + 2 * radGraphR' ε χ ^ 2 - radGraphR ε χ * radGraphR'' ε χ) /
    radGraphA ε χ ^ 3

/-- Spherical principal curvature `k_sph = (1 - ε + 6 ε cos² χ) / (r A)` (smooth extension of
`(r - r' cot χ) / (r A)` across the poles `χ = 0, π`; MB Example 6.2). -/
def radGraphKSph (ε χ : ℝ) : ℝ :=
  (1 - ε + 6 * ε * Real.cos χ ^ 2) / (radGraphR ε χ * radGraphA ε χ)

/-- Exact numerator polynomial `N(ε, z) = 1 - 6ε + 5ε² + 12ε(1+ε)z - 12ε²z²` in `z = cos² χ`
(MB Example 6.2(3)). -/
def radGraphN (ε z : ℝ) : ℝ :=
  1 - 6 * ε + 5 * ε ^ 2 + 12 * ε * (1 + ε) * z - 12 * ε ^ 2 * z ^ 2

/-- Closed-form unique root `z*(ε) = (3(1+ε) - 2 √(3(1+2ε²))) / (6ε)` of `N(ε, z) = 0`
in `(0, 1)` for `1/5 < ε < 1` (MB Example 6.2(4)). -/
def radGraphZStar (ε : ℝ) : ℝ :=
  (3 * (1 + ε) - 2 * Real.sqrt (3 * (1 + 2 * ε ^ 2))) / (6 * ε)

/-! ### Sanity examples for §4 -/

/-- Sanity (`ε = 0`, unit round sphere): `k_mer = 1`, `k_sph = 1`, `N(0, z) = 1`. -/
example (χ z : ℝ) : radGraphKMer 0 χ = 1 ∧ radGraphKSph 0 χ = 1 ∧ radGraphN 0 z = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · simp [radGraphKMer, radGraphA, radGraphR, radGraphR', radGraphR'']
  · simp [radGraphKSph, radGraphA, radGraphR, radGraphR']
  · simp [radGraphN]

/-- Sanity (`ε = 1/5`, fold birth): `N(1/5, 0) = 0`. -/
example : radGraphN (1 / 5) 0 = 0 := by
  norm_num [radGraphN]

end

end KS.Defs
