import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-ThmC23`: MA Theorem C(2)–(3), symbol ranks and Cartan's test

Canon, MA §4.2, Theorem C(2)–(3): "Let `g ∈ 𝒰`, `p ∈ Σ` and `K = K̃(g)(p)`.
2. (Five conditions.) At every point, the four algebraic identities are independent, and they span the
   left null space of the order-3 symbol map `τ₃ : S³ T*_p ⊗ Sym² → Λ² ⊗ T*`, which has rank 5.
3. (Cartan's test.) Let `g_q = ker τ_q`, and let `g_{q,k}` be its elements independent of the first `k`
   coordinates of any orthonormal frame. Then `g_q = M_K^q`, the symbols of the linearised immersions,
   and:
   - `dim g₃ = 55`, `dim g_{3,1} = 19`, `dim g_{3,2} = 4`;
   - the prolonged symbol `τ₄` has rank 12;
   - `dim g₄ = 78 = 55 + 19 + 4`."

Note: Theorem C(1) (manifold identities `div 𝕄 = 0`, Gauss) and C(4) (Goldschmidt / Cartan–Kähler
involutivity of nonlinear PDEs on manifolds) are category (c) and listed in `HANDOFF.md`.

Plan for the prover (follows MA §4.2 proof of (2) and (3)):
- (2) Show `algebraicNull4 K` vanishes on `im τ₃` (evaluating degree-0 polynomial output at `0`), has
  independent components on the 9-dimensional space of `C : Cod3` antisymmetric in its first two slots
  (4×4 minor `±k₁ k₂ k₃`), and `finrank (range (tauQ K 3)) = 5`, so the four span the left null space.
- (3) Prove `E(f K) = -(1/2) A_K(∇² f)` and polynomial Saint-Venant (`E(S) = 0 ↔ S = ∂ ⊙ ω` via
  `ω = (2/q) S x - ∇(xᵀ S x)/(q(q+1))`) plus polynomial Poincaré (`Cod_∂ L = 0 → L = ∇² f` via
  `f = xᵀ L x / (q(q-1))`) to obtain `symbolKerQ K q = immersionSpaceQ K q` for all `q ≥ 2`;
  prove injectivity of `(ω, φ) ↦ ∂ ⊙ ω + φ K` via the Kulkarni–Nomizu determinant `2(det K)²`, giving
  `finrank (symbolKerQ K q) = (q + 2) * (2 * q + 5)`; specialise to `q = 3, 4` and flag exclusions `k = 1, 2`.
-/

namespace KS.Challenge

open KS.Defs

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
  sorry

/-- Theorem C(3a): `g_q = M_K^q` for every `q ≥ 2` and every symmetric invertible `K`,
with `dim g_q = (q + 2)(2q + 5)`. -/
theorem ma_theoremC3_ker_eq_immersions (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0)
    (q : ℕ) (hq : 2 ≤ q) :
    symbolKerQ K q = immersionSpaceQ K q ∧
    Module.finrank ℝ (symbolKerQ K q) = (q + 2) * (2 * q + 5) := by
  sorry

/-- Theorem C(3b): Cartan's test numbers at `q = 3, 4`:
`dim g₃ = 55`, `dim g_{3,1} = 19`, `dim g_{3,2} = 4`, `rank τ₄ = 12`, `dim g₄ = 78 = 55 + 19 + 4`. -/
theorem ma_theoremC3_cartan_test (K : Mat3) (hKs : K.transpose = K) (hK : K.det ≠ 0) :
    Module.finrank ℝ (symbolKerQ K 3) = 55 ∧
    Module.finrank ℝ (symbolKerFlag K 3 1) = 19 ∧
    Module.finrank ℝ (symbolKerFlag K 3 2) = 4 ∧
    Module.finrank ℝ (LinearMap.range (tauQ K 4)) = 12 ∧
    Module.finrank ℝ (symbolKerQ K 4) = 78 := by
  sorry

/-- Vacuity: `K = I` is symmetric and invertible, and `55 + 19 + 4 = 78`. -/
example : (1 : Mat3).transpose = 1 ∧ (1 : Mat3).det ≠ 0 ∧ 55 + 19 + 4 = 78 := by
  simp

end KS.Challenge
