/-!
# Proof Sketch: MA §4.2 — Symbol Count and Cartan's Test (`Theorem C(2)–(3)`)

Targets: `Challenge/MATheoremC23.lean` (`ma_theoremC2_rank5`, `ma_theoremC3_ker_eq_immersions`,
`ma_theoremC3_cartan_test`).

## Proof plan (following MA §4.2, proof of (2) and (3))

1. **Theorem C(2) (`ma_theoremC2_rank5`):**
   - Left null space: for any `h ∈ sym2Homog 3`, `L = polyDAdjInv K (diffDM h)` is homogeneous of
     degree `1` (linear in `x`), so `C = diffCod L` is constant (`MvPolynomial.eval 0`).
     Check `algebraicNull4 K C = 0` using `dAdjPoly K L = diffDM h` and the divergence-free
     identity `∑_a ∂_a (diffDM h)_{ab} = 0` (linearised contracted Bianchi in flat space).
   - Independence of the 4 functionals: in a principal eigenframe of `K = diag(k₁, k₂, k₃)`
     (`Matrix.IsHermitian.spectral_theorem`), a `4×4` minor of `algebraicNull4 K` equals `±k₁ k₂ k₃ ≠ 0`,
     so `finrank (range (tauQ K 3)) ≤ 9 - 4 = 5`.
   - Lower bound `≥ 5`: restrict `tauQ K 3` to the 3 single-covector directions `((e_i · x)^3 / 6) h₀`
     (`i = 0, 1, 2`), reproducing `symbolF K e_i h₀`; in the eigenframe a `5×5` minor is a nonzero
     monomial in `k₁, k₂, k₃` (`test_332` P1).

2. **Theorem C(3a) (`ma_theoremC3_ker_eq_immersions`):**
   - **Inclusion `M_K^q ≤ g_q`:** by Lemma 4.1(1)–(2) promoted to `pderiv`, `diffDM (∂ ⊙ ω) = 0` and
     `diffDM (φ K) = -(1/2) dAdjPoly K (∇² φ)` (`test_354` P1), so `polyDAdjInv K (diffDM (φ K)) = -(1/2) ∇² φ`,
     whose `diffCod` vanishes by symmetry of mixed partial derivatives (`MvPolynomial.pderiv_comm`).
   - **Reverse inclusion `g_q ≤ M_K^q` (`q ≥ 2`):**
     * Step A (polynomial Poincaré): if `L ∈ sym2Homog (q - 2)` satisfies `diffCod L = 0`, set
       `f = (1 / (q * (q - 1))) ∑_{a,b} x_a x_b L_{ab}`; Euler's homogeneous function theorem
       (`MvPolynomial.IsHomogeneous.sum_X_mul_pderiv`) gives `∇² f = L`.
     * Step B (polynomial Saint-Venant): if `S ∈ sym2Homog q` satisfies `diffDM S = 0`, set
       `ω_i = (2/q) ∑_j S_{ij} x_j - (1/(q(q+1))) ∂_i (∑_{a,b} x_a x_b S_{ab})`; Euler's identity gives
       `S = ∂ ⊙ ω`.
     * Combine: for `h ∈ g_q`, `L = polyDAdjInv K (diffDM h)` has `diffCod L = 0`, so `L = ∇² f`;
       then `diffDM (h + 2 f K) = dAdjPoly K L - dAdjPoly K (∇² f) = 0`, so `h + 2 f K = ∂ ⊙ ω`.
   - **Injectivity & dimension count:** if `∂ ⊙ ω + φ K = 0`, taking `diffDM` yields
     `dAdjPoly K (∇² φ) = 0`, hence `∇² φ = 0` (invertibility of `dAdjPoly K`), hence `φ = 0` for `q ≥ 2`,
     and `∂ ⊙ ω = 0` (polynomial Killing equation) forces `ω = 0` for `q + 1 ≥ 3`. Thus
     `finrank M_K^q = 3 * binom(q + 3, 2) + binom(q + 2, 2) = (q + 2)(2q + 5)`.

3. **Theorem C(3b) (`ma_theoremC3_cartan_test`):**
   - Specialise `(q + 2)(2q + 5)` to `q = 3` (`55`) and `q = 4` (`78`); note `finrank (sym2Homog 4) = 6 * 15 = 90`,
     so rank–nullity gives `finrank (range (tauQ K 4)) = 90 - 78 = 12`.
   - For the flag subspaces `g_{3,k}` (`k = 1, 2`): if `h ∈ g_3` is independent of `x_0` (resp. `x_0, x_1`),
     then `L`, `f`, and `ω` are independent of those variables (`q ≥ 3`), giving
     `finrank g_{3,1} = 3 * 5 + 4 = 19` and `finrank g_{3,2} = 3 * 1 + 1 = 4`, with `55 + 19 + 4 = 78`.
-/

namespace KS.MA.SymbolProlong

end KS.MA.SymbolProlong
