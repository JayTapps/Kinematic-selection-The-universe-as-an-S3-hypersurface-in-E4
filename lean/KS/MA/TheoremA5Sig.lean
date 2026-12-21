/-!
# Proof Sketch: MA Theorem A(5) — Indefinite Signature `(+,-,-)`

Targets: `Challenge/MATheoremA5Sig.lean` (`ma_indefinite_signature_M`, `ma_indefinite_signature_Ktilde`).

## Proof plan (following MA §3, proof of Theorem A(5))

1. **Spectral decomposition (`ma_indefinite_signature_M`):**
   - Given `hMs : M.IsHermitian`, invoke `Matrix.IsHermitian.spectral_theorem` (and
     `Matrix.IsHermitian.eigenvectorBasis`) to obtain an orthogonal matrix `Q₀` (`Q₀ᵀ * Q₀ = 1`)
     and real eigenvalues `e : Fin 3 → ℝ` such that `M = Q₀ * Matrix.diagonal e * Q₀ᵀ`.
   - From `hdet : 0 < M.det`, compute `M.det = e 0 * e 1 * e 2 > 0` via `Matrix.det_mul`,
     `Matrix.det_transpose`, `Matrix.det_diagonal`, and `(det Q₀)² = 1`.
   - Hence none of `e 0, e 1, e 2` is zero (`mul_ne_zero`).
   - If all three are positive, then `M.PosDef` holds (`Matrix.posDef_iff_dotProduct_mulVec`
     on the orthonormal eigenbasis), contradicting `hnot : ¬ M.PosDef`.
   - Because the product of three nonzero reals is positive and not all three are positive,
     exactly one `e i` is positive and the other two are negative (`rcases lt_trichotomy`).
   - Multiply `Q₀` on the right by the permutation matrix `P_σ` placing the positive eigenvalue
     in slot `0` (`Q = Q₀ * P_σ`, still orthogonal by `Matrix.transpose_mul`).

2. **Gauss solution `K̃` (`ma_indefinite_signature_Ktilde`):**
   - Reuse `(Q, m₁, m₂, m₃)` from step 1 (`m₁ > 0, m₂ < 0, m₃ < 0`).
   - Since `Qᵀ = Q⁻¹`, `M⁻¹ = Q * Matrix.diagonal ![m₁⁻¹, m₂⁻¹, m₃⁻¹] * Qᵀ`
     (`Matrix.inv_eq_right_inv`, `Matrix.diagonal_mul_diagonal`).
   - Multiply by `s = Real.sqrt M.det > 0` (`Real.sqrt_pos.mpr hdet`):
     `k₁ = s / m₁ > 0`, `k₂ = s / m₂ < 0`, `k₃ = s / m₃ < 0` (`div_pos`, `div_neg_of_pos_of_neg`).
-/

namespace KS.MA.TheoremA5Sig

end KS.MA.TheoremA5Sig
