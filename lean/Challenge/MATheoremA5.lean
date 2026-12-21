import Mathlib

/-!
# Challenge `T1-MA-ThmA5`: MA Theorem A(5), convexity

Canon, MA §3, Theorem A(5): "𝕄 is positive definite iff K̃ is definite iff a realization is locally strictly
convex. 𝕄 is never negative definite on {det 𝕄 > 0}." Proof (5): "m_i = k_j k_l > 0 for all i iff the k_i share
a sign."

Pointwise form, three statements, each without a hypothesis it does not need:
- `M` is positive definite iff `K̃ = √(det M) • M⁻¹` is (for every 3×3 `M`: both sides force `det M > 0`);
- `adj K` is positive definite iff `K` or `-K` is (the eigenvalues of `K` share a sign), for every 3×3 `K`;
- with `det M > 0`, `-M` is not positive definite.
The signature statement of Theorem A(5), `(+,-,-)` in the indefinite case, is the next challenge.

Plan for the prover: `Matrix.PosDef.det_pos`, `Matrix.PosDef.inv`, `Matrix.PosDef.smul` and `Real.sqrt_pos`; for
`adj K`, `adj K = det K • K⁻¹` with `det K ≠ 0`, the sign of `det K`, and `det (-K) = -det K` on `Fin 3`
(`Matrix.det_neg`, `Fintype.card_fin`); for the converse, diagonalise (`Matrix.IsHermitian.spectral_theorem`)
and use `m_i = k_j k_l`.
-/

namespace KS.Challenge

/-- Theorem A(5): `M` is positive definite iff `K̃ = √(det M) • M⁻¹` is. -/
theorem ma_posDef_iff_Ktilde (M : Matrix (Fin 3) (Fin 3) ℝ) :
    M.PosDef ↔ (Real.sqrt M.det • M⁻¹).PosDef := by
  sorry

/-- Theorem A(5), proof: `adj K` is positive definite iff `K` is definite. -/
theorem ma_adjugate_posDef_iff (K : Matrix (Fin 3) (Fin 3) ℝ) :
    K.adjugate.PosDef ↔ K.PosDef ∨ (-K).PosDef := by
  sorry

/-- Theorem A(5): `𝕄` is never negative definite where `det 𝕄 > 0`. -/
theorem ma_not_negDef (M : Matrix (Fin 3) (Fin 3) ℝ) (hM : 0 < M.det) : ¬ (-M).PosDef := by
  sorry

/-- Vacuity: `𝕄 = Id` has `det 𝕄 > 0`. -/
example : 0 < (1 : Matrix (Fin 3) (Fin 3) ℝ).det := by simp

end KS.Challenge
