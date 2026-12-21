import Mathlib

/-!
# Challenge `T1-MA-ThmA2`: MA Theorem A(2), Gauss by construction

Canon, MA §3, Theorem A(2): "On {det 𝕄 > 0} the tensor K̃ = √(det 𝕄) 𝕄⁻¹ satisfies adj K̃ = 𝕄, so (g, K̃)
satisfies the Gauss equation, for every metric."

Pointwise form, for every 3×3 `M` with `det M > 0` (no symmetry or sign condition on the eigenvalues is needed,
as the proof in MA §3 notes).

Plan for the prover: `Matrix.adjugate_smul` gives `adjugate (r • A) = r ^ (Fintype.card n - 1) • adjugate A`, so
`adj K̃ = (√(det M))² • adj (M⁻¹) = det M • adj (M⁻¹)` (`Real.sq_sqrt`). Then `adj (M⁻¹) = det (M⁻¹) • M`, from
`Matrix.adjugate_eq_det_smul_inv`-style identities for invertible matrices (`Matrix.inv_inv_of_invertible`,
`Matrix.det_nonsing_inv`), and `det M • (det M)⁻¹ = 1`.
-/

namespace KS.Challenge

/-- Theorem A(2): `adj (√(det M) • M⁻¹) = M` when `det M > 0`. -/
theorem ma_adjugate_Ktilde (M : Matrix (Fin 3) (Fin 3) ℝ) (hM : 0 < M.det) :
    (Real.sqrt M.det • M⁻¹).adjugate = M := by
  sorry

/-- Vacuity: the round sphere's `𝕄 = Id` has `det 𝕄 > 0`. -/
example : 0 < (1 : Matrix (Fin 3) (Fin 3) ℝ).det := by simp

end KS.Challenge
