import Mathlib

/-!
# Challenge `T1-MA-ThmA3`: MA Theorem A(3), the branch

Canon, MA §3, Theorem A(3): "If (g, K) satisfies the Gauss equation at a point with det K ≠ 0, then
K = sign(det K) K̃ there." Remark 3.1: "in dimension three the system k_j k_l = m_i has at most the two
solutions ±K."

Pointwise form: `adj K = M` and `det K ≠ 0` give `K = sign (det K) • (√(det M) • M⁻¹)`; and two matrices with
`det K ≠ 0` have the same adjugate iff they agree up to sign.

Plan for the prover: `det M = (det K)²` by (2.3), so `√(det M) = |det K|` (`Real.sqrt_sq_eq_abs`). For invertible
`K`, `adj K = det K • K⁻¹` (`Matrix.inv_def`, `Matrix.mul_adjugate`), so `M⁻¹ = (det K)⁻¹ • K`. Then
`√(det M) • M⁻¹ = (|det K| / det K) • K = sign (det K) • K`, and `sign (det K) ^ 2 = 1` for `det K ≠ 0`
(`Real.sign_apply_eq_of_ne_zero`). For the corollary, `adj (-K) = adj K` (`Matrix.adjugate_smul` with `r = -1`,
`(-1)^2 = 1`), and the branch formula applied to `K` and `K'`.
-/

namespace KS.Challenge

/-- Theorem A(3): `adj K = M` with `det K ≠ 0` forces `K = sign (det K) • K̃`. -/
theorem ma_branch (K M : Matrix (Fin 3) (Fin 3) ℝ) (hKM : K.adjugate = M) (hK : K.det ≠ 0) :
    K = Real.sign K.det • (Real.sqrt M.det • M⁻¹) := by
  sorry

/-- Remark 3.1 (Beez–Killing in closed form): `adj K' = adj K` with `det K ≠ 0` iff `K' = ±K`. -/
theorem ma_adjugate_eq_iff (K K' : Matrix (Fin 3) (Fin 3) ℝ) (hK : K.det ≠ 0) :
    K'.adjugate = K.adjugate ↔ K' = K ∨ K' = -K := by
  sorry

/-- Vacuity: `K = Id` has `det K ≠ 0`. -/
example : (1 : Matrix (Fin 3) (Fin 3) ℝ).det ≠ 0 := by simp

end KS.Challenge
