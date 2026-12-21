import Mathlib

/-!
# Challenge `T1-MA-ThmA1`: MA Theorem A(1), the gate

Canon, MA §3, Theorem A(1): "If g is realizable then det 𝕄 = (det K)² ≥ 0 everywhere. For constant curvature κ,
𝕄 = κ Id and det 𝕄 = κ³, so a hyperbolic metric admits no realization on any open set."

Pointwise form: the Gauss equation is `𝕄 = adj K` ((2.2)), so the gate is `det (adj K) ≥ 0` for every `K`, and
`κ • 1` with `κ < 0` is the adjugate of no `K`.

Plan for the prover: (2.3) (`Matrix.det_adjugate` on `Fin 3`) gives `det (adj K) = (det K)^2`, then `sq_nonneg`.
`Matrix.det_smul` and `Matrix.det_one` give `det (κ • 1) = κ ^ 3`, which is negative for `κ < 0`, against the gate.
-/

namespace KS.Challenge

/-- Theorem A(1): the gate, `det (adj K) ≥ 0`. -/
theorem ma_gate (K : Matrix (Fin 3) (Fin 3) ℝ) : 0 ≤ K.adjugate.det := by
  sorry

/-- Theorem A(1): constant curvature `κ` has `det (κ • Id) = κ³`. -/
theorem ma_det_smul_one (κ : ℝ) : (κ • (1 : Matrix (Fin 3) (Fin 3) ℝ)).det = κ ^ 3 := by
  sorry

/-- Theorem A(1): a hyperbolic `𝕄 = κ • Id`, `κ < 0`, is the adjugate of no `K`. -/
theorem ma_hyperbolic_fails_gate (κ : ℝ) (hκ : κ < 0) :
    ¬ ∃ K : Matrix (Fin 3) (Fin 3) ℝ, K.adjugate = κ • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
  sorry

/-- Vacuity: `κ = -1` is hyperbolic. -/
example : (-1 : ℝ) < 0 := by norm_num

end KS.Challenge
