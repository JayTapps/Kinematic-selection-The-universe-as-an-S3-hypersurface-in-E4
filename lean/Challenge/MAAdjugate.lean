import Mathlib

/-!
# Challenge `T0-MA-2.3`: MA (2.3)

Canon, MA §2.4, (2.3): "For a 3×3 symmetric K: det adj K = (det K)², adj adj K = (det K) K."
Both identities hold for every 3×3 matrix, so the challenge states them without symmetry.

Plan for the prover: `Matrix.det_adjugate` gives `det (adjugate A) = det A ^ (Fintype.card n - 1)` and
`Matrix.adjugate_adjugate` gives `adjugate (adjugate A) = det A ^ (Fintype.card n - 2) • A` when
`Fintype.card n ≠ 1`. Specialise to `Fin 3` with `Fintype.card_fin` and finish with `simp` or `norm_num`.
-/

namespace KS.Challenge

/-- MA (2.3), first identity: `det (adj K) = (det K)²`. -/
theorem ma_det_adjugate (K : Matrix (Fin 3) (Fin 3) ℝ) :
    K.adjugate.det = K.det ^ 2 := by
  sorry

/-- MA (2.3), second identity: `adj (adj K) = (det K) • K`. -/
theorem ma_adjugate_adjugate (K : Matrix (Fin 3) (Fin 3) ℝ) :
    K.adjugate.adjugate = K.det • K := by
  sorry

end KS.Challenge
