import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.Data.Real.Basic

/-!
# Proved MA (2.3): Adjugate Identities for `3×3` Real Matrices (`KS.MA.Adjugate`)

Targets: `Challenge/MAAdjugate.lean` (`T0-MA-2.3`: `ma_det_adjugate`, `ma_adjugate_adjugate`).
-/

namespace KS.Challenge

/-- MA (2.3), first identity: `det (adj K) = (det K)²`. -/
theorem ma_det_adjugate (K : Matrix (Fin 3) (Fin 3) ℝ) :
    K.adjugate.det = K.det ^ 2 := by
  rw [Matrix.det_adjugate, Fintype.card_fin]

/-- MA (2.3), second identity: `adj (adj K) = (det K) • K`. -/
theorem ma_adjugate_adjugate (K : Matrix (Fin 3) (Fin 3) ℝ) :
    K.adjugate.adjugate = K.det • K := by
  rw [Matrix.adjugate_adjugate K (by simp), Fintype.card_fin]
  simp

end KS.Challenge
