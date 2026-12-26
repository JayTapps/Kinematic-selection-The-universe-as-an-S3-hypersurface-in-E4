import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.NormNum

/-!
# Challenge `T2-MB-Ex49`: MB Example 4.9 (`Sol`: `det 𝕄 = 1` and Codazzi norm `16`)

Canon, MB §4.3, Example 4.9: "On `Sol`, Milnor `(1, -1, 0)`, `Ric = diag(0, 0, -2)`,
`𝕄 = diag(-1, -1, 1)`, `det 𝕄 = 1`, `K̃ = diag(-1, -1, 1)` in the left-invariant orthonormal
frame. The Gauss equation holds; Codazzi fails. The invariant norm is `|Cod K̃|_g² = 16`, and
in a left-invariant orthonormal frame every nonzero component has modulus `2`."
-/

namespace KS.Challenge

open KS.Defs

/-- Example 4.9 (`Sol`, Milnor `(1, -1, 0)`): `𝕄 = diag(-1, -1, 1)`, `det 𝕄 = 1`,
`K̃ = diag(-1, -1, 1)`, invariant Codazzi norm squared `|Cod K̃|² = 16`, and every nonzero
orthonormal component has modulus `2`. -/
theorem mb_example49_sol :
    let lam : Fin 3 → ℝ := ![1, -1, 0]
    let M := milnorM lam
    let K := kTildeMB M
    milnorRic lam = Matrix.diagonal ![0, 0, -2] ∧
    M = Matrix.diagonal ![-1, -1, 1] ∧
    M.det = 1 ∧
    K = Matrix.diagonal ![-1, -1, 1] ∧
    milnorCodNormSq lam K = 16 ∧
    (∀ i j k : Fin 3, milnorCod lam K i j k = 0 ∨ |milnorCod lam K i j k| = 2) := by
  sorry

/-- Vacuity: `Sol`'s Milnor frame constants `(1, -1, 0)` are concrete reals with nonzero entries. -/
example : (![1, -1, 0] : Fin 3 → ℝ) 0 = 1 ∧ (![1, -1, 0] : Fin 3 → ℝ) 1 = -1 := by
  simp

end KS.Challenge
