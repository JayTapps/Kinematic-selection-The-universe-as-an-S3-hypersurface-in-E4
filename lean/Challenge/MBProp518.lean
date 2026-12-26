import KS.Defs.MB
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NormNum

/-!
# Challenge `T1-MB-Prop518`: MB Proposition 5.18, `J`'s integrand and Myers's density

Canon, MB §5.7, Proposition 5.18: "On every `g ∈ 𝒰`, realizable or not,
`√(det 𝕄) dV_g = √(det(-G_{ab})) d³x`, a density of the Einstein tensor alone. With
`𝒥(K) = (1/3)(3 tr K tr K² - 2 tr K³ - (tr K)³) = -2 det K`, the cubic of Myers's boundary term
for Gauss–Bonnet gravity (Myers 1987), `𝒥(K̃) - 2 G_{ab} K̃^{ab} = 4 √(det 𝕄)`."

Pointwise algebraic form:
1. Density identity: for invertible `g` (`g.det ≠ 0`) and `𝕄 = -g⁻¹ * G`,
   `𝕄.det * g.det = (-G).det`.
2. Newton power-sum identity: `myersCubic K = -2 * K.det` for every `3×3` real matrix `K`.
3. Myers's density identity: on `0 < M.det`, in an orthonormal frame (`G = -M`),
   `myersDensity (-M) (kTildeMB M) = 4 * Real.sqrt M.det`.
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 5.18(1): `det(𝕄) det(g) = det(-G)` where `𝕄 = -g⁻¹ G`. -/
theorem mb_prop518_einstein_density (g G : MBMat3) (hg : g.det ≠ 0) :
    (-(g⁻¹ * G)).det * g.det = (-G).det := by
  sorry

/-- Proposition 5.18(2): Newton's cubic identity `𝒥(K) = -2 det K` for every `3×3` matrix `K`. -/
theorem mb_prop518_myers_cubic_eq (K : MBMat3) :
    myersCubic K = -2 * K.det := by
  sorry

/-- Proposition 5.18(3): on `det 𝕄 > 0`, `Q(-𝕄, K̃) = 𝒥(K̃) - 2 tr((-𝕄) K̃) = 4 √(det 𝕄)`. -/
theorem mb_prop518_myers_density_eq (M : MBMat3) (hdet : 0 < M.det) :
    myersDensity (-M) (kTildeMB M) = 4 * Real.sqrt M.det := by
  sorry

/-- Vacuity: `M = diag(2, 3, 5)` satisfies `0 < M.det`, and `g = 1` satisfies `g.det ≠ 0`. -/
example : (1 : MBMat3).det ≠ 0 ∧ 0 < (Matrix.diagonal ![2, 3, 5] : MBMat3).det := by
  refine ⟨by simp, ?_⟩
  norm_num [Matrix.det_diagonal, Fin.prod_univ_three]

end KS.Challenge
