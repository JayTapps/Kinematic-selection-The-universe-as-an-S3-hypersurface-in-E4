import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Cor92`: MA Corollary 9.2, the realizability operator as half the chiral difference

Canon, MA §9, Corollary 9.2: "On `𝒰`, take `K = K̃`. Then `𝒢 = 0` identically (Theorem A(2)), so
`F_{A^±} = ± F(g)`, `F(g) = (1/2)(F_{A^+} - F_{A^-})`. The realizability operator is half the difference
of the two chiral curvatures, which are equal and opposite."

In `𝔰𝔲(2)` 3-vector labels (`su2Label`, matching `test_343` P4's re-posed label check): when the Gauss
residual vanishes (`gaussResidual R2 K a b = 0`), the two chiral curvature labels `su2Label F_+` and
`su2Label F_-` are equal and opposite (`∓(1/2) 𝒞_{ab}`), and their difference recovers the Codazzi
residual `𝒞_{ab}`. Orientation (see `su2Label`): `projPlus` here is MA's `A^-` and `projMinus` is MA's `A^+`,
with labels carrying a factor `1/2`, so MA's `F_{A^∓} = ∓F(g)` reads `su2Label F_+ = -(1/2) 𝒞` and
`su2Label F_- = +(1/2) 𝒞`.

Plan for the prover: apply Theorem 9.1(2) with `gaussResidual R2 K a b = 0`, so
`curv2Form Ω dΩ a b = so4Block 0 𝒞`; direct evaluation of `su2Label (projPlus (so4Block 0 𝒞))`
and `su2Label (projMinus (so4Block 0 𝒞))` gives `-(1/2) • 𝒞` and `+(1/2) • 𝒞`.
-/

namespace KS.Challenge

open KS.Defs

/-- Corollary 9.2: whenever the Gauss residual vanishes (`𝒢 = 0`, as holds identically for `K = K̃` on `𝒰`),
the `𝔰𝔲(2)`-labels of `F_{A^+}` and `F_{A^-}` are equal and opposite, and `𝒞 = label(F_{A^-}) - label(F_{A^+})`. -/
theorem ma_cor92_equal_and_opposite
    (ω : Fin 3 → Mat3) (dω : Fin 3 → Fin 3 → Mat3) (K : Mat3) (dK : Fin 3 → Fin 3 → Vec3)
    (hω : ∀ a, (ω a).transpose = -ω a) (hdω : ∀ a b, (dω a b).transpose = -dω a b)
    (a b : Fin 3)
    (hGauss : gaussResidual (fun u v => dω u v + (ω u * ω v - ω v * ω u)) K a b = 0) :
    let dΩ : Fin 3 → Fin 3 → Mat4 := fun u v => so4Block (dω u v) (dK u v)
    let Fp := curv2Form (chiralAPlus ω K) (fun u v => projPlus (dΩ u v)) a b
    let Fm := curv2Form (chiralAMinus ω K) (fun u v => projMinus (dΩ u v)) a b
    let C := codazziResidual ω dK K a b
    su2Label Fp = -(1 / 2 : ℝ) • C ∧
    su2Label Fm = (1 / 2 : ℝ) • C ∧
    su2Label Fp = -su2Label Fm ∧
    C = su2Label Fm - su2Label Fp := by
  sorry

/-- Vacuity: flat data `ω = 0, dω = 0, K = 0` has `gaussResidual = 0`. -/
example : gaussResidual (fun _ _ => (0 : Mat3)) (0 : Mat3) 0 1 = 0 := by
  ext i j; simp [gaussResidual, outer3]

end KS.Challenge
