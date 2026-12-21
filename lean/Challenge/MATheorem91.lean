import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Thm91`: MA Theorem 9.1, Gauss and Codazzi as chiral flatness

Canon, MA §9, Theorem 9.1: "`[A^+, A^-] = 0`, and the curvatures of the two halves are
`F_{A^±} = 𝒢 ± 𝒞`, where `𝒢` is the `𝔰𝔲(2)`-dual of the Gauss residual `R_{ij} - K^i ∧ K^j`, and
`𝒞 = d_Γ K`, the dual of the Codazzi residual. So `(g, K)` satisfies the Gauss and Codazzi equations
iff both chiral connections are flat."

Pointwise adapted-frame formulation (matching `MA §9` and `test_343` P1–P2):
1. Self-dual and anti-self-dual projections `P_±` on `𝔰𝔬(4)` are commuting Lie-algebra projections:
   `[P_+(X), P_-(Y)] = 0`, `P_±([X, Y]) = [P_±(X), P_±(Y)]` for all `X, Y ∈ 𝔰𝔬(4)`.
2. For an adapted connection `Ω_a = so4Block (ω_a) (K_{·,a})` with exterior derivative
   `dΩ_{ab} = so4Block (dω_{ab}) (dK_{ab})`:
   - `F_Ω(a, b) = so4Block (gaussResidual R2 K a b) (codazziResidual ω dK K a b)` where
     `R2 a b = dω a b + ω a * ω b - ω b * ω a`;
   - `F_{A^±}(a, b) = P_±(F_Ω(a, b))`, with `𝔰𝔲(2)`-labels `(1/2)(𝒢_{ab} ∓ 𝒞_{ab})`;
   - `F_{A^+} = 0 ∧ F_{A^-} = 0` iff `gaussResidual R2 K = 0 ∧ codazziResidual ω dK K = 0`.

Plan for the prover:
- (1) `fin_cases` on `Fin 4` + `simp [isSO4, hodge4, projPlus, projMinus, comm4, leviCivita4]` + `ring`
  on the 6 independent skew entries of `X, Y ∈ 𝔰𝔬(4)`.
- (2) Block multiplication of `so4Block (ω a) k_a` with `so4Block (ω b) k_b` immediately splits
  `comm4 (Ω a) (Ω b)` into tangential block `[ω_a, ω_b] - (k_a ⊗ k_b - k_b ⊗ k_a)` and normal block
  `ω_a k_b - ω_b k_a`; then apply `P_±` using (1) and `projPlus + projMinus = id`.
-/

namespace KS.Challenge

open KS.Defs

/-- Theorem 9.1(1): `𝔰𝔲(2)_+` and `𝔰𝔲(2)_-` commute inside `𝔰𝔬(4)`, and `P_±` are Lie-algebra
projections (`test_343` P1). -/
theorem ma_theorem91_chiral_ideals (X Y : Mat4) (hX : isSO4 X) (hY : isSO4 Y) :
    comm4 (projPlus X) (projMinus Y) = 0 ∧
    projPlus (comm4 X Y) = comm4 (projPlus X) (projPlus Y) ∧
    projMinus (comm4 X Y) = comm4 (projMinus X) (projMinus Y) := by
  sorry

/-- Theorem 9.1(2): the adapted `𝔰𝔬(4)` curvature splits into tangential Gauss residual and normal
Codazzi residual, its chiral projections equal `F_{A^±}`, and `F_{A^+} = F_{A^-} = 0` iff Gauss and
Codazzi both vanish (`test_343` P2). -/
theorem ma_theorem91_chiral_flatness
    (ω : Fin 3 → Mat3) (dω : Fin 3 → Fin 3 → Mat3) (K : Mat3) (dK : Fin 3 → Fin 3 → Vec3)
    (hω : ∀ a, (ω a).transpose = -ω a) (hdω : ∀ a b, (dω a b).transpose = -dω a b)
    (a b : Fin 3) :
    let Ω := adaptedOmega ω K
    let dΩ : Fin 3 → Fin 3 → Mat4 := fun u v => so4Block (dω u v) (dK u v)
    let R2 : Fin 3 → Fin 3 → Mat3 := fun u v => dω u v + (ω u * ω v - ω v * ω u)
    let Fp := curv2Form (chiralAPlus ω K) (fun u v => projPlus (dΩ u v)) a b
    let Fm := curv2Form (chiralAMinus ω K) (fun u v => projMinus (dΩ u v)) a b
    curv2Form Ω dΩ a b = so4Block (gaussResidual R2 K a b) (codazziResidual ω dK K a b) ∧
    Fp = projPlus (curv2Form Ω dΩ a b) ∧
    Fm = projMinus (curv2Form Ω dΩ a b) ∧
    ((Fp = 0 ∧ Fm = 0) ↔
      (gaussResidual R2 K a b = 0 ∧ codazziResidual ω dK K a b = 0)) := by
  sorry

/-- Vacuity: `0 : Mat4` lies in `𝔰𝔬(4)`. -/
example : isSO4 (0 : Mat4) := by simp [isSO4]

end KS.Challenge
