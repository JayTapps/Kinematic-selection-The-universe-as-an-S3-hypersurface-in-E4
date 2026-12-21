import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Prop93`: MA Proposition 9.3, reversing the normal swaps the chiral halves

Canon, MA §9, Proposition 9.3: "Under `N ↦ -N`, `K ↦ -K` and `Ω ↦ R Ω R` with
`R = diag(1, 1, 1, -1)`, which exchanges `A^+` and `A^-`. On `𝒰` this is the branch involution
`K̃ ↦ -K̃` of Theorem A(3)."

Plan for the prover:
- Direct `4×4` matrix algebra (`ext i j; fin_cases i <;> fin_cases j <;> simp [...] <;> ring`):
  1. `normalFlipR * adaptedOmega ω K a * normalFlipR = adaptedOmega ω (-K) a`;
  2. `normalFlipR * hodge4 M * normalFlipR = -hodge4 (normalFlipR * M * normalFlipR)` (since `det R = -1`);
  3. Consequently `normalFlipR * chiralAPlus ω K a * normalFlipR = chiralAMinus ω (-K) a` and
     `su2Label (chiralAPlus ω (-K) a) = su2Label (chiralAMinus ω K a)` (the two halves exchange).
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 9.3: conjugating `Ω(ω, K)` by `R = diag(1, 1, 1, -1)` negates `K` and swaps
the self-dual and anti-self-dual halves `A^+ ↔ A^-` (`test_343` P5). -/
theorem ma_prop93_normal_flip_swaps_chiral (ω : Fin 3 → Mat3) (K : Mat3) (a : Fin 3) :
    normalFlipR * adaptedOmega ω K a * normalFlipR = adaptedOmega ω (-K) a ∧
    normalFlipR * chiralAPlus ω K a * normalFlipR = chiralAMinus ω (-K) a ∧
    normalFlipR * chiralAMinus ω K a * normalFlipR = chiralAPlus ω (-K) a ∧
    su2Label (chiralAPlus ω (-K) a) = su2Label (chiralAMinus ω K a) ∧
    su2Label (chiralAMinus ω (-K) a) = su2Label (chiralAPlus ω K a) := by
  sorry

/-- Vacuity: `normalFlipR` has determinant `-1`. -/
example : normalFlipR.det = -1 := by
  norm_num [normalFlipR, Matrix.det_diagonal, Fin.prod_univ_four]

end KS.Challenge
