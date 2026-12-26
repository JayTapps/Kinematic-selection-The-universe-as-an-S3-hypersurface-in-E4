import KS.Defs.MB
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Mutants for `T1-MB-Prop515` (MB Proposition 5.15, double eigenvalue of `L`)

Verifies sharpness of Proposition 5.15:
1. Dropping the double-eigenvalue hypothesis (`L = diag(1, 2, 3)` has three distinct eigenvalues):
   `S(L) ≠ ψ L - (1/2) ψ² I` for every `ψ ∈ ℝ`.
2. Perturbing the constant `1/2` to `1`: `S(I) = (1/2) I ≠ I - I = 0`.
-/

namespace KS.Mutants.MBProp515

open KS.Defs

/-- Mutant (drop double-eigenvalue hypothesis): for `L = diag(1, 2, 3)`, no scalar `ψ` satisfies
`S(L) = ψ L - (1/2) ψ² I`. -/
theorem mutant_distinct_eigenvalues_fail :
    ∀ ψ : ℝ,
      symMatS (Matrix.diagonal ![(1 : ℝ), 2, 3]) ≠
        ψ • Matrix.diagonal ![(1 : ℝ), 2, 3] - ((1 / 2 : ℝ) * ψ ^ 2) • (1 : MBMat3) := by
  have hS : symMatS (Matrix.diagonal ![(1 : ℝ), 2, 3]) =
      Matrix.diagonal ![(-1 / 2 : ℝ), 5 / 2, 7 / 2] := by
    unfold symMatS sigma2
    rw [diag_adjugate_fin3]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.trace, Matrix.diag, Fin.sum_univ_three] <;> norm_num
  intro ψ heq
  rw [hS] at heq
  have e0 := congrArg (fun M : MBMat3 => M 0 0) heq
  have e1 := congrArg (fun M : MBMat3 => M 1 1) heq
  have e2 := congrArg (fun M : MBMat3 => M 2 2) heq
  simp at e0 e1 e2
  linarith

/-- Mutant (perturbed coefficient `1/2 → 1`): on `L = I`, `S(I) 0 0 = 1/2 ≠ 0`. -/
theorem mutant_perturbed_half_fails :
    symMatS (1 : MBMat3) 0 0 ≠ (1 : ℝ) * (1 : MBMat3) 0 0 - (1 : ℝ) ^ 2 * (1 : MBMat3) 0 0 := by
  have hadj : (1 : MBMat3).adjugate = 1 := Matrix.adjugate_one
  simp [symMatS, sigma2, hadj, Matrix.trace, Matrix.diag]
  norm_num

end KS.Mutants.MBProp515
