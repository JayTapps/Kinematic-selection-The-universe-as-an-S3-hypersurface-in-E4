import Mathlib.Algebra.Lie.Classical
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.NumberTheory.LSeries.RiemannZeta
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Proved `T2-ZetaTT0`: `ζ_TT(0) = 10 = dim SO(4, 1)` (`KS.Constants.ZetaTT`)

Targets: `Challenge/ZetaTTZero.lean` (G-44, Backlog Item 1).
-/

namespace KS.Challenge

/-- Analytic continuation value `ζ(0) = -1/2`. -/
theorem ks_riemannZeta_zero : riemannZeta 0 = (-1 / 2 : ℂ) :=
  riemannZeta_zero

/-- Trivial zero `ζ(-2) = 0`. -/
theorem ks_riemannZeta_neg_two : riemannZeta (-2) = (0 : ℂ) := by
  have h := riemannZeta_neg_two_mul_nat_add_one 0
  simpa using h

/-- Canon M4 Theorem 3.1: the regularised TT mode count `∑_{n ≥ 3} 2(n² - 4)` evaluated via
`ζ(-2)` and `ζ(0)` equals `10` in `ℂ`. -/
theorem ks_zeta_TT_zero :
    2 * (riemannZeta (-2) - ((1 : ℂ) ^ 2 + (2 : ℂ) ^ 2)) -
      8 * (riemannZeta 0 - ((1 : ℂ) + (1 : ℂ))) = (10 : ℂ) := by
  rw [ks_riemannZeta_neg_two, ks_riemannZeta_zero]
  norm_num

/-- Real-part form of `ζ_TT(0) = 10`. -/
theorem ks_zeta_TT_zero_re :
    2 * ((riemannZeta (-2)).re - 5) - 8 * ((riemannZeta 0).re - 2) = (10 : ℝ) := by
  rw [ks_riemannZeta_neg_two, ks_riemannZeta_zero]
  norm_num

private abbrev so41Sign : Fin 4 ⊕ Fin 1 → ℝ :=
  Sum.elim (fun _ => 1) (fun _ => -1)

private lemma mem_so41_iff (A : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ) :
    A ∈ LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ ↔
      ∀ x y, A y x * so41Sign y = -(so41Sign x * A x y) := by
  rw [LieAlgebra.Orthogonal.so', mem_skewAdjointMatricesLieSubalgebra,
    mem_skewAdjointMatricesSubmodule]
  change A.transpose * Matrix.diagonal so41Sign = Matrix.diagonal so41Sign * (-A) ↔ _
  constructor
  · intro h x y
    have hxy : (A.transpose * Matrix.diagonal so41Sign) x y =
        (Matrix.diagonal so41Sign * (-A)) x y := congrFun (congrFun h x) y
    simp only [Matrix.mul_diagonal, Matrix.diagonal_mul, Matrix.transpose_apply,
      Matrix.neg_apply, mul_neg] at hxy
    exact hxy
  · intro h
    apply Matrix.ext
    intro x y
    simp only [Matrix.mul_diagonal, Matrix.diagonal_mul, Matrix.transpose_apply,
      Matrix.neg_apply, mul_neg]
    exact h x y

private def so41Build (v : Fin 10 → ℝ) : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ :=
  Matrix.of fun x y =>
    match x, y with
    | Sum.inl i, Sum.inl j =>
      if i = 0 ∧ j = 1 then v 0
      else if i = 0 ∧ j = 2 then v 1
      else if i = 0 ∧ j = 3 then v 2
      else if i = 1 ∧ j = 2 then v 3
      else if i = 1 ∧ j = 3 then v 4
      else if i = 2 ∧ j = 3 then v 5
      else if i = 1 ∧ j = 0 then -v 0
      else if i = 2 ∧ j = 0 then -v 1
      else if i = 3 ∧ j = 0 then -v 2
      else if i = 2 ∧ j = 1 then -v 3
      else if i = 3 ∧ j = 1 then -v 4
      else if i = 3 ∧ j = 2 then -v 5
      else 0
    | Sum.inl i, Sum.inr _ =>
      if i = 0 then v 6
      else if i = 1 then v 7
      else if i = 2 then v 8
      else v 9
    | Sum.inr _, Sum.inl j =>
      if j = 0 then v 6
      else if j = 1 then v 7
      else if j = 2 then v 8
      else v 9
    | Sum.inr _, Sum.inr _ => 0

private lemma so41Build_mem (v : Fin 10 → ℝ) :
    so41Build v ∈ LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ := by
  rw [mem_so41_iff]
  intro x y
  rcases x with x | x <;> rcases y with y | y <;>
    fin_cases x <;> fin_cases y <;>
    simp [so41Build, so41Sign]

private def so41Coord (A : LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ) (k : Fin 10) : ℝ :=
  if k = 0 then A.1 (Sum.inl 0) (Sum.inl 1)
  else if k = 1 then A.1 (Sum.inl 0) (Sum.inl 2)
  else if k = 2 then A.1 (Sum.inl 0) (Sum.inl 3)
  else if k = 3 then A.1 (Sum.inl 1) (Sum.inl 2)
  else if k = 4 then A.1 (Sum.inl 1) (Sum.inl 3)
  else if k = 5 then A.1 (Sum.inl 2) (Sum.inl 3)
  else if k = 6 then A.1 (Sum.inl 0) (Sum.inr 0)
  else if k = 7 then A.1 (Sum.inl 1) (Sum.inr 0)
  else if k = 8 then A.1 (Sum.inl 2) (Sum.inr 0)
  else A.1 (Sum.inl 3) (Sum.inr 0)

private def so41Equiv : (LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ) ≃ₗ[ℝ] (Fin 10 → ℝ) where
  toFun := so41Coord
  map_add' A B := by
    ext k; fin_cases k <;> simp [so41Coord]
  map_smul' c A := by
    ext k; fin_cases k <;> simp [so41Coord]
  invFun v := ⟨so41Build v, so41Build_mem v⟩
  left_inv A := by
    apply Subtype.ext
    apply Matrix.ext
    intro x y
    have hxy := (mem_so41_iff A.1).mp A.2 x y
    rcases x with x | x <;> rcases y with y | y <;>
      fin_cases x <;> fin_cases y <;>
      simp [so41Build, so41Coord, so41Sign] at hxy ⊢ <;>
      linarith
  right_inv v := by
    ext k; fin_cases k <;> simp [so41Coord, so41Build]

/-- Canon M4 Theorem 3.1: the indefinite orthogonal Lie algebra `𝔰𝔬(4, 1)` (`so' (Fin 4) (Fin 1) ℝ`)
has real dimension `10`, matching `ζ_TT(0) = 10`. -/
theorem ks_dim_so41 :
    Module.finrank ℝ (LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ) = 10 := by
  rw [so41Equiv.finrank_eq, Module.finrank_pi, Fintype.card_fin]

end KS.Challenge
