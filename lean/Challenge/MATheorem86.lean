import Mathlib
import KS.Defs.MA

/-!
# Challenge `T3-MA-Thm86`: MA Theorem 8.6, Rivertz's equalities span `W`

Canon, MA §8.4, Theorem 8.6: "At a point, in an orthonormal frame, the six components of `W` and
Rivertz's six polynomials span the same six-dimensional space of polynomials in the 3-jet of the metric.
Each `r_a` is a constant linear combination of the `W^{cd}`, and each `W^{cd}` of the `r_a`."

Following MA §8.4's exact proof (`test_640` P2–P3):
1. The six upper-triangular components `W^{cd}` (`c ≤ d`) span a 6-dimensional subspace of functions
   `CurvJet3 → ℝ`.
2. Both `r₁` and `r₂` (`rivertzR1`, `rivertzR2`) lie in `span {W^{cd}}` (with exact rational coefficients).
3. The images of `r₁` and `r₂` under the six frame relabellings `σ ∈ Equiv.Perm (Fin 3)` span the exact
   same 6-dimensional subspace as `{W^{cd}}`.

Plan for the prover:
- Express `jetW J c d` and `rivertzR1 J`, `rivertzR2 J` in the 6 independent components of `R` and 15
  independent components of `S` (after eliminating 3 via `S_bianchi2`).
- Exhibit the explicit constant linear combinations for `r₁` and `r₂` in terms of `W^{cd}` (matching
  `test_640` P2, closed by `ring` after substituting `S_bianchi2`), and use equivariance of `span W`
  under `relabelJet σ` to show `span(relabellings of r₁, r₂) ≤ span(W)`.
- Evaluate at 6 concrete `CurvJet3` points to prove linear independence of the 6 `W^{cd}` and of 6
  relabellings of `r₁, r₂`, closing equality of the 6-dimensional spans by `Submodule.eq_of_le_of_finrank_eq`.
-/

namespace KS.Challenge

open KS.Defs

noncomputable section

/-- Subspace of `CurvJet3 → ℝ` spanned by the six symmetric components `W^{cd}` (`c ≤ d`). -/
def spanW : Submodule ℝ (CurvJet3 → ℝ) :=
  Submodule.span ℝ { f : CurvJet3 → ℝ | ∃ c d : Fin 3, f = fun J => jetW J c d }

/-- Subspace of `CurvJet3 → ℝ` spanned by the frame relabellings of Rivertz's `r₁` and `r₂`
(which generate Rivertz's six-dimensional space, MA §8.4). -/
def spanRivertz : Submodule ℝ (CurvJet3 → ℝ) :=
  Submodule.span ℝ
    ({ f : CurvJet3 → ℝ | ∃ σ : Equiv.Perm (Fin 3), f = fun J => rivertzR1 (relabelJet σ J) } ∪
     { f : CurvJet3 → ℝ | ∃ σ : Equiv.Perm (Fin 3), f = fun J => rivertzR2 (relabelJet σ J) })

/-- Theorem 8.6: on the space of algebraic curvature 3-jets (`CurvJet3`), the six components of `W`
and the frame relabellings of Rivertz's polynomials `r₁, r₂` span the exact same 6-dimensional space. -/
theorem ma_theorem86_rivertz_span_W :
    spanRivertz = spanW ∧ Module.finrank ℝ spanW = 6 := by
  sorry

/-- Vacuity: `CurvJet3` is inhabited (the flat jet `R = 0, S = 0`). -/
example : Nonempty CurvJet3 :=
  ⟨{ R := fun _ _ _ _ => 0
     S := fun _ _ _ _ _ => 0
     R_skew1 := fun _ _ _ _ => by simp
     R_skew2 := fun _ _ _ _ => by simp
     R_pair := fun _ _ _ _ => rfl
     S_skew1 := fun _ _ _ _ _ => by simp
     S_skew2 := fun _ _ _ _ _ => by simp
     S_pair := fun _ _ _ _ _ => rfl
     S_bianchi2 := fun _ _ _ _ _ => by simp }⟩

end

end KS.Challenge
