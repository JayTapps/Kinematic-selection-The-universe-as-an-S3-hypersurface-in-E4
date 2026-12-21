import Mathlib
import KS.Defs.MA

/-!
# Challenge `T1-MA-Prop8.1`: MA Proposition 8.1, the two polynomial forms `𝒯`, `ℛ`, and dual tensor `W`

Canon, MA §8.1, Proposition 8.1: "For every metric `g` put
`𝒯(g) = 2 (det 𝕄) Cod(ℙ) - d(det 𝕄) ∧ ℙ`,
`ℛ(g)_{ab}^d = (1/2)(∂_a det 𝕄 · δ_b^d - ∂_b det 𝕄 · δ_a^d) - ((∇_a 𝕄) ℙ)^d_b + ((∇_b 𝕄) ℙ)^d_a`.
1. On `{det 𝕄 > 0}`, `𝒯 = 2 (det 𝕄)^{3/2} F`.
2. On `{det 𝕄 > 0}`, `ℛ_{ab}^d = √(det 𝕄) F_{ab}^c 𝕄_c^d`.
3. So on `{det 𝕄 > 0}`, `𝒯 = 0` iff `ℛ = 0` iff `F = 0`, on both branches.
5. For every metric, the nine components of `ℛ` satisfy the three linear identities `ℛ_{ab}^b = 0`,
   which are the contracted Bianchi identity, and the cyclic identity `∑_{cyc(a,b,c)} ℛ_{ab}^d ℙ_{dc} = 0`.
Dualisation: `W^{cd} = (1/2) ε^{cab} ℛ_{ab}^d` is symmetric iff `ℛ_{ab}^b = 0`, and `tr(W ℙ) = 0`."

Note: Part (4) (vanishing everywhere on a realizable metric, degenerate locus included) follows pointwise
from (3) on `{det 𝕄 > 0}` and Proposition 8.2(1)–(2) on `{det 𝕄 = 0}`.

Plan for the prover:
- (1)–(2) On `det M > 0` with `M` symmetric and `dM a` symmetric: `ℙ = √(det M) • K̃` (by `M.adjugate =
  M.det • M⁻¹`), `dDetM M dM a = (M.adjugate * dM a).trace = 2 √(det M) ∂_a √(det M)`. Expand
  `polyT`, `polyR`, `codKTilde` using `Matrix.mul_adjugate`, `Real.sq_sqrt`, and `dAdjPoly`/`dAdjInv`.
- (3) Immediate from (1)–(2) since `det M > 0` makes `2 (det M)^{3/2} ≠ 0`, `√(det M) ≠ 0`, and `M` invertible.
- (5) Trace `∑ b, polyR M dM a b b`:
  `∑_b (1/2)(∂_a det M · 1 - ∂_b det M · δ_{ab}) = ∂_a det M`, cancelling `-(dM a * ℙ).trace = -∂_a det M`,
  leaving `∑_b (dM b * ℙ)_{ba} = ∑_c (div M)_c ℙ_{ca} = 0` by `divFreeM dM`!
  The cyclic identity `∑_cyc ℛ_{ab}^d ℙ_{dc} = 0` is a pure polynomial identity in `(M, dM)` (`fin_cases`, `ring`).
- Dual `W`: `W c d - W d c` equals `± ∑_b ℛ_{eb}^b` (hence `Wᵀ = W` under `divFreeM dM`), and
  `6 * (dualW M dM * polyP M).trace` equals the cyclic sum, hence `0`.
-/

namespace KS.Challenge

open KS.Defs

/-- Proposition 8.1(1): on `{det 𝕄 > 0}`, `𝒯 = 2 (det 𝕄)^{3/2} F`. -/
theorem ma_prop81_polyT_eq (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdet : 0 < M.det)
    (a b c : Fin 3) :
    polyT M dM a b c = 2 * (M.det * Real.sqrt M.det) * codKTilde M dM a b c := by
  sorry

/-- Proposition 8.1(2): on `{det 𝕄 > 0}`, `ℛ_{ab}^d = √(det 𝕄) ∑_c F_{ab}^c 𝕄_c^d`. -/
theorem ma_prop81_polyR_eq (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdet : 0 < M.det)
    (a b d : Fin 3) :
    polyR M dM a b d = Real.sqrt M.det * ∑ c : Fin 3, codKTilde M dM a b c * M c d := by
  sorry

/-- Proposition 8.1(3): on `{det 𝕄 > 0}`, `𝒯 = 0 ↔ ℛ = 0 ↔ F = 0`. -/
theorem ma_prop81_equiv_on_U (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdet : 0 < M.det) :
    (polyT M dM = 0 ↔ codKTilde M dM = 0) ∧ (polyR M dM = 0 ↔ codKTilde M dM = 0) := by
  sorry

/-- Proposition 8.1(5a): under contracted Bianchi (`div 𝕄 = 0`), `∑_b ℛ_{ab}^b = 0`. -/
theorem ma_prop81_trace_zero (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdiv : divFreeM dM)
    (a : Fin 3) :
    ∑ b : Fin 3, polyR M dM a b b = 0 := by
  sorry

/-- Proposition 8.1(5b): the cyclic identity `∑_{cyc(a,b,c)} ∑_d ℛ_{ab}^d ℙ_{dc} = 0` holds identically. -/
theorem ma_prop81_cyclic_identity (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a)
    (a b c : Fin 3) :
    (∑ d : Fin 3, polyR M dM a b d * polyP M d c) +
    (∑ d : Fin 3, polyR M dM b c d * polyP M d a) +
    (∑ d : Fin 3, polyR M dM c a d * polyP M d b) = 0 := by
  sorry

/-- MA §8.1 (dualisation after Prop 8.1): under contracted Bianchi (`div 𝕄 = 0`),
`W` is symmetric (`Wᵀ = W`) and satisfies the scalar identity `tr(W ℙ) = 0`. -/
theorem ma_prop81_dualW (M : Mat3) (dM : JetM)
    (hMs : M.transpose = M) (hdMs : ∀ a, (dM a).transpose = dM a) (hdiv : divFreeM dM) :
    (dualW M dM).transpose = dualW M dM ∧ (dualW M dM * polyP M).trace = 0 := by
  sorry

/-- Vacuity: `M = I, dM = 0` satisfies symmetry, `det M > 0`, and `divFreeM`. -/
example : (1 : Mat3).transpose = 1 ∧ 0 < (1 : Mat3).det ∧ divFreeM (0 : JetM) := by
  refine ⟨Matrix.transpose_one, by simp, fun b => by simp⟩

end KS.Challenge
