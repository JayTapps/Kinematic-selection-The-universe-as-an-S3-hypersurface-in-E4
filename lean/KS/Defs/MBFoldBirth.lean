import KS.Defs.MB
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.NormNum

/-!
# KS Definitions for MB Theorem 6.4 — Fold-Birth Limit Functions (`KS.Defs.MBFoldBirth`)

Inverse-trigonometric definitions (`arctan`, `arcsin`) needed exclusively by the Tier-3 fold-birth
limit challenge `Challenge/MBTheorem64.lean` (MB v5.2 §6.2, Theorem 6.4). Kept separate from
`KS.Defs.MB` so the core proved MB modules (`KS.MB.*`), `Audit`, and `Mutants/MB*.lean` do not
transitively pull `Trigonometric.Arctan` / `Trigonometric.Inverse` into `leanchecker KS Audit`.
-/

namespace KS.Defs

noncomputable section

/-- Gauss-map polar angle `β(χ) = χ - arctan(r'(χ) / r(χ))` (MB §6.2, Theorem 6.4). -/
def radGraphBeta (ε χ : ℝ) : ℝ :=
  χ - Real.arctan (radGraphR' ε χ / radGraphR ε χ)

/-- Antiderivative `G(b) = b / 2 - sin(2b) / 4` of `sin² b` (MB Theorem 6.4(3)). -/
def radGraphG (b : ℝ) : ℝ :=
  b / 2 - Real.sin (2 * b) / 4

/-- Fold-strip half-width `x₀(δ) = arcsin(√(z*(1/5 + δ)))` for `δ = ε - 1/5 > 0` (MB Theorem 6.4(2)). -/
def radGraphX0 (δ : ℝ) : ℝ :=
  Real.arcsin (Real.sqrt (radGraphZStar (1 / 5 + δ)))

/-- Image belt angular width `Δβ(δ) = 2 β(π/2 - x₀(δ)) - π` (MB Theorem 6.4(2)). -/
def radGraphDeltaBeta (δ : ℝ) : ℝ :=
  2 * radGraphBeta (1 / 5 + δ) (Real.pi / 2 - radGraphX0 δ) - Real.pi

/-- Normalized excess `J / (2 π²) - 1 = (4 / π) [G(β(a)) - G(π - β(a))]` with `a = π/2 - x₀(δ)`
(MB Theorem 6.4(3)). -/
def radGraphExcess (δ : ℝ) : ℝ :=
  let b := radGraphBeta (1 / 5 + δ) (Real.pi / 2 - radGraphX0 δ)
  (4 / Real.pi) * (radGraphG b - radGraphG (Real.pi - b))

/-! ### Sanity examples -/

/-- Sanity (`ε = 0`, unit round sphere): `β(χ) = χ` and `G(0) = 0`. -/
example (χ : ℝ) : radGraphBeta 0 χ = χ ∧ radGraphG 0 = 0 := by
  refine ⟨?_, ?_⟩
  · simp [radGraphBeta, radGraphR', radGraphR]
  · simp [radGraphG]

end

end KS.Defs
