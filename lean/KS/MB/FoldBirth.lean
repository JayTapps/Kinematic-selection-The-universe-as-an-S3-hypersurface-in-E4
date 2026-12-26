/-!
# Proof Sketch: MB Theorem 6.4 — Fold-Birth Constants as Limits (`δ → 0⁺`)

Targets: `Challenge/MBTheorem64.lean` (`mb_theorem64_normal_form_constants`,
`mb_theorem64_x0_limit`, `mb_theorem64_excess_limit`).

## Proof plan (following MB §6.2, Theorem 6.4; `test_350`)

1. **Normal-form Taylor constants (`mb_theorem64_normal_form_constants`):**
   - Pure rational algebra (`field_simp [hδ]; ring` and `norm_num`).

2. **Fold-strip half-width limit (`mb_theorem64_x0_limit`):**
   - Rationalize `radGraphZStar (1/5 + δ)`:
     `radGraphZStar (1/5 + δ) / δ = 5 * (4/5 - δ) / (2 * (1/5 + δ) * (3 * (6/5 + δ) + 2 * √(3 * (1 + 2 * (1/5 + δ)²))))`.
   - Since the RHS is continuous at `δ = 0` with value `4 / ((2/5) * (36/5)) = 25 / 18`,
     `Tendsto (fun δ => radGraphZStar (1/5 + δ) / δ) (𝓝[>] 0) (𝓝 (25 / 18))`.
   - Taking square roots gives `√(radGraphZStar (1/5 + δ)) / √δ → 5 / √18`.
   - Combine with `Real.arcsin u / u → 1` as `u → 0⁺` (from `Real.hasDerivAt_arcsin` at `0`)
     to conclude `radGraphX0 δ / ((5 / √18) * √δ) → 1`.

3. **Belt-width and excess limits (`mb_theorem64_excess_limit`):**
   - From `radGraphX0 δ = x₀`, put `ε = 1/5 + δ` and `a = π/2 - x₀`.
   - Then `radGraphR ε a = 1 - ε cos(2 x₀)`, `radGraphR' ε a = -2 ε sin(2 x₀)`, and
     `radGraphDeltaBeta δ = 2 * arctan(2 ε sin(2 x₀) / (1 - ε cos(2 x₀))) - 2 x₀`.
   - Use 3rd-order sandwich inequalities on `[0, 1]` (`x - x³/6 ≤ sin x ≤ x - x³/6 + x⁵/120`,
     `1 - x²/2 ≤ cos x ≤ 1 - x²/2 + x⁴/24`, `u - u³/3 ≤ arctan u ≤ u - u³/3 + u⁵/5`,
     each proved from `monotoneOn_of_deriv_nonneg`) to obtain
     `radGraphDeltaBeta δ = (25/2) δ x₀ - 3 x₀³ + O(δ^{5/2}) = (125 / (9 √2)) δ^{3/2} (1 + O(δ))`.
   - Finally, for `b = π/2 + (1/2) Δβ`,
     `radGraphG b - radGraphG (π - b) = (1/2) Δβ + (1/2) sin(Δβ) = Δβ (1 + O(Δβ²))`,
     so `radGraphExcess δ = (4 / π) * Δβ * (1 + O(δ³)) ~ (500 / (9 √2 π)) δ^{3/2}`.
-/

namespace KS.MB.FoldBirth

end KS.MB.FoldBirth
