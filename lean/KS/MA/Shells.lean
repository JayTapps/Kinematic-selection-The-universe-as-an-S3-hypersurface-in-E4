/-!
# Proof Sketch: MA §7 — Shells, Möbius Chart Flow, Lorentz Model, and Theorem 7.8

Targets:
- `Challenge/MAProp71.lean` (`ma_prop71_prefactor_identity`, `ma_prop71_stationary_iff`,
  `ma_prop71_constant_ratio_family`);
- `Challenge/MALemma73.lean` (`ma_lemma73_unit_normal`, `ma_lemma73_chart_flow`);
- `Challenge/MAProp76.lean` (`ma_prop76_hyperboloid`, `ma_prop76_metric`,
  `ma_prop76_conformal_factor`, `ma_prop76_timelike_curve`, `ma_prop76_nesting_iff`);
- `Challenge/MATheorem78.lean` (`ma_theorem78_round_shell_metric`,
  `ma_theorem78_not_in_hyperplane`, `ma_theorem78_curve_unit_speed`, `ma_theorem78_metric_ru`).

## Proof plan (following MA §7.2–§7.5)

1. **Proposition 7.1 (`MAProp71`):**
   - Derive the base Codazzi identity `deriv (kappaSph A Φ) r = (deriv Φ r / Φ r) * (kappaMer A Φ r - kappaSph A Φ r)`
     by differentiating `shellQ A Φ` with `HasDerivAt.div`, `HasDerivAt.sub`, `HasDerivAt.pow`,
     `Real.hasDerivAt_sqrt`, and matching with `shellP A Φ`.
   - Use `Real.hasDerivAt_log` on `kappaMer / kappaSph` and `field_simp; ring` to equate
     `(1 / kappaMer) * deriv (log (kappaMer / kappaSph))` to `shellPrefactorD`.
   - Constant-ratio family: `is_const_of_deriv_eq_zero` on `Set.Ioo a b` (`convex_Ioo`) gives
     `kappaMer / kappaSph = c > 0`, then `deriv (log (kappaSph / Φ^(c - 1))) = 0` integrates to
     `kappaSph = C₀ * Φ^(c - 1)`, i.e. `Φ'² = A² (1 - C₀² Φ^{2c})`.

2. **Lemma 7.3 (`MALemma73`):**
   - `mobiusE > 0` by `div_pos` and `add_pos_of_nonneg_of_pos`; `dotProduct n̂ n̂ = 1` by `field_simp; ring`.
   - Differentiate `mobiusE (u₁ s) (u₂ s) (u₃ s) p q` via `HasDerivAt.div`, `HasDerivAt.add`,
     `HasDerivAt.pow`, divide by `E`, and match `-dotProduct (chartW ...) (mobiusN ...)` by `field_simp; ring`.

3. **Proposition 7.6 (`MAProp76`):**
   - `(1)` and `(3)`: unfold `lorentzV`, `lorentzQ`, `lorentzB`, `lorentzN`, `mobiusE`; close by `field_simp; ring`.
   - `(2)` and `(4)`: compute `HasDerivAt` for each component of `lorentzV` and `Φ • lorentzV`, evaluate
     `lorentzQ` and `lorentzB`, close by `field_simp; ring`.
   - `(5)` Nesting: Cauchy–Schwarz (`Finset.sum_mul_sq_le_sq_mul_sq` on `Fin 3`) gives
     `-(Real.sqrt (dotProduct W W)) ≤ dotProduct W n` for unit `n`, with equality at
     `n = -(1 / Real.sqrt (dotProduct W W)) • W` when `W ≠ 0` (and arbitrary unit `n` when `W = 0`).

4. **Theorem 7.8 (`MATheorem78`):**
   - `(1)` Differentiate `embed78 f g r u φ` in `u` and `φ` (`Real.hasDerivAt_sqrt`, `Real.hasDerivAt_cos`,
     `Real.hasDerivAt_sin`, `HasDerivAt.mul`), expand `dotProduct`, apply `Real.sin_sq_add_cos_sq` and
     `hspeed : f'² + g'² = 1`, close by `field_simp; ring`.
   - `(2)` Fix `u₀ ∈ I`. Subtracting `φ = 0` and `φ = π` kills `a 0`, subtracting `φ = π/2` and
     `φ = -π/2` kills `a 1` (since `r ≠ 0` and `√(1 - u₀²) > 0`); then `a 2 * f u + a 3 * g u` is
     constant on `I`, so `hnotline` gives `a 2 = a 3 = 0`.
   - `(3)` `ma_theorem78_curve_unit_speed`: `field_simp; ring` (noting `1 + ω² u² > 0`).
     `ma_theorem78_metric_ru`: differentiate `embed78` in `r` and `u`, contract, and simplify using
     `Real.sin_sq_add_cos_sq` and `Real.sq_sqrt`.
-/

namespace KS.MA.Shells

end KS.MA.Shells
