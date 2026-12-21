/-!
# Proof Sketch: MA §9 — The Chiral Form (`Theorem 9.1`, `Corollary 9.2`, `Proposition 9.3`)

Targets:
- `Challenge/MATheorem91.lean` (`ma_theorem91_chiral_ideals`, `ma_theorem91_chiral_flatness`);
- `Challenge/MACor92.lean` (`ma_cor92_equal_and_opposite`);
- `Challenge/MAProp93.lean` (`ma_prop93_normal_flip_swaps_chiral`).

## Proof plan (following MA §9 and `test_343`)

1. **Theorem 9.1 (`MATheorem91`):**
   - `(1)` On `X, Y ∈ 𝔰𝔬(4)` (`Xᵀ = -X`, `Yᵀ = -Y`), expand `comm4 (projPlus X) (projMinus Y)` and
     `projPlus (comm4 X Y) - comm4 (projPlus X) (projPlus Y)` entrywise (`ext i j; fin_cases i <;> fin_cases j`,
     `simp [isSO4, hodge4, projPlus, projMinus, comm4, leviCivita4, Matrix.mul_apply, Fin.sum_univ_four]`),
     rewrite the 6 upper-triangular entries via `hX`, `hY`, and close by `ring`.
   - `(2)` Compute `comm4 (so4Block (ω a) k_a) (so4Block (ω b) k_b)` entrywise:
     * tangential `3×3` block is `[ω a, ω b] - (k_a ⊗ k_b - k_b ⊗ k_a)`;
     * mixed `(i, 3)` block is `-(ω a * k_b - ω b * k_a)`.
     Adding `so4Block (dω a b) (dK a b)` gives `so4Block (gaussResidual R2 K a b) (codazziResidual ω dK K a b)`.
     Applying `(1)` gives `Fp = projPlus (curv2Form Ω dΩ a b)` and `Fm = projMinus (curv2Form Ω dΩ a b)`.
     Finally `Fp + Fm = curv2Form Ω dΩ a b` gives the flatness equivalence `(Fp = 0 ∧ Fm = 0) ↔ (𝒢 = 0 ∧ 𝒞 = 0)`.

2. **Corollary 9.2 (`MACor92`):**
   - Apply `ma_theorem91_chiral_flatness` with `hGauss : gaussResidual ... = 0`, so
     `curv2Form Ω dΩ a b = so4Block 0 C`.
   - Direct evaluation (`ext i; fin_cases i`) of `su2Label (projPlus (so4Block 0 C))` and
     `su2Label (projMinus (so4Block 0 C))` yields `-(1/2) • C` and `+(1/2) • C`, from which
     `su2Label Fp = -su2Label Fm` and `C = su2Label Fm - su2Label Fp` follow by `ring`.

3. **Proposition 9.3 (`MAProp93`):**
   - Pure `4×4` entrywise matrix algebra (`ext i j; fin_cases i <;> fin_cases j`,
     `simp [normalFlipR, adaptedOmega, so4Block, chiralAPlus, chiralAMinus, projPlus, projMinus, hodge4, leviCivita4, su2Label, Matrix.mul_apply, Fin.sum_univ_four]`, `ring`).
-/

namespace KS.MA.Chiral

end KS.MA.Chiral
