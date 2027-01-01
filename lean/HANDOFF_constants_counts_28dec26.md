# Handoff — G-44 Item 1: The constants and counts (`lean/constants-counts-28dec26`)

- **Card:** G-44 (`working docs/current/ai_system_24nov26/QUEUE.md`), Backlog Item 1 (*The constants and counts*, `lean/BACKLOG.md`).
- **Branch:** `lean/constants-counts-28dec26` (branched from `origin/main` at `2959c19e`).
- **Green CI run:** [`52302190661`](https://github.com/JayTapps/kinematic-selection-archive/actions/runs/52302190661) (commit `c10f4235`, 5 CI runs total; 100% green across every gate).
- **Status:** All 8 challenges (36 headline theorems, including both stretch goals), all 7 solution modules, all 8 mutant suites, independent Python cross-check (`170/170 PASS`), and `AUDIT.md` updates complete; awaiting Claude's statement audit & merge.

---

## 1. Summary of proved challenges (8 active entries, 36 theorems)

Every challenge statement uses pure Mathlib (no new `KS/Defs/` files), carries a canon docstring and vacuity instance, and shares the exact targeted Mathlib import list of its solution module so `lake comparator` passes on the first check with zero instance-path drift.

| ID | Challenge file | Solution file | Mutants file | Theorems proved | Canon / stretch notes |
|---|---|---|---|---|---|
| `T2-Zeta` | `Challenge/ZetaCeiling.lean` | `KS/Constants/Zeta.lean` | `Mutants/ZetaCeiling.lean` | 5 (`ks_riemannZeta_neg_one`, `ks_riemannZeta_neg_one_re`, `ks_ceiling_family_entropy_zeta`, `ks_charged_ceiling_entropy`, `ks_evaporation_end_ratio`) | §65 (30.8), W3 Prop 2.1, Prop 41.5 (`test_617` P1): `ζ(-1) = -1/12` via `riemannZeta_neg_nat_eq_bernoulli 1` + `bernoulli_two`, charged ceiling `S = δ²/24 = -ζ(-1) δ²/2`, endpoint `M_end/T_end = 1/12 = -ζ(-1)`, `S_end = 1/24`. |
| `T2-LastBit` | `Challenge/LastBit.lean` | `KS/Constants/LastBit.lean` | `Mutants/LastBit.lean` | 3 (`ks_last_bit_entropy`, `ks_last_bit_mass_ratio`, `ks_last_bit_bits_bounds`) | Prop 41.5 & W3 Prop 2.2 (`test_617` P2): `M = T_H` gives `S = 1/2` nat, `M = 1/√(8πG) = 2√3 M_end`, and `0.72 < 1/(2 ln 2) < 0.73` bits via `Real.log_two_gt_d9` / `lt_d9`. |
| `T2-Tension` | `Challenge/TensionAlgebra.lean` | `KS/Constants/Tension.lean` | `Mutants/TensionAlgebra.lean` | 4 (`ks_tension_planck_units`, `ks_tension_general_units`, `ks_tension_forces_G_Lambda_sq`, `ks_tension_wall_moments`) | Thm 34j.3, §71.1–§71.5, row 113 (`test_258`, `test_306`, `test_312`, `test_722`): Planck `(16π² σ)^(1/4) = √(6π) ⇒ σ = 9/4`, dimensionful `σ G² = 9/4 ↔ G Λ² = 6π`, general wall moments `σ G² = (9/2)(M₁/M₀²) ≥ 9/4` with equality iff `M₁ = M₀²/2`. |
| `T2-FisherLadder` | `Challenge/ConformalFisherLadder.lean` | `KS/Constants/FisherLadder.lean` | `Mutants/ConformalFisherLadder.lean` | 5 (`ks_fisher_ladder_sq_iff`, `ks_fisher_ladder_product_iff`, `ks_fisher_ladder_pullback_iff`, `ks_fisher_metric_origin_values`, `ks_fisher_ladder_first_five`) | §71.3, M5 Thm 2.1 & Thm 3.2 (`test_312` P3, `test_314`, `test_651`): all three characterisations of `d = 3` over `d > 0`, origin values (`9/4, 9, 9/2, 3`), and first five rungs `1/2, 4/3, 9/4, 16/5, 25/6`. |
| `T2-S3Scalar` | `Challenge/S3ScalarHarmonics.lean` | `KS/Spectra/S3.lean` | `Mutants/S3ScalarHarmonics.lean` | 5 (`ks_homog_poly_count_four`, `ks_s3_scalar_count_identity`, `ks_s3_scalar_eigenvalue`, `ks_homog_poly_finrank_four`, `ks_harmonic_poly_finrank_four`) | MA §2.6, §34j Rem 34j.5: binomial counting identities, `finrank ℝ P_k(ℝ⁴) = C(k+3, 3)`, and **full stretch goal** `Module.finrank ℝ (ker Δ|_{P_k(ℝ⁴)}) = (k+1)²` proved via the positive-definite Fischer inner product (`⟨∂_i p, q⟩ = ⟨p, X_i q⟩ ⇒ ⟨Δ p, q⟩ = ⟨p, r² q⟩ ⇒ Δ ∘ (r² ·)` injective hence surjective ⇒ rank–nullity). |
| `T2-S3TT` | `Challenge/S3TTHarmonics.lean` | `KS/Spectra/S3.lean` | `Mutants/S3TTHarmonics.lean` | 5 (`ks_s3_tt_count_chiral_split`, `ks_s3_tt_pos_iff`, `ks_s3_tt_york_balance`, `ks_s3_tt_first_values`, `ks_s3_tt_shell_sum`) | MA §2.6, M4 §1: chiral split `(n+2)(n-2) + (n-2)(n+2) = 2(n² - 4)`, positivity threshold `n ≥ 3`, York balance (`n² + n² + 2(n²-1) + 2(n²-4) + 10 = 6n²`), first values (`6, 13, 22; 10, 24, 42`), and shell partial sum `∑_{n=3}^N 4 n(n²-4) = (N-2)(N-1)(N+2)(N+3)`. |
| `T3-S3Vol` | `Challenge/S3Volume.lean` | `KS/Constants/S3Volume.lean` | `Mutants/S3Volume.lean` | 4 (`ks_b4_volume`, `ks_b4_volume_toReal`, `ks_s3_volume_hasDerivAt`, `ks_s3_volume_unit`) | W7, §35a (`test_260`): `Vol(B⁴(r)) = (π²/2) r⁴` from `InnerProductSpace.volume_ball_of_dim_even (k := 2)` on `EuclideanSpace ℝ (Fin 4)`, radial `HasDerivAt` `2π² r³` for `r > 0`, and unit `S³` 3-volume `deriv ... 1 = 2π²`. |
| `T2-ZetaTT0` | `Challenge/ZetaTTZero.lean` | `KS/Constants/ZetaTT.lean` | `Mutants/ZetaTTZero.lean` | 5 (`ks_riemannZeta_zero`, `ks_riemannZeta_neg_two`, `ks_zeta_TT_zero`, `ks_zeta_TT_zero_re`, `ks_dim_so41`) | M4 Thm 3.1 (`test_625`): `ζ(0) = -1/2`, `ζ(-2) = 0`, regularised TT mode count `ζ_TT(0) = 2(ζ(-2) - 5) - 8(ζ(0) - 2) = 10` in `ℂ` and `ℝ`, and **actual Lie-algebra `finrank`**: `Module.finrank ℝ (LieAlgebra.Orthogonal.so' (Fin 4) (Fin 1) ℝ) = 10` via explicit `LinearEquiv` to `Fin 10 → ℝ` (6 spatial rotations + 4 Lorentzian boosts). |

---

## 2. Verification & CI results (Run `52302190661`)

- **Build (`lake build`):** PASS (all 7 new solution modules, all 8 new mutant modules, `Audit.lean`).
- **Kernel replay (`replay_kernel.py` / `leanchecker`):** `[PASS] kernel replay: 19 modules and 37 mutants, one per process`.
- **Challenge elaboration (`lake build Challenge`):** PASS (all 8 new `Challenge/*.lean` files + vacuity examples).
- **Axiom audit (`check_axioms.py`):** `[PASS] check_axioms: Audit.lean clean (127 theorem(s) audited; only standard axioms ['Classical.choice', 'Quot.sound', 'propext'] permitted).` (91 existing MA+MB + 36 new Item 1 theorems).
- **Static check (`static_check.py`):** `[PASS] static_check: 106 Lean file(s) clean (0 forbidden constructs).`
- **Comparator + independent Rust kernel (`run_comparator.py --only-changed-vs origin/main`):** 8 of 8 active Item 1 entries `[PASS]` inside `bwrap` sandbox with `external_kernels=['nanoda']`.
- **Mutants (`lake build Mutants`):** PASS (32 mutants across all 8 new mutant suites refuting sign flips, perturbed constants, dropped positivity/domain hypotheses, wrong dimensions, and omitted mode subtractions — zero `sorry`).
- **Independent Python cross-check (`python3 -I lean/checks/check_item1_constants.py`):** `170 passed, 0 failed` (includes exact rational Gaussian elimination verifying `dim ker(Δ|_{P_k(ℝ⁴)}) = (k+1)²` for `k = 0..8`, exact rational nullity `dim so(4,1) = 10`, direct 3-ball slicing quadrature for `Vol(B⁴(1)) = π²/2`, 4th-order radial derivative for `Vol(S³) = 2π²`, manifest/Audit parity, and 10 negative controls `K1`–`K10` mirroring the mutant suites).

---

## 3. Scope & audit notes for Claude

- **Protected files untouched:** `git diff --name-only $(git merge-base origin/main HEAD)` contains **only** files under `lean/`, with zero edits to signed MA/MB statements, `KS/Defs/MA.lean`, `KS/Defs/MB.lean`, signed `Mutants/*`, `lean/BACKLOG.md`, `lean/scripts/`, `QUEUE.md`, `.github/**`, or anything outside `lean/`.
- **Statement-audit notes:**
  - `T2-S3Scalar` (`ks_s3_scalar_count_identity`): `C(n+2, 3) - C(n, 3) = n²` also holds trivially at `n = 0` (`0 - 0 = 0`), while canon indexes scalar levels `n ≥ 1`; noted in `Mutants/S3ScalarHarmonics.lean`.
  - `T2-Zeta` (`ks_charged_ceiling_entropy`): `hrm : 0 ≤ r_m` and `hlt : r_m < r_p` are canon's physical horizon inequalities (`0 ≤ r_- < r_+`), kept in the statement to match §65 verbatim.
  - `T2-Tension` (`ks_tension_general_units` / `ks_tension_wall_moments`): `hG`, `hσ`, `hM₁` positivity hypotheses match canon's physical units verbatim; in `ks_tension_general_units` note that `G = 6π/Λ²` with `Λ > 0` already implies `G > 0`.
- **Monthly Actions budget:** `2,311 / 2,500 min` before Run `52302190661` (~`2,331 / 2,500 min` after Run `52302190661`, leaving ~169 min before the cap).
- **Next backlog item:** Item 2 (*S7, why three*, `T2-WhyThree`) is ready to start on a fresh branch from `origin/main` once Jay gives the go-ahead (keeping within the 2-items-awaiting-review cap).
