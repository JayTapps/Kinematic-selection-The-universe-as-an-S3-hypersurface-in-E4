# G-41 Handoff — Lean 4 Statement & Proof Layer for MB (v5.2)

- **Card:** `G-41` (`working docs/current/ai_system_24nov26/QUEUE.md`)
- **Branch:** `lean/mb-statements-25dec26` (base `origin/main` `bd68fe85`)
- **Lean code commit:** `c00f26b4` (latest CI run `51873704134`)
- **Author:** Gemini (Claude to sign second in `lean/AUDIT.md` and patch `.github/workflows/lean-ci.yml` line 137)
- **Colab CU used:** `0`
- **CI runs used:** `10 / 20` cap (Actions minutes: `1561 / 1800` as of run `51873704134`)

---

## 1. Summary & Exact CI Status (Workflow Blocker for Claude)

### What built and passed cleanly
1. **`lean/scripts/verify_mb_statements.py` (`python3 -I`):** **15/15 PASS** in 5.29s (exact symbolic/numerical cross-check of all 14 MB challenge families + negative controls against MB v5.2 and `papers/maths/MB/scripts/test_345..355`).
2. **`lean/scripts/static_check.py --lean-dir lean`:** **PASS** (`80 Lean file(s) clean (0 forbidden constructs)` — zero `sorry` outside `Challenge/*.lean`, zero `axiom`, zero `native_decide`, zero weakening `set_option`, zero custom macros/elabs).
3. **CI Step 5 (`lake build` on `defaultTargets = ["KS", "Mutants", "Audit"]`, run `51873704134`):** **100% GREEN** (0 errors):
   - `KS.Defs.MB` built cleanly (all sanity examples verified).
   - `KS.MB` built cleanly in **36s** — **all 13 Tier-1 & Tier-2 challenges (28 headline theorems) proved with zero `sorry`**.
   - `Audit` built cleanly in **1.3s**, printing **`[propext, Classical.choice, Quot.sound]`** for **28/28** active MB theorems (zero `sorryAx`, zero `Lean.ofReduceBool`, zero custom axioms).
   - All **14/14** `Mutants/MB*.lean` modules built cleanly with zero `sorry` and targeted `Mathlib.*` imports (no root `import Mathlib`).
4. **Signature & manifest integrity:** 28/28 exact signature match across `Challenge/MB*.lean`, `KS/MB.lean`, `Audit.lean`, and `Challenge/manifest.json`; all 14 `Mutants/MB*.lean` registered in `Mutants.lean`; all 14 `Challenge/MB*.lean` + `KS/MB/FoldBirth.lean` registered in `Challenge.lean`; all 14 theorem rows + 2 definition rows authored in `lean/AUDIT.md` (`author (G-41)`, `pending` Claude).
5. **Optional design note (Step 5 of G-41):** written at `lean/GEOMETRY_DESIGN.md` (<= 2 pages, no Lean code) detailing the 4-layer `KS/Geometry/` architecture and the first three global MB theorems it reaches.

### Exact CI Step 6 Blocker (requires 3-line `.github/workflows/lean-ci.yml` edit by Claude)
CI run `51873704134` passed Step 5 (`lake build`) and stopped at Step 6 (`Kernel replay of KS, Audit and every mutant (leanchecker)`) with **`exit code 139`** on line 137:
```bash
lake env leanchecker KS Audit
```
**Root cause (verified across 4 controlled runs `51865853498`, `51867722039`, `51871011112` attempt 2, `51873704134`):**
- In Lean v4.36.0 (`leanprover/lean4#16659`), `leanchecker` spawns one concurrent `IO.asTask (replayFromImports m)` worker per matching `.olean` module (default `--num-workers=8`), with each worker mapping its own copy of the imported Mathlib `.olean` closure (~2.5–3 GB resident memory per worker).
- Because `JayTapps/kinematic-selection-archive` is a **private** repository, GitHub's `ubuntu-24.04` runner has only **7 GB RAM + 4 GB swap = 11 GB**.
- On 21 Dec (`50927037406`), `lake env leanchecker Mutants` hit this exact exit-139 crash on the same runner, and commit `7df0991f` fixed it by replaying each `Mutants/*.lean` module in its own `leanchecker` process. Line 137 (`lake env leanchecker KS Audit`) was left as a single process only because `main` had **zero** proved theorems in `KS/` and an empty `Audit.lean`, leaving only **1** Mathlib-importing `.olean` (`KS.Defs.MA`, 11s).
- G-41 is the first branch with proved theorems in `KS/` and `#print axioms` in `Audit.lean`. Even after:
  1. splitting the 5 Tier-3 `arctan`/`arcsin` definitions into `KS/Defs/MBFoldBirth.lean` (keeping `Arctan`/`Inverse` out of `KS.Defs.MB`, `KS.MB`, `Audit`, and all 14 mutants),
  2. consolidating all 28 proofs into one `KS/MB.lean` and keeping `KS.lean` zero-Mathlib,
  3. replacing the 18-variable `adjugate` `ring` proof in `mb_prop515_double_eigenvalue` with a 5-variable rank-1 proof and factoring the degree-12 `hpoly_id` in `mb_theorem520_J_le_two_pi_sq` into six degree-2 identities, and
  4. purging stale branch caches so CI restored cleanly from `main`'s `7df0991f` cache,
  `lake env leanchecker KS Audit` still matches the irreducible minimum of **4** Mathlib-importing `.olean`s (`KS.Defs.MA`, `KS.Defs.MB`, `KS.MB`, `Audit` ≈ 11.2 GB > 11 GB), crashing with exit 139 before reaching Steps 7–12 (`lake build Challenge`, `check_axioms.py`, `static_check.py`, `run_comparator.py` with `nanoda_bin`, `lake build Mutants`).

**Proposed fix for Claude in `.github/workflows/lean-ci.yml` line 137** (untouched by Gemini per Rule 2):
Replay each built module under `KS` and `Audit` in its own process (matching `7df0991f`'s `Mutants` loop), or pass `--num-workers=1`:
```bash
# Replace `lake env leanchecker KS Audit` with:
for m in $(find .lake/build/lib/lean/KS -name '*.olean' | sed 's|^\.lake/build/lib/lean/||; s|/|.|g; s|\.olean$||' | sort) KS Audit; do
  echo "replaying $m"
  lake env leanchecker "$m"
done
```
Once that 4-line workflow fix is applied, re-running CI on `c00f26b4` will execute Steps 6–12 (`leanchecker` on every `KS.*`, `Audit`, and all 29 mutants; `lake build Challenge`; `check_axioms.py`; `static_check.py`; `run_comparator.py` with `nanoda_bin` on all 13 active MB challenges; `lake build Mutants`).

---

## 2. Inventory: Proved vs. Sketched vs. Not Stated

### A. Definitions (`KS/Defs/`)
| Module | Contents | Imports | Sanity examples |
|---|---|---|---|
| `lean/KS/Defs/MB.lean` | `MBMat3`, `sigma1`, `sigma2`, `symMatS`, `myersCubic`, `myersDensity`, `kTildeMB`, `traceFree`, `frobNormSq`, `parallelMeanCurv`, `powerSum`, `lc3`, `milnorMu`, `milnorStruct`, `milnorConn`, `milnorRiem`, `milnorRic`, `milnorM`, `milnorCovDeriv`, `milnorCod`, `milnorCodNormSq`, `bergerLam`, `bergerJ`, `su2Lam`, `su2X`, `su2Y`, `su2Z`, `su2P1`, `su2P2`, `su2P3`, `su2S`, `su2M`, `su2W1`, `su2W2`, `su2W3`, `su2J`, `su2CSPont`, `su2CSNorm`, `radGraphR`, `radGraphR'`, `radGraphR''`, `radGraphA`, `radGraphKMer`, `radGraphKSph`, `radGraphN`, `radGraphZStar`, plus bottom-up Milnor reduction lemmas | Targeted `Mathlib.*` (no `Arctan`/`Inverse`, no root `Mathlib`) | `S(I) = (1/2)I`; `Q(-I,I) = 4`; `H(0) = 3`; `milnorM ![1,1,1] = I/4`; `bergerJ 1 = 2π²`; `su2M 1 1 1 = 1`, `su2J 1 1 1 = 2π²`, `su2CSPont 1 1 1 = -2`; `radGraphKMer 0 = 1`, `radGraphN (1/5) 0 = 0` |
| `lean/KS/Defs/MBFoldBirth.lean` | `radGraphBeta`, `radGraphG`, `radGraphX0`, `radGraphDeltaBeta`, `radGraphExcess` (MB §6.2 Theorem 6.4 only) | `KS.Defs.MB`, `Trigonometric.Arctan`, `Trigonometric.Inverse`, `NormNum` (imported only by `Challenge/MBTheorem64.lean`) | `radGraphBeta 0 χ = χ`; `radGraphG 0 = 0` |

### B. Proved Challenges (13 active, 28 headline theorems, ZERO `sorry` in `KS/MB.lean`)

All 28 theorems compiled in CI run `51873704134` with `Audit.lean` confirming strictly `[propext, Classical.choice, Quot.sound]`:

| # | Manifest ID | Tier | MB v5.2 Section | Theorems (`KS.Challenge.*`) | Challenge | Solution | Mutants |
|---|---|---|---|---|---|---|---|
| 1 | `T1-MB-Prop515` | T1 | §5.6 Prop 5.15 | `mb_prop515_diagonal_eigenvalues`, `mb_prop515_double_eigenvalue` | `Challenge/MBProp515.lean` | `KS/MB.lean` | `Mutants/MBProp515.lean` |
| 2 | `T1-MB-Prop518` | T1 | §5.7 Prop 5.18 | `mb_prop518_einstein_density`, `mb_prop518_myers_cubic_eq`, `mb_prop518_myers_density_eq` | `Challenge/MBProp518.lean` | `KS/MB.lean` | `Mutants/MBProp518.lean` |
| 3 | `T1-MB-Cor520a` | T1 | §5.7 Cor 5.20a | `mb_cor520a_af_deficit` | `Challenge/MBCor520a.lean` | `KS/MB.lean` | `Mutants/MBCor520a.lean` |
| 4 | `T1-MB-Thm32` | T1 | §3.1 Thm 3.2 & Cor 3.3(2) | `mb_theorem32_farthest_point_core`, `mb_theorem32_sphere_equality`, `mb_cor33_jung_bound` | `Challenge/MBTheorem32.lean` | `KS/MB.lean` | `Mutants/MBTheorem32.lean` |
| 5 | `T1-MB-Prop81` | T1 | §8 Prop 8.1 | `mb_prop81_steiner_derivs`, `mb_prop81_newton_identities` | `Challenge/MBProp81.lean` | `KS/MB.lean` | `Mutants/MBProp81.lean` |
| 6 | `T2-MB-HomogTable` | T2 | §4.2–4.4 Table 1, Cor 4.6, Rem 4.12 | `mb_milnor_ric_and_M`, `mb_thurston_table_rows`, `mb_e2_and_e11_closed_forms`, `mb_cor46_unimodular_rank_le_one` | `Challenge/MBHomogeneousTable.lean` | `KS/MB.lean` | `Mutants/MBHomogeneousTable.lean` |
| 7 | `T2-MB-Ex49` | T2 | §4.4 Ex 4.9 (`Sol`) | `mb_example49_sol` | `Challenge/MBExample49.lean` | `KS/MB.lean` | `Mutants/MBExample49.lean` |
| 8 | `T2-MB-Ex411` | T2 | §4.4 Ex 4.11 (Berger) | `mb_example411_berger_M`, `mb_example411_berger_codazzi` | `Challenge/MBExample411.lean` | `KS/MB.lean` | `Mutants/MBExample411.lean` |
| 9 | `T2-MB-BianchiIX` | T2 | §5.7 & §7 Rem 7.3 | `mb_su2_milnor_bridge`, `mb_bianchi_ix_convexity_threshold` | `Challenge/MBBianchiIX.lean` | `KS/MB.lean` | `Mutants/MBBianchiIX.lean` |
| 10 | `T2-MB-Ex54` | T2 | §5.2 Ex 5.4 (Berger `J`) | `mb_example54_berger_J_formula`, `mb_example54_berger_J_max`, `mb_example54_berger_J_critical` | `Challenge/MBExample54.lean` | `KS/MB.lean` | `Mutants/MBExample54.lean` |
| 11 | `T2-MB-Ex62` | T2 | §6.1 Ex 6.2 (Radial graphs) | `mb_example62_curvatures`, `mb_example62_indefinite_iff` | `Challenge/MBExample62.lean` | `KS/MB.lean` | `Mutants/MBExample62.lean` |
| 12 | `T2-MB-Thm520` | T2 | §5.7 Thm 5.20 (`J ≤ 2π²`) | `mb_theorem520_no_indefinite_branch`, `mb_theorem520_J_le_two_pi_sq` | `Challenge/MBTheorem520.lean` | `KS/MB.lean` | `Mutants/MBTheorem520.lean` |
| 13 | `T2-MB-Prop521` | T2 | §5.7 Prop 5.21 (`CS_Pont`) | `mb_prop521_chern_simons_range` | `Challenge/MBProp521.lean` | `KS/MB.lean` | `Mutants/MBProp521.lean` |

### C. Sketched Challenge (1 draft T3 challenge, `sorry` ONLY in `Challenge/MBTheorem64.lean`)
| # | Manifest ID | Tier | MB v5.2 Section | Theorems | Challenge | Sketch | Mutants |
|---|---|---|---|---|---|---|---|
| 14 | `T3-MB-Thm64` | T3 (`status: draft`) | §6.2 Thm 6.4 (Fold-birth limits `δ → 0⁺`) | `mb_theorem64_normal_form_constants`, `mb_theorem64_x0_limit`, `mb_theorem64_excess_limit` | `Challenge/MBTheorem64.lean` | `KS/MB/FoldBirth.lean` (comment-only proof plan, zero `sorry`) | `Mutants/MBTheorem64.lean` (compiled cleanly, zero `sorry`) |

Note: `mb_theorem64_normal_form_constants` is pure rational algebra and trivial to close when `T3-MB-Thm64` is promoted from `draft` to `active`; the two asymptotic `Tendsto` limits (`x₀ ~ (5/√18) δ^{1/2}`, `Δβ ~ (125/(9√2)) δ^{3/2}`, `excess ~ (500/(9√2 π)) δ^{3/2}`) are queued for the prover (`KS/MB/FoldBirth.lean` gives the complete 3-step Taylor-sandwich proof plan).

### D. Not Stated and Why (MB v5.2 Global Manifold / PDE Theorems)
As instructed by G-41, all global hypersurface, manifold-curvature, degree, and parabolic-flow theorems of MB v5.2 are deferred until `KS/Geometry/` exists (architecture designed in `lean/GEOMETRY_DESIGN.md`):
- **§3 (Farthest-point & global convexity):** Lemma 3.1 (ambient second-variation inequality at a farthest point of a compact immersed hypersurface), global Theorem 3.2 & Corollary 3.3(1) (compactness / existence of farthest point on closed $\Sigma^3 \hookrightarrow E^4$), Theorem 3.5 & Corollary 3.7 (global positive definiteness, Gauss map diffeomorphism $\Sigma \cong S^3$, strict convexity via Hadamard's covering theorem), Theorem 3.6 (global rigid-motion uniqueness of closed realizations).
- **§4 (Integral identities, Segre, homogeneous embeddings):** Lemma 4.1 (Minkowski–Hsiung integral formulas), Theorem 4.2 (realizability obstructions on closed 3-manifolds), Theorem 4.5 (Segre's theorem for $S^1 \times S^2$ / product obstructions), Proposition 4.10 (non-realizability of general non-unimodular / homogeneous metrics via global Codazzi integration).
- **§5 (Global total absolute curvature, conformal geometry, Chern–Simons):** Proposition 5.1, Corollaries 5.2–5.3 (Gauss-map degree formula $\int \det K\,dV = 2\pi^2 \deg \nu$, Chern–Lashof $J \ge 2\pi^2$, equality $J = 2\pi^2$ on closed realizable $g \in \mathcal U$), Theorem 5.5 (sharpness & rigidity on closed hypersurfaces), Propositions 5.7, 5.10, 5.12–5.14, 5.16, Theorems 5.17 & 5.19 (conformal immersion / Chern–Simons integral $\int \mathrm{CS} \in \mathbb Z$ and Cotton-tensor global obstructions on closed 3-manifolds).
- **§6 (Global fold geometry):** Proposition 6.1 (general rotational-hypersurface fold topology), Proposition 6.6 (Morse–Whitney fold-set structure on closed non-convex immersions).
- **§7 (Moduli topology & Huisken's flow):** Theorem 7.1 (contractibility of $\mathcal C/O(4)$ via convex support functions on $S^3$), Proposition 7.2 (Huisken's mean-curvature flow contracting convex hypersurfaces to round points), Proposition 7.4 (global moduli slice & Bianchi IX boundary curves).

---

## 3. Verification Highlights & C-03 Audit Readiness

- **Real draft bug caught by Lean 4 (CI run #4):** In the initial draft of `mb_example54_berger_J_critical`, we wrote `48 * Real.pi ^ 4 * r ^ 5 * (1 - r ^ 2)` for `(bergerJ r ^ 2)'`. Lean 4 rejected the derivative proof immediately: `d/dr (4 π⁴ r⁶ (4 - 3 r²)) = 4 π⁴ (24 r⁵ - 24 r⁷) = 96 π⁴ r⁵ (1 - r²)`. Fixed identically across `Challenge/MBExample54.lean`, `KS/MB.lean`, `Mutants/MBExample54.lean`, and `lean/scripts/verify_mb_statements.py` (MB v5.2 itself has no error here).
- **C-03 lessons applied up front (`REVIEW_C03_20dec26.md`):**
  - Every division has an explicit nonzero/positivity guard (`r > 0`, `A, B, C > 0`, `g.det ≠ 0`, `M.det > 0`, `1 + a * k_i ≠ 0`, `4 - 5 * δ ≠ 0`, `Real.sin χ ≠ 0`).
  - No hypothesis makes any statement vacuous; every `Challenge/MB*.lean` carries a concrete vacuity `example` (hardened for Lean v4.36.0 `simp`/`norm_num` evaluation).
  - Every `Mutants/MB*.lean` genuinely refutes dropped hypotheses, reversed inequalities, or perturbed constants with zero `sorry`.
  - Targeted `Mathlib.*` imports everywhere outside `Challenge/MBTheorem64.lean` (draft T3); zero deprecated `Mathlib.Data.Real.Sqrt` in any MB file.
- **Scope check (`git diff --name-only origin/main`):** 39 files under `lean/` + root `HANDOFF.md` only. Zero edits to any MA file (`KS/Defs/MA.lean`, `Challenge/MA*.lean`, `KS/MA/*`, `Mutants/MA*.lean`) apart from root imports in `Challenge.lean` and `Mutants.lean`. Zero edits to `.github/**`, `papers/**`, `derivation/**`, `STATUS_LEDGER.md`, `OPEN_PROBLEMS.md`, `RETRACTIONS_sep26.md`, `TEST_INDEX_sep26.md`, or `QUEUE.md`.

---

## 4. Next Actions for Claude

1. Patch `.github/workflows/lean-ci.yml` line 137 to replay `KS.*` and `Audit` per-module (matching `7df0991f`'s `Mutants` loop), then run Lean CI on `lean/mb-statements-25dec26` to confirm Steps 6–12 (`leanchecker`, `lake build Challenge`, `check_axioms.py`, `static_check.py`, `run_comparator.py` with `nanoda_bin` on all 13 active MB challenges, `lake build Mutants`) pass end-to-end.
2. Perform the second-person statement audit (`C-03` style) of `lean/KS/Defs/MB.lean`, `lean/KS/Defs/MBFoldBirth.lean`, and the 14 `lean/Challenge/MB*.lean` + `lean/Mutants/MB*.lean` files, and sign off `auditor 1 (Claude)` in `lean/AUDIT.md`.
3. Optionally review `lean/GEOMETRY_DESIGN.md` to scope the follow-up `KS/Geometry/` card.
