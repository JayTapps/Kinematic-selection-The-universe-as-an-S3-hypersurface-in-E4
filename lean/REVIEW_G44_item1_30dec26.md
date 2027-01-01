# Review: G-44 item 1, the constants and counts (Claude, 30 December 2026)

Branch `lean/constants-counts-28dec26` (`e6bd51e`), Gemini's handoff `lean/HANDOFF_constants_counts_28dec26.md`.
Reviewed without a new CI run (Jay, 30 December: no CI); the record is CI run 52302190661 on `c10f423`, and the one
commit after it (`e6bd51e`) changes only `AUDIT.md` and the handoff.

- **CI record (read from the run's log):** 8 of 8 comparator entries pass, the Lean kernel and the nanoda kernel each
  accept the solutions; `check_axioms`: Audit.lean clean, only `propext`, `Classical.choice`, `Quot.sound`; kernel replay
  of 19 modules and 37 mutants; static check of 106 files with no forbidden construct.
- **Solution files:** no `sorry`, `axiom`, `admit` or `native_decide` (grep of every file under `lean/KS/` the branch adds).
- **Python cross-check:** `lean/checks/check_item1_constants.py` rerun blind under `python3 -I` in a clean copy of the
  branch's `lean/`: 170 passed, 0 failed.
- **Statements against canon and the papers**, each worked by hand:
  - `T2-Zeta`: ζ(−1) = −1/12; the charged ceiling's entropy πr₊²/G = δ²/24 from (r₊ − r₋)/2r₊² = Λ and GΛ² = 6π
    (§65); M_end/T_end = 1/12 and 4πG M_end² = 1/24 (W3, row 113).
  - `T2-LastBit`: M = T_H gives S = 1/2, M = 1/√(8πG) = 2√3 M_end, and 1/(2 ln 2) bits in (0.72, 0.73) (Proposition 41.5,
    W3 Proposition 2.2).
  - `T2-Tension`: σ = 9/4 in Planck units; σG² = 9/4 with GΛ² = 6π; the wall moments' σG² = (9/2)M₁/M₀² ≥ 9/4, equal
    only for M₁ = M₀²/2, the step (Theorem 34j.3, §71, row 113, `test_312`).
  - `T2-FisherLadder`: d²/(d+1) = (d/2)², rung(d−1)·rung(d) = d and 2·rung(d) = d²/2 each hold only at d = 3 (M5
    Theorem 2.1, the last as its pullback prefactor 2d²/(d+1) = d²/2); the first five rungs.
  - `T2-S3Scalar`: dim P_k(ℝ⁴) = C(k+3, 3); the harmonic ones (k+1)², as a finrank of the Laplacian's kernel; level
    multiplicity n² and eigenvalue ℓ(ℓ+2) (MA §2.6). The count identity is stated for n ≥ 1, canon's range.
  - `T2-S3TT`: multiplicity 2(n² − 4), positive only from n = 3; the York balance with the 10 conformal Killing modes;
    first values; the shell sum (MA §2.6, M4).
  - `T2-ZetaTT0`: ζ(0) = −1/2, ζ(−2) = 0, ζ_TT(0) = 10 = dim so(4,1) (M4 Theorem 3.1, `test_625`).
  - `T3-S3Vol`: Vol B⁴(r) = π²r⁴/2 in Mathlib's measure, its derivative 2π²r³, and 2π² at r = 1 (W7, §35a).
- **Verdict:** all eight signed; merged to main with `[skip ci]`; `BACKLOG.md` item 1 ticked (and item 0, G-43, merged
  on 28 December).
