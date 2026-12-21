/-!
# Proof Sketch: MA §8 — Polynomial Forms `𝒯`, `ℛ`, Degenerate Locus, and Rivertz Span

Targets:
- `Challenge/MAProp81.lean` (`ma_prop81_polyT_eq`, `ma_prop81_polyR_eq`, `ma_prop81_equiv_on_U`,
  `ma_prop81_trace_zero`, `ma_prop81_cyclic_identity`, `ma_prop81_dualW`);
- `Challenge/MAProp82.lean` (`ma_prop82_rank_adjugate`, `ma_prop82_rank2_not_adjugate`,
  `ma_prop82_rank_le_one_silent`, `ma_prop82_rank2_condition`);
- `Challenge/MATheorem86.lean` (`ma_theorem86_rivertz_span_W`).

## Proof plan (following MA §8.1–§8.2, §8.4)

1. **Proposition 8.1 (`MAProp81`):**
   - Set `φ = Real.sqrt M.det > 0`. On `det M > 0`, `M.adjugate = M.det • M⁻¹ = φ • kTilde M`
     (`Matrix.inv_def`, `Real.sq_sqrt`).
   - Show the pointwise algebraic identity `dAdjInv (kTilde M) X = (1 / φ) • (dAdjPoly M X - ((1 / (2 * M.det)) * (M.adjugate * X).trace) • M.adjugate)`
     (differentiating `ℙ = φ K̃`, matching MA §8.1 proof of (1)). Antisymmetrising in `(a, b)` and
     multiplying by `2 * M.det * φ` gives `ma_prop81_polyT_eq`.
   - Right-multiplying `codKTilde M dM a b` by `M` using `M * kTilde M = φ • 1` gives `ma_prop81_polyR_eq`.
   - `(3)` follows immediately from `(1)–(2)` since `M.det > 0` makes `M` invertible (`Matrix.isUnit_iff_isUnit_det`).
   - `(5a)` expands `∑ b, polyR M dM a b b` using `dDetM M dM a = (polyP M * dM a).trace`, leaving
     `∑ b c, dM b b c * polyP M c a = 0` by `divFreeM dM` and symmetry.
   - `(5b)` and `dualW`: pure polynomial identities on `Fin 3` (`fin_cases`, `simp [polyR, polyP, dDetM, dualW, leviCivita3]`, `ring`).

2. **Proposition 8.2 (`MAProp82`):**
   - `(1)` Use `Matrix.rank` (`Module.finrank ℝ (LinearMap.range K.mulVecLin)`):
     * `rank K = 3 ↔ K.det ≠ 0 ↔ K.adjugate.det ≠ 0 ↔ rank (adj K) = 3` (`Matrix.det_adjugate`);
     * `rank K ≤ 1`: every `2×2` minor vanishes, so `K.adjugate = 0` (`Matrix.adjugate_fin_three`);
     * `rank K = 2`: `K.det = 0` so `K * K.adjugate = 0` (`Matrix.mul_adjugate`), hence
       `range (adj K) ≤ ker K` (dimension `3 - 2 = 1`), while at least one `2×2` minor is nonzero so
       `K.adjugate ≠ 0`, forcing `rank (adj K) = 1`.
   - `(1b)` Immediate contradiction from `(1)` (`rank (adj K) ∈ {0, 1, 3}`).
   - `(2)` By `(1)`, `M.rank ≤ 1 → polyP M = 0`, `M.det = 0`, hence `dDetM = 0`, `polyT = 0`, `polyR = 0`.
   - `(3)` With `M = Q * diag(m₁, m₂, 0) * Qᵀ` and `Qᵀ Q = 1`: `M.det = 0`,
     `M.adjugate = Q * diag(0, 0, m₁ m₂) * Qᵀ = (m₁ * m₂) • outer3 v v ≠ 0` (`Matrix.adjugate_mul`,
     `Matrix.adjugate_diagonal`). Substituting into `polyT` kills the `2 M.det` term and leaves
     `-(m₁ * m₂) * (dDetM a * v b * v c - dDetM b * v a * v c)`, which vanishes iff `dDetM ∥ v`.

3. **Theorem 8.6 (`MATheorem86`):**
   - Express `rivertzR1 J` and `rivertzR2 J` explicitly as rational linear combinations of the six
     components `jetW J c d` using `J.S_bianchi2` and `ring` (exact coefficients from `test_640` P2).
   - Show `relabelJet σ` permutes the components of `jetW` (`jetW (relabelJet σ J) c d = jetW J (σ c) (σ d)`
     up to `Equiv.Perm.sign σ`), so `spanRivertz ≤ spanW`.
   - Exhibit 6 explicit `CurvJet3` evaluation points where the `6×6` evaluation matrix of the 6 `W^{cd}`
     (and of 6 relabellings of `r₁, r₂`) has nonzero determinant (`norm_num`), yielding
     `finrank spanW = 6` and `finrank spanRivertz ≥ 6`, hence `spanRivertz = spanW` by
     `Submodule.eq_of_le_of_finrank_eq`.
-/

namespace KS.MA.PolyForms

end KS.MA.PolyForms
