# KS Lean 4 Statement Audit Ledger

This file records the two-person statement audit and paper-faithfulness map required by
`working docs/current/ai_system_24nov26/LEAN_PLAN.md` (matching the verification standard of
Aiger, Har-Peled and Žužić, arXiv:2611.32334, Appendix A).

## Acceptance standard for every row

A headline theorem counts as **proved** only when all seven gates hold:
1. Standalone `Challenge/<Name>.lean` (Mathlib + audited `KS/Defs` only, twin canon docstring, vacuity `example`, ending in `sorry`).
2. `lake comparator` confirms the solution theorem in `KS/` has the exact type, universe levels, and trusted declarations of `Challenge/<Name>.lean`.
3. Kernel replay (`lake check` using built-in `leanexport` + kernel replay + axiom check, plus `lake env leanchecker`; independent kernels including bundled `nanoda_bin` via `external_kernels` or `lake check --paranoid` on our pin `v4.36.0`).
4. `#print axioms` in `Audit.lean` lists only a subset of `{propext, Classical.choice, Quot.sound}`.
5. `lean/scripts/static_check.py` passes (forbids `axiom`, `sorry`, `admit`, `native_decide`, `implemented_by`, `extern`, `unsafe`, custom macros/elaborators/syntax/tactics, weakening `set_option`).
6. `Mutants/<Name>.lean` builds cleanly with zero `sorry`, proving every dropped-hypothesis / reversed-inequality / perturbed-constant mutant false (or exhibiting a counterexample).
7. Two auditors (Claude and Gemini), at least one of whom did not write the statement, sign off quantifiers, hypotheses, types (`ℝ` vs `ℂ`, `ℕ` subtraction, `x / 0 = 0`), vacuity instances, and paper-section faithfulness below.

## Toolchain & pins

- **Toolchain:** `leanprover/lean4:v4.36.0` (`lean/lean-toolchain`)
- **Primary dependency:** `Physlib` (`1c3c16e796fb270aa85cdd488b19d3a086299a46`), inheriting its pinned `mathlib4` (`v4.36.0`, `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`)
- **Authoring policy:** Claude and Gemini write the challenge statements; Leanstral 1.5 writes the proofs in `lab/jobs/lean_loop.py` on the A100; goals it cannot close go to Claude or Gemini.

## Audited definitions (`KS/Defs/`)

| def module | symbol(s) | canon citation | sanity example(s) | auditor 1 (Claude) | auditor 2 (Gemini) | status |
|---|---|---|---|---|---|---|
| `KS/Defs/MA.lean` (§4.1) | `Vec3`, `Mat3`, `Cod3`, `sym3Submodule`, `outer3`, `symProd`, `projPerp`, `adj2`, `compQ`, `firstNewton`, `dAdjPoly`, `dAdjInv`, `sigma2DM`, `codSymbol`, `symbolFLin`, `gaugeSubspace`, `TTAt`, `sliceS` | MA §4.1 | `firstNewton 1 = 2 • 1`; `K = diag(2, 3, -3)` TT-char at `e₁` | signed (Claude, C-03, 20 Dec) | author (G-21) | audited |
| `KS/Defs/MA.lean` (§4.2) | `sym2Homog`, `vecHomog`, `scalarHomog`, `diffDM`, `polyDAdjInv`, `diffCod`, `tauQ`, `symbolKerQ`, `symbolKerFlag`, `immersionSpaceQ`, `algebraicNull4` | MA §4.2 | `algebraicNull4 K 0 = 0` | signed (Claude, C-03, 20 Dec) | author (G-21) | audited |
| `KS/Defs/MA.lean` (§7) | `shellQ`, `shellP`, `kappaSph`, `kappaMer`, `shellPrefactorD`, `mobiusE`, `mobiusN`, `chartW`, `lorentzV`, `lorentzQ`, `lorentzB`, `lorentzN`, `embed78` | MA §7.1–§7.5 | `𝒬(V(0,0,1)) = 1`; `𝒬(N) = 0`; `mobiusE/N` at `(0,0,1,0,0)` | signed (Claude, C-03, 20 Dec) | author (G-21) | audited |
| `KS/Defs/MA.lean` (§8) | `JetM`, `kTilde`, `polyP`, `dDetM`, `dPolyP`, `polyT`, `polyR`, `codKTilde`, `divFreeM`, `dualW`, `CurvJet3`, `jetM`, `jetDM`, `jetW`, `relabelJet`, `rivertzR1`, `rivertzR2` | MA §8.1–§8.2, §8.4 | `polyT/R/dualW = 0` at `(I, 0)`; `polyP diag(-1,-2,0) = diag(0,0,2)` | signed (Claude, C-03, 20 Dec) | author (G-21) | audited |
| `KS/Defs/MA.lean` (§9) | `Mat4`, `isSO4`, `comm4`, `hodge4`, `projPlus`, `projMinus`, `so4Block`, `adaptedOmega`, `chiralAPlus`, `chiralAMinus`, `su2Label`, `curv2Form`, `gaussResidual`, `codazziResidual`, `normalFlipR` | MA §9 | `normalFlipR^2 = 1`; `projPlus + projMinus = id` | signed (Claude, C-03, 20 Dec) | author (G-21) | audited |
| `KS/Defs/MB.lean` (§1–§4) | `MBMat3`, `sigma1`, `sigma2`, `symMatS`, `myersCubic`, `myersDensity`, `kTildeMB`, `traceFree`, `frobNormSq`, `parallelMeanCurv`, `powerSum`, `lc3`, `milnorMu`, `milnorStruct`, `milnorConn`, `milnorRiem`, `milnorRic`, `milnorM`, `milnorCovDeriv`, `milnorCod`, `milnorCodNormSq`, `bergerLam`, `bergerJ`, `su2Lam`, `su2X`, `su2Y`, `su2Z`, `su2P1`, `su2P2`, `su2P3`, `su2S`, `su2M`, `su2W1`, `su2W2`, `su2W3`, `su2J`, `su2CSPont`, `su2CSNorm`, `radGraphR`, `radGraphR'`, `radGraphR''`, `radGraphA`, `radGraphKMer`, `radGraphKSph`, `radGraphN`, `radGraphZStar` | MB v5.2 §§3–8 | `S(I) = (1/2) I`; `Q(-I, I) = 4`; `H(0) = 3`; `milnorM(1,1,1) = I/4`; `bergerJ 1 = 2π²`; `su2M 1 1 1 = 1`, `su2J = 2π²`, `su2CSPont = -2`; `radGraphKMer 0 = 1`, `radGraphN (1/5) 0 = 0` | signed (Claude, G-41, 26 Dec) | author (G-41) | audited |
| `KS/Defs/MBFoldBirth.lean` (§6.2) | `radGraphBeta`, `radGraphG`, `radGraphX0`, `radGraphDeltaBeta`, `radGraphExcess` | MB v5.2 §6.2 (Thm 6.4) | `radGraphBeta 0 χ = χ`; `radGraphG 0 = 0` | pending | author (G-41) | awaiting C-audit (draft T3) |

## Headline theorem audit table (T0–T4)

| id | tier | canon citation | statement in words | challenge file | solution file | mutants file | paper-section map | auditor 1 (Claude) | auditor 2 (Gemini) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| `T0-MA-2.3` | T0 | MA (2.3) | `det (adj K) = (det K)^2` and `adj (adj K) = (det K) • K` for `3×3` matrices | `Challenge/MAAdjugate.lean` | `KS/MA/Adjugate.lean` | `Mutants/MAAdjugate.lean` | MA §2.4 | author | signed (Gemini, G-03) | audited (G-03); proved (G-43, CI 52209935267) |
| `T1-MA-2.4` | T1 | MA (2.4) | the derivative of `adj` at invertible `K`, entrywise, and injective there; at a singular symmetric `K` it kills a nonzero symmetric direction (`det (D adj_K) = -2 (det K)^2` on symmetric matrices is next) | `Challenge/MAAdjugateDiff.lean` | `KS/MA/AdjugateDiff.lean` | `Mutants/MAAdjugateDiff.lean` | MA §2.4 | author | signed (Gemini, G-03) | audited (G-03); proved (G-43, CI 52209935267) |
| `T1-MA-ThmA1` | T1 | MA §3, Thm A(1) | Realizability gate: `det M = (det K)^2 ≥ 0`; `det (κ I) = κ^3` so `κ < 0` fails the gate | `Challenge/MATheoremA1.lean` | `KS/MA/TheoremA.lean` | `Mutants/MATheoremA1.lean` | MA §3 | author | signed (Gemini, G-03) | audited (G-03); proved (G-43, CI 52209935267) |
| `T1-MA-ThmA2` | T1 | MA §3, Thm A(2) | `K̃ = √(det M) • M⁻¹` satisfies `adj K̃ = M` when `det M > 0` | `Challenge/MATheoremA2.lean` | `KS/MA/TheoremA.lean` | `Mutants/MATheoremA2.lean` | MA §3 | author | signed (Gemini, G-03) | audited (G-03); proved (G-43, CI 52209935267) |
| `T1-MA-ThmA3` | T1 | MA §3, Thm A(3) | Uniqueness up to sign: `adj K = M` and `det K ≠ 0` imply `K = sign(det K) • K̃`; `adj K' = adj K` iff `K' = ±K` | `Challenge/MATheoremA3.lean` | `KS/MA/TheoremA.lean` | `Mutants/MATheoremA3.lean` | MA §3 | author | signed (Gemini, G-03) | audited (G-03); proved (G-43, CI 52209935267) |
| `T1-MA-ThmA5` | T1 | MA §3, Thm A(5) | `M` PD iff `K̃` PD; `adj K` PD iff `K` or `-K` PD; never negative definite when `det M > 0` | `Challenge/MATheoremA5.lean` | `KS/MA/TheoremA.lean` | `Mutants/MATheoremA5.lean` | MA §3 | author | signed (Gemini, G-03) | audited (G-03); proved (G-43, CI 52209935267) |
| `T1-MA-ThmA5Sig` | T1 | MA §3, Thm A(5) | Indefinite signature `(+,-,-)` for symmetric `M` with `det M > 0`, `¬ M.PosDef`, and same signature for `K̃` | `Challenge/MATheoremA5Sig.lean` | `KS/MA/TheoremA5Sig.lean` | `Mutants/MATheoremA5Sig.lean` | MA §3 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T1-MA-Prop8.1` | T1 | MA §8.1, Prop 8.1 | Two polynomial forms `𝒯 = 2(det 𝕄)^{3/2} F`, `ℛ = √(det 𝕄) F 𝕄`, equivalence on `det 𝕄 > 0`, trace & cyclic identities, symmetric `W` & `tr(W ℙ) = 0` | `Challenge/MAProp81.lean` | `KS/MA/PolyForms.lean` | `Mutants/MAProp81.lean` | MA §8.1 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T2-Zeta` | T2 | §65; W3 | `ζ(-1) = -1/12`, so `S = δ^2/24 = -ζ(-1) δ^2/2` on the ceiling family | `Challenge/ZetaCeiling.lean` | `KS/Constants/Zeta.lean` | `Mutants/ZetaCeiling.lean` | W3 / §65 | pending | pending | queued |
| `T2-LastBit` | T2 | Prop 41.5; W3 | `S = 1/2 nat = 1/(2 ln 2) bits`, `0.72 < 1/(2 ln 2) < 0.73` | `Challenge/LastBit.lean` | `KS/Constants/LastBit.lean` | `Mutants/LastBit.lean` | W3 / Prop 41.5 | pending | pending | queued |
| `T2-S3Scalar` | T2 | MA §2.6 | Scalar harmonics on `S^3` at level `n` have multiplicity `n^2` | `Challenge/S3ScalarHarmonics.lean` | `KS/Spectra/S3.lean` | `Mutants/S3ScalarHarmonics.lean` | MA §2.6 | pending | pending | queued |
| `T2-Tension` | T2 | Thm 34j.3; row 113 | Given heat-kernel and ceiling hypotheses, `σ = 9/4` and `G Λ^2 = 6π` | `Challenge/TensionAlgebra.lean` | `KS/Constants/Tension.lean` | `Mutants/TensionAlgebra.lean` | §34j / row 113 | pending | pending | queued |
| `T2-FisherLadder` | T2 | §71; `test_312`, `test_314` | `d^2/(d+1) = (d/2)^2` iff `d = 3`; `rung(d)·rung(d-1) = d` iff `d = 3`; Fisher metric `(4d^2/(d+1)) δ` | `Challenge/ConformalFisherLadder.lean` | `KS/Constants/FisherLadder.lean` | `Mutants/ConformalFisherLadder.lean` | §71 | pending | pending | queued |
| `T2-S3TT` | T2 | MA §2.6 | TT harmonics on `S^3` at level `n ≥ 3` have multiplicity `2(n^2 - 4)` | `Challenge/S3TTHarmonics.lean` | `KS/Spectra/S3.lean` | `Mutants/S3TTHarmonics.lean` | MA §2.6 | pending | pending | queued |
| `T3-MA-Lem41` | T3 | MA §4.1, Lem 4.1 | The three symbol factors: `σ₂(D 𝕄)(ξ) h = -(1/2) adj₂(P h P)`, `adj₂` involutive, `D adj_K` polynomial form & `D adj_K(ξ⊗ξ) = adj₂(Q_ξ)`, `ker(ξ ∧ ·) = span{ξ⊗ξ}` | `Challenge/MALemma41.lean` | `KS/MA/Symbol.lean` | `Mutants/MALemma41.lean` | MA §4.1 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-ThmB` | T3 | MA §4.1, Thm B | Principal symbol: rank `2`, `ker σ(ξ) = {ξ⊙v} ⊕ span{Q_ξ}` (dim `4`), TT injectivity iff `ξᵀ T₁ ξ ≠ 0`, `Q_ξ ∝ P` for all `ξ` iff `K ∝ I` | `Challenge/MATheoremB.lean` | `KS/MA/Symbol.lean` | `Mutants/MATheoremB.lean` | MA §4.1 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Cor42` | T3 | MA §4.1, Cor 4.2 | `ker σ(ξ) = {ξ⊙v} ⊕ span{K}`, complement slice `S_ξ`, TT complementarity iff `ξᵀ T₁ ξ ≠ 0`, eigenvalue criterion `k₁+k₂ ≤ 0 ≤ k₂+k₃`, convex branch TT-admissible | `Challenge/MACor42.lean` | `KS/MA/Symbol.lean` | `Mutants/MACor42.lean` | MA §4.1 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-ThmC23` | T3 | MA §4.2, Thm C(2)–(3) | `rank τ₃ = 5` with 4 independent algebraic left-null identities; `g_q = M_K^q` of dim `(q+2)(2q+5)`; Cartan test `dim g₃ = 55`, `g_{3,1} = 19`, `g_{3,2} = 4`, `rank τ₄ = 12`, `dim g₄ = 78` | `Challenge/MATheoremC23.lean` | `KS/MA/SymbolProlong.lean` | `Mutants/MATheoremC23.lean` | MA §4.2 | signed (Claude, 21 Dec): independence of the four functionals added to `ma_theoremC2_rank5`, as C-03 asked | author (G-21) | audited (C-03; fixes checked 21 Dec); proved (G-43, CI 52209935267) |
| `T3-MA-Prop71` | T3 | MA §7.2, Prop 7.1 | Prefactor `𝒟 = (1/κ_mer) ∂_r ln(κ_mer/κ_sph)`, stationary iff `(κ_mer/κ_sph)' = 0`, `𝒟 ≡ 0` iff `Φ'² = A²(1 - C₀² Φ^{2c})` | `Challenge/MAProp71.lean` | `KS/MA/Shells.lean` | `Mutants/MAProp71.lean` | MA §7.2 | signed (Claude, 21 Dec): `hdΦ` dropped; vacuity instance `A = 1, Φ = sin` on `Ioo 0 π`, as C-03 asked | author (G-21) | audited (C-03; fixes checked 21 Dec); proved (G-43, CI 52209935267) |
| `T3-MA-Lem73` | T3 | MA §7.3, Lem 7.3 | Möbius chart unit normal `‖n̂‖² = 1`, `E > 0`, and exact chart flow `E'/E = -W · n̂` | `Challenge/MALemma73.lean` | `KS/MA/Shells.lean` | `Mutants/MALemma73.lean` | MA §7.3 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Prop76` | T3 | MA §7.3, Prop 7.6 | Lorentz model of a shell: `𝒬(V) = 1`, `-𝒬(V') = ‖W‖²`, `E = (1/2) ℬ(V, N)`, `𝒬(𝒴') = Φ'² - Φ²‖W‖²`, nesting iff `Φ' > Φ‖W‖` iff future-timelike | `Challenge/MAProp76.lean` | `KS/MA/Shells.lean` | `Mutants/MAProp76.lean` | MA §7.3 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Thm78` | T3 | MA §7.5, Thm 7.8(1)–(2) | Explicit immersion `X(r,u,φ)` has intrinsically round shells `r²[du²/(1-u²) + (1-u²)dφ²]`, lies in no affine 3-plane for non-linear `(f,g)`, rational curve unit speed & `g_{ru}` formula | `Challenge/MATheorem78.lean` | `KS/MA/Shells.lean` | `Mutants/MATheorem78.lean` | MA §7.5 | signed (Claude, 21 Dec): vacuity instances for (1), `g_{ru}` and (2), as C-03 asked | author (G-21) | audited (C-03; fixes checked 21 Dec); proved (G-43, CI 52209935267) |
| `T3-MA-Prop82` | T3 | MA §8.2, Prop 8.2 | Rank of `adj K` in `{3,1,0}` (never 2); `rank 𝕄 ≤ 1` silences `ℙ, d(det 𝕄), 𝒯, ℛ`; `rank 𝕄 = 2` gives `ℙ = m₁m₂ v⊗v ≠ 0` and `𝒯 = 0 ↔ d(det 𝕄) ∥ v` | `Challenge/MAProp82.lean` | `KS/MA/PolyForms.lean` | `Mutants/MAProp82.lean` | MA §8.2 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Thm86` | T3 | MA §8.4, Thm 8.6 | Rivertz's polynomials `r₁, r₂` under `S₃` frame relabellings span the same 6-dimensional subspace of `CurvJet3 → ℝ` as the six components of `W` | `Challenge/MATheorem86.lean` | `KS/MA/PolyForms.lean` | `Mutants/MATheorem86.lean` | MA §8.4 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Thm91` | T3 | MA §9, Thm 9.1 | Commuting `𝔰𝔲(2)_±` projections in `𝔰𝔬(4)`; adapted curvature splits into Gauss and Codazzi blocks, `F_{A^±} = P_±(F_Ω)`, flat iff Gauss and Codazzi vanish | `Challenge/MATheorem91.lean` | `KS/MA/Chiral.lean` | `Mutants/MATheorem91.lean` | MA §9 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Cor92` | T3 | MA §9, Cor 9.2 | When Gauss residual vanishes (`K = K̃` on `𝒰`), `𝔰𝔲(2)` labels of `F_{A^+}, F_{A^-}` are equal and opposite `∓(1/2) 𝒞`, recovering `𝒞 = label(F_-) - label(F_+)` | `Challenge/MACor92.lean` | `KS/MA/Chiral.lean` | `Mutants/MACor92.lean` | MA §9 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-MA-Prop93` | T3 | MA §9, Prop 9.3 | Conjugation by `R = diag(1,1,1,-1)` negates `K` and swaps `A^+ ↔ A^-` | `Challenge/MAProp93.lean` | `KS/MA/Chiral.lean` | `Mutants/MAProp93.lean` | MA §9 | signed (Claude, C-03, 20 Dec) | author (G-21) | audited (C-03); proved (G-43, CI 52209935267) |
| `T3-S3Vol` | T3 | W7; §35a | `∫ σ_3 = 2π^2` for round `S^3` | `Challenge/S3Volume.lean` | `KS/Constants/S3Volume.lean` | `Mutants/S3Volume.lean` | W7 / §35a | pending | pending | queued |
| `T3-MA-ThmE` | T3 | MA §6; §42.3 | Theorem E (linearisation at round sphere — category (c) in G-21; S5's `-K/1440` separate) | `Challenge/MALinearisation.lean` | `KS/MA/Linearisation.lean` | `Mutants/MALinearisation.lean` | MA §6 / §42.3 | pending | pending | queued |
| `T1-MB-Prop515` | T1 | MB §5.6, Prop 5.15 | Eigenvalues of `S(L) = -adj L + (1/2) σ₂(L) I`; double eigenvalue `ψ` gives `S(L) = ψ L - (1/2) ψ² I` | `Challenge/MBProp515.lean` | `KS/MB.lean` | `Mutants/MBProp515.lean` | MB §5.6 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T1-MB-Prop518` | T1 | MB §5.7, Prop 5.18 | `det(𝕄) det(g) = det(-G)`, Newton `𝒥(K) = -2 det K`, and Myers density `Q(-𝕄, K̃) = 4 √(det 𝕄)` on `det 𝕄 > 0` | `Challenge/MBProp518.lean` | `KS/MB.lean` | `Mutants/MBProp518.lean` | MB §5.7 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T1-MB-Cor520a` | T1 | MB §5.7, Cor 5.20a | For left-invariant `SU(2)` metrics in `𝒰`, Alexandrov–Fenchel deficit `w₂² - 3 w₁ w₃ = (3/2) A B C ‖𝕄^tf‖² ≥ 0`, zero iff `A = B = C` | `Challenge/MBCor520a.lean` | `KS/MB.lean` | `Mutants/MBCor520a.lean` | MB §5.7 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T1-MB-Thm32` | T1 | MB §3.1, Lem 3.1, Thm 3.2, Cor 3.3(2) | Pointwise farthest-point core: `K ≥ R⁻¹ I` gives `k_i ≥ R⁻¹`, `det K ≥ R⁻³`, `det(adj K) ≥ R⁻⁶ > 0`, equality at `R⁻¹ I`; Jung bound `125 / (8 d⁶) ≤ R⁻⁶` | `Challenge/MBTheorem32.lean` | `KS/MB.lean` | `Mutants/MBTheorem32.lean` | MB §3.1 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T1-MB-Prop81` | T1 | MB §8, Prop 8.1 | Parallel-hypersurface Steiner derivatives `H(0) = p₁`, `H'(0) = -p₂`, `H''(0) = 2 p₃`, and Newton identities for `σ₁, σ₂, σ₃` | `Challenge/MBProp81.lean` | `KS/MB.lean` | `Mutants/MBProp81.lean` | MB §8 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-HomogTable` | T2 | MB §4.2–§4.4, Cor 4.6, Table 1, Rem 4.12 | Milnor Koszul Ricci/`𝕄` formulas; `S³` `(1/4)I`, `SL̃₂` `-7/64`, `Nil` `-3/64`; `Ẽ(2)` and `E(1,1)` closed forms; unimodular `m₁ = m₂ = 0 → m₃ = 0` | `Challenge/MBHomogeneousTable.lean` | `KS/MB.lean` | `Mutants/MBHomogeneousTable.lean` | MB §4.2–§4.4 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-Ex49` | T2 | MB §4.3, Ex 4.9 | `Sol` Milnor `(1, -1, 0)`: `Ric = diag(0,0,-2)`, `𝕄 = diag(-1,-1,1)`, `det 𝕄 = 1`, `K̃ = diag(-1,-1,1)`, `|Cod K̃|² = 16`, nonzero components of modulus `2` | `Challenge/MBExample49.lean` | `KS/MB.lean` | `Mutants/MBExample49.lean` | MB §4.3 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-Ex411` | T2 | MB §4.4, Ex 4.11 | Berger spheres `(1/r, 1/r, r)`: `𝕄 = diag(r²/4, r²/4, 1 - 3r²/4)`, `det 𝕄 = r⁴(4-3r²)/64` (`> 0` iff `r < 2/√3`), `Cod(adj 𝕄)` factor `r³(r² - 1)` zero iff `r = 1` | `Challenge/MBExample411.lean` | `KS/MB.lean` | `Mutants/MBExample411.lean` | MB §4.4 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-BianchiIX` | T2 | MB §5.7, §7 Rem 7.3 | Bridge `milnorM (su2Lam A B C) = su2M A B C`; Bianchi IX `diag(1+e, 1, 1-e)` (`|e| < 1`) has `𝕄 > 0` iff `|e| < (√2 - 1)/2` | `Challenge/MBBianchiIX.lean` | `KS/MB.lean` | `Mutants/MBBianchiIX.lean` | MB §5.7, §7 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-Ex54` | T2 | MB §5.1, Ex 5.4 | Berger spheres (`0 < r < 2/√3`): `J(r) = 2π² r³ √(4 - 3r²) ≤ 2π²`, equality & critical point of `J²` only at `r = 1` | `Challenge/MBExample54.lean` | `KS/MB.lean` | `Mutants/MBExample54.lean` | MB §5.1 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-Ex62` | T2 | MB §6.1, Ex 6.2 | Radial graphs `r = 1 + ε cos(2χ)` (`0 ≤ ε < 1`): `k_sph > 0`, `N(0) = (1-ε)(1-5ε)`, unique root `z* ∈ (0,1)` past `ε = 1/5`, indefinite iff `ε > 1/5` | `Challenge/MBExample62.lean` | `KS/MB.lean` | `Mutants/MBExample62.lean` | MB §6.1 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-Thm520` | T2 | MB §5.7, Thm 5.20 | Left-invariant metrics on `SU(2)`: no indefinite branch; on `𝒰`, `(J / 2π²)² = 512 P₁P₂P₃(P₁+P₂)(P₂+P₃)(P₃+P₁) / ∏(S+P_i)² ≤ 1`, equality iff `A = B = C` | `Challenge/MBTheorem520.lean` | `KS/MB.lean` | `Mutants/MBTheorem520.lean` | MB §5.7 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T2-MB-Prop521` | T2 | MB §5.7, Prop 5.21 | Left-invariant metrics on `SU(2)` in `𝒰`: `X, Y, Z > 0`, `CS_Pont ∈ (-4, -2]`, normalized `(1/2) CS_Pont ∈ (-2, -1)` for non-round metrics | `Challenge/MBProp521.lean` | `KS/MB.lean` | `Mutants/MBProp521.lean` | MB §5.7 | signed (Claude, G-41, 26 Dec) | author (G-41, proved) | audited; proved (CI 51945129811) |
| `T3-MB-Thm64` | T3 | MB §6.2, Thm 6.4 | Fold-birth constants as `δ → 0⁺`: `a₁(1/5+δ) = -25δ/(4-5δ)`, `a₃(1/5) = 3/2`, `x₀ ~ (5/√18) δ^{1/2}`, `Δβ ~ (125/(9√2)) δ^{3/2}`, excess `~ (500/(9√2 π)) δ^{3/2}` | `Challenge/MBTheorem64.lean` | `KS/MB/FoldBirth.lean` | `Mutants/MBTheorem64.lean` | MB §6.2 | pending | author (G-41, sketched) | awaiting C-audit |
| `T4-Physics` | T4 | W4, W5 | `SO(4)` compact vs `SO(3,1)`, Wick rotation, lattice reflection positivity (Physlib) | `Challenge/PhysicsCore.lean` | `KS/Physics/Core.lean` | `Mutants/PhysicsCore.lean` | W4, W5 | pending | pending | queued |

## C-03 (Claude, 20 December 2026): G-21's definitions and fifteen challenge files

Method: every definition in `KS/Defs/MA.lean` read against MA §§4, 7, 8, 9; every statement read for quantifiers,
hypotheses, types and `x / 0 = 0`; and every statement tested true from an independent Python transcription of the
definitions (`working docs/current/ai_system_24nov26/c03_checks_20dec26/`): random instances on both branches for
§§3, 4.1, 8, 9; exact symbolic identities for §7; Theorem C's ranks and dimensions in exact rationals at five shape
operators (convex, indefinite, `diag(2,3,-3)`, umbilic, negative determinant; non-principal frames); Theorem 8.6's
span on random curvature 3-jets. Every statement is true. Twelve files and the five definition sections are signed;
three files go back to G-21 with the change each needs (`REVIEW_C03_20dec26.md`).

Convention recorded: `projPlus` is MA's `A^-` and `projMinus` MA's `A^+` (orientation `ε_{0123} = +1` on
`(e₁, e₂, e₃, N)`), with labels carrying `1/2`; docstrings of `su2Label` and `MACor92` corrected to say so.

For the mutation suite: these hypotheses are canon's but not needed, so their drop-mutants are true and are recorded,
not refuted: Lemma 4.1(2a) `hK` (the formula holds for every `K`); Proposition 8.1(1) `hMs`, `hdMs` (Proposition
8.1(2) and the cyclic identity do need them); and `det K ≠ 0` in Theorem B and Corollary 4.2 generalises canon's
`det K̃ > 0`, true on both signs.

## G-43 (Claude, 28 December 2026): the comparator's last four entries

Gemini's Run #7 (`52190448259`) passed everything but four comparator entries, all mechanical. Fixed on
`lean/ma-proofs-26dec26`, with every statement's text unchanged:
- `Challenge/MAAdjugateDiff.lean`, `MALemma41.lean`, `MAProp71.lean`: `import Mathlib` replaced by exactly the imports of
  their solution modules (`KS/MA/AdjugateDiff.lean`, `Symbol.lean`, `Shells.lean`). Their statements use `HasDerivAt` or
  `ContDiffOn`, and with all of Mathlib in scope the challenge elaborated their instances by a different path, so the
  comparator's syntactic check failed on byte-identical headers. Each challenge now elaborates in the same environment
  as its solution. The statements are as signed in C-03.
- `manifest.json`, `T3-MA-Thm86`: `KS.Defs.CurvJet3` out of `definition_names`. It is a structure in the audited
  `KS/Defs/MA.lean`, which challenge and solution import alike; the comparator compares definitions only.
- `lean-ci.yml`: `timeout-minutes` 60 (a full run with MA's 21 entries took 41 minutes).

Result (28 December): CI run 52209935267 green on the branch: build, leanchecker, Audit.lean (91 theorems, standard
axioms only), static check (83 files clean) and the comparator, 34 of 34 entries (MA 21, MB 13). Merged to main as f70f041–2952f52 (rebased onto main).
MA's 21 entries are proved; T3-MA-ThmE is still to be written and signed.
