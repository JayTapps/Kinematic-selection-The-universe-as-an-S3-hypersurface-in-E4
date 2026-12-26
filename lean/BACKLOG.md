# Lean backlog

The papers' results that Gemini can state and prove in Lean without a person on hand, in the order to take them (Jay,
26 December: "queue up all the papers and theorems we can try for first without human help ... go through the list
methodically, not all at once"). Card G-44 in `QUEUE.md` runs it. Only Claude edits this file on main and ticks an item
when its review is merged.

## What qualifies

A result goes on this list when its statement and proof live where Mathlib already reaches:
- pointwise linear algebra: shape operators as symmetric matrices, adjugates, Cayley–Hamilton, signatures;
- polynomial and rational identities and inequalities in a few variables (`ring`, `linear_combination`, `nlinarith`,
  `polyrith`, `positivity`);
- explicit families: closed forms in one or two variables, their derivatives, extrema, limits and definite integrals
  of elementary functions;
- exact constants: π², values of ζ and of Hurwitz's ζ at non-positive integers, Bernoulli numbers, Γ, bounds on
  `Real.log 2`, ball volumes;
- finite counting: dimensions of polynomial spaces, multiplicities, equation counts.

Physical premises enter as named hypotheses, as LEAN_PLAN's tension row does ("given the heat-kernel and ceiling
relations, σ = 9/4 and GΛ² = 6π"). Lean then shows the step from premises to result is airtight.

What waits for the geometry layer (`GEOMETRY_DESIGN.md`) or for analysis Mathlib does not have, and so is not on this
list: closed hypersurfaces and the Gauss map's degree, curvature tensors on a manifold, integrals over a manifold,
Alexandrov–Fenchel for bodies, elliptic estimates, Banach-manifold structure, flows, spectral asymptotics beyond explicit
sums. Each item names what it leaves out.

## How each item runs

The MB layer (G-41) is the model: definitions with sanity examples in `KS/Defs/<paper>.lean`; challenge files with the
paper's statement quoted in the docstring and a vacuity example; proofs in `KS/<paper>/`; mutants; manifest entries;
`AUDIT.md` rows with Gemini as author; a Python cross-check of every statement against the paper's tests, under
`python3 -I`, printing PASS/FAIL; a HANDOFF listing what is proved, what is stated but open (the exact goals), and what is
not stated and why. Claude audits the statements, signs second and merges. Statements are fixed once signed.

## The list

Ticks: `[ ]` open, `[~]` on a branch, `[r]` waiting for Claude's review, `[x]` merged.

0. `[~]` **MA's proofs** (card G-43). The 21 signed challenges, 61 theorems: T0 and T1 first, then T3.

1. `[ ]` **The constants and counts** (LEAN_PLAN's T2 rows; W3, §65, Prop 41.5, row 113, §71, MA §2.6). Mathlib
   reaches all of it.
   - ζ(−1) = −1/12, so S = δ²/24 = −ζ(−1)δ²/2 on the ceiling family (`riemannZeta_neg_nat_eq_bernoulli`).
   - The last bit: S = 1/2 nat = 1/(2 ln 2) bits, with 0.72 < 1/(2 ln 2) < 0.73 (`Real.log_two_gt_d9`, `Real.log_two_lt_d9`).
   - The tension's algebra: from the heat-kernel and ceiling relations as hypotheses, σ = 9/4 and GΛ² = 6π
     (Theorem 34j.3; state the hypotheses exactly as canon writes them).
   - The conformal Fisher ladder's algebra: rung(d) = d²/(d+1); rung(d) = (d/2)² iff d = 3, and
     rung(d)·rung(d−1) = d iff d = 3, among positive reals (and the third characterisation of M5 Theorem 3.2).
   - Multiplicities on S³: the scalar count n² and the TT count 2(n² − 4) for n ≥ 3, first as the counting identities
     (dim of homogeneous polynomials of degree k in four variables is C(k+3, 3), so C(n+2, 3) − C(n, 3) = n²); the
     dimension of harmonic polynomials as a `finrank` is a stretch goal (it needs the Laplacian onto P_{k−2}).
   - Vol(S³) = 2π² from Mathlib's ball volume in `EuclideanSpace ℝ (Fin 4)` (the sphere from the ball), for
     ∫σ₃ = 2π² on the round S³ (W7, §35a).
   - ζ_TT(0) = 10 (M4 Theorem 3.1): the regularised sum of 2(n² − 4) over n ≥ 3 is 2(ζ(−2) − 5) − 8(ζ(0) − 2) = 10,
     with `riemannZeta` at 0 and at −2; and 10 = dim SO(4, 1).

2. `[ ]` **S7, why three** (S7 Theorem A, Propositions 2.1, 2.2, 3.1, 4.1, Theorem 5.1, Proposition 6.1).
   - Proposition 2.1: σ₂I − σ₁K + K² = adj K for every 3×3 K (Cayley–Hamilton), and the identity fails for some K in
     every other dimension n ≥ 2 (an explicit diagonal counterexample for each n ≠ 3, stated for all n).
   - Proposition 2.2: n²(n² − 1)/12 = n(n + 1)/2 iff n = 3 for integers n ≥ 2 (in ℚ, or cleared of fractions, to keep
     clear of ℕ's division and subtraction); and where det(−G) > 0,
     K = adj(−G)/√det(−G) solves adj K = −G, up to sign (MA Theorem A(2) and (3) on main once G-43 lands; cite them).
   - Proposition 3.1's algebraic part: σ_{n−2} is linear in its argument iff n = 3 (degree n − 2), as a statement
     about the polynomial map on symmetric matrices.
   - Proposition 4.1: ((n − 1)/2)² − n(n − 1)/6 = (n − 1)(n − 3)/12, zero exactly at n = 1 and n = 3.
   - Theorem 5.1: (d − 2)(2d − 3) r(d)/(2d) with r(d) = √π Γ((d+1)/2)/Γ(d/2) equals 1 exactly at d = 3 and increases
     with d, on integers d ≥ 2 (Γ's recurrence and monotonicity of the ratio).
   - Proposition 6.1: the rationality-at-d = 3 statement where it reduces to Γ values at half-integers.
   - Each item of Theorem A that is one of the above is stated as that; the rest are named in the HANDOFF.
   - Not stated: Theorem 3.3 and 3.4 (heat-trace coefficients), Proposition 3.2's integral identity.

3. `[ ]` **M5, the Fisher ladder; G2 §4** (M5 Theorems 3.1, 3.2, 4.2(1), Proposition 3.1a; G2 Propositions 4.1, 4.2).
   - Theorem 3.1: W(a) = (d − 1)Σaᵢ; D*(a) = L − R_eff > 0; the sharp extremal ratio (AM–HM), with equality cases.
   - Proposition 3.1a: the interior maximiser pᵢ = ½ − ((d − 2)/2)(R_eff/aᵢ) and Q*_d = L − (d − 2)R_eff when every
     aᵢ > (d − 2)R_eff; the crossing with τ(K_d) = d²/4 only at d = 3.
   - Theorem 3.2: the three characterisations of d = 3 (shared with item 1; prove each once, cite it here).
   - Theorem 4.2(1): N₃(X) = X⁴/(16a), from ∫₀^X n²√(X² − n²) dn = πX⁴/16 (interval integrals, FTC).
   - G2 Propositions 4.1 and 4.2 are the same tripod and d-star facts: state them as corollaries.
   - Not stated: Theorem 2.1's Fisher metric (an integral over Sᵈ), Proposition 2.2, Theorem 4.1's asymptotics,
     Theorem 4.2(2) for all d (Beta functions: a stretch goal).

4. `[ ]` **M9, three-manifolds in space forms** (Lemma 2.1, Theorem 4.1, Corollary 4.2, Theorem 5.1, Theorem 6.1,
   Proposition 4.4, Theorem 6.2). Builds on MB's Milnor layer (`KS/Defs/MB.lean`).
   - Lemma 2.1: the algebraic Gauss reduction adj K = 𝕄_κ, pointwise, the shifted form of MA Theorem A.
   - Theorem 4.1: which left-invariant metrics on SU(2) (positive Milnor constants λ) admit K with adj K = 𝕄_κ, by κ,
     as algebra on λ and κ; Corollary 4.2 for the Berger family λ = (2/r, 2/r, 2r): r = 1 and κ ≤ 1, or r = 2 and κ = 4.
   - Theorem 5.1 and Theorem 6.1: the classification and the table, row by row, as algebra on Milnor constants.
   - Proposition 4.4: Cartan's family's Chern–Simons value in closed form (MB Proposition 5.21's normalisation).
   - Theorem 6.2: the explicit map Sol → H⁴(−1) satisfies the metric and normal equations (calculus with exp).
   - Not stated: Proposition 2.4 and Corollary 6.3 (closed manifolds), Theorem 3.1 and Proposition 3.2 (integrals).

5. `[ ]` **M1, the Einstein volume** (Proposition 4.3, Proposition 5.2, Theorem 3.6(1), Theorem 5.1(1), Theorem 3.2's
   integrals, Proposition 3.5's arithmetic).
   - Proposition 4.3: the Milnor summary and the exact Alexandrov–Fenchel deficit square (MB Corollary 5.20a's
     neighbour: reuse its definitions).
   - Proposition 5.2: the Milnor gravitational Chern–Simons closed form and its Schur positivity; the Berger case.
   - Theorem 3.6(1): pointwise parallel-motion invariance, κᵢ/(1 − tκᵢ) identities for σ_k.
   - Theorem 5.1(1): the pointwise chiral sum identity, if it is algebra in the frame (say which in the HANDOFF).
   - Theorem 3.2: the three tubes' curvature totals as explicit integrals in the tube parameters, independent of the
     radii; Proposition 3.5's floors 2π²(1 + g) as arithmetic.
   - Not stated: Theorems 3.1, 3.3, 3.4 (degree, closed surfaces and curves), 4.1, 4.2, 6.1, Proposition 6.3.

6. `[ ]` **M3, the quermassintegral ladder** (Theorem 3.2, Theorem 3.1's algebra, Theorem 4.3(1), Proposition
   4.2(1)'s calculus, Theorem 5.2's counts).
   - Theorem 3.2: the Steiner quartic's two forms; Newton's inequalities for a real-rooted quartic (if Mathlib lacks
     them, prove the quartic case through Rolle); the real-zero statement.
   - Theorem 3.1: the depressed Steiner cubic and u_crit as polynomial algebra.
   - Theorem 4.3(1): along κᵢ' = −(κᵢ² + c), the pointwise identity for each k, and the uniqueness of c = 0 as
     Theorem 4.3 states it.
   - Proposition 4.2(1): the AF inequalities as concavity of W₀^{1/3} and W₁^{1/2} along the parallel flow, as calculus
     on the Steiner polynomials.
   - Theorem 5.2: d_TT(n) = 2(n² − 4), eigenvalues n² − 3, and the ζ-traces as Hurwitz values.
   - Not stated: Theorems 2.1, 2.2, 4.1, 5.1 (integrals on hypersurfaces).

7. `[ ]` **M4, the linearised operator on odd spheres** (Theorem 3.1, Theorem 4.1, Theorem 5.1's counts).
   - Theorem 3.1: ζ_TT(0) = 10 (from item 1) and the exact rule for its shifts, on the even-power multiplier class, as
     a statement about Hurwitz values.
   - Theorem 4.1: zero multiplicative anomaly and odd-power cancellation for even polynomial multiplicities, as algebra
     on ζ_H(−2j, N₀) = −B_{2j+1}(N₀)/(2j + 1).
   - Theorem 5.1: ζ_TT^(n)(0) = dim SO(n + 1, 1) for odd n, and the uniqueness of n = 3, where they are sums.
   - Not stated: Theorems 2.1, 2.2, 3.2, 4.3, 5.2 (operators on S³); Theorem 4.2's determinants (ζ' values) unless
     Mathlib has the derivative values it needs.

8. `[ ]` **M10, degenerate and folded realizations** (Theorem 2.1's pointwise core, Proposition 2.2, Theorem 5.1(2)).
   - Theorem 2.1: on det 𝕄 > 0, R ≥ 0 gives 2-convexity and TT-ellipticity, pointwise, on both branches.
   - Proposition 2.2: the spherically symmetric R ≥ 0 families and the Flamm paraboloid's total absolute curvature,
     as explicit integrals.
   - Theorem 5.1(2): the A_{2m−1} onset hierarchy's exponents and constants on the explicit families.
   - Not stated: Theorem 3.1 (spinors), Theorem 4.1 (jets across a fold, a stretch goal), Proposition 5.2.

9. `[ ]` **M8, the realizable set's local geometry** (Proposition 3.1, Theorem 7.1(1), Theorem 7.3's pointwise
   sandwich, Theorem 8.1, Proposition 8.2).
   - Proposition 3.1 and Theorem 7.1(1): the principal symbols, pointwise in MA's symbol language (`KS/Defs/MA.lean`),
     and the parabolic threshold at α = 1/2.
   - Theorem 7.3: the pointwise eigenvalue sandwich in k_min, k_max and the condition number.
   - Theorem 8.1: the DeWitt supermetric's cone laws, pointwise quadratic-form signatures.
   - Proposition 8.2: the causal-cone crossing on r(χ) = 1 + ε cos 2χ (MB Example 6.2's family, reuse it).
   - Not stated: Lemma 2.1, Theorems 2.2, 2.3, 4.1, 4.2, 5.1–5.3, 6.1 (global analysis), Proposition 3.2.

10. `[ ]` **M6, Kubota's formulas** (Lemma 3.1, Proposition 6.1, Proposition 6.3(1), Theorem 2.1's constants; G2
    Lemma 3.1's constants).
    - Lemma 3.1: the Schur complement and the projected Newton-flux identity, pointwise.
    - Proposition 6.1: branch-sign separation of the integrands on 𝒰, pointwise.
    - Proposition 6.3(1): the generating-function Newton–Schur identity in every dimension.
    - Theorem 2.1 and G2 Lemma 3.1: the seven constants as ratios of ball volumes (Mathlib's κ_n), not the formulas.
    - Not stated: Theorems 3.2, 4.1, 5.1 (integrals over hypersurfaces and projections).

11. `[ ]` **M7, total scalar curvature inequalities** (Proposition 1.1, Theorem 5.1(1), Proposition 5.3, Lemma 3.1).
    - Proposition 1.1: Q_A ≥ Q_B^{4/3} from the quermassintegral relations it uses, taken as hypotheses.
    - Theorem 5.1(1): automatic 2-convexity for R ≥ 0, pointwise (shared with item 8; prove once).
    - Proposition 5.3: m-convexity interpolating linearly on the smoothed SO(p)×SO(q) hyperboloids, as algebra.
    - Lemma 3.1: the SO(2)×SO(2) integration by parts on an arclength meridian, as one-variable calculus.
    - Not stated: Theorems 2.1, 3.2, 4.1, 4.3 (global constructions; their numerics stay in the tests).

12. `[ ]` **M2, the conformal Codazzi equation** (Proposition 3.1(2), Theorem 5.1(1), Theorem 4.2's algebra,
    Proposition 8.1(1), Theorem 3.2 if it goes through).
    - Proposition 3.1(2): the algebraic shift identities.
    - Theorem 5.1(1): P(L) = 3L² − 2σ₁L + σ₂g = L² − 2S(L) and its trace, pointwise.
    - Theorem 4.2: the gap factors H₁, H₂, H₃ and their algebra.
    - Proposition 8.1(1): p'(L) has alternating signature (⌈n/2⌉, ⌊n/2⌋) for n distinct eigenvalues (interlacing).
    - Theorem 3.2: homogeneous cubics on S³, stated on polynomials in ℝ⁴ if the Codazzi condition can be written
      without the sphere's connection (a stretch goal; say in the HANDOFF).
    - Not stated: Propositions 2.1–2.3, Theorems 3.3, 4.1, 5.2, 6.1, 6.2, 7.1, 7.2 (PDE on manifolds).

13. `[ ]` **N1, the zeros** (Propositions 2.1, 2.3, 9.1, 7.1; Lemma 4.0 and Theorem 4.2 as stretch goals).
    - Proposition 2.1: only the scalar on S³ has a multiplicative count, from the explicit level counts
      (f(2)f(3) = 120 ≠ 196 = f(6) for S⁵'s re-indexed count, and so on).
    - Proposition 2.3: ln n − ln √(n² − 1) = Σ n^{−2k}/(2k) = I₁(ln n), from Mathlib's log series.
    - Proposition 9.1: W_m W_n = W_{mn}, and W_p(f) ≡ f^p mod p on ℤ[z, z⁻¹].
    - Proposition 7.1: the Hankel determinant's split into parts with none, one or both of x± occupied.
    - Results that use RH take Mathlib's `RiemannHypothesis` as a hypothesis, so they can be discharged later by
      importing the Lean proof of RH (leanprover-community/riemann-hypothesis) once its toolchain matches ours.
    - Not stated: Theorems 4.1, 4.3, 5.1, 5.2, Propositions 2.2, 5.3, 6.2 (analysis on the explicit formula).

14. `[ ]` **MB's remainder.** Theorem 6.4 (the sketch in `KS/MB/FoldBirth.lean`: the constants as limits as δ → 0⁺),
    the `MBFoldBirth` definitions for the audit (AUDIT row 34), and the two docstring notes from the G-41 review
    (Corollary 4.6: other pairs by permuting λ; Example 4.11: the Codazzi values are adj 𝕄's).

15. `[ ]` **S6's backbone** (§2): Branson's powers on S³ as products of shifted eigenvalues, where they are polynomial
    identities in the level n. Short; the rest of S6 is synthesis and is not stated.

16. `[ ]` **The physics map** (a document, no new Lean). For each physics paper (W1–W8, S1–S7, R3, G1, G2), a table of
    its exact steps: which are now a signed Lean theorem (file and name), which reduce to one plus named physical
    premises (write the premise), and which need the geometry layer. Saved as `lean/PHYSICS_MAP.md`.

## With people

These need decisions with Claude and Jay before any code.

- **The geometry layer** (`GEOMETRY_DESIGN.md`): hypersurfaces in E⁴, the second fundamental form, Gauss's and
  Codazzi's equations as theorems. 2026's Lean work to build on: Mathlib's Levi-Civita connection and Riemannian
  modules, TauCeti's curvature tensors, the Lean formalization of Hamilton's three-manifold theorem. First question:
  does our pin (Physlib's Mathlib `fc4f59e5`) have them, and what would moving the pin cost MA's and MB's files.
- **Reflection positivity** (W4, W5, S-rows): stating KS's positivity results against the Osterwalder–Schrader
  framework formalized this year (OSforGFF; the P(φ)₂ cylinder project), if it builds on our pin.
- **RH for N1:** importing the Lean proof, when the toolchains match.
