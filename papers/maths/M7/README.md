# Verification bundle

**Paper.** J. Thrussell, *The total scalar curvature quermassintegral inequalities on non-convex hypersurfaces of Euclidean four-space* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017120](https://doi.org/10.5281/zenodo.25017120).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M7.pdf`, `paper/M7.md` | the paper and its source |
| `scripts/test_3048_m7_starshaped_sigma2_landscape.py` | exact symbolic $SO(3)$ & Hopf IBP, Poincaré + AM–GM, 4D isoperimetric, and hyperboloid curvature identities (`P1a`–`P1b`), six extreme non-convex $SO(3)$ rigidity graphs (`P2`, `C1`), Regime I Hopf counterexamples (`P3a`–`P3b`), finite-$(R, p)$ Regime IIa & non-star-shaped mean-convex spheres (`P4`, `P5`, `C3`), Regime IIb $R_g > 0$ folded funnel & sign-flipped $\tilde K$ control (`P6`, `C2`), and local stability + 4D cubic benchmark (`P7`) (12 checks) |
| `scripts/test_3049_m7_exact_hyperboloid_proofs.py` | exact Sturm real-root isolation certifying global $\sigma_1(\mathcal H) > 0$ on $t \ge 1$ for both rational hyperboloids (`P1`, `P2`), coordinate-free $\mathbb R^4$ log-sum-exp smoothing curvature identity & Hopf corner-ridge sum (`P3`), exact rational asymptotic cone+cap quotients at $c = 1, \tfrac{23}{20}, \tfrac{201}{200}$ (`P4`), exact Regime IIb algebraic / MCF-gradient / waist-curvature identities (`P5`), the threshold slope $c_A$ (exact) and barrier slope $c_{\min}$ (numerical) of Remark 4.2 and Open Problem 1 (`P6`), and three failing controls (`C1`–`C3`) (9 checks) |
| `scripts/test_3056_signed_kubota_and_simons_cones.py` | smoothed $SO(p)\times SO(q)$ hyperboloid $m$-convexity interpolation, waist ladder, and star-shaped $(n - 2)$-convex counterexamples in $E^4$ through $E^8$ (8 checks total; `P3`–`P5`, `C2`–`C3` serve M7 while `P1`–`P2`, `C1` serve M6) |
| `scripts/test_3130_m7_pair_cone_torus_and_imcf.py` | the pair cone (§5.4): Schur's polynomial and its sign (`P1`, `P2`), rates under inverse mean curvature flow by finite differences (`P3`), Theorem 5.4's steps on a non-convex sphere (`P4`), the round limit (`P5`), and controls (`C1`–`C3`) (8 checks) |
| `scripts/test_3131_pair_cone_m7.py` | Google's Gemini: Theorem 5.4's rearrangement, the cone's boundary under the flow, saddle lenses and a symmetric flow, mean curvature flow's non-monotonicity, controls (5 checks) |
| `RUN_LOG.txt` | verbatim output of all six scripts under `python3 -I` (49 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy` and `numpy`. The run log was produced with Python 3.13.18, SymPy 1.14.0, and NumPy 2.5.3 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`–`C3`) in its docstring before computing, prints `[PASS]` or `[FAIL]` for each check, and exits non-zero if any fails. Total runtime is about 11.0 seconds.

## Arithmetic

All algebraic, symbolic, Sturm-sequence, and rational-asymptote certificates in `test_3049` (`P1`–`P5`, `C1`–`C3`, and the exact half of `P6`) and `test_3048` (`P1a`–`P1b`) run in exact symbolic / rational arithmetic (SymPy), with no `nsimplify`. Floating-point Gauss–Legendre quadrature with explicit corner-angle splitting is used for the numerical landscape benchmarks in `test_3048` (`P2`–`P7`, `C1`–`C3`), all cross-checked against exact Gauss–Bonnet $W_3 = 2\pi^2$ and exact IBP formulas to $10^{-10}$–$10^{-16}$. As recorded in `test_3049`'s docstring under `First-run note`, negative control `C1` was re-posed after its first run to cleanly isolate the asymptotic cone barrier $c > 1$ with positive vertex slope $P(0) > 0$.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the scripts above. All errors remain the author's.
