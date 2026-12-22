# Verification bundle

**Paper.** J. Thrussell, *Kubota's integral-geometric formulas on hypersurfaces of Euclidean four-space: exact projection constants, the signed non-convex extension, fold excesses, and intrinsic branch signs* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017118](https://doi.org/10.5281/zenodo.25017118).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M6.pdf`, `paper/M6.md` | the paper and its source |
| `scripts/test_3047_m6_signed_kubota_R4.py` | symbolic Schur-complement & Reilly–Newton identities (`P1a`), exact $S^2_x$ averages (`P1b`), exact 4D capsule Steiner expansion & all 7 $\mathbb R^4$ Kubota formulas for $q = 3, 2, 1$ (`P2a`–`P2b`), triaxial 4D ellipsoid benchmark (`P3`), folded radial graph $r(\chi) = 1 + 0.40\cos(2\chi)$ pointwise Stokes bridge in 3-component & 1-component cusped regimes (`P4-setup`, `P4a`), $S^3$-averaged signed Kubota for $W_0$–$W_3$ including 1D signed slice breadth (`P4b`), exact fold excesses (`P4c`), intrinsic $\mathcal U$-branch transformation (`P5`), and three failing unsigned/branchless controls (`C1`–`C3`) (13 checks) |
| `scripts/test_3056_signed_kubota_and_simons_cones.py` | all-dimension $E^{n+1}$ generating-function Newton–Schur identity, signed Kubota, fold excess $2\binom{n-1}{r}\omega_{n-1}$, branch-sign parity & dumbbell control (8 checks total; `P1`, `P2`, `C1` serve M6 while `P3`–`P5`, `C2`–`C3` serve M7) |
| `RUN_LOG.txt` | verbatim output of both scripts under `python3 -I` (21 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1a`, `P1b`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy`, `numpy`, and `scipy`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

The script registers its claims (`P1a`, `P1b`, …) and negative controls (`C1`–`C3`) in its docstring before computing, prints `[PASS]` or `[FAIL]` for each check, and exits non-zero if any fails. Total runtime is about 7.3 seconds.

## Arithmetic

All Schur-complement, Reilly–Newton, spherical-average, Steiner-tube, four-dimensional capsule Kubota, and intrinsic branch-sign identities (`P1a`, `P1b`, `P2a`, `P2b`, `P5`) are verified in exact symbolic arithmetic (SymPy), with no `nsimplify`. Floating-point Gauss–Legendre quadrature with explicit splitting at shadow, cusp, and seam bifurcation angles is used for the triaxial 4D ellipsoid (`P3`, max relative error $1.701 \times 10^{-14}$) and the folded radial graph (`P4-setup`, `P4a`–`P4c`, `C1`–`C3`, pointwise error $8.481 \times 10^{-16}$ and $S^3$-averaged error $4.417 \times 10^{-12}$). As recorded in the script docstring under `First-run note`, quadrature grids and bifurcation splits were refined after the first run without weakening any mathematical claim.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run this verification script. Every load-bearing claim is gated by the script above. All errors remain the author's.
