# Verification bundle

**Paper.** J. Thrussell, *Degenerate and folded realizations in Euclidean four-space: nonnegative scalar curvature and 2-convexity, the chiral spinor Weitzenböck identity, 1-jet fold-seam recovery, and the $A_{2m-1}$ fold-birth hierarchy* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017126](https://doi.org/10.5281/zenodo.25017126).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M10.pdf`, `paper/M10.md` | the paper and its source |
| `scripts/test_355_J_stationary_quartic_sign_isolated_onset.py` | isolated Morse onset integral (`P3`) and smooth embedded $S^2\times S^1$ circle-tube & scope examples (`P4`) (4 checks total; P3–P4 serve M10) |
| `scripts/test_666_R_nonnegative_TT_elliptic.py` | symbolic & $2\times 10^5$-draw proof of $R \ge 0 \implies T_1$ definite ($2$-convex & $TT$-elliptic), exact $c < \min(a,b)$ boundary controls, and spherical $R \ge 0$ profiles (4 checks) |
| `scripts/test_3039_ext_e_posR_spinors_seams_folds.py` | $R \ge 0$ & complete Flamm $J = 2\pi^2$, off-shell chiral spinor Weitzenböck identity on non-homogeneous $O(2)\times O(2)$ metrics, frame-independent $1$-jet fold-seam recovery & tight $S^2\times S^1$ tube ($J = 4\pi^2$), Codazzi-constrained codim-$6$ jet count, exact $A_{2m-1}$ onset hierarchy & 3D quadrature, and 4 failing controls (13 checks) |
| `scripts/test_3057_witten_spinors_and_grassmannian_skyrmions.py` | chiral Witten boundary-mass identity $4\pi(m_{\rm ADM} - 2c^2)$, exact all-$r$ Flamm parallel spinor $\psi_{\rm par}$, Codazzi curvature, and Brill–Witten / $\|DF(h^{TT})\|^2$ split (8 checks total; `P1`–`P3`, `C1` serve M10 while `P4`–`P5`, `C2`–`C3` serve M1) |
| `RUN_LOG.txt` | verbatim output of all four scripts under `python3 -I` (29 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy`, `numpy`, and `mpmath`. The run log was produced with Python 3.13.18, SymPy 1.14.0, NumPy 2.5.3, and mpmath 1.3.0 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and controls (`C1`, …) in its docstring before computing, prints `[PASS]`/`[FAIL]` (or `PASS  `/`FAIL  ` in `test_666`) for each check, and exits non-zero if any fails. Total runtime is about 1.9 minutes (dominated by `test_355` P2's companion conformal-quartic calculation at 99 s; `test_666` + `test_3039` together run in 13.4 s).

## Arithmetic

All curvature, Newton-tensor, Pauli-matrix chiral Weitzenböck, frame-independent seam-jet, $S^2\times S^1$ tube, Codazzi jet-rank, and $A_{2m-1}$ integral checks use exact symbolic SymPy arithmetic (no `nsimplify`). High-precision numerical quadrature verifies $J(\mathrm{Flamm}_{\rm complete}) = 2\pi^2$ to `3.55e-15` and the perturbed $3$D $A_{2m-1}$ asymptotics (`m = 1, 2, 3`) to relative error `< 6e-6` at $\delta = 10^{-8}$.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the scripts above. All errors remain the author's.
