# Verification bundle

**Paper.** J. Thrussell, *Local geometry of the realizable set, variational stability of the Einstein volume, and the DeWitt cone on three-manifolds* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017122](https://doi.org/10.5281/zenodo.25017122).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M8.pdf`, `paper/M8.md` | the paper and its source |
| `scripts/test_3034_ext_bc_variational_symbol_coercivity.py` | 4th-order principal symbol of $J''$, exact $Y(g)$ identities, global $J'_g$, normal-variation identity on Bianchi IX / Berger / $O(2)\times O(2)$, Theorem 4.1 algebraic core, $\mathcal L_{g_0}$ symbol rank on $\mathcal U_+$ vs $\mathcal U_-$, 4-term sum-of-squares symbol norm on $S_\xi$ (17 checks) |
| `scripts/test_3037_ext_d1_global_j_flow_ym.py` | 2nd-order Fourier symbol of $\partial_t g = -\tilde K$, double eigenvalue & $K_\perp$ zero mode, volume-preserving Berger flow, sharp chiral Yang–Mills sandwich (13 checks total; P3, P4, C1a–C1b serve M8 while P1–P2 serve M1) |
| `scripts/test_3042_m8_dewitt_cones_and_flow_threshold.py` | DeWitt supermetric Lorentzian signature & $G_{\rm DW}(2\varphi K, 2\varphi K) = -4\int\varphi^2 R\,dV$, exact equatorial three-threshold ladder $\varepsilon = \tfrac15, \tfrac{3}{11}, \tfrac13$ and transverse light-cone crossing on [MB, Example 6.2], $\alpha$-interpolated cross-curvature flow eigenvalues & $\alpha = \tfrac12$ threshold, Lemma 2.1 / Theorem 2.2 / Proposition 3.2(3) algebra, full $13\times 6$ Douglis–Nirenberg symbol rank on $\mathcal U_+$ and $\mathcal U_-$ (15 checks) |
| `RUN_LOG.txt` | verbatim output of all three scripts under `python3 -I` (45 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy` and `numpy`. The run log was produced with Python 3.13.18, SymPy 1.14.0, and NumPy 2.5.3 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`, …) in its docstring before computing, prints `[PASS]` or `[FAIL]` for each check, and exits non-zero if any fails. Total runtime is about 77 seconds.

## Arithmetic

All algebraic, symbol, curvature, DeWitt, and flow identities are verified in exact symbolic arithmetic (SymPy), with no `nsimplify`. Non-homogeneous integral checks (`test_3034` P3 and `test_3037` P4b, plus the M1 checks P1b–P1c and P2b in `test_3037`) use floating-point quadrature at tolerances $10^{-10}$–$10^{-13}$ as documented in each script. Where two checks in `test_3034` (`P2c` and `P3`) were re-posed after their first run, the script docstring records the original run and exact reason.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing algebraic and analytic-symbol claim is gated by the scripts above. All errors remain the author's.
