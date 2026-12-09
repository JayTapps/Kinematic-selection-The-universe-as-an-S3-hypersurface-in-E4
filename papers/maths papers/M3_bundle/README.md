# Verification bundle

**Paper.** J. Thrussell, *The quermassintegral ladder of convex hypersurfaces in Euclidean four-space: exact Alexandrov–Fenchel deficits, the depressed Steiner cubic, and Noether conservation laws* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017112](https://doi.org/10.5281/zenodo.25017112).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M3.pdf`, `paper/M3.md` | the paper and its source |
| `scripts/test_623_gemini_extensions_one.py` | parallel-flow concavities $(W_0^{1/3})'' \le 0$, $(W_1^{1/2})'' \le 0$, $(\ln W_0)'' \le -\tfrac{1}{3}((\ln W_0)')^2$ and $W_2^3/W_0 \ge 108\pi^4$ (8 checks total; P4, P7 serve M3) |
| `scripts/test_633_flat_ambient_forced.py` | curved space-form Riccati–Steiner chain $d(\sigma_k dV)/dr = [(k+1)\sigma_{k+1} - c(4-k)\sigma_{k-1}]dV$ and uniqueness of flat $E^4$ (6 checks total; P1–P4 serve M3) |
| `scripts/test_661_the_steiner_quartic.py` | Steiner quartic $V(\delta)$, Newton's inequalities = Brunn–Minkowski + both AF inequalities, fourfold zero at the round sphere, linear complex-root splitting under zonal deformations, $4$-cube & parallel-body four real zeros, $2$D control (6 checks) |
| `scripts/test_662_lift_and_corrugation.py` | radial-graph volume density, fixed-$4$-volume second variation $(|\nabla h|^2 - 3h^2)/2$, $SO(4)$ helicity-$s$ degeneracies $n^2 - s^2$ and Weyl character check (5 checks) |
| `scripts/test_3001_item1_J_gradient.py` | shared exact rational 4-jet library imported by `test_3020` (7 checks) |
| `scripts/test_3017_items_6_to_13.py` | exact all-amplitude polynomial verification of $W_2^2 - 3W_1W_3$ and $O(\varepsilon^2)$ ratio $a^2$ for $W_1^2 - 3W_0W_2$ (9 checks total; P5, C2 serve M3) |
| `scripts/test_3018_smarr_measure_bridge.py` | finite-amplitude multi-mode spectral identity $W_2^2 - 3W_1W_3 = 6\pi^2 a^2\int\zeta(B^2-4)\zeta\,d\nu$ and negative controls (7 checks total; P1, C1–C2 serve M3) |
| `scripts/test_3019_ext6_cubic_AF_and_mellin.py` | Reilly adjugate pairing $\int\det L_\zeta = \tfrac{1}{3}\int\zeta\sigma_2(L_\zeta)$, exact all-amplitude $W_1^2 - 3W_0W_2$, and Ferus skewness pairing $\mathcal C_3 = -\tfrac{2}{3}\int\tilde\varphi(B^2-4)\tilde f$, controls (7 checks total; P1–P3, C1–C2 serve M3; also imported by `test_3020`) |
| `scripts/test_3020_ext7_noether_ladder.py` | Noether's $16 + 3$ laws, depressed Steiner cubic & $(I_2, \mathcal C_3)$, zonal prolate/oblate sign split, fourth-order $\nabla W_1$ & Bianchi $\operatorname{div}\nabla W_1 = 0$ & realizable $D_B\cdot K = 0$, TT ladder $\lambda_0\dots\lambda_3$ & shared AF Hessian $\tfrac{3}{4}(n^2-1)^2$ & $\zeta$-traces, Milnor AF square, controls (14 checks total; P1–P8, C1–C3 serve M3) |
| `RUN_LOG.txt` | verbatim output of all nine scripts under `python3 -I` (69 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy`, `numpy`, and `mpmath`. The run log was produced with Python 3.13.18, SymPy 1.14.0, NumPy 2.5.3, and mpmath 1.3.0 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`, …) in its docstring before computing, prints `[PASS]`/`[FAIL]` (or `PASS  `/`FAIL  ` in `test_633`, `test_661`, `test_662`) for each check, and exits non-zero if any fails. Total runtime is about 2.5 minutes (dominated by `test_623` at 108 seconds).

## Arithmetic

All spherical-harmonic polynomial integrations, Reilly identities, depressed-cubic and Ferus-pairing checks, Noether I/II jet calculations, TT eigenmodes, $\zeta$-traces, space-form Riccati–Steiner laws, and Milnor Koszul checks are exact rational (`fractions.Fraction`) or exact symbolic (SymPy) arithmetic, with no `nsimplify`. Arbitrary-precision `mpmath` (30–40 digits) is used for the zonal Steiner-quartic roots and $4$-cube sign changes in `test_661` and the spectral zeta cross-check in `test_662` P4.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the scripts above. All errors remain the author's.
