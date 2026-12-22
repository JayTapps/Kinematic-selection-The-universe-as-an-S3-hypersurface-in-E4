# Verification bundle

**Paper.** J. Thrussell, *The conformal Fisher ladder $d^2/(d+1)$: spherical Cauchy families, $d$-leg tripod extrema, spectral bathtub inequalities, and characterisations of dimension three* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017116](https://doi.org/10.5281/zenodo.25017116).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266); [S1] DOI [10.5281/zenodo.24322817](https://doi.org/10.5281/zenodo.24322817).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M5.pdf`, `paper/M5.md` | the paper and its source |
| `scripts/test_311_native_17.8_shape_fisher_polya.py` | intra-shell quadrupole Fisher law $\tfrac{2}{3}n^2$ on $S^3$ and upper-half-space spherical Cauchy Fisher metric $\frac{d^2}{d+1}(ds^2+|dX|^2)/s^2$ ($d = 2, 3, 4$) (15 checks total; P2–P3 serve M5) |
| `scripts/test_312_conformal_fisher_and_sigma.py` | general-$d$ Weyl–Seeley coefficients $c_0(d), c_2(d)$, bathtub step minimality, dimension rationality scan, Möbius invariance and $r \to 1^-$ diagonal KL concentration of $(4\pi^2\sigma|x-y|^2)^{-1}$, and dual $\ell = 1$ tilt Fisher readings (15 checks) |
| `scripts/test_606_one_operator.py` | two-sided Dirichlet–Neumann map $B_3$, $4$D Green kernel restriction, and spherical Cauchy Fisher metric $\frac{9}{4}g_{\mathbb H^4} = \frac{9}{2}\int\partial u\,P_1\,\partial u\,d\mu$ plus $d^2/(d+1)$ for $d = 1 \dots 5$ (9 checks total; P1–P2, P5–P6 serve M5) |
| `scripts/test_651_tripod_rate_is_the_fisher_ladder.py` | $d$-star Resistor Ladder Extremal Theorem $W(a)/D_*(a) \le d^2/(d+1)$ via AM–HM, 20,000 random draws, flat rate contrast, and unique $d = 3$ solutions (8 checks) |
| `scripts/test_659_the_count_gives_G.py` | cylinder $\mathbb R \times S^d(a)$ Weyl mode count $N_3 = X^4/16a$, $Z_3 = X^4/8a$, heat-kernel match, discrete sum control, and $\rho_{\rm spec}(d)$ through $d = 12$ (13 checks) |
| `scripts/test_683_shared_bit_price_is_the_ladder_energy.py` | $E^4$ Kubota–$V_1$ identity $V_1(\Omega) = W_2/(4\pi) = \tfrac{1}{8\pi}\int R\,dV$, shape independence, $D_* = L - R_{\rm eff}$ (8 checks) |
| `scripts/test_684_the_price_is_heard.py` | spectral residue $6\pi\,\operatorname{Res}_{1/2}\zeta_g = V_1(\Omega)$ and star resistor network (8 checks total; P1–P2, P4, P6, C2 serve M5) |
| `scripts/test_688_d_star_tensor_ladder.py` | Zhou's quadratic mass $Q_d^*$, short-arm drop-out, complete-graph tensor ladder $d^2/4$ vs resistor ladder $d^2/(d+1)$ crossing uniquely at $d = 3$ (9 checks) |
| `scripts/test_3093_d_star_blind_check.py` | Thomson's principle on the star: Zhou's objective $= L - \sum a_iq_i^2$, the bound $Q_d^* \le L - (d-2)^2R_{\rm eff}$ on every arm vector with its drop-out threshold, the regimes $d = 2, 3, \ge 4$; written without sight of `test_688` (15 checks, all serve M5) |
| `scripts/test_3017_items_6_to_13.py` | exact indicator moment ratio $2M_1/M_0 = 1$ and smooth-cutoff controls (9 checks total; P3, C1 serve M5) |
| `scripts/test_3046_m5_ladder_bathtub_and_uniqueness.py` | universal general-$d$ Dirichlet–Neumann pullback $\int(\partial_i u_0)B_d(\partial_j u_0)\,d\mu = 2\delta_{ij}$, resistor AM–HM sum-of-squares + controls, general-$d$ bathtub & exact integer $k$-th root rationality scan through $d = 25$, and all-$d$ Cauchy–Schwarz proof of $\rho_{\rm spec}(d) < \sqrt{\pi d/2} < d - 1$ for $d \ge 4$ (7 checks) |
| `RUN_LOG.txt` | verbatim output of all eleven scripts under `python3 -I` (116 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy`, and `mpmath`. The run log was produced with Python 3.13.18, SymPy 1.14.0, NumPy 2.5.3, SciPy 1.18.1, and mpmath 1.3.0 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and controls (`C1`, …) in its docstring before computing, prints `[PASS]`/`[FAIL]` (or `PASS `/`FAIL ` in `test_651` and `test_659`) for each check, and exits non-zero if any fails. Total runtime is about 15 seconds.

## Arithmetic

All symbolic Dirichlet–Neumann ODEs, tripod AM–HM sum-of-squares identities, algebraic $d = 3$ characterisations, exact integer $k$-th root rationality checks (`test_3046`), and Gamma-function simplifications use exact SymPy rational/Gamma arithmetic with no `nsimplify` in `test_3046`. High-precision `mpmath` (20–30 digits) and `numpy`/`scipy` quadrature verify the Cauchy–Schwarz inequality through $d = 100$, the off-origin Fisher metric on $S^3$, harmonic-basis quadrupole eigenvalues, and mode-sum asymptotics.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the scripts above. All errors remain the author's.
