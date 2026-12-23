# Verification bundle

**Paper.** J. Thrussell, *The conformal Codazzi equation on three-dimensional space forms: Ferus potentials, triply orthogonal systems, and global rigidity* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017110](https://doi.org/10.5281/zenodo.25017110).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M2.pdf`, `paper/M2.md` | the paper and its source |
| `scripts/test_3006_ext2_open_prob7_jets_and_l3.py` | 3-jet map $M_3$ (rank 4, kernel 6), 4-jet map $M_4$ (rank 9, kernel 6, cokernel 18), even-parity vanishing of all 18 quadratic cokernel forms on $\ker M_3$, controls (6 checks) |
| `scripts/test_3007_ext2b_cartan_open_prob7.py` | 6 characteristic covectors over $\mathbb Q[i]$, characteristic plane waves $(\xi_r\cdot y)^k \in \ker\sigma_k$ ($k = 3\dots 6$), flat $\mathbb R^3$ triaxial solution, 5-jet $M_5$ (rank 15, ker 6) and 6-jet $M_6$ (rank 22, ker 6), controls (9 checks) |
| `scripts/test_3008_ext2c_global_l3.py` | global $S^3$ pure-axis cubics $x_i^3$, 6 cross-term Codazzi rank 6, non-zonal $\ell = 3$ harmonics, flat $\mathbb R^3$ triaxial $\mathrm{inc}(df\otimes df + 2w\delta) = 0$, controls (6 checks) |
| `scripts/test_3035_ext_a1_cubics_rank1_rigidity.py` | flat vs $S^3$ cubic $x_0 x_1 x_2$ 3-jet obstruction, zonal linearisation & $\ell \ge 2$ obstruction, non-zonal cone affine modes & 2D Bochner identity, shift & $\sigma_2(S)$ identities, complete $\mathcal H_3(S^3)$ classification (Cases 1–3, 0/1/2-jets, rotated zonal control) (15 checks) |
| `scripts/test_3036_ext_a2_pythagorean_flat_h3_step7.py` | flat Lorentzian metric $P(L)$, $O(2)\times O(2)$ family, Pythagorean orthogonal coordinates (partial-fraction trio, 3 curl–Lamé identities, 6 straightened characteristics), Flat-Surface Distance Theorem on $S^3$, conformal Schouten PDE & global $H^3$ solution, global $(X, V, w, \varphi)$ lock, weighted-curvature identity, Combescure/mixed-volume shift identity, experimental BFGS scan on $\mathcal H_2\oplus\mathcal H_3$ with rank-1 barrier (12 checks) |
| `scripts/test_3043_m2_ferus_ambient_lame_and_h3.py` | exact ambient $\mathbb R^4$ Schwarz obstruction & closed-form Ferus potentials for all three rank-1 families including tangent developables, exact $e_k(\ln H_i^2) = 2a_{ki}$ Lamé 1-form closedness, $O(2)\times O(2)$ multi-valued $X$ & eigenvalue gaps, full 2-parameter global $H^3$ family $f_{A,B}$, global Ferus–Steiner cubic pairing, controls (9 checks) |
| `scripts/test_3055_darboux_egorov_all_n.py` | Darboux–Egorov in every dimension $n \ge 3$: alternating flat signature, Pythagorean law, closed-Lamé rank $n - 2$, uniqueness of $S_2(L)$ at $n = 3$, finite-$\pi_1$ obstruction, and Dubrovin pencil (8 checks) |
| `scripts/test_3103_m2_rank_one_tangent_space.py` | Theorem 3.3(2) in full: the rank-one tangent space at a rank-one matrix, the structure of the three ruled families (two nondegenerate tangent rulings, $\alpha = \lambda(1 - h^2)$), the extension through the tangent rulings by Whitney's even functions, the polarised Saint-Venant identity, controls (9 checks) |
| `RUN_LOG.txt` | verbatim output of all eight scripts under `python3 -I` (74 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy` and `numpy`. The run log was produced with Python 3.13.18, SymPy 1.14.0, and NumPy 2.5.3 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`, …) in its docstring before computing, prints `[PASS]` or `[FAIL]` for each check, and exits non-zero if any fails. Total runtime is about 5.8 minutes (dominated by `test_3035` at 3.6 minutes).

## Arithmetic

All 56 algebraic, jet-prolongation, Codazzi, Lamé, Ferus, Bochner, Combescure, and $H^3$ checks are exact rational (`fractions.Fraction`) or exact symbolic (SymPy) arithmetic, with no `nsimplify`. Only Remark 7.4 (`test_3036` P7) is floating-point numerical evidence (BFGS with exact analytic gradients checked against central differences to $3\times 10^{-10}$), and is explicitly marked as experimental evidence rather than a proof.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the exact scripts above. All errors remain the author's.
