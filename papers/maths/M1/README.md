# Verification bundle

**Paper.** J. Thrussell, *The Einstein volume of three-manifolds: topological floors, global variational bounds, chiral helicity, and the Gauss-map Skyrme bound* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017108](https://doi.org/10.5281/zenodo.25017108).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M1.pdf`, `paper/M1.md` | the paper and its source |
| `scripts/test_668_skyrme_gauss_map.py` | Gauss map as a Skyrme field of degree $\chi(B)$: strain $D = K^2$, $\sigma_2(D) = |G|^2$, completed square $\mathcal E \ge 3\sqrt{\kappa_2\kappa_4}J \ge 6\pi^2\sqrt{\kappa_2\kappa_4}$, round-sphere equality & $4$D ellipsoid strict gap (5 checks; P1–P4 serve M1, P5 belongs to the companion physics archive) |
| `scripts/test_3001_item1_J_gradient.py` | exact rational 4-jet verification of first variation $\delta L_J = -\tfrac{1}{2}\tilde K^{ab}\delta G_{ab}\sqrt{g}$ and fourth-order Euler–Lagrange gradient $\nabla J(g) = -\tfrac{1}{4}\operatorname{Sym}(\operatorname{curl}_g\,{\star}F)$ (curl as in §2 of the paper; the script writes it derivative index first, so with the opposite sign), controls (7 checks) |
| `scripts/test_3002_check_delta_G.py` | exact curved 3D double-curl decomposition of $\delta G$ with bilinear remainder $\Delta^{cd}(M, h)$, $\tilde K$-orthogonality, trace law $\operatorname{tr}_g(\nabla J) = -\tfrac{1}{4}\operatorname{div}_g(\nabla\tilde H - \operatorname{div}_g\tilde K)$, controls (6 checks; imports `test_3001`) |
| `scripts/test_3003_ext1_milnor_J.py` | Milnor $SU(2)$ empty indefinite branch, $J \le 2\pi^2$, unique round critical point, tensorial $\nabla J$, and off-shell degree-5 jet Noether–Bianchi identity $\operatorname{div}_g(\nabla J) = 0$, controls (8 checks) |
| `scripts/test_3025_ext12_aps_eta_chern_simons.py` | chiral Chern–Simons sum/difference identities, Milnor $CS_{\rm Pont}$ & Schur positivity, APS $\eta_{\rm sig}$ & Hitchin $\eta_D$ with $\lambda = 4$ zero-mode jump, parity-odd TT duality ratio $+3$, Hopf Beltrami threading Berger metric, controls (12 checks) |
| `scripts/test_3037_ext_d1_global_j_flow_ym.py` | global $O(2)\times O(2)$ bound $J \le 2\pi^2$ & exact deficit identity, absence of $\mathcal U_-$ in $[\gamma]$ & 150-draw conformal sampling (13 checks total; P1a–P1c, P2a–P2b, C1c serve M1 while P3–P4, C1a–C1b serve M8) |
| `scripts/test_3040_ext_f_odd_dims_helicity_regge.py` | explicit $2\times 2$ $\mathfrak{su}(2)$ chiral Chern–Simons sum/difference identities on Bianchi IX and exact Berger chiral helicity $H(g_r) = -64\pi^2 r^2(r^2-1)^2/(4-3r^2)$ (12 checks total; P2a–P2b, C1b serve M1 while P1 serves M4 and P3 is discrete Regge) |
| `scripts/test_3044_m1_topological_floors_and_tubes.py` | direct $E^4$ embedding verification of the three fundamental tubes ($S^2\times D^2$, $S^1\times D^3$, $T^2\times D^2$), general surface tubes $F_h\times S^1$ & tight saturation, torsion-cancelling space-curve tubes (ellipse vs $(2,3)$-torus trefoil), parallel-motion conservation & focal times, separated topological floor table, symbolic Milnor Koszul $M = -G$ & AF deficit square, controls (12 checks) |
| `scripts/test_3051_lovelock_einstein_volume_odd_n.py` | odd-dimensional Lovelock–Einstein volume $J^{(2m+1)}$: off-shell first variation, $S^5$ determinant, normal-variation square, Lovelock flow $n = 3$ uniqueness, and Lovelock–Skyrme Bogomol'nyi bound (8 checks) |
| `scripts/test_3057_witten_spinors_and_grassmannian_skyrmions.py` | Grassmannian Skyrmions in arbitrary codimension, Böttcher–Wenzel $\sigma_2(D) \ge |G|^2$, Bogomol'nyi bound & BPS spectrum (8 checks total; P4–P5, C2–C3 serve M1 while P1–P3, C1 serve M10) |
| `RUN_LOG.txt` | verbatim output of all ten scripts under `python3 -I` (90 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy`, `numpy`, and `scipy`. The run log was produced with Python 3.13.18, SymPy 1.14.0, NumPy 2.5.3, and SciPy 1.18.1 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`, …) in its docstring before computing, prints `[PASS]`/`[FAIL]` (or `PASS  `/`FAIL  ` in `test_668`) for each check, and exits non-zero if any fails. Total runtime is about 2 minutes (dominated by `test_668`'s 3D quadrature at 78 seconds).

## Arithmetic

All variational jet, double-curl, Bianchi, tubular-embedding, parallel-motion, topological-floor, Milnor Koszul/AF, chiral Chern–Simons, Hopf exterior-algebra, and Skyrme algebraic checks are exact rational (`fractions.Fraction`) or exact symbolic (SymPy) arithmetic, with no `nsimplify`. Floating-point quadrature or spectral summation is used only where explicitly documented (`test_3044` P2c, `test_3037` P1b–P1c & P2b, `test_3025` P4–P5, `test_668` P2 & P4). Where `test_3044` C3 and `test_668` P3 were corrected after their first runs, the script docstrings record the original run and exact reason.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the scripts above. All errors remain the author's.
