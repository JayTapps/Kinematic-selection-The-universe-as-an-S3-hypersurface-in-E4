# Verification bundle

**Paper.** J. Thrussell, *The linearised realizability operator on round odd spheres is the linearised Cotton operator, and on $S^3$ Branson's spin-2 intertwiner: $\zeta_{TT}(0) = \dim SO(n+1, 1)$, exact functional determinants, and spin-2/spin-0 trace duality* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017114](https://doi.org/10.5281/zenodo.25017114).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M4.pdf`, `paper/M4.md` | the paper and its source |
| `scripts/test_333_zeta_count_scope.py` | analytic Hurwitz continuation of $\zeta_{TT}(0) = 10$ on even-power multipliers and the odd-power families ($112/9$, $313/36$, $26/3$) (4 checks) |
| `scripts/test_336_round_sphere_linearisation.py` | $TT$ factorisation $DF_\gamma = \operatorname{Cod}\circ\tfrac{1}{2}(-\Delta+2)$, level-3 $SU(2)$ identity, augmented symbol, $\zeta_{TT}(0) = 10$ and $\ln\det_\zeta P_3|_{TT} = -14.0371968\ldots$ (5 checks total; P1–P4 serve M4) |
| `scripts/test_625_dF_equals_dC.py` | exact rational dual-number verification of $DF_\gamma(H) = DC_\gamma(H)$ pointwise on all $\operatorname{Sym}^2 T^*S^3$ + conformal/Lie controls (2 checks) |
| `scripts/test_627_zeta_tt_count.py` | Gilkey–Lichnerowicz York–Hodge mode-count table ($TT = +10$, $\operatorname{im}\mathcal K = -5 - 5$, Obata scalar shape $= -5$, full bundles $= 0$, odd-power control) (5 checks) |
| `scripts/test_629_branson_intertwiner.py` | $SU(2)$ Peter–Weyl $\operatorname{curl}$ spectrum ($\pm n$, mult $n^2-4$, $\operatorname{curl}^2 = -\Delta+3$) and exact rational Möbius dilation covariance of $DC_\gamma$ (imports `test_625_dF_equals_dC.py`) (2 checks) |
| `scripts/test_631_gemini_extensions_two.py` | vanishing $\zeta$-trace $\operatorname{Tr}_\zeta(\mathcal Q_{TT}) = 0$ and sector balance $\zeta_{TT}(0) + 2\zeta_{\mathrm{scal}, n\ge 3}(0) = 0$ (1 check: P4) |
| `scripts/test_662_lift_and_corrugation.py` | $SO(4)$ helicity-$s$ count $n^2 - s^2$ per chirality and Weyl character check (5 checks total; P3–P5 serve M4) |
| `scripts/test_672_ext_theorem38_zeta_tt_odd_spheres.py` | independent Rubin–Ordóñez (1984) verification of $\zeta_{TT}^{(n)}(0) = \dim SO(n+1, 1) = 10, 21, 36, 55$ for $n = 3, 5, 7, 9$ + two controls (7 checks) |
| `scripts/test_3017_items_6_to_13.py` | exact level-by-level spin-2/spin-0 trace swap $\operatorname{Tr}_{TT,n}(\mathcal Q_{TT}) = -\tfrac{1}{8}\operatorname{Tr}_{\mathrm{scal},n}((B^2-1)(B^2-4))$ for $1 \le n \le 24$ (9 checks total; P4 serves M4) |
| `scripts/test_3018_smarr_measure_bridge.py` | four-way shell trace identity ($n(n^2 - 4)$ for $3 \le n \le 19$), closed-form walled quartic sum, and failing multiplicity/factor controls (7 checks total; P3–P4, C3 serve M4) |
| `scripts/test_3040_ext_f_odd_dims_helicity_regge.py` | odd-sphere Lovelock variation $\delta\mathbb M^{(n)} = \tfrac{1}{n-2}\delta(-G)$, $DF^{(n)}_\gamma = DC_\gamma$, gaps $288, 120, \tfrac{2688}{25}$, $SO(n+1)$ Weyl dimensions & $\zeta_{TT}^{(n)}(0) = 10, 21, 36, 55, 78$ ($n=3,5,7,9,11$), controls (12 checks total; P1a–P1c, C1a serve M4) |
| `scripts/test_3045_m4_exact_determinants_and_duality.py` | exact symbolic + 50-digit closed forms for $\ln\det_\zeta$ of $P_1, P_3, \tfrac{1}{2}P_3^2, \tfrac{1}{16}P_1P_3$ on $TT(S^3)$, $(B^2-4)$ on scalar shape modes, and $DF^{(5)*}_\gamma DF^{(5)}_\gamma|_{TT}$ on $S^5$; universal odd-power cancellation & zero multiplicative anomaly + controls (5 checks) |
| `scripts/test_3052_calabi_bgg_and_dtn_symbol.py` | curved Calabi–BGG exactness on strictly convex realizable $S^3$, Gauss-map pullback, Kontsevich–Vishik odd-class symbols $\Pi_0$–$\Pi_{-3}$ giving $\zeta_{\mathcal S(g_0)}(0) = 10$ across the convex cone (7 checks total; P1–P2, C1–C2 serve M4) |
| `scripts/test_691_zeta_tt_exact_shift_rule.py` | the exact rule $\zeta_{TT,\lambda}(0) = 10 + (8c_1 - 2c_3)/p$: odd powers beyond $n^{-3}$ leave $10$, $4c_1 = c_3$ leaves $10$, a mixed multiplier gives $173/16$, Theorem 3.1(2)'s families recovered, and a failing control (6 checks) |
| `scripts/test_743_the_product_determinant_directly.py` | the determinants of $P_1$, $P_3$ and $P_1P_3$ on $TT(S^3)$ from their own zeta functions, with no factorisation, and the comparison with Dowker (2015) (3 checks) |
| `scripts/test_3120_sn13_sn11_plebanski_lovelock.py` | the Lovelock expansion's $K_2^{(n)}$ along a conformal ray and the rank-one identity in every dimension (8 checks total; P5–P8 serve M4) |
| `scripts/test_734_one_nat_ceiling_and_higher_spin_counts.py` | $\zeta_{TT_s}(0)$ on $S^3$ and $S^5$ as the count of rank-$(s-1)$ conformal Killing tensors (8 checks total; P4–P6, C1 serve M4) |
| `scripts/test_744_the_count_is_the_gauge_kernel.py` | Theorem 5.2 on the whole convex cone: the Schur complement's ellipticity at rank 3, $C^*$ maps $\mathcal W$ into $\mathcal S(g_0)$ exactly, the adjugate identity, the trace identity $\zeta_{\mathcal S}(0) = \dim\ker G$ in a flat model (odd dimension; fails in even), and the round-sphere end (9 checks) |
| `RUN_LOG.txt` | verbatim output of every script under `python3 -I` (105 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy`, `numpy`, and `mpmath`. The run log was produced with Python 3.13.18, SymPy 1.14.0, NumPy 2.5.3, and mpmath 1.3.0 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`, …) in its docstring before computing, prints `[PASS]`/`[FAIL]` (or `PASS  `/`FAIL  ` in `test_662`) for each check, and exits non-zero if any fails. Total runtime is about 3.6 minutes (dominated by the exact rational stereographic dual-number calculations in `test_625` at 57 s, `test_629` at 54 s, and `test_336` at 32 s).

## Arithmetic

All tensor linearisations (`test_625`, `test_629` P2, `test_336` P1–P3), Lovelock contractions and Weyl-dimension Hurwitz evaluations (`test_3040` P1, `test_672`), shell-by-shell trace swaps (`test_3017` P4, `test_3018` P3–P4), and symbolic determinant reductions (`test_3045`) use exact rational (`fractions.Fraction` / `sympy.Rational`) or exact symbolic arithmetic, with no `nsimplify` in any newly written script. Arbitrary-precision `mpmath` (30–70 digits) is used for direct Hurwitz zeta continuations in `test_333`, `test_336` P4, `test_627`, `test_631` P4, and `test_3045` (50-digit cross-checks agreeing with the exact elementary formulas to `7.34e-44` on $S^3$ and `8.55e-50` on $S^5$).

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing claim is gated by the scripts above. All errors remain the author's.
