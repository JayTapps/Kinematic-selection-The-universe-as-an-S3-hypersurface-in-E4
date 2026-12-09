# Verification bundle

**Paper.** J. Thrussell, *Three-manifolds as hypersurfaces of four-dimensional space forms: the shifted Einstein
adjugate, unimodular Lie groups, and the eight Thurston geometries* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25017124](https://doi.org/10.5281/zenodo.25017124).
**Companions:** [MA] DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514); [MB] DOI
[10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/M9.pdf`, `paper/M9.md` | the paper and its source |
| `scripts/test_3038_ext_d2_spaceforms_bianchi_thurston.py` | shifted structural identities, $J'_\kappa$, 4D Chern–Gauss–Bonnet, Bianchi IX & Cartan $q = 3$, $\mathrm{Sol}$, $\mathrm{Nil}$, $O(2)$-symmetric & anisotropic $\widetilde{SL}_2(\mathbb R)$ (14 checks) |
| `scripts/test_3041_m9_explicit_embeddings_unimodular.py` | explicit $\mathrm{Sol} \hookrightarrow H^4(-1)$, BFZ $O^+(4,1)$ congruence & Ricci check, $\mathrm{Sol}$ uniqueness, Cartan $SO(3)$-orbits in $S^4(1)$, $\widetilde E(2)$ & general $E(1,1)$, universal $m_i - m_j$ & algebraic trace-vanishing, product Thurston realizations, $J'_\kappa$ sign & non-symmetric $Y$ positivity (15 checks) |
| `scripts/test_671_m9_chern_simons_and_bfz_sol.py` | the Chern–Simons invariant on Cartan's family ($-20$) and Bryant–Florit–Ziller's $f_{-1}$ from their (15) (12 checks) |
| `RUN_LOG.txt` | output of the final run of all three scripts under `python3 -I` (41 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (`P1`, `P2`, …) that reproduce it.

## Running

Python 3.10 or later with `sympy` (standard library + `sympy` only). The run log was produced with Python 3.13.18 and
SymPy 1.14.0 under `python3 -I`:

```bash
cd scripts
for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script registers its claims (`P1`, `P2`, …) and negative controls (`C1`, …) in its docstring before computing,
prints `[PASS]` or `[FAIL]` for each check, and exits non-zero if any fails. Total runtime is about 20 seconds.

## Arithmetic

Exact symbolic arithmetic (SymPy) throughout, with no floating point, quadrature or `nsimplify`.

Where a check was re-posed after its first run (`test_3038` `P3d`, the bonus anisotropic $\widetilde{SL}_2(\mathbb R)$
check), the script docstring records the first run, the algebra slip in the initial shift, and the exact corrected
shift $\kappa = -\lambda_1\lambda_3$.

## Disclosure

Large-language-model systems (Google's Gemini and Anthropic's Claude) were used, under the author's direction, to derive
and check results, draft the paper, verify citations, and write and run these verification scripts. Every load-bearing
claim is gated by the exact symbolic scripts above. All errors remain
the author's.
