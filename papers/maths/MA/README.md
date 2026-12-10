# Verification bundle

**Paper.** J. Thrussell, *Riemannian three-manifolds as hypersurfaces of Euclidean four-space: the realizability
operator, its symbol, and its linearisation at the round sphere* (2026).
**This record:** DOI [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514).
**The author's earlier work** (programme archive, full numbered test suite): concept DOI
[10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/MA.pdf`, `paper/MA.md` | the paper and its source |
| `scripts/test_325_*.py` … `scripts/test_3013_*.py` | the verification scripts: tests 325–327, 329–344, 354, 625–627, 629, 640, 666, 3001, 3012 and 3013 (twenty-nine; 328 is superseded by 338; `test_3012` loads `test_3001`'s exact jet arithmetic from the same directory) |
| `scripts/ratjets.py` | exact (eps, x, u)-jet arithmetic for the realizability chain, used by tests 337, 339, 340 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (P1, P2, …) that reproduce it.

## Running

Python 3.10 or later with sympy, numpy, scipy and mpmath. The run log was produced with Python 3.13.16, sympy
1.14.0, numpy 2.5.3, scipy 1.18.1 and mpmath 1.3.0 (tests 625–627, 629 and 640 with Python 3.13.18). Tests 3001, 3012 and
3013 need only Python's standard library; they were run with Python 3.13.18. Test 666 was run with Python 3.12.16 and
sympy 1.14.0.

    cd scripts
    for t in test_*.py; do python3 "$t" || echo "FAILED: $t"; done

Each script states its claims (P1, P2, …) in its docstring before computing, prints `[PASS]` or `[FAIL]` for each,
and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the
first run, what failed and why. Most scripts take seconds to a few minutes. `test_336` and `test_340` take
several minutes each.

## Arithmetic

Exact (rational, symbolic, or exact algebraic numbers) except where a script says floating point:
- the floating-point rank checks of `test_325` and `test_326`, superseded by the exact `test_332`;
- the TT singular values of `test_325` P2 and `test_341` P3;
- the numerical embedding of `test_338` P1;
- the eigenvalues in `test_629` P1, where the representation matrices are exact and the eigenvalues are integers to
  $10^{-13}$.

A few zero tests on exact algebraic expressions fall back to evaluation at 60 digits, as the scripts state. No
script uses sympy's `nsimplify`: on a number it can return a different algebraic number that agrees to about 15
digits. It was removed from tests 325, 327, 331 and 335 before the final run, with the edit recorded in each
docstring.

## Numbering, and what this bundle supersedes

The numbering continues the archive's. For this paper, the scripts here supersede the archive scripts that covered
the same results:

| archive script(s) | superseded by |
|---|---|
| 96, 227 | 335 |
| 79, 80, 83, 98; the TT parts of 315; audit2 b2 | 336 (with 327) |
| 88, 99, t108, t110; audit2 b1 | 337 |
| 324 (P3), 328 | 338 |
| 100, 103; audit2 b5 | 339 |
| 105, t107d–t107h, t109 | 340 |
| 233 (P1, P4), 246 | 341 |
| 279, 291 | 342 |
| 295 | 343 |

Several of these were records (printing results without a verdict) or used an exit-code wrapper. Three things
were found while replacing them:
1. The general-base second-order runs (t107d–h, t109) froze the drift's coefficients at a point. The transversal
   zero they reported belongs to that freezing; with the drift itself every component has a double root
   (`test_340`).
2. `test_233` P4 generalised one covector. The smallest singular value on TT stays bounded only at covectors
   orthogonal to the vanishing principal direction (`test_341` P3).
3. t107h, t109 and t110 call a function (`set_point`) that the archived `bijet.py` had lost, so they did not run as
   archived. It is restored in the archive's `bijet.py` (29 October 2026), and `ratjets.py` carries it.

`test_344` gates four statements that the text makes explicit. `test_354` checks the identities behind the proof of
Theorem C(3) at every shape operator, the combined family in the proof of Theorem 7.7, and the scope examples of
§§6–8. `test_625` checks $DF_\gamma = DC_\gamma$ (Remark 6.1), `test_626` the dualisation of §8, `test_627` the count of
ten as a theorem, `test_629` the curl spectrum on TT and the conformal covariance of the intertwiner, and `test_640`
that Rivertz's six equalities span $W$ (Theorem 8.6). `test_627` and `test_629` load `test_625`'s exact engine from the same directory.

## Disclosure

Large-language-model systems (Anthropic's Claude) were used, under the author's direction, to derive and check
results, to draft the paper and to write and run these scripts. An independent read of the draft was done by a
separate instance, and further reads by Google Deep Review and by ChatGPT. The last supplied the proofs of
Theorem C(3) at every shape operator and of Theorem 7.7. A review by Gemini supplied the identity $DF_\gamma = DC_\gamma$,
the intertwiner and the count of ten in Remark 6.1, and the dualisation of §8; a second Gemini review proposed
Theorem 8.6, whose proof here is the finite check of `test_640`. Every load-bearing claim of the paper is gated by a script
here. All errors remain the author's.
