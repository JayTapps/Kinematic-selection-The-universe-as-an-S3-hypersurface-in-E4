# Verification bundle

**Paper.** J. Thrussell, *Closed three-manifolds as hypersurfaces of Euclidean four-space: compactness, the
homogeneous geometries, and total absolute curvature* (2026).
**This record** carries the paper, its verification scripts and their run log. Its DOI is on the record's page.
**The companion paper** [MA], *Riemannian three-manifolds as hypersurfaces of Euclidean four-space: the
realizability operator, its symbol, and its linearisation at the round sphere*: DOI
[10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514).
**The author's earlier work** (programme archive, full numbered test suite): concept DOI
[10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/MB.pdf`, `paper/MB.md` | the paper and its source |
| `scripts/test_345_*.py` … `scripts/test_3025_*.py` | the verification scripts: tests 345–353, 355, 624, 628, 639, 666, 3001, 3003–3008, 3019, 3020 and 3025 (twenty-four; `test_628` loads `test_624`'s quadrature, `test_3004` loads `test_3001`'s jet arithmetic, and `test_3005` loads `test_3004`'s, from the same directory) |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check (P1, P2, …) that reproduce it.

## Running

Python 3.10 or later with sympy and mpmath, and numpy for tests 624 and 628. The run log was produced with Python
3.13.16, sympy 1.14.0 and mpmath 1.3.0, tests 624 and 628 with Python 3.13.18 and numpy 2.5.3, and test 639 with
Python 3.13.18. Tests 3001, 3003–3008 and 3025 need only Python's standard library; they were run with Python 3.13.18. Tests 666, 3019
and 3020 were run with Python 3.12.16 and sympy 1.14.0.

    cd scripts
    for t in test_*.py; do python3 "$t" || echo "FAILED: $t"; done

Each script states its claims (P1, P2, …) in its docstring before computing, prints `[PASS]` or `[FAIL]` for each,
and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the
first run, what failed and why. Most scripts take seconds to a minute. `test_352` takes about four minutes and
`test_348` about ten.

## Arithmetic

Exact (rational, symbolic, or exact algebraic numbers), except:

- quadratures at 30–40 digits: `test_345` P2 and P5, `test_346` P3, `test_347` P2, `test_349` P4–P5, `test_350` P3–P4,
  `test_351` P6, `test_352` P5–P6, `test_355` P4(d)–(e);
- sampled positivity checks in floating point: `test_348` P5 (the conformal metric stays in the nondegenerate
  domain), `test_351` P3, `test_352` P5 (the inequality on random triples), `test_353` P3 (the axis bound) and P4
  (the preimage count);
- the quadratures of the quartic coefficient on $S^3$ in `test_624` P3–P6 and `test_628` P3–P4 (Gauss–Legendre in
  double precision, zero to $10^{-12}$ against controls of size $10^{-2}$ to $1$), and the determinant check of
  `test_628` P4 at 30 digits.

`test_639` (Proposition 5.14) is exact: rational jets in stereographic coordinates, and the quaternion frame below for
the identities on all of $S^3$. `test_348`, `test_351` and `test_355` carry an exact curvature engine. $S^3$ is the unit quaternions. The left-invariant fields
are linear vector fields on $\mathbb R^4$, so curvature computations stay polynomial, and integrals over $S^3$ are exact
monomial moments. No script uses sympy's `nsimplify`.

## Numbering, and what this bundle supersedes

The numbering continues the archive's. For this paper, the scripts here supersede the archive scripts that covered
the same results:

| archive script(s) | superseded by |
|---|---|
| 184; the closed-leaf part of 255 | 345 |
| 161d, 165, 179, 199, 215, 302 | 346 |
| 111, 154, 154b | 347 |
| 112, 120–124, 146, 158 | 348 |
| 255, 267; 324 P4 | 349 |
| 324 P5 | 350 |
| 214, 226, 244 | 351 |
| 134, 183, 249, 279, 281 | 352 |

Three things were found while replacing them:

1. `test_179` gated the coordinate sum $16\cosh4z$ for $\mathrm{Sol}$, not the invariant norm, which is 16 (`test_346` P2).
2. `test_158` extracted the second variation of total absolute curvature numerically, matching the law to 0.3%.
   `test_348` evaluates it exactly at five levels and on a mirror tensor.
3. The non-unimodular exclusion of `test_215` is a case of a classification (Agaoka and Hashinaga 2017), which
   `test_346` checks from structure constants, including its one degenerate survivor, $H^2\times\mathbb R$.

## Disclosure

Large-language-model systems (Anthropic's Claude) were used, under the author's direction, to:

- derive and check results;
- search the literature;
- draft the paper;
- write and run these scripts.

Independent machine-assisted reviews of the paper, by Google Deep Review, by ChatGPT and by Gemini, were also used.
ChatGPT supplied Proposition 5.10, Corollary 5.11 and Proposition 6.6; Gemini supplied the second family of
Proposition 5.12 and the equivalence of Proposition 5.13, and in a second review proposed Proposition 5.14(1).

Every load-bearing claim of the paper is gated by a script here, or is a cited classical result. All errors remain
the author's.
