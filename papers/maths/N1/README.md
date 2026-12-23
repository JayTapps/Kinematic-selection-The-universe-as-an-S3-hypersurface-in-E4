# Verification bundle

**Paper.** J. Thrussell, *One positivity on a stack of three-spheres: the Riemann hypothesis read in flat four-space* (December 2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25570491](https://doi.org/10.5281/zenodo.25570491).
**Programme archive:** concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/N1.pdf`, `paper/N1.md` | the paper and its source |
| `scripts/c01_counting_and_the_turn.py` | §2.5 (15 checks) |
| `scripts/c02_rh_folder_check.py` | Theorem 4.1, Proposition 7.1, §9.3, the central zero, $31/240$ (15 checks) |
| `scripts/c03_index_and_reconstruction.py` | Theorems 4.2 (odd profiles), 5.1, 5.2 and 6.1, the table of §5.2, Propositions 5.3 and 9.1, §9.2, the sphere's ladder, the circle's count (13 checks) |
| `scripts/test_287_*.py`, `test_288_*.py`, `test_304_*.py` | §§2.2, 2.3 and 5.4, with Landau's sum (30 checks) |
| `scripts/test_663_*.py`, `test_664_*.py` | (3.3), Proposition 2.3, Theorem 4.1 (10 checks) |
| `scripts/test_699_bare_spectrum_breaks_the_signature.py` | "The levels matter" (§4.3): the counts gated exactly, with a second family and a control (5 checks) |
| `scripts/x20_eight_fields.py` | the form $4 - n^2$, and Nyman and Beurling's constant (8 checks) |
| `scripts/x22_one_time_direction.py`, `x26_finite_family.py` | the signature from pairs and primes alone, and the bare spectrum in place of the levels (15 checks) |
| `scripts/test_641_*.py` to `test_650_*.py` | §§6.1, 6.2, 6.4, 8.1 and 8.2 (41 checks) |
| `scripts/explore_*_verify.py` (six) | §7's predictions, §§6.3, 7, 8.1, 8.3, 8.4 and 10 (36 checks) |
| `RUN_LOG.txt` | verbatim output of all 28 scripts under `python3 -I` (188 checks, all pass) |
| `README.md` | this file |

Appendix V of the paper indexes each result against the scripts that check it, and says who wrote which.

## Running

Python 3.10 or later with `numpy`, `sympy`, `scipy` and `mpmath`. The run log was produced with Python 3.13.18, NumPy
2.5.3, SymPy 1.14.0, SciPy 1.18.1 and mpmath 1.3.0 under `python3 -I`, about 25 minutes in all (`x22` takes the longest,
about 7 minutes):

```bash
cd scripts
for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done
```

Each script states its claims before computing, prints a PASS or FAIL verdict computed from the values, and exits
non-zero on any failure.
