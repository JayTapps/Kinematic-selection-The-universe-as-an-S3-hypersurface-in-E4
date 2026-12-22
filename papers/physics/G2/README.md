# Verification bundle

**Paper.** J. Thrussell, *The price of a shared bit is the energy of a hypersurface: Euclidean tensor prices and the Steiner ladder in four dimensions* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25300589](https://doi.org/10.5281/zenodo.25300589).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/G2.pdf`, `paper/G2.md` | the paper and its source |
| `scripts/` | the verification scripts: tests 651, 683, 684, 688, 3093 and 3101 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath. The run log was produced with Python 3.12.16 and numpy 2.5.5,
sympy 1.14.0, scipy 1.18.1, mpmath 1.3.0 under `python3 -I`.

    cd scripts
    for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records
the first run, what failed and why. Every script here runs in under two minutes.
