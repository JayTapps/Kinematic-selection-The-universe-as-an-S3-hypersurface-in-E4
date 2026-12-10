# Verification bundle

**Paper.** J. Thrussell, *Bohm's quantum potential on an embedded hypersurface: one Jacobian, three consequences, and why a fold is not a node* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.24322829](https://doi.org/10.5281/zenodo.24322829).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/Q1.pdf`, `paper/Q1.md` | the paper and its source |
| `scripts/` | the verification scripts: tests 324 and 610 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath. The run log was produced with Python 3.13.18 and numpy 2.5.3, sympy 1.14.0, scipy 1.18.1, mpmath 1.3.0.

    cd scripts
    for t in test_*.py; do python3 "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records
the first run, what failed and why. Every script here runs in under a minute.
