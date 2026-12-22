# Verification bundle

**Paper.** J. Thrussell, *The round three-sphere in flat four-space: one operator fixes its Jacobi operator, Branson's conformal powers, the trace of the ambient free field and the Fisher metric of its conformal family* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.24322817](https://doi.org/10.5281/zenodo.24322817).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/S1.pdf`, `paper/S1.md` | the paper and its source |
| `scripts/` | the verification scripts: tests 324, 606, 651, 688 and 3093 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath.

    cd scripts
    for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records
the first run, what failed and why. Every script here runs in under a minute.
