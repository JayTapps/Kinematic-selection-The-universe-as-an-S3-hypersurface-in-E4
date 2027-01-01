# Verification bundle

**Paper.** J. Thrussell, *The Einstein–Rosen bridge as one smooth leaf: one entropy, two saddles, and no pinch-off in a flat four-space base* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.24322837](https://doi.org/10.5281/zenodo.24322837).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/W7.pdf`, `paper/W7.md` | the paper and its source |
| `scripts/` | the verification scripts: tests 218, 219, 614, 654, 679, 707, 729, 742, 766, 3033, 3062, 3116 and 3117 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath.

    cd scripts
    for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records
the first run, what failed and why. Every script here runs in about two minutes or less; `test_707` needs `test_654` beside it.
