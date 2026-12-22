# Verification bundle

**Paper.** J. Thrussell, *Thermodynamics of a convex hypersurface in flat four-space: Steiner's chain as a first law, and Smarr's relation as the Alexandrov–Fenchel equality* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.24322813](https://doi.org/10.5281/zenodo.24322813).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/G1.pdf`, `paper/G1.md` | the paper and its source |
| `scripts/` | the verification scripts: tests 310, 324, 605, 661, 668, 683, 684, 3001, 3019, 3020 and 3021 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath.

    cd scripts
    for t in test_*.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records
the first run, what failed and why. Every script here runs in under two minutes.
