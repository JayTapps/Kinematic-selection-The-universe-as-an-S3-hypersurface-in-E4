# Verification bundle

**Paper.** J. Thrussell, *As many ways to tilt as to turn: what only three dimensions in four can do* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25583135](https://doi.org/10.5281/zenodo.25583135).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/S7.pdf`, `paper/S7.md` | the paper and its source |
| `paper/figure1.pdf`, `paper/figure1.png` | Figure 1, drawn by `figure.py` |
| `scripts/` | the verification scripts: `s7_checks.py` and tests 659, 686, 687, 695, 696, 697 and 793 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath (matplotlib for `figure.py` only).

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Every script here runs in under a minute.
