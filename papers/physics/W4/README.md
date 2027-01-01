# Verification bundle

**Paper.** J. Thrussell, *Time from reconstruction: a timeless flat four-space, one advancing hypersurface, and the Lorentzian world it reconstructs* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.24322833](https://doi.org/10.5281/zenodo.24322833).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/W4.pdf`, `paper/W4.md` | the paper and its source |
| `scripts/` | the verification scripts: tests 612, 622, 631, 652, 656, 658, 670, 700, 735, 736, 737, 738, 741, 781, 782, 783 and 3021, with the data files of tests 737 and 738 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath. The run log was produced with Python 3.13.18 and numpy 2.5.3, sympy 1.14.0, scipy 1.18.1, mpmath 1.3.0.

    cd scripts
    for t in test_*.py; do python3 "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records
the first run, what failed and why. Every script here runs in under a minute except `test_737`, about seven minutes.
