# Verification bundle

**Paper.** J. Thrussell, *One sphere in thirteen fields: Branson's operators, three involutions, and the coincidences of three dimensions in four* (2026).
**This record** carries the paper, its supplement, its verification scripts and their run log: concept DOI [10.5281/zenodo.25304500](https://doi.org/10.5281/zenodo.25304500).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/S6.pdf`, `paper/S6.md` | the paper and its source |
| `supplement/P16.pdf`, `supplement/P16.md` | the supplement: *The Kinematic Selection matrix in thirteen fields: catalogue and atlas*, all 481 cells with their sources, checks and links |
| `supplement/atlas_13col.html` | the interactive atlas, one self-contained page (open it in a browser); also at tools.research.jtapps.co.uk |
| `scripts/` | the verification scripts: tests 685, 686, 3071, 3072 and 3073 |
| `RUN_LOG.txt` | the output of the final run of every script |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it. Each cell of the
supplement names its own check or source.

## Running

Python 3.10 or later with numpy, sympy, scipy and mpmath.

    cd scripts
    for t in test_*.py; do python3 "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints PASS or FAIL for each from the computed
values, and exits non-zero if any fails. Tests 3071, 3072 and 3073 were written by Google's Gemini and are included as
received, with a provenance header; they were run blind under `python3 -I`. Every script here runs in under a minute.
