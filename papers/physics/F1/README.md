# Verification bundle

**Paper.** J. Thrussell, *The turn, the edge and the two sides of a leaf: time's arrow, heat, horizons, gravity, a black
hole's life and Born's rule in flat four-space* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25722577](https://doi.org/10.5281/zenodo.25722577).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/F1.md`, `paper/F1.pdf`, `paper/F1_figure1.png` to `paper/F1_figure5.png` | the paper source, its PDF and its five figures |
| `scripts/` | the six `_checks.py` scripts, the five `_figure.py` scripts that draw the figures, and tests 256, 262, 292, 317 to 321, 610 to 612, 614, 622, 631, 633, 652 to 655, 658 to 661, 667 to 670, 679, 683, 684, 689, 702, 707, 708, 3021, 3023, 3024, 3029, 3033, 3047 and 3062 |
| `libraries/ks_speclib.py` | the spectral library test 262 imports |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (516 checks, 0 failures) |
| `README.md` | this file |

Appendix V of the paper indexes every displayed result against the script and check that verify it. The `_checks` and
`_figure` scripts keep the names of the six drafts this paper joins (`p15`, `f4`, `f5`, `f2`, `f1`, `f3`). The numbered
tests also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy`, `mpmath` and `matplotlib`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed
values, and exits non-zero if any fails. A figure script run with `--save <file>` also writes its figure:
`p15_figure.py`, `f4_figure.py`, `f5_figure.py`, `f1_figure.py` and `f3_figure.py` draw Figures 1 to 5.
