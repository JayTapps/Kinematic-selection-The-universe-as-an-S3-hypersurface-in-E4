# Verification bundle

**Paper.** J. Thrussell, *The nine fourths: one number in four fields, and why it belongs to three dimensions* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25722583](https://doi.org/10.5281/zenodo.25722583).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/F7.md`, `paper/F7.pdf`, `paper/F7_figure1.png` | the paper source, its PDF and its figure |
| `scripts/` | tests 312, 611, 651, 653, 659, 683, 684, 688 and 3046, `f7_checks.py`, and `f7_figure.py`, which draws the figure |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (115 checks, 0 failures) |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map |

Appendix V of the paper indexes every displayed result against the script and check that verify it. The numbered tests also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy`, `mpmath` and `matplotlib`. The whole set takes about a minute.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails.
