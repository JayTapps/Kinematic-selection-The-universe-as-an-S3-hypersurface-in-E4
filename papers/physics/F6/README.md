# Verification bundle

**Paper.** J. Thrussell, *No singularity anywhere: one wall, and the four places where general relativity breaks down* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25722581](https://doi.org/10.5281/zenodo.25722581).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/F6.md`, `paper/F6.pdf`, `paper/F6_figure1.png` | the paper source, its PDF and its figure |
| `scripts/` | tests 615, 616, 689, 702, 703, 757, 794, 795 (Claude Opus 5.6), 796 (Gemini), 3028 and 3033, `f6_checks.py`, and `f6_figure.py`, which draws the figure |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (96 checks, 0 failures) |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map |

Appendix V of the paper indexes every displayed result against the script and check that verify it. The numbered tests also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy`, `mpmath` and `matplotlib`. The whole set takes about a minute.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails.
