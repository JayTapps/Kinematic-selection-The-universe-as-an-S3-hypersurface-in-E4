# Verification bundle

**Paper.** J. Thrussell, *One light cone in four places: an expanding leaf, crossing shells, Buchdahl's bound and the translations of null infinity* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716965](https://doi.org/10.5281/zenodo.25716965).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P14.md`, `paper/P14.pdf` | the paper source and its PDF |
| `scripts/` | tests 177, 302, 318, 632, 756, 3026 and 3080, and `p14_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (67 checks, 0 failures) |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map |

Appendix V of the paper indexes every displayed result against the script and check that verify it. The numbered tests also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`. `p14_checks.py` takes about a minute.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails.
