# Verification bundle

**Paper.** J. Thrussell, *CPT and spin–statistics from the turns of a square: two theorems at finite lattice spacing, and exact CPT at an ultraviolet wall* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716947](https://doi.org/10.5281/zenodo.25716947).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P9.md`, `paper/P9.pdf` | the paper source and its PDF |
| `scripts/` | the verification scripts: tests 148, 656, 657, 700, 3022 and 3076, and `p9_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (63 checks, 0 failures) |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map, objections |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the first run, what failed and why.
