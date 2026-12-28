# Verification bundle

**Paper.** J. Thrussell, *What would show it wrong: fifteen tests of one leaf in flat four-space, and a new one from the first black holes* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25722579](https://doi.org/10.5281/zenodo.25722579).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P13.md`, `paper/P13.pdf` | the paper source and its PDF |
| `paper/P13_supplement.md` | the 57 derived items, each with the part or parts of the stage it is derived from |
| `scripts/` | tests 307, 654, 655, 656, 681, 704, 707, 3021, 3022, 3023, 3029 and 3030, and `p13_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (201 checks, 0 failures) |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map |

Appendix V of the paper indexes every displayed result against the script and check that verify it. The numbered tests also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`. Tests 654 and 707 compute greybody factors and take a few minutes; 707 loads 654 from the same folder.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

`python3 -I p13_checks.py --table` prints the supplement's table. Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails.
