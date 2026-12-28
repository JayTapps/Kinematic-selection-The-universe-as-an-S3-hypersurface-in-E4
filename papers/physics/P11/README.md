# Verification bundle

**Paper.** J. Thrussell, *A logarithm for every rigid motion: what two positions of a closed universe share in light and in gravity, and a near–far duality that only three dimensions allow* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716953](https://doi.org/10.5281/zenodo.25716953).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P11.md`, `paper/P11.pdf` | the paper source and its PDF |
| `scripts/` | the verification scripts: tests 627, 660, 3017, 3019, 3073 and 3090, and `p11_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (81 checks, 0 failures) |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map, objections |

Appendix V of the paper indexes every displayed result against the script and check that verify it. Tests 3017, 3019 and 3073 also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails.
