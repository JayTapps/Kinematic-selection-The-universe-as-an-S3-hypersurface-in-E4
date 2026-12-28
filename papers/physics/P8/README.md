# Verification bundle

**Paper.** J. Thrussell, *The entropy of a leaf is the charge of its advance: an area law from the first moment of the mass, the sign of clumping, and a first law for stars at rest* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716926](https://doi.org/10.5281/zenodo.25716926).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P8.md`, `paper/P8.pdf` | the paper source and its PDF |
| `scripts/` | the verification scripts: tests 662, 3018, 3020 (with 3001 and 3019, which it imports), 3033 and 3089, and `p8_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map, objections |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the first run, what failed and why.
