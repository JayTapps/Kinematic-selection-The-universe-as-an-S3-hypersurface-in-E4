# Verification bundle

**Paper.** J. Thrussell, *Strong CP without an axion: $\bar\theta = 0$ from a positive Euclidean measure, no elementary pseudoscalar, and the smallest instanton* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716897](https://doi.org/10.5281/zenodo.25716897).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P4.md`, `paper/P4.pdf` | the paper source and its PDF |
| `scripts/` | the verification scripts: tests 277, 285, 700, 776 and 3075, and `p4_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: ledger map, objections, prior art, dossier diff |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with `sympy`, `numpy` and `mpmath`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `[PASS]` or `[FAIL]` for each from the computed values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the first run, what failed and why. `p4_checks.py` takes about two minutes, test 776 about seven, and the others under a minute each.
