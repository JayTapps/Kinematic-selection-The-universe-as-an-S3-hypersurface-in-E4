# Verification bundle

**Paper.** J. Thrussell, *Charge on a closed leaf: Maxwell and gravitoelectromagnetism as one split, no net monopole or NUT charge, and why a neutral universe has three colours* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716887](https://doi.org/10.5281/zenodo.25716887).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P1.md`, `paper/P1.pdf` | the paper source and its PDF (includes P3 as Section 3) |
| `scripts/` | the verification scripts: tests 277, 300, 320, 630, 658, 777 and 3077, and `p1_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: ledger map, objections, prior art, dossier diff |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with `sympy`, `numpy` and `scipy`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `[PASS]` or `[FAIL]` for each from the computed values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the first run, what failed and why. Every script here runs in under a minute.
