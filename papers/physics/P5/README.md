# Verification bundle

**Paper.** J. Thrussell, *Neutrinos on a closed leaf: one length for every oscillation phase, no CP violation from heavy partners, and the mass sum in a closed universe* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716902](https://doi.org/10.5281/zenodo.25716902).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P5.md`, `paper/P5.pdf` | the paper source and its PDF |
| `scripts/` | the verification scripts: tests 322, 656, 657, 658, 700, 775, 3027 and 3088, and `p5_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map, objections |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the first run, what failed and why. `p5_checks.py` takes about two minutes.
