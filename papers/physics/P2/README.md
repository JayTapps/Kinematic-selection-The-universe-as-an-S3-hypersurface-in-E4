# Verification bundle

**Paper.** J. Thrussell, *One lattice for the wall: Hurwitz quaternions, reflection-positive gauge fields and fermions on a closed leaf, and the couplings measured at the cutoff* (2026).
**This record** carries the paper, its verification scripts and their run log: concept DOI [10.5281/zenodo.25716893](https://doi.org/10.5281/zenodo.25716893).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P2.md`, `paper/P2.pdf` | the paper source and its PDF |
| `scripts/` | the verification scripts: tests 285, 636, 656, 657, 665, 682, 700, 701, 735, 736, 737, 738, 781, 782, 783, 3030, 3031 and 3078, and `p2_checks.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: ledger map, objections, prior art, dossier diff |

Appendix V of the paper indexes every displayed result against the script and check that verify it.

## Running

Python 3.10 or later with `sympy`, `numpy` and `scipy`.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

Each script states its checks in its docstring before computing, prints pass/fail verdicts from the computed values, and exits non-zero if any fails. Where a check had to be re-posed after its first run, the docstring records the first run, what failed and why.
