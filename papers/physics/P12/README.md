# Verification bundle

**Paper.** J. Thrussell, *Three hints, one number: DESI DR2 and the CMB against a closed universe with a fixed cosmological constant* (2026).
**This record** carries the paper, its verification scripts and their run logs: concept DOI [10.5281/zenodo.25716955](https://doi.org/10.5281/zenodo.25716955).
**The author's other work** is archived at concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).

## Contents

| path | what |
|---|---|
| `paper/P12.md`, `paper/P12.pdf`, `paper/P12_fig1.png` | the paper source, its PDF and its figure |
| `scripts/` | tests 303, 322, 613, 653, 669, 681 and 758, `p12_checks.py`, `p12_supernovae.py` and `p12_figure.py` |
| `RUN_LOG.txt` | the output of the final run of every script under `python3 -I` (85 checks, 0 failures) |
| `SUPERNOVA_LOG.txt` | the output of `p12_supernovae.py` with the public supernova data |
| `README.md` | this file |
| `HANDOFF.md` | drafting handoff: what the review changed, ledger map, objections |

Appendix V of the paper indexes every displayed result against the script and check that verify it. Tests 303 and 613 also hold checks for other papers.

## Running

Python 3.10 or later with `sympy`, `numpy`, `scipy` and `mpmath`; `matplotlib` for the figure. `p12_checks.py` takes about two minutes.

    cd scripts
    for t in *.py; do python3 -I "$t" || echo "FAILED: $t"; done

The DESI and CMB numbers are embedded. The supernova samples (about 55 MB, public) are not in the bundle:

    git clone --depth 1 https://github.com/CobayaSampler/sn_data
    python3 -I p12_supernovae.py sn_data

Each script states its checks in its docstring before computing, prints `PASS` or `FAIL` for each from the computed values, and exits non-zero if any fails.
