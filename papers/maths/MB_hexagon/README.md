# MB, LaTeX source for Hexagon

`MB.tex` is the paper deposited at concept DOI 10.5281/zenodo.23805266 with its verification bundle (`../MB_bundle/`),
converted for Hexagon, which compiles from TeX source. It was produced from
`../MB_bundle/paper/MB.md`, without its title block, by `build/prep.py` and pandoc 3.1.3 (standalone LaTeX, default
template, 11pt, 1in margins, the `lists_without_preceding_blankline` reader extension), with the author line set by
hand. It compiles cleanly with pdflatex and with xelatex (41 pages each), with no errors, no overfull boxes and no
missing characters.

The submission zip holds `MB.tex` and `anc/`, which carries the twenty-one verification scripts (tests 345–353, 355, 624,
628, 639, 3001, 3003–3008 and 3025; they import sympy, mpmath and the standard library, and 624 and 628 also numpy) and the run log
(`RUN_LOG.log`, Hexagon's accepted extension for logs). Hexagon accepts only `.py` and data extensions in `anc/`, so
the bundle's README stays on Zenodo.
