# MA, LaTeX source for Hexagon

`MA.tex` is the paper deposited at concept DOI 10.5281/zenodo.23765514, converted for Hexagon, which compiles from
TeX source. It was produced from `../MA_bundle/paper/MA.md`, without its title block, by `build/prep.py` and pandoc 3.1.3
(standalone LaTeX, default template, 11pt, 1in margins, the `lists_without_preceding_blankline` reader extension), with
the author line set by hand. It compiles cleanly with pdflatex and with xelatex (42 pages each), with no errors, no
overfull boxes and no missing characters.

The submission zip holds `MA.tex` and `anc/`, which carries the twenty-eight verification scripts (tests 325–327,
329–344, 354, 625–627, 629, 640, 3001, 3012 and 3013), `ratjets.py` and the run log (`RUN_LOG.log`, Hexagon's accepted extension for logs).
Hexagon accepts only `.py` and data extensions in `anc/`, so the bundle's README stays on Zenodo.
