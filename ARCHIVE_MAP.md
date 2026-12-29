# Archive map

**Kinematic Selection — the git repository.** This map describes the repository. The public archive at Zenodo, concept
DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118), which resolves to the current version, is built
from it; see *The Zenodo deposit* at the end. Correspondence: jaythrussell@gmail.com

---

## If you only read one thing

**`derivation/KS_complete_mathematical_derivation_v4.md`** — the master derivation, about 100,000 words in
twenty-five Parts, by topic, each opening with its results and their routes. It states every result with its proof and is the source of truth for the programme. It has its own
DOI ([10.5281/zenodo.22260676](https://doi.org/10.5281/zenodo.22260676)); the repository's text is ahead of the
deposit.

**For the status of a result**, read `STATUS_LEDGER.md`: one row per result, with its status, its routes, its checks
and every place it is stated.

**For the mathematics alone**, read MA and MB (concept DOIs [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514)
and [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266)). They assume nothing about the physics and
replace the five earlier mathematics papers.

**For whether it can be trusted**, read `RETRACTIONS_sep26.md`: every idea the programme held that failed, why it
fails, and what stands in its place.

---

## Structure

```
(root)                          the front documents (below)
derivation/                     the master derivation, the synthesis, the derivation's changelog
papers/                         physics papers/  maths papers/
scripts/                        main suite/  referee_tests/  libraries/  per paper/  graph/
                                pre sep 2026 scripts_superseded/
working docs/                   current/  superseded/  superseded_working files/ (not deposited)
verification_NEED_SEP_AUDIT/    pre aug 2026/  aug 2026/  sep 2026 full corpus double audit/ (not deposited)
figures/
software/                       leafgeom/
lean/                           the Lean 4 statements, proofs and statement audit
build/                          PDF build tooling and the documents' checks
zenodo/, .github/               Zenodo publishing (not deposited)
aixiv/                          aiXiv submissions: each paper's LaTeX and form text, the log (not deposited)
rh/                             everything on the Riemann hypothesis, kept apart from canon
lab/, .agents/                  the AI system's jobs and Gemini's skills (not deposited)
```

Several folder names contain spaces. Quote them in a shell.

---

## Root documents

| file | what it is |
|---|---|
| `README_sep26.md` | orientation: the postulate, where the programme stands, the deposits |
| `STATUS_LEDGER.md` | **the status of every result.** Every other document is written from it |
| `OPEN_PROBLEMS.md` | the unsolved problems and the leads, each a ledger row, and the work the archive owes |
| `RETRACTIONS_sep26.md` | the ideas that failed, and the deposits that carry one |
| `CHANGELOG.md` | the record of corrections to the front documents and registers, with their earlier texts |
| `KS_ANCHOR_v6_nov26.md` | the anchor: what KS is, how status is kept, what KS does not claim |
| `PROGRAMME_SUMMARY_sep26.md` | the results by topic |
| `KS_CHAIN_MAP_sep26.md` | the chains of results: what each node uses, what checks it, what it does not claim |
| `KS_supersession_manifest_sep26.md` | **the live file for every role**, and where the replaced files are |
| `ARCHIVE_MAP.md` | this map |
| `TEST_INDEX_sep26.md` | every numbered test to 708, 3001–3074 and 3093: what each checks and where it is. *Not a list of passing results* |
| `WORKING_METHODOLOGY.md` | the rules the work is run by |
| `HANDOFF_nov26.md` | the handoff between sessions: where the work stands, what is next, the publishing rules, the traps |
| `PROJECT_CANON.txt` | which files mirror into the claude.ai Project |
| `AI_DISCLOSURE.txt` | how the work was produced |

Every front document is written from the ledger and is on the lint's clean list (`build/stale_lint.py --gate`). The
deposits table is in the README, the programme summary and RETRACTIONS. `build_pdfs.sh` and `ks_pandoc_template.tex`
also sit at the root; see *Build tooling*.

---

## derivation/

| file | what it is |
|---|---|
| `KS_complete_mathematical_derivation_v4.md` | **the source of truth.** DOI [10.5281/zenodo.22260676](https://doi.org/10.5281/zenodo.22260676) |
| `KS_synthesis_sep26.md` | **the synthesis — the argument in brief.** The framework stated, every result cited to the derivation. DOI [10.5281/zenodo.22844356](https://doi.org/10.5281/zenodo.22844356) |
| `CHANGELOG.md` | the derivation's record of corrections and its provenance notes |
| `CHANGELOG_part_XIII_record.md` | Part XIII's earlier text, verbatim |

The derivation and the synthesis each have a `.pdf` beside them.

Precedence: **where any other document disagrees with the derivation, the derivation wins. Where the derivation
disagrees with a numbered test carrying explicit pass criteria, the test wins, and the derivation is corrected.**

---

## papers/

**`physics papers/`** — Papers I–VIII and 9–11, with the Paper II appendix. Each is `.md` with a `.pdf` beside it.

| # | title | file | DOI |
|---|---|---|---|
| I | The postulate and its forced consequences | `KS_paper1_v3` | [20946486](https://doi.org/10.5281/zenodo.20946486) |
| II | What can be a leaf — appendix `KS_paper2_appendix_v2`, same DOI | `KS_paper2_v2` | [20946777](https://doi.org/10.5281/zenodo.20946777) |
| III | Horizons and boundaries | `KS_paper3_v3` | [20947189](https://doi.org/10.5281/zenodo.20947189) |
| IV | Realization and regularity of the leaf | `KS_paper4_v1` | [21263832](https://doi.org/10.5281/zenodo.21263832) |
| V | The second-order realization: residue, kernel, and stratification | `KS_paper5_v1` | [21264520](https://doi.org/10.5281/zenodo.21264520) |
| VI | The structure survey | `KS_paper6_v2` | [21325679](https://doi.org/10.5281/zenodo.21325679) |
| VII | Rotation, inhomogeneity, and the mathematical closure of the selection criterion | `KS_paper7` | [21997570](https://doi.org/10.5281/zenodo.21997570) |
| VIII | Placement gauge, the integral ladder, and the scope of the Euclidean reconstruction | `KS_paper8_v1` | [22258125](https://doi.org/10.5281/zenodo.22258125) |
| 9 | The quermassintegral ladder and the parts of the gravitational action — *standalone, no framework assumed* | `KS_paper9` | [22844252](https://doi.org/10.5281/zenodo.22844252) |
| 10 | The thermodynamics of the quermassintegral ladder — *needs only Paper 9* | `KS_paper10` | [22844277](https://doi.org/10.5281/zenodo.22844277) |
| 11 | The Euclidean measure: tension, the causal ceiling, and what reconstruction returns | `KS_paper11` | [22844308](https://doi.org/10.5281/zenodo.22844308) |

**`maths papers/`** — MA and MB, and mathematics papers 1–5, which they replace. All are independent of the physics.

| # | title | file | DOI |
|---|---|---|---|
| MA | Riemannian three-manifolds as hypersurfaces of Euclidean four-space: the realizability operator, its symbol, and its linearisation at the round sphere | `papers/maths/MA/paper/MA` | concept [23765514](https://doi.org/10.5281/zenodo.23765514); version 6.1 [24723795](https://doi.org/10.5281/zenodo.24723795) |
| MB | Closed three-manifolds as hypersurfaces of Euclidean four-space: compactness, the homogeneous geometries, and total absolute curvature | `papers/maths/MB/paper/MB` | concept [23805266](https://doi.org/10.5281/zenodo.23805266); version 5.1 [24723797](https://doi.org/10.5281/zenodo.24723797) |
| 1 | The Einstein adjugate and the Codazzi obstruction | `KS_maths_paper_1_v4` (deposit v3; erratum `KS_maths_paper_1_v3_erratum`) | [21978286](https://doi.org/10.5281/zenodo.21978286) |
| 2 | Meagerness of the realizable set, and a degenerate-branch obstruction | `KS_maths_paper_2_v2` | [22171949](https://doi.org/10.5281/zenodo.22171949) |
| 3 | An exclusion atlas for the Thurston geometries | `KS_maths_paper_3_v2` | [22172083](https://doi.org/10.5281/zenodo.22172083) |
| 4 | The realizability operator: symbol, ellipticity, and meagreness | `KS_maths_paper_4` | [22844150](https://doi.org/10.5281/zenodo.22844150) |
| 5 | The atlas completed: exclusions, the ladder, and three routes to the round sphere | `KS_maths_paper_5` | [22844201](https://doi.org/10.5281/zenodo.22844201) |

A deposited text is fixed. A failed idea it carries is listed in `RETRACTIONS_sep26.md` with the deposit; an erratum to
a result that holds is in the paper's erratum file or its next Zenodo version. Papers 9–11 are deposited as drafts; the
physics draft G1 recuts Papers 9 and 10 for geometric analysts. MA and MB each list in their Appendix C every
statement of mathematics papers 1–5 that changes. `papers/maths/MA/` and `papers/maths/MB/` are MA's and MB's deposits (paper,
scripts, run log), with their sources in `working docs/current/maths_rewrite/`; `MA_hexagon/` and `MB_hexagon/` hold
the LaTeX sources sent to Hexagon. The script bundle for each earlier paper is in `scripts/per paper/`.

---

## scripts/

Python 3.11+, with numpy, sympy, scipy and mpmath; matplotlib for the five scripts that draw figures. No pinned
requirements file is in the repository.

| folder | contents |
|---|---|
| `main suite/` | 447 files: 407 numbered and named tests (15–355 and 622–688, with letter variants, the legacy named tests and the twelve scope tests), the helper and audit scripts (`audit2_*`, `run_b*`, `t107d`–`t110`, `g196`–`g200`, `verify*`, `vf2`, `patch4`, `ks_selector_szekeres_gate`), copies of the libraries, and `_SILENT_SCRIPTS.txt` |
| `gemini/` | tests 3001–3129, with gaps (with `RUN_LOG.txt` for 3001–3033, 3118–3125 and 3126–3129; 3050–3058 in the run logs of `working docs/current/further_explore_11dec26/` and 3074 in `big_witt_ene_bridge_16dec26/`; 3034–3049 are logged in the run logs of the maths papers' bundles, `papers/maths/M1/` to `papers/maths/M10/`, 3059–3063 in their reviews, and 3071–3073 in S6's bundle), self-contained scripts running under `python3 -I` |
| `referee_tests/` | tests 180–190, with copies of three libraries. 181–189 are only here; 180 and 190 are identical to the main-suite copies |
| `libraries/` | `bijet`, `ratjets`, `ks_jlib`, `ks_speclib`, `ks_pathlib`: the master copies. The copies in the test folders are identical. The three `ks_*` libraries carry `__main__` guards; `bijet` runs its self-test on import |
| `graph/` | the octality matrix as a graph: `build_graph.py`, `build_atlas.py`, `curated.json`, the atlas template and a README |
| `per paper/` | 16 zip bundles: Papers I–VI (`ks_paperN_tests_images.zip`, scripts and figures), Paper VII (`paper7_scripts.zip`), Paper VIII (`paper8_scripts.zip`), mathematics papers 1–3 (`mathspaperN_scripts.zip`), and mathematics papers 4–5 and Papers 9–11 (`KS_*_bundle.zip`, with their drafts) |
| `pre sep 2026 scripts_superseded/` | 117 scripts written before September 2026: tests 1–5 under their `testN_` names, earlier copies of tests 15–84 and of the legacy and scope tests, `rederive_m_rho.py`, and `retired/` — the retired tests 18–20, `historical/` (tests 6–14 and the KO-era tests 16, 17, 23, 24, 27, 30–32) and the June `session scripts/` |

MA's and MB's tests are also in their bundles; each physics paper's tests (600–621) are in its bundle,
`papers/physics/<ID>/scripts/`.

**Not every script gates.** Every script in the main suite loads its libraries under `python3 -I` from any folder.
The older scripts carry an exit-code wrapper that turns printed verdicts into an exit code and exits 1 on a crash or a
nonzero `sys.exit`; 30 of them carry G-11's gated checks, and 56 scripts that print no verdict are classified in
`_SILENT_SCRIPTS.txt` (13 exploratory, 36 replaced, 7 retired) — for those, exit 0 means only that they ran, not a
pass. Tests 157–355, 600–688, 3001–3074, 3093 and the referee tests carry their own gates.

**Numbering.** Tests 1–14 exist only under their `testN_` names, in `pre sep 2026 scripts_superseded/`. 118, 127 and
151 are libraries, not tests. 37, 42 and 43 are not used. Three file names carry a download suffix ` (1)` (190, 200,
210), and `test_200` is present twice, byte-identical.

**Three scripts pass their own gates and are wrong** — `test_185`, `test_186`, `test_188`, in `referee_tests/`. They
carry banners naming the error (RETRACTIONS F31–F32). Several other scripts carry one failed check; the test index
lists the tests that replace others.

**Retired tests also sit in the main suite.** Copies of the retired tests 18–20 and of the KO-era tests 16, 17, 23, 24,
27 and 30–32 are in `main suite/`, harnessed and without a banner. Read them as history, not as live checks.

**`test_105` carries its helpers inline** and prints gated checks (one case per call with an argument).

**Two traps that will bite anyone re-running this work.** `sympy.simplify` does not reduce certain trigonometric
expressions arising in Codazzi computations and returns false nonzero components: expand trigonometrically first, and
always carry a positive control on the round sphere. And Gauss–Legendre nodes crowd the poles of the polar coordinate,
so $\det\mathbb M$ evaluated at the outermost node can be spuriously negative: recheck on an interior grid.

---

## working docs/

Not papers: the dated working record. `KS_supersession_manifest_sep26.md` lists each file's role.

`current/`

| file or folder | what it is |
|---|---|
| `KS_session_log_oct26.md` | **the session log**: every commit with its hash, and the results and decisions behind it |
| `KS_archive_repair_plan_12nov26.md` | the repair of the archive to its current form |
| `KS_physics_paper_plan_01nov26.md` | the physics papers by audience and grade, with their DOIs |
| `KS_paper_plan_25oct26.md` | the paper plan whose maths half became MA and MB |
| `KS_extensions_writeup_oct26.md` | the working write-up the derivation cites for write-ups G7, G8 and H5 |
| `KS_parked_referee_corrections_sep26.md` | referee items routed to documents other than the derivation |
| `KS_openai_math_repo_review_07oct2026.md` | OpenAI's mathematics release, read against KS |
| `KS_outreach_list_22oct26.md` | outreach: the people whose work the papers meet |
| `KS_outreach_contacts_08nov26.md`, `KS_outreach_tracker.md`, `outreach_endorsements_10dec26/`, `outreach_posts_10dec26/` | outreach contacts, drafts and posts; they hold people's addresses, so they stay out of the archive's deposit, as `outreach_drafts_30nov26/` does |
| `maths_rewrite/` | MA's and MB's sources and drafting notes |
| `maths_drafts_dec26/` | the working notes of the maths papers M1–M10: each paper's drafting and polish handoff |
| `intake_physics_drafts_nov26/` | the drafting record of the seventeen physics papers R1–W8: the brief, the findings, the notes, W8's draft |
| `intake_15oct26/`, `intake_17oct26/`, `intake_24oct26/`, `intake_25oct26/`, `intake_gemini_carbon_12nov26/`, `intake_gemini_app_02dec26/` and the eleven `intake_gemini_*` folders of 25–27 November | intake folders, as received; kept out of the archive's deposit |
| `gemini_extended_maths_07dec26/`, `m6_m7_research_dec26/`, `paper_dossiers_dec26/`, `downstream_dec26/` | Gemini's December work as received, with its handoffs and Claude's reviews; kept out of the archive's deposit like every intake folder |
| `graph_08dec26/`, `refit_24oct26/`, `scratch_26oct26/`, `scripts_15oct26/` | working folders; `graph_08dec26/` holds the rebuilt octality graph, and `scripts_15oct26/` holds the run log of tests 273–355 |
| `kerr_pappas_14dec26/` | the note on Pappas's exterior metrics, every result checked with Claude's own code (tests 673–677, in its `scripts/`) |
| `further_explore_11dec26/`, `big_witt_ene_bridge_16dec26/` | nine extensions (Kerr's leaf in $E^4$, the odd-dimensional Einstein volume, the leaf's Dirichlet-to-Neumann operator, conformal realizability, the Lorentzian mirror, Darboux–Egorov, Kubota in every dimension, Witten spinors, the odd spheres) with Gemini's write-ups and Claude's review (`REVIEW_20dec26.md`), canon in derivation §112; and the Big Witt note with its review; intake material, kept out of the archive's deposit |
| `review_15dec26/` | Claude's reviews of Gemini's row work (rows 47, 70, 73, 80, C-11) and the checks of the Pappas note, with their scripts and run logs |
| `matrix_cols_9_to_13_16dec26/`, `p16_matrix_atlas_13col_16dec26/` | the matrix's fields 9–13 as Gemini built them, with Claude's review and grading; the catalogue of all 481 cells (S6's supplement), the 13-field graph and the atlas the site serves (`graph_13col/`); intake material, kept out of the archive's deposit |

`superseded/` — earlier findings and plans, the working plans that have been carried out, and the October handoff.

`superseded_working files/` — the earlier anchors (v4, v5), the earlier derivations (August, the first September
pass), and the rest of the August document set. Its `aug26 findings/` folder holds identical copies of eleven files
that are also in `superseded/`.

---

## verification_NEED_SEP_AUDIT/

Audits, red-team passes and code audits, by date. `pre aug 2026/` holds the July code audit, the red-team passes,
objections and dispositions for Papers V and VI, and the red/blue review. `aug 2026/` holds the two mathematical
audits, the August code audits of tests 85–107, the sweeps and the phase 2–3 verification records. `sep 2026 full
corpus double audit/` is the placeholder for the audit of the whole archive in its current form, which follows the
repair (`working docs/current/KS_archive_repair_plan_12nov26.md`).

The September referee pass produced 42 findings: roughly two dozen were applied, several were rejected on examination,
and three of the referee's own predictions were refuted by the tests they prompted. That record is in
`derivation/CHANGELOG.md`, in `working docs/current/KS_parked_referee_corrections_sep26.md`, and in the tests in
`scripts/referee_tests/`. The external review of MA, MB and the physics papers is in
`working docs/current/intake_gemini_carbon_12nov26/`, and its findings are applied.

---

## figures/

Figures from Papers I–VI (`fig_ks1_*` … `fig_ks6_*`), and `E4_sign_robustness.png`, the plot `test_49` writes.

---

## software/

`leafgeom/`, with its README. The octality matrix's graph, its builder and the atlas page's template are in
`scripts/graph/`, with a README; the built graph is `working docs/current/graph_08dec26/`. The 13-field graph, read from both
spreads of §61, and its atlas are built in `working docs/current/p16_matrix_atlas_13col_16dec26/graph_13col/`.

---

## Replaced material

Three folders: `working docs/superseded/`, `working docs/superseded_working files/` and
`scripts/pre sep 2026 scripts_superseded/`. Nothing in them is current. If a file exists both there and elsewhere, the
other copy is the live one; `KS_supersession_manifest_sep26.md` gives the mapping.

---

## Build tooling

`build/` holds the PDF tooling: `prep.py`, a glyph preprocessor that replaces glyphs with words or maths so that
xelatex can build (run its `--report` mode first); `build.sh`; `tpl.tex`; and `README_build.md`, which gives the pandoc
command, with the `lists_without_preceding_blankline` reader extension. It also holds the documents' two checks:
`stale_lint.py`, which flags superseded wordings, provenance notes and stale hedges against the ledger (its `--gate`
mode fails on any hit in a clean file), and `check_open_problems.py`, which checks that `OPEN_PROBLEMS.md` cites every
open or lead row of the ledger. `build_pdfs.sh` and `ks_pandoc_template.tex` at the root are the older pdflatex route.

---

## The Zenodo deposit

The public archive is built from this repository and published by the `zenodo-archive-release` workflow
(`.github/zenodo/archive_release.py` and `.json`). The root documents the `.json` names go up as files, and each
top-level folder as a zip: `derivation`, `figures`, `lean`, `papers`, `rh`, `scripts` and `software`. Left out:
`working docs`, `verification_NEED_SEP_AUDIT`, `lab`, the pre-September scripts, every `HANDOFF.md`, the working
files at the root (the handoff, `PROJECT_CANON.txt`, `WORKING_METHODOLOGY.md`), the build tooling and the publishing
plumbing (`zenodo/`, `aixiv/`, `hexagon/`, `.github/`). The public repository is built from the same list, so it
holds the same files. Every record's keywords and links are set from `.github/zenodo/metadata_plan.json`, all by
concept DOI.

Version 5.4 was the first deposit built this way. Versions up to 5.1 used numbered folders, which have never existed
in git; for anyone holding one of those deposits, they correspond to the repository as follows (read from the folder
names).

| deposit folder | repository |
|---|---|
| `00_START_HERE/` | the root documents (the synthesis is in `derivation/`) |
| `01_papers/physics/`, `mathematics/` | `papers/physics papers/`, `papers/maths papers/` |
| `02_derivation/` | `derivation/` |
| `03_scripts/main_suite/`, `per_paper/`, `libraries/`, `superseded/` | `scripts/main suite/`, `per paper/`, `libraries/`, `pre sep 2026 scripts_superseded/` |
| `04_working_docs/current/`, `superseded/` | `working docs/current/`, `superseded/`, `superseded_working files/` |
| `05_verification/` | `verification_NEED_SEP_AUDIT/` |
| `06_figures/` | `figures/` |
| `99_superseded/` | `working docs/superseded_working files/` |

---

## Two things worth knowing before you read anything

**On prior art.** The algebraic reduction the selection criterion rests on — that the Gauss equation determines the
second fundamental form and realizability then reduces to Codazzi on that tensor — is the Beez–Killing theorem on the
nondegenerate branch and, as a condition on every metric, Bryan, Ivaki and Scheuer's in Lorentzian signature
(arXiv:1906.02381), whose driving tensor is Chow and Hamilton's cross curvature tensor, $\mathrm{adj}\,\mathbb M$, the same
tensor as the branch-free variable $P$. What is new is the analysis of the operator — its symbol, linearisation,
kernel, closed range, the TT exclusion, the shell classification and the second-order structure — and the Euclidean
global results (`RETRACTIONS_sep26.md` N1–N4).

**On how this was produced.** Derivations were checked and scripts drafted with the assistance of a large language
model. Results are checked apart from the drafting: symbolically where the quantity is exact, numerically on an
independent pipeline where it is not. The record has known gaps: 56 older scripts print no verdict (classified in
`scripts/main suite/_SILENT_SCRIPTS.txt`), and the independent code audits cover the suite to test 107. Where a
prediction made during verification was refuted by it, the refutation is kept with the failed pre-registration. The
full disclosure is in `AI_DISCLOSURE.txt`.
