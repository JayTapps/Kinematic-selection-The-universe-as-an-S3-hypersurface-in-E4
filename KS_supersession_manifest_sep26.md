# Archive supersession manifest

Which file is live for each role, where the files it replaced are kept, and the rule that settles a disagreement.
Paths are from the repository root.

## Live documents

| role | live file |
|---|---|
| the status of every result | `STATUS_LEDGER.md` |
| the unsolved problems and the leads | `OPEN_PROBLEMS.md` |
| the ideas that failed | `RETRACTIONS_sep26.md` |
| the record of corrections to the front documents and registers | `CHANGELOG.md` |
| master mathematics, the source of truth | `derivation/KS_complete_mathematical_derivation_v4.md` |
| the derivation's record of corrections | `derivation/CHANGELOG.md`, with `derivation/CHANGELOG_part_XIII_record.md` |
| synthesis | `derivation/KS_synthesis_sep26.md` |
| framework anchor | `KS_ANCHOR_v6_nov26.md` |
| programme summary | `PROGRAMME_SUMMARY_sep26.md` |
| chain map | `KS_CHAIN_MAP_sep26.md` |
| archive front matter | `README_sep26.md` |
| archive map | `ARCHIVE_MAP.md` |
| supersession manifest | this file |
| test index | `TEST_INDEX_sep26.md` |
| working method | `WORKING_METHODOLOGY.md` |
| handoff between sessions | `HANDOFF_nov26.md` |
| Project mirror list | `PROJECT_CANON.txt` |
| the mathematics, local questions | MA: source `working docs/current/maths_rewrite/MA_draft.md`; deposit `papers/maths papers/MA_bundle/` (concept [10.5281/zenodo.23765514](https://doi.org/10.5281/zenodo.23765514), version 5.1) |
| the mathematics, global questions | MB: source `working docs/current/maths_rewrite/MB_draft.md`; deposit `papers/maths papers/MB_bundle/` (concept [10.5281/zenodo.23805266](https://doi.org/10.5281/zenodo.23805266), version 4.1) |
| the deposited papers | `papers/physics papers/` and `papers/maths papers/` |
| the physics papers of November 2026 | `papers/physics papers/<ID>_bundle/` (deposited; DOIs in `README_sep26.md`); W8, held, in `working docs/current/intake_physics_drafts_nov26/W8/`; planned in `working docs/current/KS_physics_paper_plan_01nov26.md` |
| the test suite | `scripts/main suite/`, `scripts/referee_tests/`, the MA and MB bundles' `scripts/`, and each draft's `scripts/` |
| the lint and the open-problems check | `build/stale_lint.py`, `build/check_open_problems.py` |
| AI disclosure | `AI_DISCLOSURE.txt` |

## Working records

Dated records in `working docs/current/`. Each is the record of its date; the live documents above state the
current position.

| record | file |
|---|---|
| the session log: every commit with its hash, results, decisions | `KS_session_log_oct26.md` |
| the archive's repair to its current form | `KS_archive_repair_plan_12nov26.md` |
| the paper plan (the maths half executed as MA and MB; the physics half replaced by the plan of 1 November) | `KS_paper_plan_25oct26.md` |
| the working write-up of the 15 October extensions, cited by the derivation for write-ups G7, G8 and H5 | `KS_extensions_writeup_oct26.md` |
| referee items routed to documents other than the derivation | `KS_parked_referee_corrections_sep26.md` |
| the OpenAI mathematics release read against KS | `KS_openai_math_repo_review_07oct2026.md` |
| outreach | `KS_outreach_list_22oct26.md`, `KS_outreach_contacts_08nov26.md` |
| MA's and MB's drafting notes | `maths_rewrite/MA_drafting_notes.md`, `maths_rewrite/MB_drafting_notes.md` |
| intake folders, as received | `intake_15oct26/`, `intake_17oct26/`, `intake_24oct26/`, `intake_25oct26/`, `intake_gemini_carbon_12nov26/` |
| the Riemann layer | `rh/` at the root: everything on RH, from Fable and Gemini, kept apart from canon (its README) |
| working folders | `graph_24oct26/`, `refit_24oct26/`, `scratch_26oct26/`, `scripts_15oct26/` |

## Where the replaced files are

| what | where |
|---|---|
| the earlier anchors (v4, v5), the August and September derivations (v3 among them), the maths root, the IFT setup, the dimension-general boundary note, the forward Euclidean selector note, the observational status note, the placement-law note, the August programme overview, the August supersession note | `working docs/superseded_working files/` |
| earlier findings and plans: the August findings documents, the Paper VII plan and errata, the September repair plan, the September routing plan for papers 2–3, the findings for tests 111–156, the maths rewrite outline, MB's outline, the ox-alpha session output, the October handoff | `working docs/superseded/` |
| the August findings documents, a second copy | `working docs/superseded_working files/aug26 findings/` |
| the scripts written before September 2026; the retired scripts | `scripts/pre sep 2026 scripts_superseded/`; its `retired/` |
| mathematics papers 1–5 | replaced by MA (papers 1, 2 and 4) and MB (papers 2, 3, 4 and 5); each paper's Appendix C lists every statement that changes, and the Zenodo records carry the links |
| the earlier texts of the front documents and RETRACTIONS | `CHANGELOG.md` |
| the derivation's earlier Part XIII and its provenance notes | `derivation/CHANGELOG_part_XIII_record.md`, `derivation/CHANGELOG.md` |

Not in the repository: the KO-era documents other than `working docs/superseded/KO_embedding_positivity_measure_derivation.md`;
`KS_programme_overview_sep26.md`; the derivation's `sep26_v2`; `KS_corpus_edit_script_aug26.md`;
`KS_canal_tie_theorem_postaudit.md` (the canal tie is derivation §§21–24); `KS_programme_plan_beyond_VI_aug26.md`
(a sweep copy is `verification_NEED_SEP_AUDIT/aug 2026/KS_programme_plan_beyond_VI_sweep.md`); the July release's
`requirements_frozen.txt`.

## Historical records — keep, do not update

The red-team passes and dispositions, the two mathematical audits with their findings logs (all in
`verification_NEED_SEP_AUDIT/`), the per-session findings documents, the earlier paper drafts inside the bundles in
`scripts/per paper/`, and the KO-era document above. They record how results were reached, wrong turns included.
Where one is wrong on a point, `RETRACTIONS_sep26.md` says so and the master derivation carries the result.

## Known trap

`KO_issues_register_june2026_v2.md` is wrong on the void-embedding obstruction, which it declares resolved on a
Gauss-only criterion, and on the non-variational bending selector (RETRACTIONS F1, F3). It is not in the repository;
do not source a copy of it.

## The rule

The ledger decides a result's status. Where any document disagrees with the master derivation, the master wins.
Where the master disagrees with a numbered test that carries explicit pass criteria, the test wins, and the master
is corrected.
