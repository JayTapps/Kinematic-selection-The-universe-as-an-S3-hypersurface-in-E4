# Gemini's tests (3001 onward)

Gemini's verification scripts. Its scripts take numbers from 3000 upward (Claude's stay below), and new ones follow
the standard in `.agents/skills/ks-scripts/SKILL.md`.

**3001–3033** are the 33 scripts of branch `gemini-extensions-19nov26`
(`working docs/current/intake_gemini_extensions_19nov26/scripts/`), renumbered in the order of Gemini's notes. Each
is self-contained (standard library only) and follows the standard:
- claims registered in its docstring;
- a `[PASS]`/`[FAIL]` line for every check;
- at least one control that must fail;
- exit 1 on any failure.

The conversion (card G-06) is described in `working docs/current/intake_gemini_scripts_standard_25nov26/HANDOFF.md`.
It also replaced the three checks that tested nothing: two in 3023 and 3031's $\Pi_E = \Pi_B$.

`RUN_LOG.txt` is their run on 25 November 2026: each script on its own with `python3 -I` from an empty directory. All
33 exit 0, with 357 `[PASS]` lines (118 of them controls) and no `[FAIL]`. Claude reran them on 26 November with the
same result.

Eight scripts import a sibling: 3002, 3004, 3005, 3010, 3012, 3014, 3015 and 3020. They put their own folder on
`sys.path` first, so they run under `python3 -I`.

What each checks, and the derivation section it supports, is in `TEST_INDEX_sep26.md` ("Tests 3001–3033").

| test | was |
|---|---|
| 3001 | `verify_item1_J_gradient.py` |
| 3002 | `check_delta_G.py` |
| 3003 | `verify_ext1_milnor_J.py` |
| 3004 | `verify_item2_open_prob7.py` |
| 3005 | `verify_item2_l2_classification.py` |
| 3006 | `verify_ext2_open_prob7_jets_and_l3.py` |
| 3007 | `verify_ext2b_cartan_open_prob7.py` |
| 3008 | `verify_ext2c_global_l3.py` |
| 3009 | `verify_item3_k_adapted_elliptic.py` |
| 3010 | `check_gram_formula.py` |
| 3011 | `verify_ext3_gram_formula.py` |
| 3012 | `verify_item4_round_shells.py` |
| 3013 | `verify_ext4_orthogonal_shells.py` |
| 3014 | `verify_item5_kerr_doran_realizability.py` |
| 3015 | `derive_exact_kerr_M.py` |
| 3016 | `verify_ext5_kerr_BL_and_HT.py` |
| 3017 | `verify_items_6_to_13.py` |
| 3018 | `verify_smarr_measure_bridge.py` |
| 3019 | `verify_ext6_cubic_AF_and_mellin.py` |
| 3020 | `verify_ext7_noether_ladder.py` |
| 3021 | `verify_ext8_unruh_rindler.py` |
| 3022 | `verify_ext9_cpt_so4.py` |
| 3023 | `verify_ext10_multinode_bell_decoherence.py` |
| 3024 | `verify_ext11_imcf_penrose_row57.py` |
| 3025 | `verify_ext12_aps_eta_chern_simons.py` |
| 3026 | `verify_ext13_bms_memory_row75.py` |
| 3027 | `verify_ext14_neutrino_budget_row74.py` |
| 3028 | `verify_ext15_membrane_kss.py` |
| 3029 | `verify_ext16_qnm_greybody_echoes_row75.py` |
| 3030 | `verify_ext17_smatrix_qed_wall.py` |
| 3031 | `verify_ext17b_4d_os_isotropy.py` |
| 3032 | `verify_ext18_double_copy_berry.py` |
| 3033 | `verify_ext19_statmech_gsl.py` |
