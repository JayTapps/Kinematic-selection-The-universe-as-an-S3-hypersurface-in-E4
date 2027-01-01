#!/usr/bin/env python3
"""
test_3100_atlas_p16_integrity.py — Integrity, parser, and sync checks for the
13-column P16 matrix document, graph_13col.json, and atlas_13col.html.

Verifies every fix from working docs/current/intake_revision_briefs_21dec26/
S6_P16_atlas_revision_brief.txt and G-35 (21 December 2026):
  - S6_bundle/supplement/ is byte for byte the working copy, or S6 version 1.2 as deposited (the working
    copy moves with canon, and the deposited supplement follows with S6's next version)
  - zero row references > 37 and zero split 3-digit ledger row references
  - zero theorem-number cell references (e.g. 32.3/32.4 from 11.2; 7.8/7.9 from 34.1)
  - zero false-positive hub memberships (steiner, n_6pi, n_m5, n_bern, Q, n_sb)
  - dark-theme CSS variables (--f9..--f13) and removal of dead S.anim block
  - 21 and 26 December content syncs, and zero wording that STATUS_LEDGER.md lists as superseded
  - every cell of the atlas is the cell of derivation §61 today (P8, 26 December, Claude)
  - failing controls verifying the validator catches injected regressions.
"""
import contextlib
import hashlib
import importlib.util
import io
import json
import re
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
P16_DIR = REPO / "working docs" / "current" / "p16_matrix_atlas_13col_16dec26"
GRAPH_DIR = P16_DIR / "graph_13col"
S6_SUPP = REPO / "papers" / "physics papers" / "S6_bundle" / "supplement"
DERIVATION = REPO / "derivation" / "KS_complete_mathematical_derivation_v4.md"
S6_DEPOSITED = {  # sha256 of S6 version 1.2's supplement (as deposited)
    "P16.md": "d22600c77ea6dfc79985b485229275e796ae2a764f85c804e2eff239c9237d03",
    "atlas_13col.html": "74a6f4f5eec6160ecc875e20f15fe06993e3423cf6252c8b911b9d992fcb5980",
}

CLAIMS = [
    ("P1", "S6_bundle/supplement holds the working P16.md and atlas_13col.html, or S6 version 1.2's as deposited, byte for byte"),
    ("P2", "Embedded atlas DATA matches graph_13col.json with 481 cells, all filled, 36.5 the last (checked, test_754; 29 December)"),
    ("P3", "Zero row refs > 37 and zero bogus split 3-digit ledger row refs in DATA and P16.md"),
    ("P4", "Zero theorem-number cell refs (11.2->32.3/32.4, 34.1->7.8/7.9) in DATA and P16.md compositions"),
    ("P5", "Zero false-positive hubs (steiner on W2, n_6pi on 16pi, n_m5 on -5, n_bern on Bernoulli pressure, Q on 14.2/19.12, n_sb on 10.6)"),
    ("P6", "atlas_13col.html dark theme defines --f9..--f13 without duplication and omits dead S.anim block"),
    ("P7", "P16.md and atlas_13col.html carry the fixes of 21 and 26 December and no superseded wording of the ledger"),
    ("P8", "Every cell of the atlas equals the cell parsed from derivation §61 today, and P16.md carries the 26 December readings"),
    ("C1", "Failing control: row-ref validator catches injected row 184 / split [4,18] while build_graph_13col.find_refs strips it"),
    ("C2", "Failing control: cell-ref validator catches injected theorem numbers while build_graph_13col.find_refs strips them"),
    ("C3", "Failing control: hub validator catches injected false hubs while build_graph_13col.HUBS rejects them"),
]

results = []


def check(cid, cond, detail):
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"  {tag} {cid}: {detail}")
    results.append((cid, bool(cond), detail))


def load_builder():
    spec = importlib.util.spec_from_file_location("build_graph_13col", GRAPH_DIR / "build_graph_13col.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def extract_embedded_data(html_text):
    m = re.search(r"const DATA = (\{.*?\});\n", html_text, flags=re.S)
    if not m:
        return None
    return json.loads(m.group(1))


def validate_row_refs(cells_map):
    """Return list of invalid or bogus-split row references."""
    bad = []
    bogus_pairs = {
        "9.12": {4, 18},
        "15.7": {4, 18},
        "15.12": {4, 18},
        "10.9": {3, 16},
        "22.3": {3, 16},
        "12.9": {1, 19},
    }
    for cid, c in cells_map.items():
        for r in c.get("refs_rows", []):
            if not (1 <= r <= 37):
                bad.append((cid, f"row>{37}:{r}"))
            if r in bogus_pairs.get(cid, set()):
                bad.append((cid, f"bogus_split_row:{r}"))
    return bad


def validate_theorem_cell_refs(cells_map, compositions):
    """Return list of theorem-number false cell references."""
    bad = []
    forbidden_cell_refs = {
        "11.2": {"32.3", "32.4"},
        "34.1": {"7.8", "7.9"},
    }
    for cid, forb in forbidden_cell_refs.items():
        got = set(cells_map.get(cid, {}).get("refs_cells", []))
        hits = sorted(got & forb)
        if hits:
            bad.append((cid, f"theorem_cell_ref:{hits}"))
    for comp in compositions:
        tri = (comp["a"], comp["via"], comp["b"])
        if tri in {
            ("11.2", "32.3", "17.4"),
            ("11.2", "32.3", "17.3"),
            ("11.2", "32.4", "16.4"),
            ("34.4", "34.1", "7.9"),
            ("34.4", "34.1", "7.8"),
        }:
            bad.append(("comp", f"fake_comp:{tri}"))
    return bad


def validate_false_hubs(cells_map):
    """Return list of known false-positive hub memberships."""
    forbidden = {
        "steiner": [
            "4.10", "5.10", "7.10", "11.10", "12.10", "15.10", "17.10",
            "20.10", "22.10", "24.10", "26.10", "28.10", "32.10", "34.10",
        ],
        "n_6pi": ["13.1", "29.2", "33.4"],
        "n_m5": ["4.2", "26.6", "36.4"],
        "n_bern": ["13.11", "30.11"],
        "Q": ["14.2", "19.12"],
        "n_sb": ["10.6"],
    }
    bad = []
    for hub, cids in forbidden.items():
        for cid in cids:
            if hub in cells_map.get(cid, {}).get("hubs", []):
                bad.append((cid, f"false_hub:{hub}"))
    return bad


def main():
    print("=" * 72)
    print("test_3100_atlas_p16_integrity.py — Registered Claims")
    for cid, desc in CLAIMS:
        print(f"  {cid}: {desc}")
    print("=" * 72)

    p16_work = P16_DIR / "P16.md"
    p16_supp = S6_SUPP / "P16.md"
    atlas_work = GRAPH_DIR / "atlas_13col.html"
    atlas_supp = S6_SUPP / "atlas_13col.html"
    graph_json_path = GRAPH_DIR / "graph_13col.json"

    # P1: Byte-for-byte identity
    p16_bytes_w = p16_work.read_bytes()
    p16_bytes_s = p16_supp.read_bytes()
    atlas_bytes_w = atlas_work.read_bytes()
    atlas_bytes_s = atlas_supp.read_bytes()
    same = p16_bytes_w == p16_bytes_s and atlas_bytes_w == atlas_bytes_s
    deposited = (hashlib.sha256(p16_bytes_s).hexdigest() == S6_DEPOSITED["P16.md"]
                 and hashlib.sha256(atlas_bytes_s).hexdigest() == S6_DEPOSITED["atlas_13col.html"])
    check(
        "P1",
        (same or deposited) and len(p16_bytes_w) > 100000,
        f"P16 {len(p16_bytes_w)} B, atlas {len(atlas_bytes_w)} B; the supplement is "
        + ("the working copy" if same else "S6 version 1.2 as deposited" if deposited else "neither"),
    )

    # P2: Embedded atlas DATA == graph_13col.json & counts
    p16_text = p16_bytes_w.decode("utf-8")
    atlas_text = atlas_bytes_w.decode("utf-8")
    graph_data = json.loads(graph_json_path.read_text(encoding="utf-8"))
    atlas_data = extract_embedded_data(atlas_text)
    cells_map = {c["id"]: c for c in graph_data["cells"]}
    blanks_1_8 = sum(1 for c in graph_data["cells"] if c["evidence"] == "blank" and c["col"] <= 8)
    blanks_9_13 = sum(1 for c in graph_data["cells"] if c["evidence"] == "blank" and c["col"] >= 9)
    filled = sum(1 for c in graph_data["cells"] if c["evidence"] != "blank")
    # atlas_data embeds curated cards and omits raw 'cites' from each cell entry
    cell_keys = ("col", "domains", "evidence", "hubs", "id", "object", "refs_cells", "refs_rows", "row", "text")
    cells_match = atlas_data is not None and len(atlas_data.get("cells", [])) == len(graph_data["cells"]) and all(
        {k: ac[k] for k in cell_keys} == {k: gc[k] for k in cell_keys}
        for ac, gc in zip(atlas_data["cells"], graph_data["cells"])
    )
    core_match = cells_match and all(
        atlas_data.get(k) == graph_data.get(k)
        for k in ("objects", "hubs", "ref_edges", "candidates", "compositions", "loops")
    )
    check(
        "P2",
        core_match and len(graph_data["cells"]) == 481 and filled == 481 and blanks_1_8 == 0 and blanks_9_13 == 0 and cells_map["36.5"]["evidence"] == "checked",
        f"core_match={core_match}, cells={len(graph_data['cells'])}, filled={filled}, "
        f"blanks=({blanks_1_8}+{blanks_9_13})",
    )

    # P3: Row refs in DATA and P16.md
    bad_rows = validate_row_refs(cells_map)
    # Also scan P16.md *Links:* blocks for any row > 37 or leaked bogus row pairs
    p16_bad_links = []
    for m in re.finditer(r"^\- \*\*(\d+\.\d+) — .*?\*Links:\*\s*(.*)$", p16_text, flags=re.M):
        cid, links_str = m.group(1), m.group(2)
        for rm in re.finditer(r"\brows?\s+(\d+)\b", links_str):
            r = int(rm.group(1))
            if not (1 <= r <= 37):
                p16_bad_links.append((cid, f"row>{37}:{r}"))
        if cid == "15.7" and ("row 4" in links_str or "row 18" in links_str):
            p16_bad_links.append((cid, f"leaked_184_split:{links_str}"))
        if cid == "22.3" and ("row 3" in links_str or "row 16" in links_str):
            p16_bad_links.append((cid, f"leaked_163_split:{links_str}"))
    check(
        "P3",
        len(bad_rows) == 0 and len(p16_bad_links) == 0,
        f"DATA bad_rows={bad_rows}, P16 bad_links={p16_bad_links}",
    )

    # P4: Theorem-number cell refs in DATA and P16.md
    bad_thm = validate_theorem_cell_refs(cells_map, graph_data["compositions"])
    p16_fake_comp = "34.4 – 34.1 – 7.9" in p16_text or "11.2 – 32.3 – 17.4" in p16_text
    check(
        "P4",
        len(bad_thm) == 0 and not p16_fake_comp,
        f"DATA bad_thm={bad_thm}, P16 fake_comp={p16_fake_comp}",
    )

    # P5: False-positive hubs
    bad_hubs = validate_false_hubs(cells_map)
    check(
        "P5",
        len(bad_hubs) == 0,
        f"false_hubs={bad_hubs}",
    )

    # P6: CSS dark theme and dead S.anim block
    media_dark = re.search(r"@media \(prefers-color-scheme: dark\)\s*\{(.*?)\n  \}", atlas_text, flags=re.S)
    root_dark = re.search(r':root\[data-theme="dark"\]\s*\{(.*?)\}', atlas_text, flags=re.S)
    media_f9_count = media_dark.group(1).count("--f9:") if media_dark else -1
    root_has_f9_13 = root_dark is not None and all(f"--f{k}:" in root_dark.group(1) for k in range(9, 14))
    has_dead_anim = "S.anim" in atlas_text
    check(
        "P6",
        media_f9_count == 1 and root_has_f9_13 and not has_dead_anim,
        f"media_dark --f9 count={media_f9_count}, root_dark has --f9..--f13={root_has_f9_13}, has_S.anim={has_dead_anim}",
    )

    # P7: 21 Dec content syncs & zero superseded wordings
    superseded_pats = [
        r"OpenAI's \$d\$-leg",
        r"\$d\$-leg tripod (?:ladder|rate|tensor)",
        r"OpenAI's tripod rate on \$d\$ legs",
        r"1\.21600",
        r"through dimension 6\b",
        r"mean 2D shadow",
        r"Kubota 2D shadow",
    ]
    sec = REPO.joinpath("STATUS_LEDGER.md").read_text(encoding="utf-8").split("## Superseded wordings", 1)[1].split("\n## ", 1)[0]
    superseded_pats += re.findall(r"^- `([^`]+)` -> ", sec, flags=re.M)
    stale_hits = []
    for name, txt in (("P16.md", p16_text), ("atlas_13col.html", atlas_text)):
        for pat in superseded_pats:
            if re.search(pat, txt):
                stale_hits.append((name, pat))
    required_phrases = [
        ("P16.md", "mass dimension 6"),
        ("P16.md", "mean shadow boundary area"),
        ("P16.md", "1.21601"),
        ("P16.md", "two-level (zero/one-excitation) truncation"),
        ("P16.md", r"(\det L_h)^{-1}"),
        ("P16.md", r"d^2/4"),
        ("atlas_13col.html", "mass dimension 6"),
        ("atlas_13col.html", "mean shadow boundary area"),
        ("atlas_13col.html", "1.21601"),
        ("atlas_13col.html", "two-level (zero/one-excitation) truncation"),
        ("atlas_13col.html", "d^2/4"),
    ] + [
        (name, phr)
        for name in ("P16.md", "atlas_13col.html")
        for phr in ("16\\varepsilon" if name == "P16.md" else "16\\\\varepsilon", "test_705", "test_707", "test_709", "test_710", "Huygens",
                    "Fock", "advance}")
    ]
    missing_req = [
        (name, phr)
        for name, phr in required_phrases
        if phr not in (p16_text if name == "P16.md" else atlas_text)
    ]
    check(
        "P7",
        len(stale_hits) == 0 and len(missing_req) == 0,
        f"stale_hits={stale_hits}, missing_req={missing_req}",
    )

    # Load live builder for P8 and the failing controls
    builder = load_builder()

    # P8: the atlas is canon's §61 today
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        builder.main(str(DERIVATION), str(DERIVATION), tmp)
        live = {c["id"]: c for c in json.loads(Path(tmp, "graph_13col.json").read_text(encoding="utf-8"))["cells"]}
    moved = [k for k in live if live[k]["text"] != cells_map[k]["text"] or live[k]["evidence"] != cells_map[k]["evidence"]]
    badges = dict(re.findall(r"^- \*\*(\d+\.\d+) — [^*]+\*\* `\[([a-z]+)\]`", p16_text, flags=re.M))
    off = [k for k in live if badges.get(k) != live[k]["evidence"]]
    probe = dict(live["11.3"], text="one field induces $G$; no graviton pole")
    check(
        "P8",
        not moved and not off and len(live) == 481 and probe["text"] != cells_map["11.3"]["text"],
        f"cells that differ from §61: {moved}; P16 badges off: {off}",
    )

    # C1: Failing control for bogus row refs (>37 and split 184 -> 4,18)
    injected_rows = {"15.7": {"refs_rows": [4, 18, 184]}}
    caught_rows = validate_row_refs(injected_rows)
    _, live_rr = builder.find_refs("see ledger row 184 and row 163", 15)
    check(
        "C1",
        len(caught_rows) == 3 and len(live_rr) == 0,
        f"injected caught={len(caught_rows)} violations; live find_refs on ledger rows -> {live_rr}",
    )

    # C2: Failing control for theorem-number cell refs
    injected_thm = {"11.2": {"refs_cells": ["32.3", "32.4"]}, "34.1": {"refs_cells": ["7.8", "7.9"]}}
    caught_thm = validate_theorem_cell_refs(injected_thm, [{"a": "34.4", "via": "34.1", "b": "7.9"}])
    live_cr1, _ = builder.find_refs("Kerr modes (Theorems 32.3–32.4) and MA Theorems 7.8–7.9", 11)
    check(
        "C2",
        len(caught_thm) == 3 and len(live_cr1) == 0,
        f"injected caught={len(caught_thm)} violations; live find_refs on theorem ranges -> {live_cr1}",
    )

    # C3: Failing control for false-positive hubs
    injected_hubs = {
        "11.10": {"hubs": ["steiner"]},
        "13.1": {"hubs": ["n_6pi"]},
        "13.11": {"hubs": ["n_bern"]},
        "4.2": {"hubs": ["n_m5"]},
        "14.2": {"hubs": ["Q"]},
        "10.6": {"hubs": ["n_sb"]},
    }
    caught_hubs = validate_false_hubs(injected_hubs)
    hub_pats = {h[0]: [re.compile(p) for p in h[3]] for h in builder.HUBS}
    false_samples = [
        ("steiner", "Wasserstein distance $W_2(\\Sigma_0, \\Sigma_N) = O(a/N)$"),
        ("n_6pi", "Penrose inequality $M = \\sqrt{A/16\\pi}$"),
        ("n_bern", "exact steady Euler equation with Bernoulli pressure $p_B = \\frac34\\cos^2\\theta$"),
        ("n_m5", "CMB amplitude $4.6 \\times 10^{-5}$ and $t^{-5/2}$"),
        ("Q", "static spherical lump $Q = 2v^2/(c^2 r^2)$ and instanton charge $Q = \\Delta CS$"),
        ("n_sb", "Einstein-volume floor $864\\pi^4$"),
    ]
    live_false_hits = [
        h for h, sample in false_samples
        if any(p.search(sample) for p in hub_pats[h])
    ]
    check(
        "C3",
        len(caught_hubs) == 6 and len(live_false_hits) == 0,
        f"injected caught={len(caught_hubs)} violations; live HUBS false hits={live_false_hits}",
    )

    n_pass = sum(1 for _, ok, _ in results if ok)
    n_tot = len(results)
    print("=" * 72)
    print(f"SUMMARY: {n_pass}/{n_tot} PASS")
    if n_pass != n_tot:
        sys.exit(1)


if __name__ == "__main__":
    main()
