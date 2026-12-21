#!/usr/bin/env python3
"""Axiom audit checker for KS Lean 4 formalisation (LEAN_PLAN.md §Aim #4 & §CI #2).

Runs `lake env lean Audit.lean` (or parses captured output in --self-test) and verifies:
  1. Lean exits 0 with zero errors.
  2. Every `#print axioms` declaration lists ONLY a subset of the permitted axioms:
       {"propext", "Classical.choice", "Quot.sound"}
     (catching `sorryAx`, `Lean.ofReduceBool`, `Lean.ofReduceNat`, `Lean.trustCompiler`,
     and any custom `axiom`).
  3. If `Challenge/manifest.json` registers headline theorems, every registered theorem
     must appear in `Audit.lean`'s `#print axioms` output.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

PERMITTED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

# Standard Lean 4 `#print axioms` output formats:
#   'Foo.bar' depends on axioms: [propext, Classical.choice, Quot.sound]
#   'Foo.baz' does not depend on any axioms
RE_DEPENDS = re.compile(r"^'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]\s*$")
RE_NO_AXIOMS = re.compile(r"^'([^']+)'\s+does not depend on any axioms\s*$")


def parse_print_axioms(output: str) -> dict[str, list[str]]:
    """Parse Lean `#print axioms` output into {theorem_name: [axioms...]}."""
    found: dict[str, list[str]] = {}
    for raw in output.splitlines():
        line = raw.strip()
        m1 = RE_DEPENDS.match(line)
        if m1:
            thm = m1.group(1).strip()
            ax_str = m1.group(2).strip()
            axioms = [a.strip() for a in ax_str.split(",") if a.strip()]
            found[thm] = axioms
            continue
        m2 = RE_NO_AXIOMS.match(line)
        if m2:
            found[m2.group(1).strip()] = []
    return found


def audit_axioms_output(
    output: str,
    required_theorems: list[str] | None = None,
    permitted: frozenset[str] = PERMITTED_AXIOMS,
) -> tuple[bool, dict[str, Any]]:
    """Validate parsed `#print axioms` output against permitted axioms and required theorem list."""
    parsed = parse_print_axioms(output)
    bad_theorems: list[dict[str, Any]] = []
    for thm, axioms in parsed.items():
        disallowed = sorted(set(axioms) - permitted)
        if disallowed:
            bad_theorems.append({"theorem": thm, "disallowed_axioms": disallowed, "all_axioms": axioms})

    missing_theorems = sorted(set(required_theorems or []) - set(parsed.keys()))
    ok = (len(bad_theorems) == 0) and (len(missing_theorems) == 0)
    return ok, {
        "ok": ok,
        "permitted_axioms": sorted(permitted),
        "audited_theorems": parsed,
        "n_audited": len(parsed),
        "bad_theorems": bad_theorems,
        "missing_required_theorems": missing_theorems,
    }


def load_required_theorems(lean_dir: Path) -> list[str]:
    manifest_path = lean_dir / "Challenge" / "manifest.json"
    if not manifest_path.is_file():
        return []
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception:
        return []
    req: list[str] = []
    for entry in data.get("challenges") or []:
        if entry.get("status", "active") == "draft":
            continue
        for t in entry.get("theorem_names") or []:
            req.append(str(t))
    return req


def run_self_test() -> int:
    fails: list[str] = []

    def check(name: str, cond: bool) -> None:
        if not cond:
            fails.append(name)
        print(f"[{'PASS' if cond else 'FAIL'}] {name}", flush=True)

    good_out = (
        "'KS.MA.det_adjugate_3x3' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
        "'KS.MA.simple_id' does not depend on any axioms\n"
    )
    ok, rep = audit_axioms_output(good_out, required_theorems=["KS.MA.det_adjugate_3x3"])
    check("P1: standard axioms + empty axioms pass", ok and rep["n_audited"] == 2)

    ok_empty, _ = audit_axioms_output("", required_theorems=[])
    check("P2: empty Audit.lean passes when 0 challenges registered", ok_empty)

    # Negative controls
    bad_sorry = "'KS.MA.thmA' depends on axioms: [propext, sorryAx]\n"
    ok_s, rep_s = audit_axioms_output(bad_sorry)
    check("C1 [control]: sorryAx MUST fail", (not ok_s) and rep_s["bad_theorems"][0]["disallowed_axioms"] == ["sorryAx"])

    bad_native = "'KS.MA.thmA' depends on axioms: [propext, Lean.ofReduceBool, Lean.trustCompiler]\n"
    ok_n, _ = audit_axioms_output(bad_native)
    check("C2 [control]: Lean.ofReduceBool / trustCompiler MUST fail", not ok_n)

    bad_custom = "'KS.MA.thmA' depends on axioms: [propext, KS.postulate_axiom]\n"
    ok_c, _ = audit_axioms_output(bad_custom)
    check("C3 [control]: custom axiom MUST fail", not ok_c)

    ok_miss, rep_m = audit_axioms_output(good_out, required_theorems=["KS.MA.missing_thm"])
    check("C4 [control]: missing required headline theorem MUST fail", (not ok_miss) and rep_m["missing_required_theorems"] == ["KS.MA.missing_thm"])

    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Audit Lean 4 #print axioms output against standard axioms.")
    ap.add_argument("--lean-dir", type=Path, default=Path("lean"))
    ap.add_argument("--audit-file", type=str, default="Audit.lean")
    ap.add_argument("--json-out", type=Path, default=None)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return run_self_test()

    audit_path = args.lean_dir / args.audit_file
    if not audit_path.is_file():
        print(f"[FAIL] check_axioms: missing {audit_path}", flush=True)
        return 1

    proc = subprocess.run(
        ["lake", "env", "lean", str(args.audit_file)],
        cwd=str(args.lean_dir),
        capture_output=True,
        text=True,
        timeout=600,
    )
    combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
    required = load_required_theorems(args.lean_dir)
    ok_ax, rep = audit_axioms_output(combined, required_theorems=required)
    rep["lean_exit_code"] = proc.returncode
    rep["ok"] = (proc.returncode == 0) and ok_ax

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")

    if proc.returncode != 0:
        print(f"[FAIL] check_axioms: `lake env lean {args.audit_file}` exited {proc.returncode}:\n{combined}", flush=True)
        return 1
    if not ok_ax:
        for b in rep["bad_theorems"]:
            print(f"[FAIL] check_axioms: {b['theorem']} uses disallowed axioms {b['disallowed_axioms']}", flush=True)
        if rep["missing_required_theorems"]:
            print(f"[FAIL] check_axioms: missing #print axioms for {rep['missing_required_theorems']}", flush=True)
        return 1

    print(
        f"[PASS] check_axioms: {args.audit_file} clean ({rep['n_audited']} theorem(s) audited; "
        f"only standard axioms {sorted(PERMITTED_AXIOMS)} permitted).",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
