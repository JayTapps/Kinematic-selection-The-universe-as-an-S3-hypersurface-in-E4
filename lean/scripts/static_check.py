#!/usr/bin/env python3
"""Static integrity check for KS Lean 4 formalisation files (LEAN_PLAN.md §Aim #5).

Enforces the Hadwiger / LEAN_PLAN.md static standard across `lean/`:
  - Strips Lean line comments (`-- ...`), nested block comments (`/- ... -/`),
    and string literals while preserving line numbers.
  - Rejects in all solution/mutant/audit files:
      * `axiom`, `sorry`, `admit`, `sorryAx`, `lcProof`
      * `native_decide`, `Lean.ofReduceBool`, `Lean.ofReduceNat`, `Lean.trustCompiler`
      * `implemented_by`, `extern`, `unsafe`, `opaque`, `partial`
      * custom elaborators, macros, syntax, or tactics (`macro`, `macro_rules`,
        `elab`, `elab_rules`, `syntax`, `declare_syntax_cat`, `initialize`,
        `builtin_initialize`, `notation`, `infix`, `infixl`, `infixr`, `prefix`, `postfix`)
      * weakening `set_option` directives (`debug.*`, `linter.*`, `sorryAsError`,
        `maxHeartbeats`, `Elab.async`, `kernel.*`, `trust*`, `backward.*`, `compiler.*`)
  - Inside `Challenge/*.lean`, allows `sorry` (the required statement placeholder) while
    still forbidding every other construct above.

Prints [PASS]/[FAIL] per check and exits 1 on any violation.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

# Forbidden token/keyword patterns applied to comment-stripped, string-stripped Lean code.
ALWAYS_FORBIDDEN: list[tuple[str, re.Pattern[str]]] = [
    ("axiom_decl", re.compile(r"\baxiom\b")),
    ("admit", re.compile(r"\badmit\b")),
    ("sorryAx", re.compile(r"\bsorryAx\b")),
    ("lcProof", re.compile(r"\blcProof\b")),
    ("native_decide", re.compile(r"\bnative_decide\b")),
    ("ofReduceBool", re.compile(r"\b(?:Lean\.)?ofReduce(?:Bool|Nat)\b")),
    ("trustCompiler", re.compile(r"\b(?:Lean\.)?trustCompiler\b")),
    ("implemented_by", re.compile(r"\bimplemented_by\b")),
    ("extern_attr", re.compile(r"@\[[^\]]*\bextern\b|\bextern\b")),
    ("unsafe_kw", re.compile(r"\bunsafe\b")),
    ("opaque_decl", re.compile(r"(?:^|\s)opaque\s+")),
    ("partial_def", re.compile(r"(?:^|\s)partial\s+(?:def|theorem|lemma|instance)\b")),
    ("custom_macro", re.compile(r"(?:^|\s)(?:local\s+|scoped\s+)?(?:macro|macro_rules)\b")),
    ("custom_elab", re.compile(r"(?:^|\s)(?:local\s+|scoped\s+)?(?:elab|elab_rules)\b")),
    ("custom_syntax", re.compile(r"(?:^|\s)(?:local\s+|scoped\s+)?(?:syntax|declare_syntax_cat)\b")),
    ("custom_notation", re.compile(r"(?:^|\s)(?:local\s+|scoped\s+)?(?:notation|infixl?|infixr|prefix|postfix)\b")),
    ("init_hook", re.compile(r"(?:^|\s)(?:builtin_)?initialize\b")),
    (
        "weakening_set_option",
        re.compile(
            r"\bset_option\s+(?:"
            r"debug\.|"
            r"linter\.|"
            r"sorryAsError|"
            r"maxHeartbeats\s+0\b|"
            r"Elab\.async|"
            r"kernel\.|"
            r"trust|"
            r"backward\.|"
            r"compiler\.|"
            r"checkBinderAnnotations"
            r")"
        ),
    ),
]

SOLUTION_ONLY_FORBIDDEN: list[tuple[str, re.Pattern[str]]] = [
    ("sorry", re.compile(r"\bsorry\b")),
]


def strip_lean_comments_and_strings(src: str) -> str:
    """Remove Lean `--` comments, nested `/- ... -/` comments, and string literals, preserving newlines."""
    out: list[str] = []
    i = 0
    n = len(src)
    block_depth = 0
    in_line_comment = False
    in_string = False

    while i < n:
        ch = src[i]
        nxt = src[i + 1] if i + 1 < n else ""

        if in_line_comment:
            if ch == "\n":
                in_line_comment = False
                out.append("\n")
            else:
                out.append(" ")
            i += 1
            continue

        if block_depth > 0:
            if ch == "/" and nxt == "-":
                block_depth += 1
                out.append("  ")
                i += 2
            elif ch == "-" and nxt == "/":
                block_depth -= 1
                out.append("  ")
                i += 2
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        if in_string:
            if ch == "\\" and i + 1 < n:
                out.append("\n" if nxt == "\n" else "  ")
                i += 2
            elif ch == '"':
                in_string = False
                out.append('"')
                i += 1
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        if ch == "-" and nxt == "-":
            in_line_comment = True
            out.append("  ")
            i += 2
        elif ch == "/" and nxt == "-":
            block_depth = 1
            out.append("  ")
            i += 2
        elif ch == '"':
            in_string = True
            out.append('"')
            i += 1
        else:
            out.append(ch)
            i += 1

    return "".join(out)


def check_lean_source(src: str, filename: str, allow_sorry: bool = False) -> list[dict[str, Any]]:
    """Return list of static violations found in Lean source text."""
    cleaned = strip_lean_comments_and_strings(src)
    rules = list(ALWAYS_FORBIDDEN)
    if not allow_sorry:
        rules.extend(SOLUTION_ONLY_FORBIDDEN)

    violations: list[dict[str, Any]] = []
    for line_no, line in enumerate(cleaned.splitlines(), start=1):
        for rule_name, pat in rules:
            m = pat.search(line)
            if m:
                violations.append(
                    {
                        "file": filename,
                        "line": line_no,
                        "rule": rule_name,
                        "match": m.group(0).strip(),
                        "snippet": line.strip()[:120],
                    }
                )
    return violations


def collect_lean_files(lean_dir: Path) -> list[tuple[Path, bool]]:
    """Return list of (path, allow_sorry) for all project .lean files under lean_dir."""
    files: list[tuple[Path, bool]] = []
    skip_dirs = {".lake", "build", "_lean4export", "_nanoda_lib", "scripts"}
    for path in sorted(lean_dir.rglob("*.lean")):
        rel = path.relative_to(lean_dir)
        if any(part in skip_dirs for part in rel.parts):
            continue
        is_challenge = len(rel.parts) >= 2 and rel.parts[0] == "Challenge"
        files.append((path, is_challenge))
    return files


def check_directory(lean_dir: Path) -> tuple[bool, dict[str, Any]]:
    files = collect_lean_files(lean_dir)
    all_violations: list[dict[str, Any]] = []
    checked_files: list[str] = []
    for path, allow_sorry in files:
        rel = path.relative_to(lean_dir).as_posix()
        checked_files.append(rel)
        src = path.read_text(encoding="utf-8", errors="replace")
        v = check_lean_source(src, rel, allow_sorry=allow_sorry)
        all_violations.extend(v)
    ok = len(all_violations) == 0
    return ok, {
        "ok": ok,
        "n_files_checked": len(checked_files),
        "files_checked": checked_files,
        "n_violations": len(all_violations),
        "violations": all_violations,
    }


def run_self_test() -> int:
    fails: list[str] = []

    def check(name: str, cond: bool) -> None:
        if not cond:
            fails.append(name)
        print(f"[{'PASS' if cond else 'FAIL'}] {name}", flush=True)

    # Positive: clean Lean file whose comments and strings mention forbidden words
    clean_src = """
    /- Nested /- sorry axiom native_decide -/ comment -/
    -- another comment mentioning unsafe implemented_by extern macro elab
    def msg : String := "sorry axiom native_decide set_option debug.skipKernelTC true"
    theorem trivial_ok : True := trivial
    """
    check("P1: clean file with forbidden words only in comments/strings passes", len(check_lean_source(clean_src, "KS/Clean.lean")) == 0)
    check("P2: Challenge file allows sorry", len(check_lean_source("theorem t : True := by sorry\n", "Challenge/T.lean", allow_sorry=True)) == 0)

    # Negative controls: EVERY forbidden construct MUST fail!
    bad_cases = [
        ("C1 [control]: solution sorry rejected", "theorem t : True := by sorry\n", False),
        ("C2 [control]: axiom rejected", "axiom bogus : False\n", False),
        ("C3 [control]: challenge axiom rejected", "axiom bogus : False\n", True),
        ("C4 [control]: native_decide rejected", "theorem t : 1 = 1 := by native_decide\n", False),
        ("C5 [control]: implemented_by rejected", "@[implemented_by foo] def bar := 1\n", False),
        ("C6 [control]: extern rejected", "@[extern \"c_fn\"] def bar : Nat := 1\n", False),
        ("C7 [control]: unsafe rejected", "unsafe def bad : Nat := 0\n", False),
        ("C8 [control]: custom macro rejected", "macro \"cheat\" : tactic => `(tactic| trivial)\n", False),
        ("C9 [control]: custom elab rejected", "elab \"cheat\" : tactic => pure ()\n", False),
        ("C10 [control]: custom syntax rejected", "syntax \"my_tac\" : tactic\n", False),
        ("C11 [control]: weakening set_option debug.skipKernelTC rejected", "set_option debug.skipKernelTC true\n", False),
        ("C12 [control]: weakening set_option linter false rejected", "set_option linter.unusedVariables false\n", False),
        ("C13 [control]: weakening set_option sorryAsError rejected", "set_option sorryAsError false\n", False),
        ("C14 [control]: initialize hook rejected", "initialize myRef : Nat := pure 0\n", False),
        ("C15 [control]: admit rejected", "theorem t : True := by admit\n", False),
    ]
    for label, code, allow_sorry in bad_cases:
        v = check_lean_source(code, "Test.lean", allow_sorry=allow_sorry)
        check(label, len(v) > 0)

    # Directory walk test
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "KS").mkdir()
        (root / "Challenge").mkdir()
        (root / ".lake").mkdir()
        (root / "KS" / "Good.lean").write_text("theorem ok : True := trivial\n", encoding="utf-8")
        (root / "Challenge" / "C.lean").write_text("theorem c : True := by sorry\n", encoding="utf-8")
        (root / ".lake" / "Ignored.lean").write_text("axiom ignored_dep : False\n", encoding="utf-8")
        ok, rep = check_directory(root)
        check("P3: directory scan passes clean KS + Challenge and ignores .lake/", ok and rep["n_files_checked"] == 2)

    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Static integrity checker for KS Lean 4 files.")
    ap.add_argument("--lean-dir", type=Path, default=Path("lean"))
    ap.add_argument("--file", type=Path, action="append", default=[], help="Check specific file(s) instead of full lean-dir.")
    ap.add_argument("--allow-sorry", action="store_true", help="Allow sorry (for checking a standalone Challenge file).")
    ap.add_argument("--json-out", type=Path, default=None)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return run_self_test()

    if args.file:
        all_v: list[dict[str, Any]] = []
        for f in args.file:
            v = check_lean_source(f.read_text(encoding="utf-8", errors="replace"), str(f), allow_sorry=args.allow_sorry)
            all_v.extend(v)
        ok = len(all_v) == 0
        rep = {"ok": ok, "n_files_checked": len(args.file), "files_checked": [str(f) for f in args.file], "n_violations": len(all_v), "violations": all_v}
    else:
        ok, rep = check_directory(args.lean_dir)

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")

    if ok:
        print(f"[PASS] static_check: {rep['n_files_checked']} Lean file(s) clean (0 forbidden constructs).", flush=True)
        return 0
    for v in rep["violations"]:
        print(f"[FAIL] static_check: {v['file']}:{v['line']} [{v['rule']}] matched {v['match']!r} -> {v['snippet']}", flush=True)
    return 1


if __name__ == "__main__":
    sys.exit(main())
