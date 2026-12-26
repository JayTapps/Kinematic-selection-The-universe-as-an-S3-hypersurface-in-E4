#!/usr/bin/env python3
"""Kernel replay of exactly the modules KS and Audit import, one module per leanchecker process (G-43, 26 Dec).

Why this script:
  - `leanchecker M` reads M as a prefix and replays every built module under it at once. A parent module (KS.Defs,
    KS.MB) therefore drags in its children, and a run that replayed KS.Defs together with KS.Defs.MA, KS.Defs.MB and
    KS.Defs.MBFoldBirth was killed (exit 139, run 52007522877, 26 Dec).
  - The children were there because lean-action restores `.lake` from the previous run's cache, which holds the
    .oleans the challenge build made. So the set of built .oleans is not the set to replay.

What it does:
  1. The local import closure of the roots (default KS and Audit), read from the sources' `import` lines.
  2. For each module in the closure with declarations of its own (import-only roots such as KS and KS.Defs carry
     none, so there is nothing of theirs to replay), and for each Mutants module: move aside every built .olean under
     that module's name that the module does not itself import, run `lake env leanchecker <module>`, put them back.
     Each run then replays the module and only what it imports from under its own name.
  3. Exit 1 on the first failure, or if a module in the closure was not built.
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

IMPORT_RE = re.compile(r"^\s*import\s+([A-Za-z0-9_.']+)", re.M)
DECL_RE = re.compile(
    r"^\s*(?:@\[[^\]]*\]\s*)*(?:(?:private|protected|noncomputable|partial|nonrec)\s+)*"
    r"(?:def|theorem|lemma|abbrev|structure|class|inductive|instance|example|axiom|opaque|namespace|section|variable)\b",
    re.M,
)


def strip_comments(src: str) -> str:
    """Remove nested /- -/ block comments and -- line comments (strings in Lean sources here never hold them)."""
    out, i, depth, n = [], 0, 0, len(src)
    while i < n:
        if src.startswith("/-", i):
            depth += 1
            i += 2
        elif depth and src.startswith("-/", i):
            depth -= 1
            i += 2
        elif depth:
            i += 1
        elif src.startswith("--", i):
            j = src.find("\n", i)
            i = n if j < 0 else j
        else:
            out.append(src[i])
            i += 1
    return "".join(out)


def source_of(lean_dir: Path, module: str) -> Path:
    return lean_dir / (module.replace(".", "/") + ".lean")


def local_imports(lean_dir: Path, module: str) -> list[str]:
    path = source_of(lean_dir, module)
    if not path.is_file():
        return []
    mods = IMPORT_RE.findall(strip_comments(path.read_text(encoding="utf-8")))
    return [m for m in mods if source_of(lean_dir, m).is_file()]


def has_declarations(lean_dir: Path, module: str) -> bool:
    return bool(DECL_RE.search(strip_comments(source_of(lean_dir, module).read_text(encoding="utf-8"))))


def closure(lean_dir: Path, roots: list[str]) -> dict[str, set[str]]:
    """Every local module reachable from the roots, mapped to the local modules it imports transitively."""
    deps: dict[str, set[str]] = {}

    def visit(m: str, stack: tuple[str, ...]) -> set[str]:
        if m in deps:
            return deps[m]
        if m in stack:
            return set()
        acc: set[str] = set()
        for d in local_imports(lean_dir, m):
            acc.add(d)
            acc |= visit(d, stack + (m,))
        deps[m] = acc
        return acc

    for r in roots:
        visit(r, ())
    return deps


def built_modules(oleans: Path) -> dict[str, Path]:
    return {
        str(p.relative_to(oleans).with_suffix("")).replace(os.sep, "."): p
        for p in oleans.rglob("*.olean")
    }


def to_hide(module: str, own_deps: set[str], built: dict[str, Path]) -> list[str]:
    """Built modules whose names start with `module`'s and that it does not import: leanchecker's prefix match would
    replay them. A raw string prefix, not only children after a dot, in case the match is on the string
    (KS.Defs.MB against KS.Defs.MBFoldBirth); setting aside a module the target does not import costs nothing."""
    return sorted(c for c in built if c != module and c.startswith(module) and c not in own_deps)


def replay(lean_dir: Path, module: str, own_deps: set[str], built: dict[str, Path], oleans: Path) -> int:
    hide = to_hide(module, own_deps, built)
    with tempfile.TemporaryDirectory(dir=oleans.parent) as tmp:
        moved = []
        try:
            for c in hide:
                dst = Path(tmp) / (c + ".olean")
                os.replace(built[c], dst)
                moved.append((dst, built[c]))
            note = f" (set aside: {', '.join(hide)})" if hide else ""
            print(f"replaying {module}{note}", flush=True)
            return subprocess.run(["lake", "env", "leanchecker", module], cwd=lean_dir).returncode
        finally:
            for dst, src in moved:
                os.replace(dst, src)


def run_self_test() -> int:
    fails: list[str] = []

    def check(name: str, cond: bool) -> None:
        fails.extend([] if cond else [name])
        print(f"[{'PASS' if cond else 'FAIL'}] {name}", flush=True)

    with tempfile.TemporaryDirectory() as t:
        root = Path(t)
        files = {
            "KS.lean": "/- root -/\nimport KS.Defs\n",
            "KS/Defs.lean": "/-\nRoot module for definitions. def in a comment\n-/\n",
            "KS/Defs/MA.lean": "import Mathlib.Data.Real.Basic\ndef a : Nat := 1\n",
            "KS/Defs/MB.lean": "def b : Nat := 2\n",
            "KS/Defs/MBFoldBirth.lean": "import KS.Defs.MB\nnoncomputable def c : Nat := 3\n",
            "KS/MB.lean": "import KS.Defs.MB\ntheorem t : True := trivial\n",
            "Audit.lean": "import KS\nimport KS.MB\n#print axioms t\n",
        }
        for rel, txt in files.items():
            (root / rel).parent.mkdir(parents=True, exist_ok=True)
            (root / rel).write_text(txt, encoding="utf-8")
        deps = closure(root, ["KS", "Audit"])
        check("P1: the closure is KS, KS.Defs, KS.MB, KS.Defs.MB, Audit", set(deps) == {"KS", "KS.Defs", "KS.MB", "KS.Defs.MB", "Audit"})
        check("P2: KS.Defs.MA and KS.Defs.MBFoldBirth (challenge-only) are outside it", "KS.Defs.MA" not in deps and "KS.Defs.MBFoldBirth" not in deps)
        check("P3: import-only roots carry no declarations", not has_declarations(root, "KS") and not has_declarations(root, "KS.Defs"))
        check("P4: modules with declarations are found", has_declarations(root, "KS.MB") and has_declarations(root, "KS.Defs.MBFoldBirth"))
        built = {m: Path(m) for m in ["KS", "KS.Defs", "KS.Defs.MA", "KS.Defs.MB", "KS.Defs.MBFoldBirth", "KS.MB", "KS.MB.FoldBirth", "Audit"]}
        check("P5: replaying KS.Defs.MB sets aside KS.Defs.MBFoldBirth (a string prefix it does not import)",
              to_hide("KS.Defs.MB", deps["KS.Defs.MB"], built) == ["KS.Defs.MBFoldBirth"])
        check("P6: replaying KS.MB sets aside a cached child it does not import", to_hide("KS.MB", deps["KS.MB"], built) == ["KS.MB.FoldBirth"])
        check("C1 [control]: a parent's imported child is kept", to_hide("KS.Defs.MBFoldBirth", {"KS.Defs.MB"}, built) == []
              and to_hide("KS.Defs", {"KS.Defs.MB"}, built) == ["KS.Defs.MA", "KS.Defs.MBFoldBirth"])
    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lean-dir", type=Path, default=Path("lean"))
    ap.add_argument("--roots", nargs="*", default=["KS", "Audit"])
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return run_self_test()

    lean_dir = args.lean_dir.resolve()
    oleans = lean_dir / ".lake" / "build" / "lib" / "lean"
    if not oleans.is_dir():
        print(f"no {oleans} after the build", flush=True)
        return 1
    deps = closure(lean_dir, args.roots)
    built = built_modules(oleans)
    missing = sorted(m for m in deps if m not in built)
    if missing:
        print(f"[FAIL] not built: {', '.join(missing)}", flush=True)
        return 1
    targets = [m for m in sorted(deps) if has_declarations(lean_dir, m)]
    skipped = sorted(set(deps) - set(targets))
    print(f"[select] {len(targets)} modules with declarations in the closure of {args.roots}; import-only, nothing to replay: {', '.join(skipped) or 'none'}", flush=True)
    mutants = sorted("Mutants." + p.stem for p in (lean_dir / "Mutants").glob("*.lean"))
    unbuilt = [m for m in mutants if m not in built]
    if unbuilt:
        print(f"[FAIL] mutants not built: {', '.join(unbuilt)}", flush=True)
        return 1
    for m in targets + mutants:
        own = deps.get(m) or set(closure(lean_dir, [m])[m])
        rc = replay(lean_dir, m, own, built, oleans)
        if rc != 0:
            print(f"[FAIL] leanchecker {m}: exit {rc}", flush=True)
            return 1
    print(f"[PASS] kernel replay: {len(targets)} modules and {len(mutants)} mutants, one per process", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
