#!/usr/bin/env python3
"""Comparator + kernel replay verifier for KS Lean 4 formalisation (LEAN_PLAN.md §Aim #2–#3, card G-16).

In Lean v4.35.0+ (including our pinned Physlib toolchain `leanprover/lean4:v4.36.0`),
`leanprover/comparator` and `leanprover/lean4checker` are built into core Lean as:
  - `lake comparator --config=<FILE> [--paranoid]`
  - `lake check [--paranoid]`
  - `lake env leanchecker [MODULES...]`
  - `leanexport` (built-in toolchain exporter used automatically by `lake comparator` & `lake check`)
  - `nanoda_bin` (independent Rust kernel bundled inside the v4.36.0 toolchain)

Every challenge runs with `nanoda_bin` enabled by default (`external_kernels: {"nanoda": [...]}`),
resolving bare `"nanoda_bin"` to the exact toolchain binary path from `lake env which nanoda_bin`
so `lake comparator`'s outer `whichExe` check always succeeds on both GitHub CI and Colab.

Passing `--paranoid` runs Lean's own kernel PLUS all 5 bundled independent checkers in v4.36.0:
`leanchecker-paranoid`, `lean4lean`, `nanoda`, `con-leche`, and `con-ron`.

Sandboxing:
  `lake comparator` and `lake check` sandbox untrusted project evaluation/build/export inside
  `bwrap` (`bubblewrap`, `COMPARATOR_BWRAP`). By default this script NEVER disables sandboxing:
  missing or blocked `bwrap` fails loudly (for GitHub CI). Only when an operator explicitly passes
  `--allow-no-sandbox-in-container` (e.g. inside a Colab Docker container without nested user
  namespaces) and `bwrap` fails with a container namespace error will it retry with
  `--inadvisably-no-sandbox` and record `"sandbox_mode": "inadvisably-no-sandbox-container-fallback"`.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any

STANDARD_AXIOMS = ["propext", "Quot.sound", "Classical.choice"]
DEFAULT_EXTERNAL_KERNELS: dict[str, list[str]] = {"nanoda": ["nanoda_bin"]}

_BWRAP_ERROR_MARKERS = (
    "bwrap",
    "bubblewrap",
    "no permissions to create new namespace",
    "operation not permitted",
    "setting up uid map",
    "cannot create user namespace",
    "unprivileged user namespaces",
    "can't create tmpfs",
    "can't mount",
    "can't bind mount",
)


def run_streaming(
    cmd: list[str],
    cwd: Path,
    timeout: int = 300,
    label: str = "",
    env: dict[str, str] | None = None,
) -> tuple[int, str, float]:
    """Run a command streaming output line-by-line so hangs are immediately diagnosable."""
    t0 = time.monotonic()
    tag = label or cmd[0]
    print(f"[run_comparator] $ {' '.join(cmd)}", flush=True)
    lines: list[str] = []
    proc = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    )
    assert proc.stdout is not None
    timed_out = False

    def _reader() -> None:
        for line in proc.stdout:
            lines.append(line.rstrip("\n"))
            print(f"[run_comparator:{tag}] {line}", end="", flush=True)

    th = threading.Thread(target=_reader, daemon=True)
    th.start()
    try:
        rc = proc.wait(timeout=timeout)
    except subprocess.TimeoutExpired:
        timed_out = True
        try:
            proc.terminate()
            proc.wait(timeout=10)
        except Exception:
            try:
                proc.kill()
            except Exception:
                pass
        rc = 124
    th.join(timeout=5)
    dt = round(time.monotonic() - t0, 2)
    out = "\n".join(lines)
    if timed_out:
        out = f"[timed out after {timeout}s]\n{out}".strip()
    print(f"[run_comparator] {tag} exit={rc} ({dt}s)", flush=True)
    return rc, out, dt


def detect_lean_tools(lean_dir: Path) -> dict[str, Any]:
    """Probe which verification tools are available in the active Lean toolchain / PATH."""
    bwrap_env = os.environ.get("COMPARATOR_BWRAP")
    info: dict[str, Any] = {
        "lake": shutil.which("lake"),
        "lean": shutil.which("lean"),
        "bwrap": (bwrap_env if bwrap_env and Path(bwrap_env).is_file() else None) or shutil.which("bwrap"),
        "leanchecker": None,
        "leanexport": None,
        "nanoda_bin": None,
        "lake_comparator": False,
        "lake_check": False,
        "standalone_comparator": shutil.which("comparator"),
    }
    if info["lake"] is None:
        return info

    for tool_name in ("leanchecker", "leanexport", "nanoda_bin"):
        try:
            p = subprocess.run(
                ["lake", "env", "which", tool_name],
                cwd=str(lean_dir),
                capture_output=True,
                text=True,
                timeout=60,
            )
            if p.returncode == 0 and p.stdout.strip():
                info[tool_name] = p.stdout.strip().splitlines()[-1].strip()
        except Exception:
            pass

    for sub, key in (("comparator", "lake_comparator"), ("check", "lake_check")):
        try:
            p = subprocess.run(
                ["lake", sub, "--help"],
                cwd=str(lean_dir),
                capture_output=True,
                text=True,
                timeout=30,
            )
            if p.returncode == 0:
                info[key] = True
                info[f"{key}_help"] = ((p.stdout or "") + (p.stderr or ""))[:1400]
        except Exception:
            pass
    return info


def resolve_external_kernels(
    entry_kernels: dict[str, list[str]] | None,
    manifest_kernels: dict[str, list[str]] | None = None,
    *,
    enable_nanoda: bool = True,
    nanoda_bin_path: str | None = None,
) -> dict[str, list[str]]:
    """Merge manifest + entry external_kernels, defaulting to nanoda_bin and resolving toolchain paths."""
    merged: dict[str, list[str]] = {}
    if enable_nanoda:
        for k, v in DEFAULT_EXTERNAL_KERNELS.items():
            merged[k] = list(v)
    if manifest_kernels:
        for k, v in manifest_kernels.items():
            merged[str(k)] = [str(x) for x in v]
    if entry_kernels:
        for k, v in entry_kernels.items():
            merged[str(k)] = [str(x) for x in v]

    resolved: dict[str, list[str]] = {}
    for k, cmd in merged.items():
        if cmd and cmd[0] == "nanoda_bin" and nanoda_bin_path:
            resolved[k] = [str(nanoda_bin_path), *cmd[1:]]
        else:
            resolved[k] = list(cmd)
    return resolved


def build_comparator_payload(
    entry: dict[str, Any],
    *,
    manifest_external_kernels: dict[str, list[str]] | None = None,
    enable_nanoda: bool = True,
    nanoda_bin_path: str | None = None,
) -> dict[str, Any]:
    """Build exact Lean v4.36.0 `lake comparator` JSON config (see `lake comparator --help`)."""
    payload: dict[str, Any] = {
        "challenge_module": str(entry["challenge_module"]),
        "solution_module": str(entry["solution_module"]),
        "theorem_names": [str(t) for t in entry["theorem_names"]],
        "definition_names": [str(d) for d in (entry.get("definition_names") or [])],
        "permitted_axioms": list(entry.get("permitted_axioms") or STANDARD_AXIOMS),
    }
    ext = resolve_external_kernels(
        entry.get("external_kernels"),
        manifest_external_kernels,
        enable_nanoda=enable_nanoda,
        nanoda_bin_path=nanoda_bin_path,
    )
    if ext:
        payload["external_kernels"] = ext
    return payload


def build_lake_comparator_cmd(
    cfg_path: Path,
    *,
    paranoid: bool = False,
    no_sandbox: bool = False,
) -> list[str]:
    """Construct exact `lake comparator` command line for Lean v4.36.0."""
    cmd = ["lake", "comparator", f"--config={cfg_path}"]
    if paranoid:
        cmd.append("--paranoid")
    if no_sandbox:
        cmd.append("--inadvisably-no-sandbox")
    return cmd


def build_lake_check_cmd(
    *,
    paranoid: bool = False,
    no_sandbox: bool = False,
) -> list[str]:
    """Construct exact `lake check` command line for Lean v4.36.0 (checks defaultTargets; no positional module args)."""
    cmd = ["lake", "check"]
    if paranoid:
        cmd.append("--paranoid")
    if no_sandbox:
        cmd.append("--inadvisably-no-sandbox")
    return cmd


def _is_bwrap_sandbox_error(rc: int, out: str) -> bool:
    low = out.lower()
    if rc == 2 and any(m in low for m in ("bwrap", "bubblewrap", "sandbox", "namespace", "permission")):
        return True
    return any(m in low for m in _BWRAP_ERROR_MARKERS)


def _comparator_env(tools: dict[str, Any]) -> dict[str, str]:
    """Augment PATH with the toolchain bin directory so `whichExe` finds `nanoda_bin` cleanly."""
    env = os.environ.copy()
    extra_dirs: list[str] = []
    for k in ("nanoda_bin", "leanchecker", "leanexport"):
        p = tools.get(k)
        if p:
            parent = str(Path(str(p)).parent)
            if parent not in extra_dirs:
                extra_dirs.append(parent)
    if extra_dirs:
        env["PATH"] = ":".join(extra_dirs) + ":" + env.get("PATH", "")
    return env


def run_one_comparator(
    lean_dir: Path,
    entry: dict[str, Any],
    tools: dict[str, Any],
    *,
    manifest_external_kernels: dict[str, list[str]] | None = None,
    enable_nanoda: bool = True,
    paranoid: bool = False,
    allow_no_sandbox_in_container: bool = False,
    step_timeout: int = 360,
) -> tuple[bool, dict[str, Any]]:
    # Note: if --paranoid is passed, lake comparator already runs bundled nanoda; avoid duplicate nanoda entry.
    payload = build_comparator_payload(
        entry,
        manifest_external_kernels=manifest_external_kernels,
        enable_nanoda=(enable_nanoda and not paranoid),
        nanoda_bin_path=tools.get("nanoda_bin"),
    )
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
        json.dump(payload, tf, indent=2)
        cfg_path = Path(tf.name)

    env = _comparator_env(tools)
    try:
        if tools.get("lake_comparator"):
            sandbox_mode = "bwrap"
            cmd = build_lake_comparator_cmd(cfg_path, paranoid=paranoid, no_sandbox=False)
            rc, out, dt = run_streaming(cmd, cwd=lean_dir, timeout=step_timeout, label="lake_comparator", env=env)
            if rc != 0 and allow_no_sandbox_in_container and _is_bwrap_sandbox_error(rc, out):
                sandbox_mode = "inadvisably-no-sandbox-container-fallback"
                bwrap_err = out[-800:]
                cmd = build_lake_comparator_cmd(cfg_path, paranoid=paranoid, no_sandbox=True)
                rc, out, dt = run_streaming(
                    cmd, cwd=lean_dir, timeout=step_timeout, label="lake_comparator_nosandbox", env=env
                )
                return rc == 0, {
                    "entry": payload,
                    "cmd": cmd,
                    "sandbox_mode": sandbox_mode,
                    "bwrap_error_tail": bwrap_err,
                    "exit_code": rc,
                    "elapsed_sec": dt,
                    "ok": rc == 0,
                    "output_tail": out[-2000:],
                }
            return rc == 0, {
                "entry": payload,
                "cmd": cmd,
                "sandbox_mode": sandbox_mode,
                "exit_code": rc,
                "elapsed_sec": dt,
                "ok": rc == 0,
                "output_tail": out[-2000:],
            }

        if tools.get("standalone_comparator"):
            cmd = [str(tools["standalone_comparator"]), str(cfg_path)]
            rc, out, dt = run_streaming(cmd, cwd=lean_dir, timeout=step_timeout, label="comparator", env=env)
            return rc == 0, {
                "entry": payload,
                "cmd": cmd,
                "sandbox_mode": "standalone",
                "exit_code": rc,
                "elapsed_sec": dt,
                "ok": rc == 0,
                "output_tail": out[-2000:],
            }

        return False, {"entry": payload, "ok": False, "error": "neither `lake comparator` nor `comparator` found"}
    finally:
        cfg_path.unlink(missing_ok=True)


def run_kernel_replay(
    lean_dir: Path,
    modules: list[str],
    tools: dict[str, Any],
    *,
    paranoid: bool = False,
    allow_no_sandbox_in_container: bool = False,
    skip_lake_check: bool = False,
    step_timeout: int = 360,
) -> tuple[bool, dict[str, Any]]:
    """Run bundled `leanchecker` on built modules and `lake check` on defaultTargets (export + kernel replay)."""
    results: dict[str, Any] = {"ok": True, "steps": []}

    if tools.get("leanchecker"):
        cmd = ["lake", "env", "leanchecker", *modules] if modules else ["lake", "env", "leanchecker"]
        rc, out, dt = run_streaming(cmd, cwd=lean_dir, timeout=step_timeout, label="leanchecker")
        step_ok = rc == 0
        results["steps"].append(
            {
                "tool": "leanchecker",
                "cmd": cmd,
                "exit_code": rc,
                "elapsed_sec": dt,
                "ok": step_ok,
                "output_tail": out[-1500:],
            }
        )
        if not step_ok:
            results["ok"] = False
    else:
        results["steps"].append({"tool": "leanchecker", "ok": False, "error": "leanchecker binary not found in toolchain"})
        results["ok"] = False

    if tools.get("lake_check") and not skip_lake_check:
        sandbox_mode = "bwrap"
        cmd = build_lake_check_cmd(paranoid=paranoid, no_sandbox=False)
        rc, out, dt = run_streaming(cmd, cwd=lean_dir, timeout=step_timeout, label="lake_check")
        bwrap_err = ""
        if rc != 0 and allow_no_sandbox_in_container and _is_bwrap_sandbox_error(rc, out):
            sandbox_mode = "inadvisably-no-sandbox-container-fallback"
            bwrap_err = out[-800:]
            cmd = build_lake_check_cmd(paranoid=paranoid, no_sandbox=True)
            rc, out, dt = run_streaming(cmd, cwd=lean_dir, timeout=step_timeout, label="lake_check_nosandbox")
        step_ok = rc == 0
        step_rec: dict[str, Any] = {
            "tool": "lake_check",
            "paranoid": paranoid,
            "sandbox_mode": sandbox_mode,
            "cmd": cmd,
            "exit_code": rc,
            "elapsed_sec": dt,
            "ok": step_ok,
            "output_tail": out[-2000:],
        }
        if bwrap_err:
            step_rec["bwrap_error_tail"] = bwrap_err
        results["steps"].append(step_rec)
        if not step_ok:
            results["ok"] = False

    return results["ok"], results


# Files whose change can alter any challenge's statement or how every entry is checked: when one of them differs from
# the base, every active entry runs (G-43, 26 Dec).
_SHARED_PREFIXES = ("KS/Defs", "scripts/", "lakefile.toml", "lake-manifest.json", "lean-toolchain")


def _module_paths(module: str) -> tuple[str, str]:
    """`KS.MA.Shells` -> ("KS/MA/Shells.lean", "KS/MA/Shells/"), relative to the Lean package directory."""
    rel = module.replace(".", "/")
    return rel + ".lean", rel + "/"


def select_changed_entries(
    entries: list[dict[str, Any]],
    changed: list[str],
    base_entries: dict[str, dict[str, Any]] | None,
) -> tuple[list[dict[str, Any]], str]:
    """Choose the active entries a branch push touched.

    `changed` lists paths relative to the Lean package directory. An entry is chosen when its challenge or solution
    module's file (or a file under the module's own directory) changed, or when its manifest entry differs from the
    base's (new entries included). Any shared file, or an unreadable base manifest, chooses every entry.
    """
    if base_entries is None:
        return entries, "base manifest unreadable: all entries"
    shared = sorted(p for p in changed if p.startswith(_SHARED_PREFIXES))
    if shared:
        return entries, f"shared files changed ({', '.join(shared[:3])}{', ...' if len(shared) > 3 else ''}): all entries"
    chosen = []
    for e in entries:
        hit = base_entries.get(e.get("id")) != e
        for mod in (e.get("challenge_module", ""), e.get("solution_module", "")):
            f, d = _module_paths(mod)
            hit = hit or any(p == f or p.startswith(d) for p in changed)
        if hit:
            chosen.append(e)
    return chosen, f"{len(chosen)} of {len(entries)} active entries changed"


def changed_since(lean_dir: Path, base_ref: str) -> tuple[list[str], dict[str, dict[str, Any]] | None]:
    """Paths under `lean_dir` that differ between `base_ref` and HEAD (relative to `lean_dir`), and the base manifest's
    entries by id (None if it cannot be read)."""
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=lean_dir, capture_output=True, text=True, check=True).stdout.strip()
    prefix = os.path.relpath(lean_dir.resolve(), top).replace(os.sep, "/").rstrip("/") + "/"
    out = subprocess.run(
        ["git", "diff", "--name-only", base_ref, "HEAD", "--", "."],
        cwd=lean_dir, capture_output=True, text=True, check=True,
    ).stdout.split()
    changed = [p[len(prefix):] for p in out if p.startswith(prefix)]
    try:
        raw = subprocess.run(
            ["git", "show", f"{base_ref}:{prefix}Challenge/manifest.json"],
            cwd=lean_dir, capture_output=True, text=True, check=True,
        ).stdout
        base = {e.get("id"): e for e in (json.loads(raw).get("challenges") or []) if e.get("status", "active") != "draft"}
    except (subprocess.CalledProcessError, json.JSONDecodeError):
        base = None
    return changed, base


def run_self_test() -> int:
    fails: list[str] = []

    def check(name: str, cond: bool) -> None:
        if not cond:
            fails.append(name)
        print(f"[{'PASS' if cond else 'FAIL'}] {name}", flush=True)

    sample = {
        "challenge_module": "Challenge.MAAdjugate",
        "solution_module": "KS.MA.Adjugate",
        "theorem_names": ["KS.MA.det_adjugate_3x3"],
    }
    payload = build_comparator_payload(sample)
    check(
        "P1: comparator payload defaults permitted_axioms to standard 3 and includes definition_names",
        payload["permitted_axioms"] == STANDARD_AXIOMS and payload["definition_names"] == [],
    )
    check(
        "P2: comparator payload enables nanoda_bin external kernel by default",
        payload.get("external_kernels") == {"nanoda": ["nanoda_bin"]},
    )
    payload_resolved = build_comparator_payload(
        sample,
        nanoda_bin_path="/root/.elan/toolchains/leanprover--lean4---v4.36.0/bin/nanoda_bin",
    )
    check(
        "P3: bare nanoda_bin resolves to exact toolchain path when detected",
        payload_resolved.get("external_kernels")
        == {"nanoda": ["/root/.elan/toolchains/leanprover--lean4---v4.36.0/bin/nanoda_bin"]},
    )

    cmp_cmd = build_lake_comparator_cmd(Path("/tmp/c.json"), paranoid=True, no_sandbox=False)
    check(
        "P4: lake comparator uses --config=<file> and --paranoid without disabling sandbox",
        cmp_cmd == ["lake", "comparator", "--config=/tmp/c.json", "--paranoid"],
    )

    chk_cmd = build_lake_check_cmd(paranoid=True, no_sandbox=False)
    check(
        "P5: lake check takes no positional module arguments and honors --paranoid",
        chk_cmd == ["lake", "check", "--paranoid"],
    )

    check(
        "P6: bwrap sandbox error detector recognizes missing bwrap / userns failures",
        _is_bwrap_sandbox_error(2, "error: bwrap failed: No permissions to create new namespace")
        and _is_bwrap_sandbox_error(1, "bwrap: Can't mount proc on /newroot/proc: Permission denied")
        and (not _is_bwrap_sandbox_error(1, "error: theorem uses non-standard axiom myAxiom")),
    )

    # Control 1: missing comparator binary MUST fail loudly
    ok_missing, info_missing = run_one_comparator(
        Path("."), sample, {"lake_comparator": False, "standalone_comparator": None}
    )
    check("C1 [control]: missing comparator binary fails loudly", (not ok_missing) and "error" in info_missing)

    # Control 2: default build commands NEVER emit --inadvisably-no-sandbox
    check(
        "C2 [control]: default comparator/check commands never disable bwrap sandbox",
        "--inadvisably-no-sandbox" not in build_lake_comparator_cmd(Path("/tmp/c.json"))
        and "--inadvisably-no-sandbox" not in build_lake_check_cmd(),
    )

    e1 = {"id": "A", "status": "active", "challenge_module": "Challenge.MAProp71", "solution_module": "KS.MA.Shells"}
    e2 = {"id": "B", "status": "active", "challenge_module": "Challenge.MBProp515", "solution_module": "KS.MB"}
    base = {"A": dict(e1), "B": dict(e2)}
    sel, _ = select_changed_entries([e1, e2], ["KS/MA/Shells.lean"], base)
    check("P7: a changed solution file selects only its entry", sel == [e1])
    sel, _ = select_changed_entries([e1, e2], ["KS/MB/FoldBirth.lean"], base)
    check("P8: a file under the solution module's directory selects its entry", sel == [e2])
    sel, _ = select_changed_entries([e1, e2], ["KS/Defs/MA.lean"], base)
    check("P9: a shared definitions change selects every entry", sel == [e1, e2])
    sel, _ = select_changed_entries([e1, e2], ["Challenge/manifest.json"], {"A": dict(e1)})
    check("P10: an entry new to the manifest is selected", sel == [e2])
    sel, _ = select_changed_entries([e1, e2], ["AUDIT.md"], base)
    check("C3 [control]: a docs-only change selects no entry", sel == [])
    sel, _ = select_changed_entries([e1, e2], [], None)
    check("C4 [control]: an unreadable base manifest selects every entry", sel == [e1, e2])

    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Run Lean v4.36 comparator (with nanoda_bin) and kernel replay verification.")
    ap.add_argument("--lean-dir", type=Path, default=Path("lean"))
    ap.add_argument("--config-json", type=Path, default=None, help="Single challenge entry JSON (for lean_loop.py).")
    ap.add_argument("--modules", nargs="*", default=["KS", "Audit"], help="Modules to replay with `lake env leanchecker`.")
    ap.add_argument("--no-nanoda", action="store_true", help="Disable default nanoda_bin external kernel on challenges.")
    ap.add_argument("--paranoid", action="store_true", help="Pass --paranoid to `lake comparator` and `lake check` (runs all 5 bundled external checkers).")
    ap.add_argument(
        "--allow-no-sandbox-in-container",
        action="store_true",
        help="Allow fallback to --inadvisably-no-sandbox ONLY if bwrap fails due to container userns limits (for Colab; never use in CI).",
    )
    ap.add_argument("--skip-lake-check", action="store_true", help="Skip `lake check` on defaultTargets (used by lean_loop per-candidate gate; never in CI).")
    ap.add_argument("--step-timeout", type=int, default=360, help="Per-step timeout in seconds (default 360).")
    ap.add_argument("--skip-replay", action="store_true")
    ap.add_argument("--json-out", type=Path, default=None)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument(
        "--only-changed-vs",
        default=None,
        metavar="REF",
        help="Run the comparator only on active entries changed since REF (branch pushes; main always runs every entry).",
    )
    args = ap.parse_args()

    if args.self_test:
        return run_self_test()

    tools = detect_lean_tools(args.lean_dir)
    entries: list[dict[str, Any]] = []
    manifest_external_kernels: dict[str, list[str]] | None = None
    manifest_path = args.lean_dir / "Challenge" / "manifest.json"
    if manifest_path.is_file():
        mdata = json.loads(manifest_path.read_text(encoding="utf-8"))
        if isinstance(mdata.get("external_kernels"), dict):
            manifest_external_kernels = mdata["external_kernels"]
    if args.config_json is not None:
        entries = [json.loads(args.config_json.read_text(encoding="utf-8"))]
    elif manifest_path.is_file():
        entries = [e for e in (mdata.get("challenges") or []) if e.get("status", "active") != "draft"]
        if args.only_changed_vs:
            changed, base_entries = changed_since(args.lean_dir, args.only_changed_vs)
            entries, why = select_changed_entries(entries, changed, base_entries)
            print(f"[select] comparator vs {args.only_changed_vs}: {why}", flush=True)

    comp_results: list[dict[str, Any]] = []
    all_ok = True
    for entry in entries:
        ok, res = run_one_comparator(
            args.lean_dir,
            entry,
            tools,
            manifest_external_kernels=manifest_external_kernels,
            enable_nanoda=not args.no_nanoda,
            paranoid=args.paranoid,
            allow_no_sandbox_in_container=args.allow_no_sandbox_in_container,
            step_timeout=args.step_timeout,
        )
        comp_results.append(res)
        tag = "PASS" if ok else "FAIL"
        ext_names = sorted((res.get("entry") or {}).get("external_kernels", {}).keys())
        print(
            f"[{tag}] comparator: {entry['challenge_module']} vs {entry['solution_module']} "
            f"({entry['theorem_names']}, sandbox={res.get('sandbox_mode')}, external_kernels={ext_names})",
            flush=True,
        )
        if not ok:
            all_ok = False

    if not entries:
        print(
            f"[PASS] comparator: 0 active challenges registered in Challenge/manifest.json "
            f"(scaffold mode; nanoda_bin={'found' if tools.get('nanoda_bin') else 'missing'}).",
            flush=True,
        )

    replay_res: dict[str, Any] = {"ok": True, "steps": []}
    if not args.skip_replay:
        ok_rep, replay_res = run_kernel_replay(
            args.lean_dir,
            list(args.modules),
            tools,
            paranoid=args.paranoid,
            allow_no_sandbox_in_container=args.allow_no_sandbox_in_container,
            skip_lake_check=args.skip_lake_check,
            step_timeout=args.step_timeout,
        )
        tag = "PASS" if ok_rep else "FAIL"
        step_summary = [f"{s['tool']}({s.get('sandbox_mode', 'native')},ok={s['ok']})" for s in replay_res["steps"]]
        print(f"[{tag}] kernel_replay: modules={args.modules} steps={step_summary}", flush=True)
        if not ok_rep:
            all_ok = False

    report = {
        "ok": all_ok,
        "enable_nanoda": not args.no_nanoda,
        "paranoid": args.paranoid,
        "allow_no_sandbox_in_container": args.allow_no_sandbox_in_container,
        "tools": tools,
        "n_challenges": len(entries),
        "comparator": comp_results,
        "replay": replay_res,
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
