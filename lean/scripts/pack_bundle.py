#!/usr/bin/env python3
"""Pack lean/ (excluding .lake/ and build artifacts) plus optional paper sources into a zip bundle for Colab jobs."""

from __future__ import annotations

import argparse
import os
import sys
import zipfile
from pathlib import Path

EXCLUDE_DIRS = {".lake", "build", "__pycache__", "_lean4export", "_nanoda_lib", ".git"}
EXCLUDE_SUFFIXES = {".olean", ".ilean", ".trace", ".pyc", ".tmp"}


def pack_bundle(lean_dir: Path, out_zip: Path, extra_files: list[Path] | None = None) -> int:
    if not lean_dir.is_dir():
        raise FileNotFoundError(f"lean dir not found: {lean_dir}")
    out_zip.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_zip.with_suffix(".zip.tmp")
    count = 0
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for root, dirs, files in os.walk(lean_dir):
            dirs[:] = sorted(d for d in dirs if d not in EXCLUDE_DIRS)
            for fname in sorted(files):
                fpath = Path(root) / fname
                if fpath.suffix in EXCLUDE_SUFFIXES:
                    continue
                arcname = (Path("lean") / fpath.relative_to(lean_dir)).as_posix()
                zf.write(fpath, arcname=arcname)
                count += 1
        for ef in extra_files or []:
            if not ef.is_file():
                raise FileNotFoundError(f"extra source file not found: {ef}")
            arcname = (Path("sources") / ef.name).as_posix()
            zf.write(ef, arcname=arcname)
            count += 1
    os.replace(tmp, out_zip)
    return count


def main() -> int:
    ap = argparse.ArgumentParser(description="Pack lean/ + optional paper sources into a Colab upload zip.")
    ap.add_argument("--lean-dir", type=Path, default=Path("lean"))
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--source", type=Path, action="append", default=[], help="Extra paper source file(s) to bundle under sources/.")
    args = ap.parse_args()
    n = pack_bundle(args.lean_dir, args.out, args.source)
    print(f"[PASS] packed {n} file(s) -> {args.out} ({args.out.stat().st_size} B)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
