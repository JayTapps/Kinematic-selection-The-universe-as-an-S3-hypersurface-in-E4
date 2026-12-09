#!/usr/bin/env python3
"""Assemble the Octality Atlas page: graph.json + curated.json + atlas_template.html -> atlas.html.

Usage: python3 build_atlas.py GRAPH_DIR OUT_HTML
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main(gdir, out_html):
    g = json.loads((Path(gdir) / "graph.json").read_text())
    g["stats"] = json.loads((Path(gdir) / "stats.json").read_text())
    g["curated"] = json.loads((HERE / "curated.json").read_text())
    for c in g["cells"]:
        c.pop("cites", None)
    payload = json.dumps(g, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    tpl = (HERE / "atlas_template.html").read_text()
    assert "/*__DATA__*/" in tpl
    Path(out_html).write_text(tpl.replace("/*__DATA__*/", payload))
    print(f"wrote {out_html} ({Path(out_html).stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
