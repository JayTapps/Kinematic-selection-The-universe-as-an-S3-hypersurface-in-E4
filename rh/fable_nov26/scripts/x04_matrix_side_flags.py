"""x04 -- a machine first pass at side flags for the octality matrix (derivation section 61).

NOT a test and NOT a judgement: a keyword pass to sort the 296 cells before they are read.
It reads the derivation, changes nothing, and writes a CSV and a digest beside this script.

Flags: E = in E^4 (the leaf, the stack, the measure), O = read through the reconstruction,
       M = mathematics on the leaf needing neither, X = the cell's text names both sides,
       ? = no marker found, - = blank cell.
A cell's own [E4]/[OS]/[M] label, where canon gave one, always wins.
"""
import csv
import re
import sys

if len(sys.argv) < 3:
    print("usage: python3 x04_matrix_side_flags.py <derivation.md> <out.csv>   (a tool, not a test: nothing to gate)")
    sys.exit(0)
SRC = sys.argv[1]
OUT = sys.argv[2]

STRONG_O = ["Lorentz", "light cone", "light-cone", "null ", "boost", "clock", "redshift", "Hawking", "Unruh",
            "KMS", "unitar", "Schrödinger", "Wightman", "spacetime", "Friedmann", "FRW", "graviton",
            "radiat", "observer", "causal", "proper time", "velocity", "geodesic", "CMB", "inflat",
            "black hole", "Schwarzschild", "Kerr", "evaporat", "Page ", "S-matrix", "photon", "CPT",
            "after OS", "reconstruct", "horizon", "temperature", "thermal", "de Sitter", "Newton",
            "Einstein", "GR ", "gravitational wave", "Hamiltonian", "particle", "time "]
STRONG_E = ["E^4", "E⁴", "mathbb R^4", "embedding", "hypersurface", "Gauss map", "normal", "Codazzi",
            "leaf", "stack", "advance", "sigma_", "radial graph", "measure", "Euclidean", "SO(4)",
            "S^4", "corrugat", "tilt", "lift", "slip", "wall", "Flamm", "shape operator", "adj"]
STRONG_M = ["zeta", "\\zeta", "spectr", "eigenvalue", "heat trace", "determinant", "Fisher", "Shannon",
            "theta", "Bernoulli", "Paneitz", "Branson", "prime", "Euler product", "Mellin", "modular",
            "Eisenstein", "Ramanujan", "Riemann", "Weil", "Pólya", "Dyson", "Vandermonde", "Coulomb gas",
            "Liouville", "Cramér", "de Bruijn", "entropy power"]
TAG = re.compile(r"\[(E4 → OS|E4/OS|M → OS|E4|OS|M)\]")


def hits(text, words):
    return [w.strip() for w in words if w in text]


rows = []
for line in open(SRC, encoding="utf-8"):
    m = re.match(r"\|\s*\*\*(\d+)\.\s*(.+?)\*\*", line)
    if not m:
        continue
    cells = [c.strip() for c in line.strip().strip("|").split(" | ")]
    rows.append((int(m.group(1)), m.group(2)[:60], cells))

out = []
for num, name, cells in rows:
    for col, cell in enumerate(cells[1:9], start=1):
        tags = TAG.findall(cell)
        ho, he, hm = hits(cell, STRONG_O), hits(cell, STRONG_E), hits(cell, STRONG_M)
        if cell in ("—", "-", ""):
            flag = "-"
        elif tags:
            t = set(tags)
            flag = "X" if (len(t) > 1 or any("→" in x or "/" in x for x in t)) else {"E4": "E", "OS": "O", "M": "M"}[tags[0]]
        elif ho and he:
            flag = "X"
        elif ho:
            flag = "O"
        elif he:
            flag = "E"
        elif hm:
            flag = "M"
        else:
            flag = "?"
        out.append(dict(row=num, col=col, object=name, flag=flag, canon_tag=";".join(tags),
                        os_words=";".join(ho[:6]), e4_words=";".join(he[:6]), m_words=";".join(hm[:6]),
                        chars=len(cell), head=cell[:150].replace("\n", " ")))

with open(OUT + "/x04_matrix_side_flags_firstpass.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)

print("rows parsed:", len(rows), " cells:", len(out))
print("canon-tagged cells:", sum(1 for o in out if o["canon_tag"]))
for c in range(1, 9):
    col = [o["flag"] for o in out if o["col"] == c]
    print(f"col {c}: " + "  ".join(f"{k}={col.count(k)}" for k in "EOMX?-"))
print("\ngrid (rows 1..N, columns 1..8):")
for num, name, _ in rows:
    print(f"{num:>2} " + " ".join(o["flag"] for o in out if o["row"] == num) + "   " + name)
