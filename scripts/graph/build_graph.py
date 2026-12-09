#!/usr/bin/env python3
"""
The octality matrix as a graph (write-up L16 matrix, 37 objects x 8 fields).

Nodes: the 296 cells, the 37 row objects, and curated hubs (operators, symmetries, quantities,
mechanisms, numbers). Edges: cell -> row object (membership), cell -> hub (the cell's text contains
the hub), and cell -> cell or cell -> row references written in the text ("31.8", "row 12", "-> 17.3").

Analysis:
  * A->C candidates: pairs of cells in different rows and different fields that share a strong hub
    (operator, symmetry, quantity or mechanism) with no reference between them, ranked by the hubs'
    weight, the fields' distance and the evidence behind both cells. Pairs that share only a number
    are listed separately as leads (a shared number is a reason to look for a mechanism, not an edge).
  * composition candidates: A -ref- B -ref- C with A, C in different rows and fields and unlinked.
  * loops: reference triangles across at least two fields (consistency checks).
  * blanks: for each empty cell, its row's hubs and the cells of its field that carry them.
  * domains: each cell is tagged with the domain its text states (TT, the shape band, the full field,
    l = 1, zonal, round leaf, first or second order, static, vacuum or inside matter, local or whole
    leaf, closed leaf). A link between cells whose domains differ is marked; a link between sectors
    that exclude each other (full field and shape band, TT and zonal, vacuum and matter, ...) is
    flagged, since it needs a restriction or an extension before anything carries across.

Usage: python3 build_graph.py WRITEUP.md OUTDIR
"""
import json
import re
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

FIELDS = ["E4 geometry", "GR, cosmology, GEM", "QFT, gauge", "de Broglie-Bohm", "Liouville, strings, log-gas",
          "thermodynamics, stat. mech.", "Shannon, Fisher", "number theory"]

# (id, label, family, [regex patterns on the raw cell text, LaTeX included])
HUBS = [
    # operators
    ("B", "stage operator B = √D₀ (Branson P₁)", "operator",
     [r"\\sqrt\{D_0\}", r"\bD_0\b", r"P_1", r"stage operator", r"Branson's order-one", r"Dirichlet-to-Neumann"]),
    ("P3", "Branson's P₃ / Paneitz", "operator", [r"P_3", r"Paneitz", r"Branson's order-three"]),
    ("dent", "dent operator −Δ−3 = B²−4", "operator",
     [r"-\\Delta - 3", r"\\nabla\^2 \+ 3K", r"n\^2 - 4", r"\(n-2\)\(n\+2\)", r"\\lambda - 3", r"\(\\lambda-3\)", r"\bdent\b"]),
    ("heat", "heat trace / heat flow", "operator",
     [r"heat trace", r"heat kernel", r"heat semigroup", r"heat flow", r"\\mathrm\{Tr\}\\,e\^\{-t", r"\\sum n\^2e\^\{-n\^2t\}"]),
    ("poisson", "Poisson kernel of the four-ball", "operator", [r"Poisson kernel", r"harmonic measure", r"e\^\{-u\(\\sqrt\{D_0\}-1\)\}"]),
    ("OU", "Ornstein–Uhlenbeck / Mehler oscillators dΓ(B)", "operator",
     [r"Ornstein", r"Mehler", r"d\\Gamma\(\\sqrt\{D_0\}\)", r"oscillators"]),
    ("gaussmap", "Gauss map ν and its degree", "operator", [r"Gauss map", r"\\deg\\nu", r"\\nu: \\Sigma"]),
    ("dirac", "Dirac operator / spinors", "operator", [r"Dirac", r"spinor", r"\\gamma_5", r"\\gamma_4"]),
    # symmetries and structures
    ("mobius", "Möbius / conformal group SO(4,1)", "symmetry",
     [r"M[öo]bius", r"SO\(4,1\)", r"conformal Killing", r"conformal family", r"conformal maps", r"de Sitter's four boosts",
      r"Lorentz group", r"inversive", r"dS_5", r"kinematic space"]),
    ("ell1", "ℓ = 1 (translations, restacking)", "symmetry",
     [r"\\ell = 1", r"Obata", r"restacking", r"four translations", r"first harmonics", r"\bdipole\b"]),
    ("chiral", "chirality, SU(2)₊×SU(2)₋", "symmetry",
     [r"SU\(2\)", r"chiral", r"A\^\+", r"A\^-", r"Spin\(4\)", r"helicit"]),
    ("reflection", "reflection Θ / reflection positivity", "symmetry",
     [r"reflection", r"\\Theta", r"Osterwalder", r"positivity"]),
    ("orientation", "one orientation (the arrow)", "symmetry", [r"orientation", r"one way", r"forward", r"arrow", r"monotone"]),
    ("topology", "S³ topology, π₁, π₃, χ", "symmetry",
     [r"\\pi_1", r"\\pi_3", r"\\chi\(M", r"simply connected", r"cobordis", r"null-cobordant", r"spin structure"]),
    # quantities
    ("rhop", "ρ + p", "quantity", [r"\\rho \+ p"]),
    ("lift", "the lift ζ = δ ln a / 𝓡 / δN", "quantity", [r"\\zeta = \\delta\\ln a", r"\\mathcal R\b", r"\\delta N", r"\blift\b"]),
    ("slip", "the slip / shift / vorticity", "quantity", [r"\bslip\b", r"vorticity", r"\\mathbf B", r"\bshift\b", r"\\nabla S"]),
    ("separation", "separation in the space of leaves Δτ", "quantity",
     [r"\\Delta\\tau", r"space of leaves", r"\\Delta\\sigma", r"\\Delta u"]),
    ("temperature", "temperature, κ/2π, 1/2π", "quantity",
     [r"\\kappa/2\\pi", r"1/2\\pi", r"surface gravity", r"\\beta = 8\\pi M", r"temperature", r"\bT_\{\\rm"]),
    ("entropy", "entropy (Shannon, area, branch)", "quantity", [r"entropy", r"S = A/4G", r"\\ln 2", r"\bbit\b"]),
    ("mutualinfo", "information two leaves share", "quantity",
     [r"information two leaves share", r"two leaves share", r"shares the least", r"shared information", r"\\tfrac12\\ln Z"]),
    ("fisher", "Fisher information / metric", "quantity", [r"Fisher"]),
    ("relent", "relative entropy / KL", "quantity", [r"relative entropy", r"D_\{\\rm KL\}"]),
    ("Q", "quantum potential Q", "quantity", [r"quantum potential", r"\bQ_g\b", r"\bQ_h\b", r"\$Q\$", r"Q = ", r"\\rho Q"]),
    ("tension", "tension σ (vacuum term, stiffness)", "quantity",
     [r"\btension\b", r"\\sigma\\sqrt", r"\\sigma = 9/4", r"2\\sigma a\^2", r"\\sigma\\ell_p", r"stiffness"]),
    ("horizon", "horizon (θ = 90°)", "quantity", [r"horizon", r"90°", r"r = 2M", r"throat"]),
    ("casimir", "Casimir / zero-point energy", "quantity", [r"Casimir", r"zero-point"]),
    ("count", "mode count (Λa)³/3, degeneracy n²", "quantity",
     [r"\(\\Lambda a\)\^3/3", r"Weyl law", r"Weyl term", r"degeneracy", r"mode count", r"dimension zero"]),
    ("fold", "folds and the degenerate seam", "quantity", [r"\bfold", r"\bseam\b", r"\\det\\mathbb M = 0"]),
    ("liouvilleeq", "Liouville equation / field", "mechanism", [r"Liouville"]),
    # mechanisms
    ("OS", "Osterwalder–Schrader continuation, τ = it", "mechanism", [r"\[OS\]", r"\\tau = it", r"\bcontinued\b", r"continues"]),
    ("gauss", "Gauss and Codazzi equations", "mechanism", [r"Gauss equation", r"Gauss quadratic", r"Codazzi", r"Gauss law"]),
    ("steiner", "Steiner ladder / quermassintegrals Wₖ", "mechanism",
     [r"Steiner", r"quermass", r"W_k", r"W_[0-3]\b", r"\brung", r"Alexandrov", r"Hadwiger"]),
    ("zetareg", "ζ-regularization / Euler–Maclaurin / Mellin", "mechanism",
     [r"Euler–Maclaurin", r"Mellin", r"regularized", r"\\ln\\det_\\zeta", r"\\zeta\(0\)", r"spectral zeta", r"\\zeta_D", r"\\zeta_P"]),
    ("gaussianmeasure", "the Gaussian native measure", "mechanism",
     [r"native measure", r"Gaussian", r"free field", r"\bthe measure\b", r"Route 2"]),
    ("loggas", "log-gas / β = 2 / determinantal", "mechanism",
     [r"log-gas", r"\\beta = 2", r"Vandermonde", r"Montgomery", r"Coulomb gas", r"plasma", r"determinantal", r"Slater"]),
    ("legendre", "thermodynamic identities (E − TS − F, dE = T dS)", "mechanism", [r"E - TS", r"dE = T", r"first law", r"second law"]),
    # numbers (weak: leads only)
    ("n_9_4", "9/4", "number", [r"9/4", r"\\tfrac94"]),
    ("n_2_3", "⅔ n²", "number", [r"\\tfrac23n\^2", r"\\tfrac23"]),
    ("n_d2", "d²/(d+1): 4/3, 9/4, 16/5", "number", [r"\\tfrac43", r"\\tfrac\{16\}5", r"d\^2/\(d\+1\)"]),
    ("n_10", "10 = dim SO(4,1)", "number", [r"\\zeta\(0\) = 10", r"count of \$10\$", r"dimension, ten", r"= 10 ="]),
    ("n_m5", "−5 (five modes)", "number", [r"-5\b", r"five modes"]),
    ("n_zm1", "ζ(−1) = −1/12", "number", [r"\\zeta\(-1\)", r"1/12", r"1/24"]),
    ("n_zm3", "ζ(−3), 1/120, 1/240", "number", [r"\\zeta\(-3\)", r"1/120", r"1/240", r"240a"]),
    ("n_bern", "Bernoulli numbers", "number", [r"Bernoulli", r"B_2 = ", r"B_4"]),
    ("n_6pi", "GΛ² = 6π", "number", [r"6\\pi", r"G\\Lambda\^2"]),
    ("n_2pi2", "2π² (volume of S³)", "number", [r"2\\pi\^2"]),
    ("n_zeta3", "ζ(3), Glaisher", "number", [r"\\zeta\(3\)", r"Glaisher"]),
    ("n_sb", "Stefan–Boltzmann ζ(4), π⁴", "number", [r"Stefan", r"\\zeta\(4\)", r"\\pi\^4"]),
]
# (id, label, [regex patterns]): the domain a cell's statement holds on, read from its wording
DOMAINS = [
    ("TT", "TT tensors", [r"\bTT\b", r"transverse[- ]traceless"]),
    ("band", "shape band, n ≥ 3", [r"n \\ge 3", r"n\\ge3", r"n \\geq 3", r"shape band"]),
    ("full", "full field, every level", [r"full field", r"every level", r"all levels", r"n \\ge ?1\b", r"Möbius-invariant field"]),
    ("l1", "ℓ = 1 sector, conformal family", [r"\\ell = 1", r"conformal family", r"first harmonics"]),
    ("scalar", "scalar shape sector", [r"scalar shape", r"scalar sector"]),
    ("zonal", "zonal, axisymmetric", [r"zonal", r"axisymmetric", r"axially symmetric"]),
    ("round", "round leaf", [r"round leaf", r"round sphere", r"on the round", r"round cap", r"unit \$S\^3\$"]),
    ("first", "first order", [r"first order", r"first-order", r"lineari[sz]ed", r"linear order", r"to linear"]),
    ("second", "second order", [r"second order", r"second-order", r"second variation", r"Hessian"]),
    ("static", "static", [r"\bstatic\b"]),
    ("vacuum", "vacuum, ρ + p = 0", [r"\bvacuum\b", r"Schwarzschild", r"Kottler", r"de Sitter"]),
    ("matter", "inside matter, ρ + p ≠ 0", [r"inside matter", r"inside a star", r"\binterior\b", r"uniform star", r"\\rho \+ p"]),
    ("local", "local, at a point or a fold", [r"\blocal\b", r"pointwise", r"per normal", r"at a fold", r"per point"]),
    ("whole", "whole leaf, integrated", [r"whole[- ]leaf", r"integrated over", r"over the leaf", r"\\int\\sigma", r"\\int\\lvert"]),
    ("closed", "closed leaf", [r"closed leaf", r"closed FRW", r"closed universe", r"compact leaf"]),
]
# pairs of domains that exclude each other: a link across one needs a restriction or an extension
CONFLICTS = [("full", "band"), ("TT", "zonal"), ("TT", "scalar"), ("TT", "l1"), ("scalar", "l1"),
             ("vacuum", "matter"), ("local", "whole")]
WEIGHT = {"operator": 3.0, "symmetry": 3.0, "mechanism": 2.0, "quantity": 2.0, "number": 1.0}
CANON_PREFIX = re.compile(r"(Prop|Proposition|Theorem|Thm|Remark|Corollary|Lemma|Definition|Condition|Part K|Section|paper|Props)\s*$")


def strip_math(s):
    return re.sub(r"\$[^$]*\$", " ", s)


def parse_matrix(md):
    lines = md.split("\n")
    hdr = next(i for i, l in enumerate(lines) if l.startswith("| object | 1. $E^4$ geometry"))
    rows = []
    for l in lines[hdr + 2:]:
        if not l.startswith("| **"):
            break
        cells = [c.strip() for c in l.strip().strip("|").split(" | ")]
        assert len(cells) == 9, len(cells)
        rows.append(cells)
    return rows


def evidence(text):
    if text in ("—", "-", ""):
        return "blank"
    if "(thin)" in text:
        return "thin"
    if re.search(r"\(target, RH\)|a parallel, not|\blead\b", text):
        return "lead"
    if "`test_" in text:
        return "checked"
    if re.search(r"\b(Prop|Proposition|Theorem|Thm|Corollary|Lemma)\b", text):
        return "proved"
    return "stated"


EVID_RANK = {"checked": 3, "proved": 3, "stated": 2, "thin": 1, "lead": 1, "blank": 0}


def citations(text):
    """The pieces of work a cell cites: L-numbers, tests, sections, numbered results."""
    s = strip_math(text)
    out = set(re.findall(r"\bL\d+", s))
    out |= set(re.findall(r"test_\d+", s))
    out |= set(re.findall(r"§\d+[a-z]?(?:\.\d+)?", s))
    out |= {" ".join(m) for m in re.findall(r"\b(Prop|Proposition|Theorem|Remark|Corollary|Lemma)\s+(\d+[a-z]?\.\d+[a-z]?)", s)}
    return sorted(out)


def find_refs(text, own_row):
    """Return (cell_refs {(r, c)}, row_refs {r}) written in a cell's text, outside math."""
    s = strip_math(text)
    cells, rows = set(), set()
    for m in re.finditer(r"(?<![\w§.\-/])(\d{1,2})\.(\d)(?![\d\w])", s):
        r, c = int(m.group(1)), int(m.group(2))
        before = s[max(0, m.start() - 14):m.start()]
        if CANON_PREFIX.search(before) or before.endswith("§"):
            continue
        if 1 <= r <= 37 and 1 <= c <= 8:
            cells.add((r, c))
    for m in re.finditer(r"\brows? ((?:\d{1,2}(?:\.\d)?(?:, | and |,? and )?)+)", s):
        for tok in re.findall(r"\d{1,2}(?:\.\d)?", m.group(1)):
            if "." in tok:
                continue
            r = int(tok)
            if 1 <= r <= 37:
                rows.add(r)
    for m in re.finditer(r"→ ?((?:\d{1,2}(?:\.\d)?(?:, )?)+)", s):
        for tok in re.findall(r"\d{1,2}(?:\.\d)?", m.group(1)):
            if "." in tok:
                r, c = map(int, tok.split("."))
                if 1 <= r <= 37 and 1 <= c <= 8:
                    cells.add((r, c))
            else:
                r = int(tok)
                if 1 <= r <= 37:
                    rows.add(r)
    rows.discard(own_row)
    return cells, rows


def main(src, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows = parse_matrix(Path(src).read_text())
    hubs = {h[0]: dict(id=h[0], label=h[1], family=h[2], pats=[re.compile(p) for p in h[3]]) for h in HUBS}
    doms = [(d[0], [re.compile(p) for p in d[2]]) for d in DOMAINS]
    cells = {}
    for i, r in enumerate(rows, 1):
        obj = r[0]
        title = re.sub(r"\*\*", "", obj)
        for j in range(1, 9):
            text = r[j]
            cid = f"{i}.{j}"
            hs = sorted(h for h, d in hubs.items() if any(p.search(text) for p in d["pats"])) if text not in ("—",) else []
            cr, rr = find_refs(text, i)
            ds = sorted(d for d, pats in doms if any(p.search(text) for p in pats)) if text not in ("—",) else []
            cells[cid] = dict(id=cid, row=i, col=j, object=title, text=text, evidence=evidence(text), hubs=hs, domains=ds,
                              refs_cells=sorted(f"{a}.{b}" for a, b in cr if f"{a}.{b}" != cid), refs_rows=sorted(rr),
                              cites=citations(text) if text != "—" else [])
    # reference graph (undirected for linkage)
    linked = defaultdict(set)
    ref_edges = set()
    for cid, c in cells.items():
        for t in c["refs_cells"]:
            ref_edges.add(tuple(sorted((cid, t))))
            linked[cid].add(t); linked[t].add(cid)
        for r in c["refs_rows"]:
            for j in range(1, 9):
                t = f"{r}.{j}"
                linked[cid].add(t); linked[t].add(cid)
    hub_members = defaultdict(list)
    for cid, c in cells.items():
        for h in c["hubs"]:
            hub_members[h].append(cid)

    def col_distance(a, b):
        # fields 1-3 physics, 4 Bohm, 5-6 strings and stat mech, 7 information, 8 number theory
        groups = {1: 0, 2: 0, 3: 0, 4: 1, 5: 2, 6: 2, 7: 3, 8: 4}
        return 1.0 + 0.5 * abs(groups[a] - groups[b])

    def domain_step(da, db):
        """'' when the domains agree or one is untagged; 'change' when they differ; 'conflict' across CONFLICTS."""
        if not da or not db or set(da) == set(db):
            return ""
        for x, y in CONFLICTS:
            for p, q in ((x, y), (y, x)):
                if p in da and q in db and q not in da and p not in db:
                    return "conflict"
        return "change"

    cand, leads, known = [], [], []
    ids = [k for k, c in cells.items() if c["evidence"] != "blank"]
    for a, b in combinations(ids, 2):
        A, B = cells[a], cells[b]
        if A["row"] == B["row"] or A["col"] == B["col"] or b in linked[a]:
            continue
        cocited = sorted(set(A["cites"]) & set(B["cites"]))
        shared = set(A["hubs"]) & set(B["hubs"])
        if not shared:
            continue
        strong = [h for h in shared if hubs[h]["family"] != "number"]
        ev = min(EVID_RANK[A["evidence"]], EVID_RANK[B["evidence"]])
        # rarer hubs say more: weight by 1/sqrt(members)
        w = sum(WEIGHT[hubs[h]["family"]] / max(1.0, len(hub_members[h])) ** 0.5 for h in shared)
        score = w * col_distance(A["col"], B["col"]) * (0.6 + 0.2 * ev)
        rec = dict(a=a, b=b, shared=sorted(shared), score=round(score, 3), evidence=[A["evidence"], B["evidence"]],
                   cocited=cocited, domain=domain_step(A["domains"], B["domains"]))
        if not strong:
            leads.append(rec)
        elif cocited:
            known.append(rec)
        else:
            cand.append(rec)
    cand.sort(key=lambda r: -r["score"])
    leads.sort(key=lambda r: -r["score"])
    # composition through references: A - B - C
    comp = []
    celladj = defaultdict(set)
    for x, y in ref_edges:
        celladj[x].add(y); celladj[y].add(x)
    for bmid in cells:
        nb = sorted(n for n in celladj[bmid] if cells[n]["evidence"] != "blank")
        for a, c in combinations(nb, 2):
            A, C = cells[a], cells[c]
            if A["row"] == C["row"] or A["col"] == C["col"] or c in linked[a] or set(A["cites"]) & set(C["cites"]):
                continue
            ev = min(EVID_RANK[A["evidence"]], EVID_RANK[C["evidence"]], EVID_RANK[cells[bmid]["evidence"]])
            comp.append(dict(a=a, via=bmid, b=c, score=round(col_distance(A["col"], C["col"]) * (0.6 + 0.2 * ev), 3),
                             domain=domain_step(A["domains"], C["domains"])))
    comp.sort(key=lambda r: -r["score"])
    # loops: explicit cell-reference triangles spanning >= 2 fields
    adj = defaultdict(set)
    for a, b in ref_edges:
        adj[a].add(b); adj[b].add(a)
    loops = set()
    for a in adj:
        for b in adj[a]:
            for c in adj[b] & adj[a]:
                tri = tuple(sorted((a, b, c)))
                if len({cells[x]["col"] for x in tri}) >= 2:
                    loops.add(tri)
    # blanks
    blanks = []
    for cid, c in cells.items():
        if c["evidence"] != "blank":
            continue
        row_hubs = defaultdict(int)
        for j in range(1, 9):
            for h in cells[f"{c['row']}.{j}"]["hubs"]:
                row_hubs[h] += 1
        props = []
        for h, n in sorted(row_hubs.items(), key=lambda kv: (-WEIGHT[hubs[kv[0]]["family"]] * kv[1])):
            col_cells = [m for m in hub_members[h] if cells[m]["col"] == c["col"] and m != cid]
            if col_cells and hubs[h]["family"] != "number":
                props.append(dict(hub=h, row_uses=n, field_cells=col_cells[:6]))
        blanks.append(dict(cell=cid, object=c["object"], field=FIELDS[c["col"] - 1], proposals=props[:5]))
    graph = dict(
        fields=FIELDS,
        domains=[dict(id=d[0], label=d[1]) for d in DOMAINS], conflicts=[list(c) for c in CONFLICTS],
        objects=[dict(row=i, title=re.sub(r"\*\*", "", r[0])) for i, r in enumerate(rows, 1)],
        cells=list(cells.values()),
        hubs=[dict(id=h["id"], label=h["label"], family=h["family"], members=hub_members[h["id"]]) for h in hubs.values()
              if hub_members[h["id"]]],
        ref_edges=[list(e) for e in sorted(ref_edges)],
        row_refs=[[cid, r] for cid, c in cells.items() for r in c["refs_rows"]],
        candidates=cand[:150], leads=leads[:80], known=known[:150], compositions=comp[:120], loops=[list(t) for t in sorted(loops)],
        blanks=blanks,
    )
    (out / "graph.json").write_text(json.dumps(graph, ensure_ascii=False))
    stats = dict(cells=len(cells), blanks=sum(c["evidence"] == "blank" for c in cells.values()),
                 hubs=len(graph["hubs"]), ref_edges=len(ref_edges), row_refs=len(graph["row_refs"]),
                 candidates=len(cand), known=len(known), leads=len(leads), compositions=len(comp), loops=len(loops),
                 domain_tagged=sum(bool(c["domains"]) for c in cells.values()),
                 candidates_conflict=sum(r["domain"] == "conflict" for r in cand),
                 candidates_change=sum(r["domain"] == "change" for r in cand))
    (out / "stats.json").write_text(json.dumps(stats, indent=1))
    print(json.dumps(stats))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
