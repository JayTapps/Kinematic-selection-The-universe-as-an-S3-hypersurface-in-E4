# The octality matrix as a graph

The matrix of derivation §61 is 37 objects × 8 fields. Read as a table
it is flat; most of its content is the links between cells in different rows and fields. This folder
turns it into a graph and uses the graph to find links the matrix has not written.

## Rebuild

```
python3 scripts/graph/build_graph.py derivation/KS_complete_mathematical_derivation_v4.md "working docs/current/graph_08dec26"
python3 scripts/graph/build_atlas.py "working docs/current/graph_08dec26" "working docs/current/graph_08dec26/atlas.html"
```

The graph is regenerated from §61's table every time, so it cannot drift from canon. The current build is
`working docs/current/graph_08dec26/` (296 cells, 4 blanks, 1,721 unwritten links).
`atlas.html` is the interactive page (published privately as the Octality Atlas).

## What is in the graph

- **Nodes.** The 296 cells; the 37 row objects; and 49 hubs, curated in `build_graph.py` as regular
  expressions on each cell's LaTeX: operators (the stage operator $B$ and its functions, $P_3$, the dent
  operator, the heat trace, the Poisson kernel, the oscillators), symmetries (the Möbius group, $\ell = 1$,
  chirality, the reflection, the orientation, the topology), quantities ($\rho + p$, the lift, the slip,
  the separation $\Delta\tau$, temperature, entropy, Fisher information, …), mechanisms (OS, Gauss–Codazzi,
  the Steiner ladder, $\zeta$-regularization, the Gaussian measure, the log-gas, the thermodynamic
  identities) and numbers (9/4, ⅔$n^2$, ten, ζ(−1), …).
- **Edges.** Cell to row object; cell to hub (the cell's text contains it); cell to cell and cell to row
  where the text names them ("31.8", "row 12", "→ 17.3"). Each cell carries an evidence level read from
  its text: checked (cites a test), proved (cites a numbered result), stated, thin, lead, or blank.
- **Domains.** Each cell is tagged with the domain its text names:
  TT tensors, the shape band ($n \ge 3$), the full field, the $\ell = 1$ sector, the scalar shape sector,
  zonal, the round leaf, first or second order, static, vacuum or inside matter, local or whole leaf,
  the closed leaf (`DOMAINS` in `build_graph.py`; 70 cells state one). A link between cells whose domains
  differ is marked; a link between sectors that exclude each other (`CONFLICTS`: full field and shape band,
  TT and zonal, TT and scalar, TT and $\ell = 1$, scalar and $\ell = 1$, vacuum and matter, local and
  whole leaf) is flagged, because it needs a restriction or an extension before anything carries across.
  The tags are read from wording: a cell that mentions two contexts carries both, and an untagged cell
  is one whose text does not say.

## What it computes

- **Unwritten links.** Pairs of cells in different rows and different fields that share a hub, with no
  reference between them and no citation in common (a shared L-number, test, section or numbered result
  counts as already written). Ranked by the hubs' weight (operator and symmetry 3, quantity and mechanism
  2, number 1), divided by the square root of the hub's size so a rare hub says more, times the fields'
  distance and the weaker cell's evidence. Pairs that share only a number are kept apart as leads: a
  shared number is a reason to look for a mechanism, never an edge by itself.
- **Compositions.** $A$–$B$–$C$ through written references, with $A$ and $C$ in different rows and fields
  and unlinked.
- **Loops.** Reference triangles across at least two fields: places to compute each side independently.
- **Blanks.** For each empty cell, the hubs its row uses and the cells of its own field that carry them:
  the routes by which it could be filled.
- **Routes** (in the page): Dijkstra on the graph, cheapest through verified links (which carry their
  operation), then written references, shared operators or symmetries, quantities and mechanisms; a
  shared number costs most. Each step shows where the stated domain changes, and a step across
  excluding sectors is flagged. Proposals and leads are not used for routing.

`curated.json` holds the leads picked by hand from the machine's ranking, each with its status
(verified, proposal, consistency, lead, or blocked: a route that needs something KS does not supply) and
the next step. Every curated edge names the operation that
carries it ("residue at $s = 0$", "restrict to TT", "take the trace", "use the equality case") and the
domain it holds on, and is marked `crosses` when its two ends sit on different domains; this is what
turns a route into a calculation. The machine's own edges cannot know
their operation; they carry only their ends' domains.

## What it has found

- The information two leaves share has exactly three terms (Stefan–Boltzmann, the one-leaf entropy's finite part, the
  advance's Casimir energy), with the near–far duality $I'(u) - 1/240 = (\pi/u)^4[I'(\pi^2/u) - 1/240]$, every order
  of the remainder $O(u^{-2}e^{-2\pi^2/u})$, Ramanujan's $\zeta(3)$ formula and the heat trace's prefactor (write-up L39,
  derivation §86, `test_323`). The ladder temperature $3\int\sigma_3/2\pi\int\sigma_2$ moves with $\int\sigma_2$ even
  when folds fix the numerator, and the seam's $\ln 2$ is a local value, not an integrated entropy per fold.
- Seven cells of rows 31–37 are filled: 32.8, 34.4, 34.8, 36.6, 37.5, 31.4 and 36.4 (L40, derivation §87, `test_324`).
  The four others, 31.6, 31.7, 36.3 and 36.5, have no reading in KS: each route to them crosses from TT to the scalar
  native measure with no map between the two, the step the domain flags mark (RETRACTIONS F25).

## What it is not

Matching patterns on text finds candidates, not physics; tagging domains from text finds where to look,
not whether a step holds. A link counts when a mechanism carries it and
both sides are computed independently, as L39's did. The ranking is a way to choose what to compute
next.
