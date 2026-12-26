#!/usr/bin/env python3
"""test_727 -- filed from P2's p2_checks, whose result numbers it uses.

Checks for P2 that no numbered test makes. (Draft bundle, 23 December 2026.)

P1  Theorem 1(2): the point group of a four-dimensional lattice lies in one of Dade's nine maximal finite groups of integral
    4x4 matrices (Illinois J. Math. 9 (1965) 99), the automorphism groups of the nine lattices below. The numbers of invariant
    tensors of rank 2 and 4 are O(4)'s, 1 and 3, for one of the nine only: D4, the Hurwitz lattice, order 1152.
P2  Theorem 1(3): the rotations alone (order 576, parity dropped) have SO(4)'s invariants through rank 4 (1 and 4), none of odd
    rank, and one extra at rank 6 (26 against 25), the same totally symmetric one as the full group (16 against 15).
P3  Theorem 2: Hurwitz layers on a closed three-sphere. The boundary of a 4-cube cut into n^4 cells is an S^3; its vertices are the
    integer layers and the centres of its 3-cubes the half-integer ones. Every centre has 24 neighbours, and so has every vertex
    off the 4-cube's edges. For the bonds used, every triangle with vertices on both sides of an integer or half-integer layer is
    (-1/2, 0, 1/2) with its outer vertices joined by a pure-advance bond, so it is its own mirror image.
P4  The free scalar's covariance on that closed lattice, reflected in an integer layer, is positive.
P5  Section 2: the hypercubic lattice's coefficients are negative and the same for every species, the case where the cosmic-ray bound
    is 1e-3 and not 1e-6; they exceed it by a factor 5.9 to 8.8.
P6  Theorem 5(1): in units of the nearest-neighbour spacing, with the paper's D_W at M0 = 0, the naive operator has 72 zeros
    and Wilson's term gives the 71 doublers masses 4, 4.5, 14/3 and 16/3. (test_657's 2 to 2.67 is the same with the root
    coordinates' unit, the spacing over sqrt 2, and Wilson's coefficient fixed in that unit.)
C1  Control for P1: every other maximal group fails at rank 2 or rank 4, the hypercubic one at rank 4 (4 against 3).
C2  Control for P4: a wrong-sign coupling across the layer breaks positivity.
"""
import itertools
from collections import Counter, defaultdict
from math import pi
import numpy as np
ok = []
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)

# P1, P2, C1
def aut(G):
    """All integer matrices preserving the form G, column by column."""
    m = max(G[i, i] for i in range(4)); V = np.array([v for v in itertools.product(range(-4, 5), repeat=4) if 0 < np.array(v) @ G @ np.array(v) <= m])
    N = np.einsum('ij,jk,ik->i', V, G, V); out = []
    def rec(cols):
        k = len(cols)
        if k == 4: out.append(np.array(cols).T); return
        for x in V[N == G[k, k]]:
            if all(int(x @ G @ y) == G[k, j] for j, y in enumerate(cols)): rec(cols + [x])
    rec([]); return out
A2 = np.array([[2, -1], [-1, 2]]); A3 = np.array([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
A4 = np.array([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]); D4 = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
dual = lambda G, d: np.rint(d*np.linalg.inv(G)).astype(int)
def plus(a, b): m = np.zeros((4, 4), int); m[:len(a), :len(a)] = a; m[len(a):, len(a):] = b; return m
forms = {'Z^4': np.eye(4, dtype=int), 'D4 (Hurwitz)': D4, 'A4': A4, 'A4*': dual(A4, 5), 'A2+A2': plus(A2, A2), 'A2xA2': np.kron(A2, A2),
         'A2+Z^2': plus(A2, 3*np.eye(2, dtype=int)), 'A3+Z': plus(A3, np.array([[5]])), 'A3*+Z': plus(dual(A3, 4), np.array([[7]]))}
inv = lambda gr, k: round(float(np.mean(np.array([np.trace(g) for g in gr], float)**k)))
groups = {k: aut(G) for k, G in forms.items()}; N = {k: (inv(g, 2), inv(g, 4)) for k, g in groups.items()}
check("P1 of the nine maximal lattices only the Hurwitz lattice has O(4)'s invariants through rank 4", [k for k in N if N[k] == (1, 3)] == ['D4 (Hurwitz)'],
      "; ".join(f"{k} {len(groups[k])} {N[k]}" for k in N))
check("C1 the hypercubic lattice fails at rank 4, the leaf-type sums at rank 2", N['Z^4'] == (1, 4) and all(N[k][0] == 2 for k in ('A2+Z^2', 'A3+Z', 'A3*+Z')))
F4 = groups['D4 (Hurwitz)']; rot = [g for g in F4 if np.linalg.det(g) > 0]
check("P2 without parity: SO(4)'s invariants through rank 4, one extra at rank 6", len(rot) == 576 and [inv(rot, k) for k in (1, 2, 3, 4, 5, 6)] == [0, 1, 0, 4, 0, 26]
      and inv(F4, 6) == 16, f"rotations {[inv(rot, k) for k in (2, 4, 6)]} against 1, 4, 25; full group {inv(F4, 6)} against 15")

# P3
def sphere(n):
    pts = [p for p in itertools.product(range(n + 1), repeat=4) if any(x in (0, n) for x in p)]; V = {p: i for i, p in enumerate(pts)}; cubes = []
    for ax in range(4):
        for s in (0, n):
            for c in itertools.product(range(n), repeat=3):
                cubes.append([V[tuple(np.insert(np.array(c) + d, ax, s).tolist())] for d in itertools.product((0, 1), repeat=3)])
    E = set(); F = defaultdict(list)
    for ci, q in enumerate(cubes):
        E |= {(min(a, b), max(a, b)) for a, b in itertools.combinations(q, 2) if sum(abs(x - y) for x, y in zip(pts[a], pts[b])) == 1}
        for k in range(4):
            vals = {pts[i][k] for i in q}
            if len(vals) == 2:
                for v in vals: F[tuple(sorted(i for i in q if pts[i][k] == v))].append(ci)
    return pts, cubes, E, [tuple(f) for f in F.values()]
def cylinder(n, half):
    """Layers -half..half in steps of 1/2; returns the site list and the bonds."""
    pts, cubes, E, F = sphere(n); T = range(-half, half + 1); S = {}
    for t in T:
        for i in range(len(pts) if t % 2 == 0 else len(cubes)): S[(t, i)] = len(S)
    B = []
    for t in T:
        B += [((t, a), (t, b)) for a, b in (E if t % 2 == 0 else F)]
        if t + 1 <= half: B += [((t, a), (t + 1, c)) if t % 2 == 0 else ((t, c), (t + 1, a)) for c, q in enumerate(cubes) for a in q]
        if t + 2 <= half: B += [((t, i), (t + 2, i)) for i in range(len(pts) if t % 2 == 0 else len(cubes))]
    return pts, cubes, E, F, S, B
good = True; note = []
for n in (2, 3):
    pts, cubes, E, F, S, B = cylinder(n, 4); chi = len(pts) - len(E) + len(F) - len(cubes); deg = Counter(x for b in B for x in b)
    corner = [sum(x in (0, n) for x in p) for p in pts]
    good &= chi == 0 and all(len(f) == 2 for f in F) and all(deg[(1, c)] == 24 for c in range(len(cubes))) and all((deg[(0, i)] == 24) == (corner[i] <= 2) for i in range(len(pts)))
    nb = defaultdict(set)
    for a, b in B: nb[a].add(b); nb[b].add(a)
    for L in (0, 1):                                                          # reflect in an integer and in a half-integer layer
        cross = {frozenset((a, b, c)) for a, b in B if (a[0] - L)*(b[0] - L) < 0 for c in nb[a] & nb[b]}
        good &= len(cross) > 0 and all(sorted(x[0] - L for x in t) == [-1, 0, 1] and len({x[1] for x in t if x[0] != L}) == 1 for t in cross)
        note.append(len(cross))
check("P3 Hurwitz layers close up on an S^3; every triangle across a layer is its own mirror image", good, f"crossing triangles {note}")

# P4, C2
def reflected(n, half, flip=1.):
    pts, cubes, E, F, S, B = cylinder(n, half); K = np.zeros((len(S),)*2)
    for a, b in B:
        w = flip if (a[0], b[0]) == (-1, 1) else 1.
        i, j = S[a], S[b]; K[i, i] += 1; K[j, j] += 1; K[i, j] -= w; K[j, i] -= w
    C = np.linalg.inv(K + .3*np.eye(len(S))); up = [s for s in S if s[0] > 0]
    M = C[np.ix_([S[(-t, i)] for t, i in up], [S[s] for s in up])]; return np.linalg.eigvalsh((M + M.T)/2).min()/abs(M).max()
a, b = reflected(2, 4), reflected(2, 4, -1.)
check("P4 the free scalar on the closed lattice is reflection positive", a > -1e-12, f"smallest over largest {a:.1e}")
check("C2 a wrong-sign coupling across the layer breaks it", b < -1e-3, f"{b:.1e}")

# P5
eta = [-(1 + s)/(72*pi) for s in (1/3, 1)]
check("P5 the hypercubic coefficients are negative and exceed 1e-3 by 5.9 to 8.8", abs(eta[0]*1e3 + 5.895) < .01 and abs(eta[1]*1e3 + 8.842) < .01, f"{eta[0]:.2e} to {eta[1]:.2e}")
# P6
U = np.array([[s if j == i else 0. for j in range(4)] for i in range(4) for s in (1., -1.)] + [np.array(s)/2 for s in itertools.product((1., -1.), repeat=4)])
g = pi/6*np.arange(-12, 12); Kg = np.array(list(itertools.product(g, repeat=4))); z = Kg[np.abs(np.sin(Kg @ U.T) @ U).max(1) < 1e-9]
W = {tuple(np.round(np.r_[np.cos(k @ U.T), np.sin(k @ U.T)], 6)): round(float((1 - np.cos(k @ U.T)).sum()/6), 6) for k in z}
cnt = Counter(W.values())
check("P6 72 zeros; doubler masses 4 to 16/3 in units of the spacing", len(W) == 72 and cnt[0.0] == 1 and min(x for x in cnt if x) == 4 and abs(max(cnt) - 16/3) < 1e-5, str(dict(sorted(cnt.items()))))

print(f"\np2_checks: {sum(ok)}/{len(ok)} pass"); raise SystemExit(0 if all(ok) else 1)
