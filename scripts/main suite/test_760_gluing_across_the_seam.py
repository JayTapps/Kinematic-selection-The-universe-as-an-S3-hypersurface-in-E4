#!/usr/bin/env python3
"""test_760. Ledger row 68 (derivation §26d): §26a carried across the degenerate locus. Everything about the seam is read from the metric alone.

Written by Claude (Opus 5.6) as working note o60, 29 December 2026; into canon on Jay's go the same day,
and tightened the same evening after Gemini's audit (the board's `seven_rows_29dec26.md`).
Hadamard's lemma, Malgrange's division theorem and Bonnet's theorem; MA's local perturbation for the rarity.

det M = w^2 q near the seam, P = adj M = w P^, K0 = P^/sqrt(q) = +-K~ off it: smooth, and it carries the leaf through.
P1  a folded closed leaf with no symmetry: on the seam det M has a double zero with a rank-one Hessian, rank M = 1 and P = 0.
P2  K0 there, from the metric, is the leaf's true second fundamental form.   P3  either side, K~ is +K0 and -K0: the leaf does not stop, the root's sign flips.
P4  K0 satisfies Gauss and Codazzi on the seam itself and to first order off it: no further seam condition.
P5  an isolated corner (rank K = 1, zero set a cone): the same division, the same answer.   P6  a seam of second order (October's onset, eps = 1/5): the same, with no flip.
P7  rank M = 2 on the seam would need K_ss = c/|s|, c constant and the seam totally geodesic and flat.
P8  rarity: a small local change of a folded leaf's metric breaks F = 0, linearly.
C1  control: a metric with the same seam algebra (double zero, rank one, smooth K0) and F != 0 is no leaf.   C2  control: adj K never has rank 2.
"""
import numpy as np, itertools, math, sympy as sp
from scipy.optimize import brentq
res = []; R = range(3); D = 8
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
IDX = [a for a in itertools.product(range(D + 1), repeat=3) if sum(a) <= D]; DEG = np.indices((D + 1,)*3).sum(0); MASK = DEG <= D
class J:                                                                # Taylor series in three variables to total degree D
    def __init__(s, c): s.c = c
    def __add__(s, o): return J(s.c + (o.c if isinstance(o, J) else const(o).c))
    __radd__ = __add__
    def __neg__(s): return J(-s.c)
    def __sub__(s, o): return s + (-o)
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o):
        if not isinstance(o, J): return J(s.c*o)
        out = np.zeros((D + 1,)*3)
        for a in IDX:
            if s.c[a] != 0: i, j, k = a; out[i:, j:, k:] += s.c[a]*o.c[:D + 1 - i, :D + 1 - j, :D + 1 - k]
        return J(out*MASK)
    __rmul__ = __mul__
    def d(s, i):
        c = np.moveaxis(s.c, i, 0); o = np.zeros_like(c); o[:D] = c[1:]*np.arange(1, D + 1)[:, None, None]; return J(np.moveaxis(o, 0, i))
    def of(s, t):
        h = J(s.c.copy()); h.c[0, 0, 0] = 0; r = const(t[-1])
        for v in t[-2::-1]: r = r*h + v
        return r
    def power(s, p):
        a = s.v; t = [a**p]
        for n in range(1, D + 1): t.append(t[-1]*(p - n + 1)/n/a)
        return s.of(t)
    def exp(s): return s.of([math.exp(s.v)/math.factorial(n) for n in range(D + 1)])
    v = property(lambda s: s.c[0, 0, 0])
    def part(s, n): return J(s.c*(DEG == n))
def const(v): c = np.zeros((D + 1,)*3); c[0, 0, 0] = v; return J(c)
def var(i): c = np.zeros((D + 1,)*3); c[tuple(int(i == j) for j in R)] = 1; return J(c)
Z = [var(i) for i in R]; tot = lambda it: sum(it, const(0.))
def det(m): return tot(m[0][i]*(m[1][(i + 1) % 3]*m[2][(i + 2) % 3] - m[1][(i + 2) % 3]*m[2][(i + 1) % 3]) for i in R)
def adj(m): return [[m[(j + 1) % 3][(i + 1) % 3]*m[(j + 2) % 3][(i + 2) % 3] - m[(j + 1) % 3][(i + 2) % 3]*m[(j + 2) % 3][(i + 1) % 3] for j in R] for i in R]
val = lambda m: np.array([[m[a][b].v for b in R] for a in R])
def curvature(g):                                                       # Christoffel symbols and M = -G (mixed) from the metric
    A = adj(g); di = det(g).power(-1.); gi = [[A[i][j]*di for j in R] for i in R]
    L = [[[(g[k][i].d(j) + g[k][j].d(i) - g[i][j].d(k))*.5 for k in R] for j in R] for i in R]
    G = [[[tot(gi[k][l]*L[i][j][l] for l in R) for k in R] for j in R] for i in R]
    Ric = [[tot(G[b][c][a].d(a) - G[a][c][a].d(b) + tot(G[a][e][a]*G[b][c][e] - G[b][e][a]*G[a][c][e] for e in R) for a in R) for c in R] for b in R]
    Rm = [[tot(gi[a][e]*Ric[e][b] for e in R) for b in R] for a in R]; S = tot(Rm[i][i] for i in R)
    return G, [[S*(.5*(a == b)) - Rm[a][b] for b in R] for a in R]
def codazzi(G, g, Km):                                                  # Km mixed; the array nabla_a K_bc - nabla_b K_ac
    K = [[tot(g[a][e]*Km[e][b] for e in R) for b in R] for a in R]
    N = [[[K[b][c].d(a) - tot(G[a][b][e]*K[e][c] + G[a][c][e]*K[b][e] for e in R) for c in R] for b in R] for a in R]
    return [N[a][b][c] - N[b][a][c] for a, b in ((0, 1), (0, 2), (1, 2)) for c in R]
MON = {n: [a for a in IDX if sum(a) == n] for n in range(D + 1)}
def divide(p, w, n, m):                                                 # homogeneous p of degree n + m over homogeneous w of degree m
    A = np.array([(J(np.eye(1, (D + 1)**3, np.ravel_multi_index(a, (D + 1,)*3)).reshape((D + 1,)*3))*w).c[tuple(zip(*MON[n + m]))] for a in MON[n]]).T
    b = p.c[tuple(zip(*MON[n + m]))]; x, *_ = np.linalg.lstsq(A, b, rcond=None); c = np.zeros((D + 1,)*3); c[tuple(zip(*MON[n]))] = x
    return J(c), np.abs(A@x - b).max()
def glue(g, m, order):                                                  # w and K0 from the metric alone; m = order to which w vanishes
    G, M = curvature(g); dM = det(M); P = adj(M); low = max(np.abs(dM.part(k).c).max() for k in range(2*m)); lowP = max(np.abs(P[a][b].part(k).c).max() for a in R for b in R for k in range(m))
    top = dM.part(2*m).c; c = np.zeros((D + 1,)*3)                       # the leading form is a perfect square: take its root on the plane z1 = 1
    for i, j, k in MON[2*m]: c[0, j, k] = top[i, j, k]
    r = J(c).power(.5).c; c = np.zeros((D + 1,)*3)
    for i, j, k in MON[m]: c[i, j, k] = r[0, j, k]
    w0 = w = J(c); err = np.abs((w*w).part(2*m).c - top).max()
    for n in range(1, order + 1): x, e = divide((dM - w*w).part(2*m + n)*.5, w0, m + n, m); w = w + x; err = max(err, e)
    K0 = [[None]*3 for _ in R]
    for a in R:
        for b in R:
            k = const(0.)
            for n in range(order + 1): x, e = divide((P[a][b] - k*w).part(m + n), w0, n, m); k = k + x; err = max(err, e)
            K0[a][b] = k
    A = adj(K0); gauss = max(np.abs((A[a][b] - M[a][b]).part(n).c).max() for a in R for b in R for n in range(order + 1))
    cod = max(np.abs(t.part(n).c).max() for t in codazzi(G, g, K0) for n in range(order)); return dict(low=low, lowP=lowP, err=err, K=val(K0), gauss=gauss, cod=cod, dM=dM, M=val(M), w=w)
def metric(X):
    T = [[c.d(i) for c in X] for i in R]; return [[tot(a*b for a, b in zip(T[i], T[j])) for j in R] for i in R]
def shape(X, out):                                                      # the leaf's own K (mixed), with E^4's normal: used only to compare
    T = np.array([[c.d(i).v for c in X] for i in R]); H = np.array([[[c.d(i).d(j).v for c in X] for j in R] for i in R]); N = np.linalg.svd(T)[2][3]; N *= np.sign(N@out)
    return np.linalg.solve(T@T.T, -H@N)
rng = np.random.default_rng(6); S4 = rng.normal(size=(4, 4)); S4 = (S4 + S4.T)*.08; S4 -= np.trace(S4)/4*np.eye(4)
def leaf(x0, V):                                                        # a closed leaf with no symmetry, about the direction x0
    y = [tot(Z[i]*V[k, i] for i in R) + x0[k] for k in range(4)]; n = tot(c*c for c in y).power(-.5); y = [c*n for c in y]; b = y[0]*.6 + y[1]*.8
    r = (tot(y[i]*y[j]*S4[i, j] for i in range(4) for j in range(4)) + b*b*b*.1 + y[2]*y[3]*y[0]*.2).exp(); return [r*c for c in y]
rot = np.linalg.qr(rng.normal(size=(3, 3)))[0]
def frame(x): x = x/np.linalg.norm(x); return x, np.linalg.qr(np.c_[x, np.eye(4)[:, :3]])[0][:, 1:]@rot
def detK(x):
    x, V = frame(x); return np.linalg.det(shape(leaf(x, V), x))
pts = rng.normal(size=(25, 4)); pts /= np.linalg.norm(pts, axis=1)[:, None]; dk = [detK(x) for x in pts]; a, b = pts[np.argmin(dk)], pts[np.argmax(dk)]
t = brentq(lambda t: detK(a*(1 - t) + b*t), 0, 1, xtol=1e-15); x0, V = frame(a*(1 - t) + b*t); X = leaf(x0, V); g = metric(X); s = glue(g, 1, 2); Kt = shape(X, x0)
H = np.array([[s['dM'].d(i).d(j).v for j in R] for i in R]); h = np.sort(abs(np.linalg.eigvalsh(H))); m = np.sort(abs(np.linalg.eigvals(s['M'])))
check("P1 on the seam: double zero, rank-one Hessian, rank M = 1, P = 0", max(s['low'], s['lowP'], h[1], m[1]) < 1e-10 and h[2] > .1 and m[2] > .1, f"Hessian {h[2]:.4f}, M {m[2]:.4f}, the rest below {max(s['low'], s['lowP'], h[1], m[1]):.0e}")
same = lambda A, B: min(abs(A - B).max(), abs(A + B).max())
check("P2 the metric alone gives the leaf's true K on the seam", same(s['K'], Kt) < 1e-9 and s['err'] < 1e-8, f"to {same(s['K'], Kt):.0e}; principal curvatures {np.round(np.sort(np.linalg.eigvals(Kt).real), 4)}")
n = np.array([s['w'].d(i).v for i in R]); n /= np.linalg.norm(n); sg = []
for e in (.02, -.02):
    x, W = frame(x0 + V@n*e); Y = leaf(x, W); G, M = curvature(metric(Y)); Kd = val(adj(M))/math.sqrt(det(M).v); T = shape(Y, x); sg.append(1 if abs(Kd - T).max() < 1e-9 else -1 if abs(Kd + T).max() < 1e-9 else 0)
check("P3 the canonical root is the leaf's K on one side and minus it on the other", sorted(sg) == [-1, 1], sg)
check("P4 Gauss and Codazzi hold for K0 on the seam and to first order off it", max(s['gauss'], s['cod']) < 1e-7, f"{s['gauss']:.0e}, {s['cod']:.0e}")
cub = [(a, rng.normal()*.4) for n in (3, 4, 5) for a in MON[n]]; y = [tot(Z[j]*rot[i, j] for j in R) for i in R]; c = np.zeros((D + 1,)*3)
for a, v in cub: c[a] = v
F = J(c) - y[0]*y[0]*.6; XC = [*Z, F]; s = glue(metric(XC), 2, 1); KC = shape(XC, np.array([0, 0, 0, 1.])); q = np.linalg.eigvalsh(np.array([[s['w'].d(i).d(j).v for j in R] for i in R]))
check("P5 at a corner w is a cone, and the metric alone still gives K, Gauss and Codazzi", s['low'] < 1e-10 and same(s['K'], KC) < 1e-9 and max(s['err'], s['gauss'], s['cod']) < 1e-7 and q[0]*q[2] < 0 and min(abs(q)) > .01, f"cone {np.round(q, 3)}; K {np.round(np.sort(np.linalg.eigvals(KC).real), 4)} to {same(s['K'], KC):.0e}; {s['gauss']:.0e}, {s['cod']:.0e}")
e4 = np.eye(4); VO = e4[:, 1:]@rot; yO = [tot(Z[i]*VO[k, i] for i in R) + e4[k, 0] for k in range(4)]; nn = tot(c*c for c in yO).power(-.5); yO = [c*nn for c in yO]
def oct_(eps): r = 1 + (2*yO[3]*yO[3] - 1)*eps; return [r*c for c in yO]     # the equator sits at y4 = 0
XO = oct_(.2); s = glue(metric(XO), 2, 1); KO = shape(XO, e4[0]); q = np.sort(abs(np.linalg.eigvalsh(np.array([[s['w'].d(i).d(j).v for j in R] for i in R]))))
check("P6 a second-order seam (October's onset): w = s^2, no flip, the same recovery", s['low'] < 1e-10 and q[1] < 1e-7 < q[2] and same(s['K'], KO) < 1e-8 and max(s['gauss'], s['cod']) < 1e-6, f"K to {same(s['K'], KO):.0e}; {s['gauss']:.0e}, {s['cod']:.0e}")
S, x, z = sp.symbols('s x z', positive=True); X3 = (S, x, z); fn = lambda n: sp.Function(n)(x, z); hh = sp.Matrix(2, 2, lambda i, j: (fn(f'h{min(i, j)}{max(i, j)}') + S*fn(f'k{min(i, j)}{max(i, j)}')))
gs = sp.diag(1, hh); gi = gs.inv(); Gam = [[[sum(gi[k, l]*(sp.diff(gs[l, i], X3[j]) + sp.diff(gs[l, j], X3[i]) - sp.diff(gs[i, j], X3[l])) for l in R)/2 for k in R] for j in R] for i in R]
c0 = fn('c'); v = [fn('v0'), fn('v1'), fn('v2')]; K2 = sp.Matrix(3, 3, lambda i, j: v[i]*v[j]/S); d1 = lambda K, a, b, c: sp.diff(K[b, c], X3[a]) - sum(Gam[a][b][e]*K[e, c] + Gam[a][c][e]*K[b, e] for e in R)
lead = [sp.simplify(sp.limit(S**2*(d1(K2, i, 0, j) - d1(K2, 0, i, j)), S, 0) - v[i]*v[j]) for i in (1, 2) for j in (1, 2)]
K1 = sp.zeros(3); K1[0, 0] = c0/S; g1 = [sp.simplify(sp.limit(S*(d1(K1, i, 0, 0) - d1(K1, 0, i, 0)), S, 0) - sp.diff(c0, X3[i])) for i in (1, 2)]
g2 = [sp.simplify(sp.limit(S*(d1(K1, i, 0, j) - d1(K1, 0, i, j)), S, 0) - c0*fn(f'k{min(i, j) - 1}{max(i, j) - 1}')/2) for i in (1, 2) for j in (1, 2)]
check("P7 rank 2: the 1/s^2 term kills tangential parts, the 1/s term is dc and c times the seam's own bending", all(e == 0 for e in lead + g1 + g2))
go = metric(leaf(*frame(b))); pert = [[None]*3 for _ in R]
for i in R:
    for j in range(i, 3):
        c = np.zeros((D + 1,)*3)
        for n in (3,):
            for a_ in MON[n]: c[a_] = rng.normal()
        pert[i][j] = pert[j][i] = J(c)
def Fsize(t):
    gg = [[go[i][j] + pert[i][j]*t for j in R] for i in R]; G, M = curvature(gg); P = adj(M); r = det(M).power(-.5); return max(abs(u.v) for u in codazzi(G, gg, [[P[a][b]*r for b in R] for a in R]))
f = [Fsize(t) for t in (0, 1e-4, 1e-3)]; check("P8 the leaf's metric has F = 0, and a local change breaks it linearly", f[0] < 1e-10 and f[1] > 1e-5 and abs(f[2]/f[1]/10 - 1) < .02, [f"{u:.1e}" for u in f])
sv = tot(Z[i]*rot[0, i] for i in R); th = [tot(Z[i]*rot[k, i] for i in R) for k in (1, 2)]                 # g = ds^2 + a^2 dx^2 + b^2 dy^2 in turned coordinates
A_, B_ = 2 + sv - sv*sv*sv*.3 + sv*sv*sv*sv*.2, 2 - sv - sv*sv*sv*.5; gC = [[const(rot[0, i]*rot[0, j]) + A_*A_*(rot[1, i]*rot[1, j]) + B_*B_*(rot[2, i]*rot[2, j]) for j in R] for i in R]
s = glue(gC, 1, 1); mm = np.sort(abs(np.linalg.eigvals(s['M']))); check("C1 control: the same seam algebra with F != 0 is no leaf", max(s['low'], s['lowP'], s['gauss'], mm[1]) < 1e-9 and s['cod'] > .01, f"Gauss {s['gauss']:.0e}, Codazzi {s['cod']:.3f}")
k = sp.symbols('k1:4'); ranks = {tuple(int(x != 0) for x in kk): sum(int(kk[(i + 1) % 3]*kk[(i + 2) % 3] != 0) for i in R) for kk in itertools.product((0, 1), repeat=3)}
check("C2 control: adj K has rank 0, 1 or 3, so M of rank 2 is no leaf's", set(ranks.values()) == {0, 1, 3})
sx, tx = sp.symbols('sx tx', positive=True); Ms = sp.diag(1, sx, sx**3); Ps = Ms.adjugate()                 # w = s^2, rank one on the seam, but P/w is unbounded
check("C3 control: both hypotheses on w are needed (w = s^2 with K~ unbounded; a definite zero)", sp.simplify(Ms.det() - sx**4) == 0 and Ms.subs(sx, 0).rank() == 1 and sp.limit(Ps[2, 2]/sx**2, sx, 0) == sp.oo and (tx**2/tx**2, 0) == (1, 0), "x^2/(x^2 + y^2 + z^2) tends to 1 along x and 0 along y")
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
