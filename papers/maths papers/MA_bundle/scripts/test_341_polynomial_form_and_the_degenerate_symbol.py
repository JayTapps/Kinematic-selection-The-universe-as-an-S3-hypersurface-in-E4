#!/usr/bin/env python3
"""
test_341 -- THE POLYNOMIAL (THOMAS) FORM T = 2 det(M) Cod(P) - d(det M) ^ P, P = adj M; AND THE SYMBOL AS det K -> 0

PRE-REGISTERED:
  P1 (algebra) For symmetric K: adj adj K = (det K) K; P(K) = adj adj K is even under K -> -K and polynomial; on
     det M > 0, P = sqrt(det M) K~ with K~ = sqrt(det M) M^{-1}; P is positive definite iff K~ is definite (all sign
     patterns of the principal values).
  P2 (T against F) At the origin of a metric with g(0) = 1, prescribed M(0) and generic third-order terms,
     T_ab^c = 2 (det M) (nabla_a P^c_b - nabla_b P^c_a) - (d_a det M P^c_b - d_b det M P^c_a) equals
     2 (det M)^{3/2} F_ab^c, F_ab^c = nabla_a K~^c_b - nabla_b K~^c_a (K~ differentiated directly), exactly, for
     M(0) = diag(1, 2, 3) and M(0) = diag(2, -1, -3); and F != 0 there.
  P3 (the symbol near det K = 0) For K = diag(1, 2, k3), k3 = 10^-1, ..., 10^-6 (exact rationals), and three unit
     covectors: sigma(xi) has rank exactly 2 (exact); on TT_xi its largest singular value times k3 tends to a nonzero
     constant while the smallest stays bounded away from 0 (floating point, from k3 = 10^-3 on: relative change of
     sv_max k3 below 1e-2 per decade, sv_min within 1e-2 of its k3 = 10^-6 value).

FIRST RUN: P1 and P2 passed. P3 failed: the rank stayed 2, but the smallest singular value on TT stayed bounded only
for xi = (3/5, 4/5, 0); for the two covectors with a component along e_3 (the direction whose principal curvature
vanishes) it grew like 1/k3 as well. The registered claim generalised one covector. Re-posed after an exploration
of six covectors (recorded here, run before this re-posing):
  P3' rank sigma(xi) = 2 for every k3 and every xi below (exact). For xi orthogonal to e_3 (e_1, e_2, (3/5, 4/5, 0)):
      sv_max k3 tends to a nonzero constant and sv_min stays at a nonzero constant. For xi with a component along e_3
      (e_3, (2/3, 1/3, 2/3), (12/13, 0, 5/13)): sv_max k3 and sv_min k3 both tend to nonzero constants. So the ratio
      sv_max/sv_min grows like 1/k3 exactly at the covectors orthogonal to the vanishing principal direction.
      (Floating point; "tends" = relative change below 1e-2 per decade from k3 = 10^-3 to 10^-6.)

This script replaces test_246 (P1-P4; its P5 asserted an unconditional TT-injectivity that does not hold) and the
P1/P4 parts of test_233 for the paper's verification bundle.
"""
import sys
import itertools
import numpy as np
import sympy as sp
from sympy import Rational as R

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


SYM = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def symmat(v):
    S = sp.zeros(3, 3)
    for x, (i, j) in zip(v, SYM):
        S[i, j] = S[j, i] = x
    return S


# ---------------------------------------------------------------- P1
print("P1  the branch-free variable P")
Kg = symmat(sp.symbols("q0:6", real=True))
ok1 = sp.expand(Kg.adjugate().adjugate() - Kg.det() * Kg) == sp.zeros(3, 3)
ok1 &= sp.expand((-Kg).adjugate().adjugate() - Kg.adjugate().adjugate()) == sp.zeros(3, 3)
kp = sp.symbols("k1:4", positive=True)
for signs in itertools.product((1, -1), repeat=3):
    Kd = sp.diag(*[s * k for s, k in zip(signs, kp)])
    M = Kd.adjugate()
    Kt = sp.sqrt(M.det()) * M.inv()
    P = M.adjugate()
    ok1 &= sp.simplify(P - sp.sqrt(M.det()) * Kt) == sp.zeros(3, 3)
    Pdef = all(sp.ask(sp.Q.positive(P[i, i])) for i in range(3))
    Ktdef = all(sp.ask(sp.Q.positive(Kt[i, i])) for i in range(3)) or all(sp.ask(sp.Q.negative(Kt[i, i])) for i in range(3))
    ok1 &= Pdef == Ktdef
check("adj adj K = (det K) K; even in K; P = sqrt(det M) K~; P > 0 iff K~ definite", ok1)

# ---------------------------------------------------------------- P2
print("P2  T = 2 (det M)^{3/2} F at a point, both branches")
X = sp.symbols("x0:3", real=True)
o = {x: 0 for x in X}


def trunc(e, deg):
    e = sp.expand(e)
    if e == 0:
        return sp.Integer(0)
    return sum((c * sp.prod([x**k for x, k in zip(X, m)]) for m, c in sp.Poly(e, *X).terms() if sum(m) <= deg), sp.Integer(0))


def tmat(Mx, deg):
    return Mx.applyfunc(lambda e: trunc(e, deg))


def geometry_jet(g):
    g = tmat(g, 3)
    g0 = g.subs(o)
    g0i = g0.inv()
    A = g - g0
    gi, term = g0i, g0i
    for _ in range(2):
        term = tmat(-g0i * A * term, 2)
        gi = gi + term
    gi = tmat(gi, 2)
    dg = [[[sp.diff(g[b, c], X[a]) for c in range(3)] for b in range(3)] for a in range(3)]
    Gam = [[[trunc(sum(gi[i, e] * (dg[c][e][b] + dg[b][e][c] - dg[e][b][c]) for e in range(3)) / 2, 2)
             for c in range(3)] for b in range(3)] for i in range(3)]
    Riem = lambda a, b, c, d: trunc(sp.diff(Gam[a][d][b], X[c]) - sp.diff(Gam[a][c][b], X[d])
                                    + sum(Gam[a][c][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][c][b] for e in range(3)), 1)
    Ric = sp.Matrix(3, 3, lambda b, d: sum(Riem(a, b, a, d) for a in range(3)))
    Rs = trunc(sum(gi[b, d] * Ric[b, d] for b in range(3) for d in range(3)), 1)
    M = tmat(-gi * tmat(Ric - Rs * g / 2, 1), 1)
    return M.subs(o), [M.diff(X[a]).subs(o) for a in range(3)], [[[Gam[i][a][e].subs(o) for e in range(3)] for a in range(3)] for i in range(3)]


def cov(T0, dT, G0, a):
    return sp.Matrix(3, 3, lambda i, j: dT[i, j] + sum(G0[i][a][e] * T0[e, j] - G0[e][a][j] * T0[i, e] for e in range(3)))


def metric_with_M(Mdiag, cubic):
    sec = {(1, 2): Mdiag[0], (0, 2): Mdiag[1], (0, 1): Mdiag[2]}
    Rt = {}
    for (i, j), kk in sec.items():
        for (p, q, s, u, sg) in ((i, j, i, j, 1), (j, i, j, i, 1), (i, j, j, i, -1), (j, i, i, j, -1)):
            Rt[(p, q, s, u)] = sg * kk
    Rf = lambda p, q, s, u: Rt.get((p, q, s, u), 0)
    return sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0)
                     - R(1, 3) * sum(Rf(i, k, j, l) * X[k] * X[l] for k in range(3) for l in range(3))) + cubic


cubic = sp.zeros(3, 3)
cubic[0, 1] = cubic[1, 0] = X[0] * X[1] * X[2] / 7 + X[2]**3 / 11
cubic[0, 0] = X[1]**3 / 5
cubic[2, 2] = X[0]**2 * X[1] / 9
cubic[1, 2] = cubic[2, 1] = X[0]**3 / 13
ok2, det2 = True, []
tt = sp.Symbol("tt")
for Mdiag in ((1, 2, 3), (2, -1, -3)):
    M0, M1, G0 = geometry_jet(metric_with_M(Mdiag, cubic))
    ok2 &= M0 == sp.diag(*Mdiag)
    d = M0.det()
    P0 = M0.adjugate()
    dP = [(M0 + tt * M1[a]).adjugate().diff(tt).subs(tt, 0) for a in range(3)]
    ddet = [(M0 + tt * M1[a]).det().diff(tt).subs(tt, 0) for a in range(3)]
    nP = [cov(P0, dP[a], G0, a) for a in range(3)]
    Kt0 = sp.sqrt(d) * M0.inv()
    nK = [cov(Kt0, (sp.sqrt((M0 + tt * M1[a]).det()) * (M0 + tt * M1[a]).inv()).diff(tt).subs(tt, 0), G0, a) for a in range(3)]
    same, Fnz = True, False
    for (a, b) in ((0, 1), (0, 2), (1, 2)):
        for c in range(3):
            T = 2 * d * (nP[a][c, b] - nP[b][c, a]) - (ddet[a] * P0[c, b] - ddet[b] * P0[c, a])
            Fv = nK[a][c, b] - nK[b][c, a]
            same &= sp.simplify(T - 2 * d**R(3, 2) * Fv) == 0
            Fnz |= sp.simplify(Fv) != 0
    ok2 &= same and Fnz
    det2.append(f"M(0) = diag{Mdiag}: equal {same}, F != 0 {Fnz}")
check("T = 2 (det M)^{3/2} F exactly, convex and indefinite branches", ok2, "; ".join(det2))

# ---------------------------------------------------------------- P3
print("P3  the symbol as k3 -> 0")


def sigma_matrix(K, xi):
    P = sp.eye(3) - xi * xi.T
    s1 = K.trace()
    z = sp.symbols("z0:6")
    Z = symmat(z)
    DA = K * Z + Z * K - s1 * Z - Z.trace() * K + (s1 * Z.trace() - (K * Z).trace()) * sp.eye(3)
    Amat = sp.Matrix([[sp.diff(DA[i, j], zz) for zz in z] for (i, j) in SYM])
    Ainv = Amat.inv()
    cols = []
    for w in range(6):
        E = sp.zeros(3, 3)
        i, j = SYM[w]
        E[i, j] = E[j, i] = 1
        Y = P * E * P
        s2 = -(Y.trace() * P - Y) / 2
        L = symmat(list(Ainv * sp.Matrix([s2[i, j] for (i, j) in SYM])))
        cols.append([xi[a] * L[b, c] - xi[b] * L[a, c] for (a, b) in ((0, 1), (0, 2), (1, 2)) for c in range(3)])
    return sp.Matrix(cols).T


def tt_basis(xi):
    xf = np.array([float(v) for v in xi])
    u = np.linalg.svd(np.eye(3) - np.outer(xf, xf))[0][:, :2]
    e1, e2 = u[:, 0], u[:, 1]
    H1 = (np.outer(e1, e1) - np.outer(e2, e2)) / np.sqrt(2)
    H2 = (np.outer(e1, e2) + np.outer(e2, e1)) / np.sqrt(2)
    vec = lambda H: np.array([H[0, 0], H[1, 1], H[2, 2], H[0, 1], H[0, 2], H[1, 2]])
    return np.array([vec(H1), vec(H2)]).T


PERP = [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([R(3, 5), R(4, 5), 0])]
OBLQ = [sp.Matrix([0, 0, 1]), sp.Matrix([R(2, 3), R(1, 3), R(2, 3)]), sp.Matrix([R(12, 13), 0, R(5, 13)])]
settles = lambda v: all(abs(v[i + 1] / v[i] - 1) < 1e-2 for i in range(2, 5)) and v[-1] > 1e-3
ok3, rows = True, []
for kind, group in (("perp", PERP), ("oblique", OBLQ)):
    for xi in group:
        svmax, svmin = [], []
        for e in range(1, 7):
            k3 = R(1, 10**e)
            S = sigma_matrix(sp.diag(1, 2, k3), xi)
            ok3 &= S.rank() == 2
            sv = np.linalg.svd(np.array(S.evalf(30).tolist(), dtype=float) @ tt_basis(xi), compute_uv=False)
            svmax.append(sv.max() * float(k3))
            svmin.append(sv.min() * (1.0 if kind == "perp" else float(k3)))
        ok3 &= settles(svmax) and settles(svmin)
        rows.append(f"{kind} {list(xi)}: sv_max k3 -> {svmax[-1]:.5f}, sv_min{'' if kind == 'perp' else ' k3'} -> {svmin[-1]:.5f}")
check("P3' rank 2; sv_max ~ 1/k3 always; sv_min bounded iff xi is orthogonal to e_3, else ~ 1/k3", ok3, "; ".join(rows))

print()
print(f"test_341: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
