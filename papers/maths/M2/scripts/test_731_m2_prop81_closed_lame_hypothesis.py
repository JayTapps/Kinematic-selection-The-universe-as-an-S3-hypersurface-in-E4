#!/usr/bin/env python3
"""test_731 -- M2 Proposition 8.1 item 1: what holds pointwise, what needs the closed-Lame hypothesis.

Pre-registered checks (exact SymPy):

  P1  Lagrange's identity sum_i 1/p'(lambda_i) = 0 for n = 3..6 distinct symbolic eigenvalues, so the Lame weights
      h_i = |p'(lambda_i)|^{-1/2} satisfy sum_i (-1)^{n-i} h_i^2 = 0.
  P2  For lambda_1 < ... < lambda_n, p'(lambda_i) has the sign (-1)^{n-i} (exact rational samples, n = 3..7), so
      P(L) = p'(L) has signature (ceil(n/2), floor(n/2)).
  P3  P(L) = sum_i p'(lambda_i) theta^i (x) theta^i = sum_i (-1)^{n-i} eta^i (x) eta^i with eta^i = H_i theta^i,
      H_i^2 = |p'(lambda_i)| (diagonal check, n = 3..6).
  P4  The counterexample: on R^3, L = D^2(x^3/6 + z^2/2) = diag(x, 0, 1) is Codazzi (a flat Hessian) with distinct
      eigenvalues for x < 0, and P(L) = x(x - 1) dx^2 + x dy^2 + (1 - x) dz^2 has a non-zero curvature component.
  P5  For that L the closed-Lame hypothesis fails: d(eta^2) != 0 for eta^2 = sqrt(-x) dy (while eta^1 is closed).
  C1  Control: a diagonal metric with constant coefficients (the closed-Lame case, eta^i = du_i) is flat.

Run under python3 -I; exits 0 iff every check passes.
"""
import sys
from fractions import Fraction
import random
import sympy as sp

fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)


def pprime(lams, i):
    out = 1
    for j, l in enumerate(lams):
        if j != i:
            out *= lams[i] - l
    return out


# P1
ok = True
for n in range(3, 7):
    lam = sp.symbols(f"l0:{n}")
    if sp.simplify(sum(1 / pprime(lam, i) for i in range(n))) != 0:
        ok = False
check("P1 Lagrange: sum_i 1/p'(lambda_i) = 0, n = 3..6", ok)

# P2
random.seed(731)
ok = True
for n in range(3, 8):
    for _ in range(20):
        lams = sorted(Fraction(random.randint(-50, 50), random.randint(1, 7)) for _ in range(n))
        if len(set(lams)) < n:
            continue
        for i in range(n):
            if (pprime(lams, i) > 0) != ((n - 1 - i) % 2 == 0):  # 0-based i: sign (-1)^{n-1-i}
                ok = False
check("P2 sign p'(lambda_i) = (-1)^{n-i} for ordered distinct eigenvalues, n = 3..7", ok)

# P3
ok = True
for n in range(3, 7):
    sample = list(range(1, n + 1))  # ordered: |p'| = (-1)^{n-1-i} p' at 0-based i
    for i in range(n):
        H2 = abs(pprime(sample, i))
        if pprime(sample, i) != (-1) ** (n - 1 - i) * H2:
            ok = False
check("P3 P(L) = sum (-1)^{n-i} eta^i (x) eta^i, H_i^2 = |p'(lambda_i)| (n = 3..6)", ok)

# P4: curvature of P = A(x) dx^2 + B(x) dy^2 + C(x) dz^2
x, y, z = sp.symbols("x y z", real=True)
X = [x, y, z]
g = sp.diag(x * (x - 1), x, 1 - x)
ginv = g.inv()


def christoffel(g, ginv):
    G = [[[0] * 3 for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            for c in range(3):
                G[a][b][c] = sp.simplify(sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(3)) / 2)
    return G


def riemann(G):
    R = {}
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    R[(a, b, c, d)] = sp.simplify(sp.diff(G[a][b][d], X[c]) - sp.diff(G[a][b][c], X[d])
                                                  + sum(G[a][c][e] * G[e][b][d] - G[a][d][e] * G[e][b][c] for e in range(3)))
    return R


R = riemann(christoffel(g, ginv))
Ryzyz = sp.simplify(R[(1, 2, 1, 2)])
F = x ** 3 / 6 + z ** 2 / 2
L = sp.hessian(F, X)
codazzi = all(sp.simplify(sp.diff(L[i, j], X[k]) - sp.diff(L[i, k], X[j])) == 0 for i in range(3) for j in range(3) for k in range(3))
p = sp.Symbol("t")
charp = sp.expand((p - x) * p * (p - 1))
Pdiag = [sp.expand(sp.diff(charp, p).subs(p, ev)) for ev in (x, 0, 1)]
check("P4 counterexample: L = diag(x,0,1) Codazzi, P(L) = x(x-1)dx^2 + x dy^2 + (1-x)dz^2 curved",
      codazzi and L == sp.diag(x, 0, 1) and Pdiag == [sp.expand(x * (x - 1)), x, 1 - x] and Ryzyz != 0,
      f"R^y_zyz = {Ryzyz}")

# P5
eta1 = sp.sqrt(x * (x - 1))  # coefficient of dx: depends on x only, closed
eta2 = sp.sqrt(-x)            # coefficient of dy: d(eta2 dy) = d_x eta2 dx ^ dy
check("P5 the closed-Lame hypothesis fails for it: d(sqrt(-x) dy) != 0, d(H_1 dx) = 0",
      sp.diff(eta2, x) != 0 and sp.diff(eta1, y) == 0 and sp.diff(eta1, z) == 0)

# C1
g0 = sp.diag(1, -1, 1)
R0 = riemann(christoffel(g0, g0.inv()))
check("C1 [control] constant coefficients (eta^i = du_i): flat", all(v == 0 for v in R0.values()))

print(f"Summary: {6 - len(fails)}/6 checks passed.")
sys.exit(1 if fails else 0)
