#!/usr/bin/env python3
"""
test_279 -- THE CUBIC CURVATURE BOUND AND THE RANK-ONE EINSTEIN TENSOR, CORRECTED
(intake test_279, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, A1, A2.

Corrected version of the intake's test_279. Its P2 failed because it did not impose |v| = 1, so
the acceleration was not orthogonal to v; with the constraint the split is exact. The bound's
global step (Chern-Lashof) is checked numerically on convex and non-convex leaves in test_281.

PRE-REGISTERED:
  P1 [E4] with M = adj K: |K~|^2 = det M tr(M^-2) = sum k_i^2; pointwise |A|^3 >= 3 sqrt3 |k1 k2 k3|
          (AM-GM), equality at umbilic points.
  P2 [E4] rank K = 2 iff rank M = 1: adj diag(k1, k2, 0) = diag(0, 0, k1 k2), adj M = 0, and the
          nonzero eigenvector of M spans ker K.
  P3 [E4] if -G = mu v v with |v| = 1 (at a point, in normal coordinates, v = e3, d_a v_3 = 0),
          div(mu v v) = 0 splits into div(mu v) = 0 along v and mu a = 0 across it.
"""
import sys
import random
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
k1, k2, k3 = sp.symbols('k1 k2 k3', nonzero=True)
K = sp.diag(k1, k2, k3)
M = K.adjugate()
check("P1 [E4] |K~|^2 = det M tr(M^-2) = k1^2 + k2^2 + k3^2",
      sp.simplify(M.det() * (M.inv() ** 2).trace() - (k1 ** 2 + k2 ** 2 + k3 ** 2)) == 0)
random.seed(273)
worst = min(((a * a + b * b + c * c) ** 1.5 - 3 * 3 ** 0.5 * abs(a * b * c))
            for a, b, c in ((random.uniform(-3, 3), random.uniform(-3, 3), random.uniform(-3, 3)) for _ in range(20000)))
eq = (3 * 1.7 ** 2) ** 1.5 - 3 * 3 ** 0.5 * 1.7 ** 3
check("P1 [E4] |A|^3 >= 3 sqrt3 |k1 k2 k3| on 20000 random points; equality when umbilic",
      worst >= -1e-12 and abs(eq) < 1e-12, f"min excess {worst:.3e}")

# ---------------------------------------------------------------- P2
K2 = sp.diag(k1, k2, 0)
M2 = K2.adjugate()
check("P2 [E4] adj diag(k1, k2, 0) = diag(0, 0, k1 k2): rank one", M2 == sp.diag(0, 0, k1 * k2) and M2.rank() == 1)
check("P2 [E4] adj M = 0 on the branch (P vanishes)", M2.adjugate() == sp.zeros(3, 3))
check("P2 [E4] M's nonzero eigenvector spans ker K (the ruling)",
      K2 * sp.Matrix([0, 0, 1]) == sp.zeros(3, 1) and M2 * sp.Matrix([0, 0, 1]) == k1 * k2 * sp.Matrix([0, 0, 1]))

# ---------------------------------------------------------------- P3
mu = sp.Symbol('mu', nonzero=True)
dmu = sp.symbols('dmu1:4')
dv = sp.Matrix(3, 3, lambda a, b: sp.Symbol(f'dv_{a}{b}'))   # dv[a,b] = d_a v_b at the point
dv[:, 2] = sp.zeros(3, 1)                                      # |v| = 1 with v = e3: d_a v_3 = 0
v = [0, 0, 1]
E = [sum(dmu[a] * v[a] * v[b] + mu * dv[a, a] * v[b] + mu * v[a] * dv[a, b] for a in range(3)) for b in range(3)]
divmuv = sum(dmu[a] * v[a] + mu * dv[a, a] for a in range(3))
acc = [sum(v[a] * dv[a, b] for a in range(3)) for b in range(3)]
check("P3 [E4] along v: the Bianchi component is exactly div(mu v)", sp.simplify(E[2] - divmuv) == 0)
check("P3 [E4] across v: the components are mu times the acceleration of the ruling",
      all(sp.simplify(E[b] - mu * acc[b]) == 0 for b in (0, 1)))

print(f"\ntest_279: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
