#!/usr/bin/env python3
"""
test_282 -- ON THE DEGENERATE BRANCH, GAUSS LEAVES TWO FUNCTIONS FREE

Write-up: KS_extensions_writeup_oct26.md, A2 (open problem 6, TODO 1.5).

THE QUESTION. Open problem 6: are the Sbrana-Cartan classes visible to the operator F on
det M = 0, and in what sense? The pointwise half of the answer: on the rank-2 branch, M = adj K
fixes only the determinant of K's 2x2 block on v-perp, so Gauss no longer determines K, and
F's input cannot tell the classes apart.

PRE-REGISTERED:
  P1 [E4] K = R(phi) diag(k1, mu/k1, 0) R(phi)^T, any k1 and any rotation angle phi in v-perp:
          adj K = mu e3 e3^T, independent of k1 and phi.
  P2 [E4] the map (k1, phi) -> the 2x2 block has rank 2 at a generic point: two functions are
          free, where on det M > 0 Gauss leaves none.
  P3 [E4] on the branch det M = 0 and adj M = 0, so K~ = adj M / sqrt(det M) is 0/0; on
          det M > 0, sqrt(det M) M^-1 recovers K (positive principal curvatures).
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


k1, mu, phi = sp.symbols('k1 mu phi', positive=True)
R = sp.Matrix([[sp.cos(phi), -sp.sin(phi), 0], [sp.sin(phi), sp.cos(phi), 0], [0, 0, 1]])
K = R * sp.diag(k1, mu / k1, 0) * R.T
M = sp.simplify(K.adjugate())
check("P1 [E4] adj K = mu e3 e3^T for every k1 and phi", sp.simplify(M - sp.diag(0, 0, mu)) == sp.zeros(3, 3))

block = [K[0, 0], K[0, 1], K[1, 1]]
Jac = sp.Matrix([[sp.diff(b, v) for v in (k1, phi)] for b in block])
r = Jac.subs({k1: 2, mu: 3, phi: sp.Rational(1, 3)}).rank()
detblock = sp.simplify(K[0, 0] * K[1, 1] - K[0, 1] ** 2)
check("P2 [E4] the block keeps two free functions (Jacobian rank 2) with its determinant fixed at mu",
      r == 2 and sp.simplify(detblock - mu) == 0, f"rank {r}")

check("P3 [E4] on the branch det M = 0 and adj M = 0: K~ is 0/0", M.det() == 0 and M.adjugate() == sp.zeros(3, 3))
a, b, c = sp.symbols('a b c', positive=True)
Mp = sp.diag(a, b, c).adjugate()
check("P3 [E4] on det M > 0, sqrt(det M) M^-1 = K", sp.simplify(sp.sqrt(Mp.det()) * Mp.inv() - sp.diag(a, b, c)) == sp.zeros(3, 3))

print(f"\ntest_282: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
