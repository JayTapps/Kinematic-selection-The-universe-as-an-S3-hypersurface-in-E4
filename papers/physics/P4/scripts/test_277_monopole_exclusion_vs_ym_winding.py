#!/usr/bin/env python3
"""
test_277 -- WHAT THE LEAF'S TOPOLOGY ADMITS, CORRECTED (intake test_277, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, B4.

Corrected version of the intake's test_277. The intake's P2 failed only because sympy could not
simplify (1-cos)/sin = tan(theta/2); the norm formula is right. Its reading ("violating the causal
ceiling") is dropped: the gauge potential is not the leaf's slip, and |A| depends on the gauge.
The monopole exclusion rests on H^2(S^3) = 0, a theorem not tested here. The intake's P3 asserted
a hard-coded -12; here the winding of U^{-1}dU is computed.

PRE-REGISTERED:
  P1 [E4] div(curl A) = 0 identically for any C^2 1-form on the leaf.
  P2 [E4] the Dirac patch A = g(1 - cos theta) d phi has |A|^2 = g^2 tan^2(theta/2)/(a^2 sin^2 chi),
          singular at theta = pi; the other patch g(-1 - cos theta) d phi has
          g^2 cot^2(theta/2)/(...), finite there; the two differ by 2g d phi, a closed form:
          the string is a choice of gauge.
  P3 [E4] U = x0 + i x.sigma on the unit S^3 = SU(2): int Tr((U^{-1}dU)^3) = +-24 pi^2, so
          CS(U^{-1}dU) = -(1/24 pi^2) int Tr(A^3) = +-1, an integer winding with F = 0.
"""
import sys
import itertools
import sympy as sp
from sympy.combinatorics import Permutation

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
x, y, z = sp.symbols('x y z', real=True)
Ax, Ay, Az = [sp.Function(n)(x, y, z) for n in ('Ax', 'Ay', 'Az')]
divcurl = sp.diff(sp.diff(Az, y) - sp.diff(Ay, z), x) + sp.diff(sp.diff(Ax, z) - sp.diff(Az, x), y) \
    + sp.diff(sp.diff(Ay, x) - sp.diff(Ax, y), z)
check("P1 [E4] div(curl A) = 0 identically", sp.simplify(divcurl) == 0)

# ---------------------------------------------------------------- P2
t = sp.Symbol('t', positive=True)            # theta = 2t
north = (1 - sp.cos(2 * t)) ** 2 / sp.sin(2 * t) ** 2
south = (1 + sp.cos(2 * t)) ** 2 / sp.sin(2 * t) ** 2
check("P2 [E4] north patch: (1 - cos)^2/sin^2 = tan^2(theta/2), singular at theta = pi",
      sp.simplify(sp.trigsimp(north - sp.tan(t) ** 2)) == 0)
check("P2 [E4] south patch: (1 + cos)^2/sin^2 = cot^2(theta/2), zero at theta = pi",
      sp.simplify(sp.trigsimp(south - sp.cot(t) ** 2)) == 0 and sp.limit(south, t, sp.pi / 2) == 0)
check("P2 [E4] the patches differ by 2g d phi, which is closed: the string is gauge",
      sp.simplify(1 - sp.cos(2 * t) - (-1 - sp.cos(2 * t)) - 2) == 0)

# ---------------------------------------------------------------- P3
chi, th, ph = sp.symbols('chi theta phi', real=True)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])
x0 = sp.cos(chi)
xs = [sp.sin(chi) * sp.cos(th), sp.sin(chi) * sp.sin(th) * sp.cos(ph), sp.sin(chi) * sp.sin(th) * sp.sin(ph)]
U = x0 * sp.eye(2) + sp.I * (xs[0] * s1 + xs[1] * s2 + xs[2] * s3)
Uinv = x0 * sp.eye(2) - sp.I * (xs[0] * s1 + xs[1] * s2 + xs[2] * s3)
w = [Uinv * U.diff(q) for q in (chi, th, ph)]
D = 0
for perm in itertools.permutations(range(3)):
    D += Permutation(list(perm)).signature() * (w[perm[0]] * w[perm[1]] * w[perm[2]]).trace()
D = sp.simplify(sp.expand(D))
total = sp.integrate(D, (chi, 0, sp.pi), (th, 0, sp.pi), (ph, 0, 2 * sp.pi))
CS = sp.simplify(-total / (24 * sp.pi ** 2))
check("P3 [E4] int Tr((U^-1 dU)^3) = +-24 pi^2, so CS(U^-1 dU) = +-1", abs(CS) == 1, f"density {D}, CS = {CS}")

print(f"\ntest_277: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
