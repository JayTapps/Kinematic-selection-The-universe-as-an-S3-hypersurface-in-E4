#!/usr/bin/env python3
"""
test_287 -- WHAT THE STACK CARRIES OF THE ZETA FUNCTION

Write-up: KS_extensions_writeup_oct26.md, D1, D2, D4, D5.

PRE-REGISTERED:
  P1 [E4] OS reflection is inversion a -> l^2/a. Acting unitarily on the half-density,
          (U phi)(a) = (l/a) phi(l^2/a), it preserves int |phi|^2 da and sends the Mellin
          transform to M[U phi](s) = l^(2s-1) M[phi](1 - s): the reflection s <-> 1 - s, fixed
          line Re s = 1/2. Checked with phi = a e^-a, M[phi](s) = Gamma(s+1).
  P2 [E4] the conformally coupled field on S^3(a) (frequencies n/a, degeneracy n^2) has spectral
          zeta a^(2s) zeta(2s - 2): Riemann's zeta is in the leaf's own spectrum.
  P3 [E4] ignition steps ln n with weight n^-w sum to zeta(w) = prod_p (1 - p^-w)^-1 by unique
          factorisation, and -zeta'/zeta = sum Lambda(n) n^-w gives the von Mangoldt weights
          with no separate annihilation argument. Checked at w = 2 and 3.
  P4 [E4] canon's wall sits on the curvature-shifted spectrum, Lambda a_n = sqrt(n^2 - 1): its
          steps differ from ln n by (1/2) ln(1 - 1/n^2), about -1/(2n^2), so the prime structure
          is exact for the conformal spectrum and only approximate for the wall's.
"""
import sys
import mpmath as mp
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


mp.mp.dps = 30
ell = mp.mpf('1.7')
phi = lambda a: a * mp.e ** (-a)
Uphi = lambda a: (ell / a) * phi(ell ** 2 / a)
n1 = mp.quad(lambda a: abs(phi(a)) ** 2, [0, 1, mp.inf])
n2 = mp.quad(lambda a: abs(Uphi(a)) ** 2, [0, 1, mp.inf])
check("P1 [E4] the inversion is unitary on L^2(da)", abs(n1 - n2) < 1e-20, mp.nstr(n1, 15))
for s in (mp.mpc(0.3, 2.0), mp.mpc(0.5, 7.0)):
    lhs = mp.quad(lambda a: a ** (s - 1) * Uphi(a), [0, 1, mp.inf])
    rhs = ell ** (2 * s - 1) * mp.gamma((1 - s) + 1)
    check(f"P1 [E4] M[U phi]({mp.nstr(s, 3)}) = l^(2s-1) M[phi](1-s)", abs(lhs - rhs) < 1e-15)

for s in (3, 2.5, mp.mpc(2, 1)):
    spec = mp.nsum(lambda n: n ** 2 * n ** (-2 * s), [1, mp.inf], method='euler-maclaurin')
    check(f"P2 [E4] spectral zeta of the conformal leaf at s = {s}: sum n^2 n^-2s = zeta(2s-2)",
          abs(spec - mp.zeta(2 * s - 2)) < 1e-12, mp.nstr(abs(spec - mp.zeta(2 * s - 2)), 3))

primes = list(sp.primerange(2, 200000))
for w in (2, 3):
    euler = mp.mpf(1)
    for p in primes:
        euler *= 1 / (1 - mp.mpf(p) ** (-w))
    tol = 1e-5 if w == 2 else 1e-9   # truncation at primes < 2e5: the tail is ~ 1/(N ln N) at w = 2
    check(f"P3 [E4] w = {w}: the step sum zeta(w) equals the prime product (primes < 2e5)",
          abs(euler - mp.zeta(w)) < tol, mp.nstr(abs(euler - mp.zeta(w)), 3))
    vm = mp.nsum(lambda n: mp.mangoldt(int(n)) * n ** (-w), [1, mp.inf]) if False else \
        sum(mp.mangoldt(n) * mp.mpf(n) ** (-w) for n in range(1, 200001))
    check(f"P3 [E4] w = {w}: -zeta'/zeta = sum Lambda(n) n^-w", abs(vm + mp.zeta(w, derivative=1) / mp.zeta(w)) < (1e-4 if w == 2 else 1e-8),
          mp.nstr(vm, 12))

worst = max(abs(mp.log(mp.sqrt(n * n - 1)) - mp.log(n) - mp.log(1 - mp.mpf(1) / n ** 2) / 2) for n in range(2, 50))
dev10 = mp.log(mp.sqrt(99)) - mp.log(10)
check("P4 [E4] the wall's steps differ from ln n by (1/2) ln(1 - 1/n^2), about -1/(2n^2)",
      worst < 1e-25 and abs(dev10 + mp.mpf(1) / 200) < 1e-4, f"at n = 10: {mp.nstr(dev10, 8)}")

print(f"\ntest_287: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
