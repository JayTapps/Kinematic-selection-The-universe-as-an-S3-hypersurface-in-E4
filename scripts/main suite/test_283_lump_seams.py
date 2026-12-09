#!/usr/bin/env python3
"""
test_283 -- EVERY LUMP HAS A SEAM: THE DEGENERATE BRANCH IS GENERIC

Write-up: KS_extensions_writeup_oct26.md, A6.

THE QUESTION. On a spherical leaf M = diag(Q, P, P) with, read statically,
P = 4 pi G (rho - rho_bar(<r)/3) (Remark 28.4). Where does P change sign for real profiles?

PRE-REGISTERED:
  P1 [E4] Plummer, rho = rho0 (1 + r^2)^(-5/2): rho_bar = rho0 (1 + r^2)^(-3/2), and the seam
          is at r = sqrt(2) exactly.
  P2 [E4] Gaussian, rho0 exp(-r^2/w^2): the seam is at r*/w = 1.51122 (test_278 P3).
  P3 [E4] uniform ball: P = (8 pi/3) G rho0 > 0 inside, -(4 pi/3) G rho0 R^3/r^3 < 0 outside:
          the seam sits on the surface.
  P4 [E4] Kottler: P = 1/a^2 - M/R^3 vanishes at R*^3 = M a^2, which lies on the leaf iff
          27 M^2 <= a^2 (canon, Remark 28.4, TODO 1.9).
"""
import sys
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


r, s, R, M, a, G, rho0 = sp.symbols('r s R M a G rho0', positive=True)

rho = (1 + r ** 2) ** sp.Rational(-5, 2)
mass = sp.integrate(s ** 2 * (1 + s ** 2) ** sp.Rational(-5, 2), (s, 0, r))
rhobar = sp.simplify(3 * mass / r ** 3)
seam = sp.solve(sp.Eq(rho, rhobar / 3), r)
check("P1 [E4] Plummer: rho_bar = (1 + r^2)^(-3/2), seam at r = sqrt(2)",
      sp.simplify(rhobar - (1 + r ** 2) ** sp.Rational(-3, 2)) == 0 and seam == [sp.sqrt(2)], f"{seam}")

mp.mp.dps = 25
root = mp.findroot(lambda q: q ** 3 * mp.e ** (-q ** 2) + q / 2 * mp.e ** (-q ** 2) - mp.sqrt(mp.pi) / 4 * mp.erf(q), 1.5)
check("P2 [E4] Gaussian seam at r*/w = 1.51122", abs(root - mp.mpf('1.51121855632765657')) < 1e-15, mp.nstr(root, 12))

P_in = 4 * sp.pi * G * (rho0 - rho0 / 3)
P_out = 4 * sp.pi * G * (0 - (rho0 * R ** 3 / r ** 3) / 3)
check("P3 [E4] uniform ball: P > 0 inside, < 0 outside", sp.simplify(P_in - sp.Rational(8, 3) * sp.pi * G * rho0) == 0
      and sp.simplify(P_out + sp.Rational(4, 3) * sp.pi * G * rho0 * R ** 3 / r ** 3) == 0)

Rs = sp.solve(sp.Eq(1 / a ** 2 - M / R ** 3, 0), R)
onleaf = sp.simplify((1 - 2 * M / R - R ** 2 / a ** 2).subs(R, (M * a ** 2) ** sp.Rational(1, 3)))
check("P4 [E4] Kottler seam at R*^3 = M a^2", len(Rs) == 1 and sp.simplify(Rs[0] ** 3 - M * a ** 2) == 0)
check("P4 [E4] R'^2 >= 0 at the seam iff 27 M^2 <= a^2",
      sp.simplify(onleaf - (1 - 3 * (M * a ** 2) ** sp.Rational(2, 3) / a ** 2)) == 0
      and sp.simplify(onleaf.subs(a, sp.sqrt(27) * M)) == 0)

print(f"\ntest_283: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
