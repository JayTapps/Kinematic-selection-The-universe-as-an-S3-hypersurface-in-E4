#!/usr/bin/env python3
"""
test_274 -- GAUGE GAP, INSTANTON NUMBER, CEILING-FLAMM AND THE STACK FACTORISATION,
CORRECTED (intake test_274, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, B2, B3, C2, E2.

Corrected version of the intake's test_274. The intake script solved for R^2 and took sympy's
trivial root R^2 = 0; here the positive root is taken. The Ceiling-Flamm identity is now checked
with canon's own formulas (sigma = Lambda^4/16pi^2, G = 6pi/Lambda^2), so no choice of units is
needed. The c = 1 comparison moved to test_289.

PRE-REGISTERED:
  P1 [E4] on S^3(a), transverse 1-forms: rough eigenvalue ((n+1)^2 - 2)/a^2 plus Ric = 2/a^2
          gives the Hodge eigenvalue (n+1)^2/a^2; the lowest (n = 1) is 4/a^2, so [OS] the gap
          is 2/a, above sqrt(3)/a. The BPST density (6/pi^2) rho^4/(r^2+rho^2)^4 integrates over
          E^4 to exactly 1: one Chern-Simons step between leaves.
  P2 [E4/OS] with sigma = Lambda^4/16pi^2 and G = 6pi/Lambda^2, a ball at the ceiling density
          reaches R = 2GM(R) at exactly R = 1/Lambda, and the tension's Hubble rate is exactly
          Lambda; sigma = 9/4 when Lambda^2 = 6pi (G = 1).
  P3 [E4] for F(r) Y_l on the concentric stack, r = e^u: r^4 Delta^2 F =
          (-d_u^2 + l^2)(-d_u^2 + (l+2)^2) f exactly, with no conjugation.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
n = sp.Symbol('n', positive=True, integer=True)
check("P1 [E4] Weitzenbock: ((n+1)^2 - 2) + 2 = (n+1)^2 for transverse 1-forms on S^3",
      sp.expand(((n + 1) ** 2 - 2) + 2 - (n + 1) ** 2) == 0)
check("P1 [OS] lowest transverse frequency sqrt(4)/a = 2/a > sqrt(3)/a",
      sp.sqrt(((1 + 1) ** 2)) == 2 and 2 > sp.sqrt(3))
r, rho = sp.symbols('r rho', positive=True)
Q = sp.integrate(6 / sp.pi ** 2 * rho ** 4 / (r ** 2 + rho ** 2) ** 4 * 2 * sp.pi ** 2 * r ** 3, (r, 0, sp.oo))
check("P1 [E4] BPST instanton number over E^4 is exactly 1", sp.simplify(Q - 1) == 0, f"{Q}")

# ---------------------------------------------------------------- P2
Lam, R = sp.symbols('Lambda R', positive=True)
sigma = Lam ** 4 / (16 * sp.pi ** 2)
G = 6 * sp.pi / Lam ** 2
roots = [x for x in sp.solve(sp.Eq(R, 2 * G * sp.Rational(4, 3) * sp.pi * R ** 3 * sigma), R) if x.is_positive]
check("P2 [E4/OS] ceiling-density ball reaches R = 2GM at exactly R = 1/Lambda",
      len(roots) == 1 and sp.simplify(roots[0] - 1 / Lam) == 0, f"{roots}")
check("P2 [OS] the tension's Hubble rate: 8 pi G sigma/3 = Lambda^2",
      sp.simplify(8 * sp.pi * G * sigma / 3 - Lam ** 2) == 0)
check("P2 sigma = 9/4 at Lambda^2 = 6 pi (G = 1)",
      sp.simplify(sigma.subs(Lam, sp.sqrt(6 * sp.pi)) - sp.Rational(9, 4)) == 0 and G.subs(Lam, sp.sqrt(6 * sp.pi)) == 1)

# ---------------------------------------------------------------- P3
u = sp.Symbol('u', real=True)
l = sp.Symbol('l', positive=True)
f = sp.Function('f')
L = l * (l + 2)
F = f(sp.log(r))


def lap(Fr):
    return sp.diff(Fr, r, 2) + 3 * sp.diff(Fr, r) / r - L * Fr / r ** 2


lhs = (r ** 4 * lap(lap(F))).subs(r, sp.exp(u))
lhs = sp.simplify(lhs.doit())
g = f(u)
rhs = (lambda h: -sp.diff(h, u, 2) + l ** 2 * h)(-sp.diff(g, u, 2) + (l + 2) ** 2 * g)
check("P3 [E4] r^4 Delta^2 = (-d_u^2 + l^2)(-d_u^2 + (l+2)^2) on each harmonic",
      sp.simplify(sp.expand(lhs - rhs)) == 0)

print(f"\ntest_274: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
