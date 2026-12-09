#!/usr/bin/env python3
"""
test_289 -- WHY THE c = 1 STRING AND THE LEAF SHARE -1/240

Write-up: KS_extensions_writeup_oct26.md, D4, E4, E5.

PRE-REGISTERED:
  P1 [E4] sum_n n e^-nt = 1/(4 sinh^2(t/2)) = 1/t^2 - 1/12 + t^2/240 - ...; its t^2 coefficient is
          (1/2) sum n^3 regularised, zeta(-3)/2 = 1/240, the leaf's conformal Casimir coefficient.
  P2 [E4] in the standard genus expansion sum_g B_2g/(2g(2g-2)) mu^(2-2g), -1/240 = B_4/8 sits at
          g = 2, multiplying mu^-2; genus 1 is the logarithmic term.
  P3 [E4] in the integral normalisation -(1/2) int dt/t e^-mu t /(4 sinh^2(t/2)), the mu^-2 term
          is -1/(480 mu^2): the coefficient's size depends on normalisation, its zeta(-3) origin
          does not.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


t, mu = sp.symbols('t mu', positive=True)
n = sp.Symbol('n', integer=True, positive=True)
closed = sp.exp(-t) / (1 - sp.exp(-t)) ** 2      # the derivative of the geometric series
num = sum(k * sp.exp(-k * sp.Rational(7, 10)) for k in range(1, 400))
d1 = sp.simplify((closed - 1 / (4 * sp.sinh(t / 2) ** 2)).rewrite(sp.exp))
check("P1 [E4] sum n e^-nt = e^-t/(1 - e^-t)^2 = 1/(4 sinh^2(t/2))",
      d1 == 0 and abs(float(num) - float(closed.subs(t, sp.Rational(7, 10)))) < 1e-12, f"{d1}")
ser = sp.series(1 / (4 * sp.sinh(t / 2) ** 2), t, 0, 4).removeO()
c2 = ser.coeff(t, 2)
check("P1 [E4] t^2 coefficient = 1/240 = zeta(-3)/2, the leaf's conformal Casimir coefficient",
      c2 == sp.Rational(1, 240) and sp.zeta(-3) / 2 == c2 and ser.coeff(t, 0) == sp.Rational(-1, 12), f"{ser}")

g = sp.Integer(2)
check("P2 [E4] B_4/(2g(2g-2)) at g = 2 is -1/240, multiplying mu^(2-2g) = mu^-2",
      sp.bernoulli(4) / (2 * g * (2 * g - 2)) == sp.Rational(-1, 240) and (2 - 2 * g) == -2)

term = -sp.Rational(1, 2) * sp.integrate(t ** 2 / 240 * sp.exp(-mu * t) / t, (t, 0, sp.oo))
check("P3 [E4] integral normalisation: the mu^-2 term is -1/(480 mu^2)", sp.simplify(term + 1 / (480 * mu ** 2)) == 0)

print(f"\ntest_289: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
