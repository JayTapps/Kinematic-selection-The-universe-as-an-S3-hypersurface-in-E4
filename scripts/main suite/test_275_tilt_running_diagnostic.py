#!/usr/bin/env python3
"""
test_275 -- WHAT THE RUNNING SAYS ABOUT THE TILT'S MECHANISM, CORRECTED
(intake test_275_paneitz_logarithmic_drift_running, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, H1-H3.

Corrected version of the intake's test_275. The intake asserted alpha_s = -eps^2 for
P = 1/(1 + eps ln(k/k0)); its running is +eps^2. The sign is kept open as a prediction (the
spectrum is not changed to make a check pass). The log integral is compared after expanding the
logarithm (the intake's structural == failed). eps is not derived here: the 31/240 term's share
on CMB birth leaves is ~0.9/lambda (test_269, test_270).

PRE-REGISTERED:
  P1 [M] a crossover spectrum P = 1/(1 + c k^2) runs at alpha_s = 2(n_s-1)(1 + (n_s-1)/2):
         -0.068775 at Planck's tilt -0.035 (test_268) and -0.051324 at ACT's -0.026
         (arXiv:2503.14452); both more than 5 sigma below Planck's -0.0045 +- 0.0067.
  P2 [M] a log drift: P = 1/(1 + eps L) gives n_s - 1 = -eps, alpha_s = +eps^2;
         P = 1 - eps L gives -eps^2 (L = ln k/k0). Both signs sit inside Planck's 1 sigma
         for eps = 0.026 and 0.035.
  P3 [E4] int_{a_min}^{a} 31/(240 a') da' = (31/240) ln(a/a_min): linear in sigma = ln a.
  P4 [M] the diagnostic: running/tilt is about 2 for a crossover and |n_s - 1| (about 0.03)
         for a log drift, so a measured running says which mechanism made the tilt.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


planck_c, planck_s = -0.0045, 0.0067

# ---------------------------------------------------------------- P1
x = sp.Symbol('x', positive=True)          # x = c k^2
ns_c = -2 * x / (1 + x)
al_c = -4 * x / (1 + x) ** 2
check("P1 [M] crossover: alpha_s = 2(n_s-1)(1 + (n_s-1)/2) identically",
      sp.simplify(al_c - 2 * ns_c * (1 + ns_c / 2)) == 0)
for tilt, expect in ((-0.035, -0.068775), (-0.026, -0.051324)):
    xv = sp.solve(sp.Eq(ns_c, tilt), x)[0]
    av = float(al_c.subs(x, xv))
    check(f"P1 [M] crossover at tilt {tilt}: running {av:.6f}, more than 5 sigma below Planck",
          abs(av - expect) < 1e-6 and av < planck_c - 5 * planck_s)

# ---------------------------------------------------------------- P2
eps, Lg = sp.symbols('eps L', real=True)
for label, P, sign in (("1/(1 + eps L)", 1 / (1 + eps * Lg), +1), ("1 - eps L", 1 - eps * Lg, -1)):
    ns = sp.diff(sp.log(P), Lg).subs(Lg, 0)
    al = sp.diff(sp.log(P), Lg, 2).subs(Lg, 0)
    check(f"P2 [M] P = {label}: n_s - 1 = -eps, alpha_s = {'+' if sign > 0 else '-'}eps^2",
          sp.simplify(ns + eps) == 0 and sp.simplify(al - sign * eps ** 2) == 0, f"{al}")
for e in (0.026, 0.035):
    check(f"P2 [M] eps = {e}: both signs of eps^2 = {e*e:.6f} inside Planck's 1 sigma",
          abs(e * e - planck_c) < planck_s and abs(-e * e - planck_c) < planck_s)

# ---------------------------------------------------------------- P3
a, amin = sp.symbols('a a_min', positive=True)
S = sp.integrate(sp.Rational(31, 240) / a, (a, amin, a))
check("P3 [E4] the scale-free rung integrates to (31/240) ln(a/a_min)",
      sp.simplify(sp.expand_log(S - sp.Rational(31, 240) * sp.log(a / amin), force=True)) == 0)

# ---------------------------------------------------------------- P4
for tilt in (-0.035, -0.026):
    xv = sp.solve(sp.Eq(ns_c, tilt), x)[0]
    ratio_cross = float(al_c.subs(x, xv)) / tilt
    ratio_log = (tilt ** 2) / abs(tilt)
    check(f"P4 [M] tilt {tilt}: running/tilt is {ratio_cross:.3f} for a crossover, {ratio_log:.3f} for a log drift",
          ratio_cross > 1.9 and ratio_log < 0.05)

print(f"\ntest_275: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
