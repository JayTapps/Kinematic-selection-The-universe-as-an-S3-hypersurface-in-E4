#!/usr/bin/env python3
"""
test_288 -- THE LIFT COUNTERTERM CARRIES THE ZEROS RATHER THAN REMOVING THEM

Write-up: KS_extensions_writeup_oct26.md, D6.

THE QUESTION. Ideas Theorem 2.2: multiplying the transfer determinant by the lift's counterterm
exp(P(w)), P(w) = sum_p p^-w, gives det_2 = prod_p (1 - p^-w) e^{p^-w}, non-zero on Re w > 1/2,
"so zeros cannot exist". Does det_2's non-vanishing say anything about zeta's zeros?

PRE-REGISTERED (P computed by Moebius inversion, P(w) = sum_k mu(k)/k log zeta(k w), which
continues it into the strip):
  P1 [E4] at w = 2 the Moebius formula matches the prime sum, and zeta = e^P / det_2 with
          det_2 = exp(sum_{k>=2} mu(k)/k log zeta(k w)).
  P2 [E4] approaching the first zero rho_1 = 1/2 + 14.1347...i from the right, det_2 stays finite
          and non-zero while |zeta| -> 0 and Re P -> -infinity like log of the distance: the zero
          lives in the counterterm. det_2 != 0 is unconditional and carries no information.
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
KMAX = 60
mobius = {k: int(sp.mobius(k)) for k in range(1, KMAX + 1)}


def P(w):
    return sum(mobius[k] / mp.mpf(k) * mp.log(mp.zeta(k * w)) for k in range(1, KMAX + 1) if mobius[k])


def det2(w):
    return mp.exp(sum(mobius[k] / mp.mpf(k) * mp.log(mp.zeta(k * w)) for k in range(2, KMAX + 1) if mobius[k]))


primesum = sum(mp.mpf(p) ** -2 for p in sp.primerange(2, 2000000))
check("P1 [E4] P(2) from Moebius matches the prime sum", abs(P(2) - primesum) < 1e-6, mp.nstr(P(2), 15))
check("P1 [E4] zeta(2) = e^P(2) / det_2(2)", abs(mp.e ** P(2) / det2(2) - mp.zeta(2)) < 1e-25)

rho1 = mp.zetazero(1)
vals = []
for dlt in (mp.mpf('1e-2'), mp.mpf('1e-4'), mp.mpf('1e-6')):
    w = rho1 + dlt
    vals.append((dlt, det2(w), abs(mp.zeta(w)), mp.re(P(w))))
d2s = [v[1] for v in vals]
check("P2 [E4] det_2 stays finite and non-zero at the first zero", all(abs(d) > 0.1 for d in d2s)
      and abs(d2s[-1] - d2s[-2]) < 1e-4, f"|det_2| = {[mp.nstr(abs(d), 6) for d in d2s]}")
check("P2 [E4] |zeta| -> 0 and Re P -> -infinity like log of the distance",
      vals[-1][2] < 1e-5 and vals[-1][3] < vals[0][3] - 8,
      f"Re P = {[mp.nstr(v[3], 6) for v in vals]}")

print(f"\ntest_288: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
