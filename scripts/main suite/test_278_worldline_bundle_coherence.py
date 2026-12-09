#!/usr/bin/env python3
"""
test_278 -- WORLDLINE BUNDLES: COHERENCE, THE TWIST WALL, AND A WAVEPACKET'S SEAM, CORRECTED
(intake test_278_worldline_bundle_collapse_and_decoherence, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, A6, G5.

Corrected version of the intake's test_278. Its P2 failed because sympy compared
(Omega^2 r^2 - 1)^2 with (1 - r^2 Omega^2)^2 by structure; the formula is right. The wall is kept
as what it is, the light-cylinder limit of Prop 7.2, not a collapse trigger (Corollary 8.2 lets
rotation live inside a leaf). Its P3 number 1.50197526 does not solve its own equation; the root
is computed. Its P4 (Many-Worlds via W_3) was vacuous and is dropped from the script; the point
stands on the topology of W_3 (Section 35a), not on a computation.

PRE-REGISTERED:
  P1 [E4] an untwisted Hamilton-Jacobi bundle u = -dS has du = 0 for any S, so Frobenius holds
          at every width.
  P2 [E4] Prop 7.2 with Omega' = 0: omega^2 = Omega^2/(1 - r^2 Omega^2)^2, and gamma diverges
          as r Omega -> 1, the light cylinder.
  P3 [E4] a Gaussian lump rho0 exp(-r^2/w^2) has its seam, rho = rho_bar(<r)/3, at
          r*/w = 1.51122...; the intake's 1.50197526 is not a root.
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


# ---------------------------------------------------------------- P1
X = sp.symbols('t x y z', real=True)
S = sp.Function('S')(*X)
u = [-sp.diff(S, c) for c in X]
du = [sp.diff(u[j], X[i]) - sp.diff(u[i], X[j]) for i in range(4) for j in range(4)]
check("P1 [E4] u = -dS gives du = 0 identically: untwisted bundles pass Frobenius at any width",
      all(sp.simplify(c) == 0 for c in du))

# ---------------------------------------------------------------- P2
r, W = sp.symbols('r Omega', positive=True)
Om = sp.Function('Om')(r)
w2 = (r * sp.diff(Om, r) + 2 * Om) ** 2 / (4 * (1 - r ** 2 * Om ** 2) ** 2)
w2_rigid = w2.subs(sp.diff(Om, r), 0).subs(Om, W)
check("P2 [E4] rigid twist: omega^2 = Omega^2/(1 - r^2 Omega^2)^2",
      sp.simplify(w2_rigid - W ** 2 / (1 - r ** 2 * W ** 2) ** 2) == 0)
gam = 1 / sp.sqrt(1 - r ** 2 * W ** 2)
g1 = [float(gam.subs({W: 1, r: 1 - sp.Rational(1, 10 ** k)})) for k in (2, 6, 12)]
check("P2 [E4] gamma diverges at r Omega -> 1 (the light cylinder)", g1[0] < g1[1] < g1[2] and g1[2] > 1e5, f"{g1}")

# ---------------------------------------------------------------- P3
mp.mp.dps = 30
f = lambda q: q ** 3 * mp.e ** (-q ** 2) + q / 2 * mp.e ** (-q ** 2) - mp.sqrt(mp.pi) / 4 * mp.erf(q)
root = mp.findroot(f, 1.5)
check("P3 [E4] Gaussian seam at r*/w = 1.51122", abs(root - mp.mpf('1.5112185563276565764')) < 1e-15, f"{root}")
check("P3 [E4] the intake's 1.50197526 is not a root", abs(f(mp.mpf('1.50197526356869'))) > 1e-3,
      f"residual {mp.nstr(f(mp.mpf('1.50197526356869')), 5)}")

print(f"\ntest_278: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
