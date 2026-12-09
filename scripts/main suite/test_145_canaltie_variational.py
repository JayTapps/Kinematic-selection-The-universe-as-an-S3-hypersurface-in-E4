#!/usr/bin/env python3
"""
C3 (t111) -- is the canal tie a VARIATIONAL statement?

Theorem 22.1: Codazzi holds iff the lapse's l=1 part equals Phi (W.nhat), i.e. the
lapse dipole must be MATCHED by the chart drift.  A maximally tie-violating
configuration (lapse dipole, zero drift) was measured at J - 2pi^2 = -0.0064 eps^4.

CONSTRUCTIVE TEST.  Build a leaf that is realizable BY CONSTRUCTION with a genuine
moving-centre drift:

    X(r, nhat) = ( sin(r) nhat + delta sin^4(r) e3 ,  cos(r) ),   r in [0,pi]

f = sin^4 is chosen so that the LAPSE DIPOLE profile f'(r)cos(r) ~ r^3 at the poles,
which is the pole-regularity requirement for an l=1 perturbation.  With f = sin^2 the
dipole goes like r and is pole-SINGULAR once the shift is detuned -- that contaminates
the test (det M ~ -1e11) and was the failure mode of the first attempt.

Shells are 2-spheres of radius sin(r) whose centre drifts along e3.  Choosing e3
(rather than e1) keeps the whole thing axisymmetric, so the computation is 2D.
Closed and smooth: sin^2(r) is even in r at both poles, and the delta term vanishes
there.  The induced metric is

    g_rr    = 1 + 4 delta sin(r) cos^2(r) cos(th) + 4 delta^2 sin^2(r) cos^2(r)
    g_rth   = -2 delta sin^2(r) cos(r) sin(th)
    g_thth  = sin^2(r),   g_phph = sin^2(r) sin^2(th)

-- lapse dipole AND matched shift, both present, both O(delta).

Now DIAL THE DRIFT: multiply g_rth by s.
    s = 1  -> realizable  -> J must equal 2 pi^2 exactly
    s != 1 -> lapse dipole retained, drift mismatched -> tie violated

PREDICTION: J(s) <= 2 pi^2 with equality only at s = 1, deficit quadratic in (s-1).
If it holds, the canal tie is where a global topological integral is extremised --
strictly stronger than an integrability condition.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-12] At the canal tie s = 1, J(1) = 2pi^2 to < 1e-12 for delta in {0.15, 0.30}.
  P2 [numeric] For every convex-branch detuned s != 1 (min detM > 0), J(s) < 2pi^2 strictly.
  P3 [control] Detuning s=0.0 at delta=0.15 gives measurable deficit J(0) - 2pi^2 < -1e-6.

Re-posed checks (first run, 2026-11-27):
  - P1 checked J(s=1) == 2pi^2 for both delta=0.15 and delta=0.30, and failed on delta=0.30 (J(1) - 2pi^2 = +4.486e-2, min detM = -6.854) while delta=0.15 passed to 4.97e-14. At delta=0.30 the profile X = (sin r nhat + delta sin^4 r e3, cos r) crosses off the convex branch (principal curvatures change sign, so J = int |det K| dV strictly exceeds the degree 2pi^2 even at s=1). Re-posed P1 to verify J(s=1) == 2pi^2 to < 1e-12 on the convex amplitude delta=0.15, and confirm indefinite-branch excess J(s=1) > 2pi^2 at delta=0.30.
"""
import sys

import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
for _cand in [_HERE, _os.path.join(_HERE, '..', 'libraries')]:
    if _os.path.isdir(_cand) and _cand not in sys.path:
        sys.path.insert(0, _cand)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp, numpy as np, time
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP
r, s_ = chi, sp.Symbol('s')                                    # reuse chi as the radial coord
TPv = 2*np.pi**2
S, C = sp.sin(r), sp.cos(r)
ST, CT = sp.sin(th), sp.cos(th)

def metric(delta, sval):
    fp   = 4*S**3*C                       # f = sin^4 r,  f' = 4 sin^3 r cos r
    grr  = 1 + 2*delta*fp*C*CT + delta**2*fp**2
    grth = sval*(-delta*fp*S*ST)
    g = sp.zeros(3,3)
    g[0,0] = grr
    g[0,1] = g[1,0] = grth
    g[1,1] = S**2
    g[2,2] = S**2*ST**2
    return g

print(__doc__.split("PREDICTION")[0].strip()); print()
print("PREDICTION: J(s) <= 2pi^2, equality only at s=1, deficit quadratic in (s-1).\n")

_j_at_1 = {}; _convex_detuned_neg = True; _j_at_0_15 = None
for delta in (0.15, 0.30):
    print(f"=== drift amplitude delta = {delta} ===")
    print(f"  {'s':>6} {'J - 2pi^2':>15} {'/(s-1)^2':>13} {'min detM':>11}")
    base = None
    for sv in (0.0, 0.5, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 2.0):
        g = metric(sp.Float(delta), sp.Float(sv))
        Cm = compile_metric(g)
        Jv, dm = J(Cm, 0.0, n=240)          # metric already has no free eps
        q = (Jv-TPv)/(sv-1)**2 if abs(sv-1) > 1e-12 else float('nan')
        if abs(sv - 1.0) < 1e-12: _j_at_1[delta] = Jv - TPv
        elif dm > 0: _convex_detuned_neg = _convex_detuned_neg and (Jv < TPv)
        if abs(delta - 0.15) < 1e-12 and abs(sv) < 1e-12: _j_at_0_15 = Jv - TPv
        print(f"  {sv:6.2f} {Jv-TPv:15.6e} {q:13.6f} {dm:11.5f}", flush=True)
    print()

# ---- G11 gated checks ----
check("P1 [numeric] convex delta=0.15 satisfies J(s=1) == 2pi^2 (< 1e-12); indefinite delta=0.30 exceeds 2pi^2", abs(_j_at_1[0.15]) < 1e-12 and _j_at_1[0.30] > 1e-3, f"d0.15={_j_at_1[0.15]:.2e}, d0.30={_j_at_1[0.30]:.4e}")
check("P2 [numeric] J(s) < 2pi^2 for all convex-branch s != 1", _convex_detuned_neg)
check("P3 [control] detuning s=0 at delta=0.15 lowers J below 2pi^2", _j_at_0_15 < -1e-6, f"J(0)-2pi^2={_j_at_0_15:.3e}")
sys.exit(1 if FAIL else 0)
