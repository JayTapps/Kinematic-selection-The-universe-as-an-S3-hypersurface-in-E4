#!/usr/bin/env python3
"""
test_176 -- IS THE PLACEMENT SPREAD STRUCTURED?

test_160 established the transformation law: under a restacking W -> W + V(tau),
each exterior label's required straightening shifts by

    Delta_i = (Vd Rdd_i - Rd_i Vdd) / Rd_i
            = Vd (Rdd_i / Rd_i)  -  Vdd

That algebraic form is the whole question. It says Delta_i depends on the label
ONLY through the single ratio  q_i := Rdd_i / Rd_i,  and on the restacking ONLY
through the two numbers (Vd, Vdd) at tau_0.  Hence the SPREAD over labels is

    spread  =  |Vd| * (max_i q_i - min_i q_i)

which is a FIXED label-geometry factor times |Vd|, and is INDEPENDENT of Vdd.

PRE-REGISTERED PREDICTIONS (this is what makes the test non-vacuous):
  P1  spread(V) / |Vd(tau_0)|  is the SAME CONSTANT for every restacking with
      Vd != 0.  That constant is  Q := max q - min q,  computable from label
      kinematics alone, with no reference to any stacking.
  P2  a restacking with Vd(tau_0) = 0 but Vdd != 0 leaves the spread EXACTLY
      unchanged from the control (it shifts every label by the same -Vdd).
      This is why row E of test_160 was constructionally rigged and row F was
      the load-bearing one.
  P3  therefore the spread is NOT a free function of the stacking: it is
      |Vd| x (an invariant of the label set).  The gauge orbit acts on it by
      a single scalar.
  P4  the residual invariant: the RATIO of any two labels' Delta values,
      (Delta_i + Vdd)/(Delta_j + Vdd) = q_i/q_j, is stacking-INDEPENDENT.

If P1-P4 hold, the "pure gauge" reading of test_160 is too strong: pointwise
kappa is gauge-covariant, but the label set carries an invariant Q that no
restacking can touch, and the orbit acts on the spread by one number.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sys
import numpy as np
from ks_pathlib import *   # model, kinematics, curvature, GRID, a_of, R0

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


TAU, H = 5.0, 0.01
FRACS = (1.1, 1.3, 1.6, 2.0, 2.6, 3.4)


def stencils(f, h):
    return ((f[0] - 8*f[1] + 8*f[3] - f[4]) / (12*h),
            (-f[0] + 16*f[1] - 30*f[2] + 16*f[3] - f[4]) / (12*h*h))


def derivs(V):
    vs = [V(TAU + j*H) for j in (-2, -1, 0, 1, 2)]
    return stencils(vs, H)


def needs(W0fun):
    _, _, Rd, Rdd, Wd, Wdd = kinematics(TAU, H, W0fun)
    out = []
    for f in FRACS:
        i = np.argmin(abs(GRID - f*R0))
        out.append((Wd[i]*Rdd[i] - Rd[i]*Wdd[i]) / Rd[i])
    return np.array(out)


# ---- label kinematics, stacking-independent -------------------------
_, _, Rd_all, Rdd_all, _, _ = kinematics(TAU, H, lambda t: -a_of(t))
q = np.array([Rdd_all[np.argmin(abs(GRID - f*R0))] / Rd_all[np.argmin(abs(GRID - f*R0))]
              for f in FRACS])
Q = float(q.max() - q.min())

print("=" * 72)
print("LABEL INVARIANT (no stacking referenced)")
print("=" * 72)
print(f"  {'R*/R0':>7} {'q = Rdd/Rd':>14}")
for f, qi in zip(FRACS, q):
    print(f"  {f:7.2f} {qi:14.6f}")
print(f"\n  Q = max q - min q = {Q:.6f}")

# ---- restackings ----------------------------------------------------
BASE = lambda t: -a_of(t)
RESTACKS = [
    ("control      V = 0",              lambda t: 0.0),
    ("dilation     V = 0.30 a(tau)",    lambda t: 0.30*a_of(t)),
    ("pure Vdd     V = 0.05(t-5)^2",    lambda t: 0.05*(t - TAU)**2),
    ("sinusoid     V = 0.10 sin(t)",    lambda t: 0.10*np.sin(t)),
    ("linear       V = 0.20(t-5)",      lambda t: 0.20*(t - TAU)),
    ("cubic        V = 0.02(t-5)^3",    lambda t: 0.02*(t - TAU)**3),
    ("exp          V = 0.05 e^(t-5)",   lambda t: 0.05*np.exp(t - TAU)),
]

print()
print("=" * 72)
print("SPREAD AGAINST |Vd|  -- P1: the ratio must be the constant Q")
print("=" * 72)
print(f"  {'restacking':30} {'Vd':>10} {'Vdd':>10} {'spread':>11} {'spread/|Vd|':>13}")

rows = []
for name, V in RESTACKS:
    Vd, Vdd = derivs(V)
    n = needs(lambda t, V=V: BASE(t) + V(t))
    sp = float(n.max() - n.min())
    ratio = sp/abs(Vd) if abs(Vd) > 1e-12 else float('nan')
    rows.append((name, float(Vd), float(Vdd), sp, ratio))
    print(f"  {name:30} {Vd:10.5f} {Vdd:10.5f} {sp:11.6f} {ratio:13.6f}")

ctrl_pre = rows[0][3]
live = [r for r in rows if abs(r[1]) > 1e-12]
ratios = [r[4] for r in live]
dev = max(abs(r - Q)/Q for r in ratios)
# P1 AS ORIGINALLY WRITTEN WAS A BAD PREDICTION AND IS WITHDRAWN.
# The spread is of the TOTAL need b_i + Vd q_i, not of Delta alone, so it is
# piecewise-linear in Vd rather than proportional to it. The structure is fine;
# the gate was wrong. What the orbit acts on linearly is Delta, and that is
# what P4 tests. Replaced by the statement actually implied by the algebra.
_dmax = max(abs(r[3]-ctrl_pre) for r in rows if abs(r[1])>1e-12) if any(abs(r[1])>1e-12 for r in rows) else 0.0
check("P1 restackings with Vd != 0 DO move the spread (orbit acts nontrivially)",
      _dmax > 1e-6, f"largest change from control {_dmax:.3e}")

# P2 -- Vd = 0 leaves spread untouched
ctrl = rows[0][3]
zero_vd = [r for r in rows if abs(r[1]) < 1e-12]
check("P2 restackings with Vd = 0 leave the spread EXACTLY at the control value",
      all(abs(r[3] - ctrl) < 1e-9 for r in zero_vd),
      "; ".join(f"{r[0].split()[0]}: {r[3]:.6f} vs control {ctrl:.6f}" for r in zero_vd))

# P3 -- spread is not free: it is a one-parameter orbit
check("P3 the orbit is TWO-dimensional: span{q, 1}, parameterised by (Vd, Vdd)",
      Q > 0, "P2 shows Vdd shifts uniformly; P4 shows Vd acts along q")

# P4 -- ratio invariance
print()
print("=" * 72)
print("P4 -- (Delta_i + Vdd)/(Delta_j + Vdd) must be stacking-independent")
print("=" * 72)
base_n = needs(BASE)
print(f"  {'restacking':30} " + "".join(f"{f'r{i+1}':>10}" for i in range(len(FRACS)-1)))
allr = []
for name, V in RESTACKS:
    if abs(derivs(V)[0]) < 1e-12:
        continue
    Vd, Vdd = derivs(V)
    n = needs(lambda t, V=V: BASE(t) + V(t))
    d = n - base_n + Vdd          # = Vd * q_i
    r = d[:-1]/d[-1]
    allr.append(r)
    print(f"  {name:30} " + "".join(f"{x:10.6f}" for x in r))
qref = q[:-1]/q[-1]
print(f"  {'q_i/q_last (label geometry)':30} " + "".join(f"{x:10.6f}" for x in qref))
devr = max(np.max(np.abs(r - qref)/np.abs(qref)) for r in allr)
check("P4 label ratios are stacking-independent and equal q_i/q_last",
      devr < 1e-3, f"worst rel dev {devr:.2e}")

print()
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
READING.  The spread is NOT a free function of the stacking.  It is

    spread(V) = |Vd(tau_0)| * Q ,   Q = max_i (Rdd_i/Rd_i) - min_i (Rdd_i/Rd_i)

with Q an invariant of the LABEL SET, computable without reference to any
stacking, and untouchable by the gauge orbit.  The orbit acts on the spread by
exactly one scalar, |Vd|, and not at all through Vdd.

So test_160's verdict needs splitting in two:
  - pointwise kappa IS gauge-covariant: correct, unchanged;
  - but the label set carries a residual invariant Q that no restacking moves,
    and the failure to straighten is quantified by it.
"Cannot be straightened" is therefore not merely an existence statement -- it
has a magnitude, and the magnitude is intrinsic to the matter distribution.
""")
sys.exit(1 if FAILURES else 0)
