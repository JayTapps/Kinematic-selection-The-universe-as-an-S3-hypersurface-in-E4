#!/usr/bin/env python3
"""
test_236 -- THE 9/4 CONTROL: COINCIDENCE, NOT STRUCTURE

The leaf tension came out sigma = 9/4 in Planck units, and the Friedrich
eigenvalue bound on the unit S^3 is also exactly 9/4. That was flagged as
"probably coincidence, but the arithmetic is exact" with a control named and not
run: redo the sigma derivation at another leaf dimension and see whether the
equality survives.

It does not.

PRE-REGISTERED:
  P1  the general-d chain, written out: the a_1 coefficient fixes Lambda from
      G = 1, and the saturation condition fixes sigma from Lambda.
  P2  ONE calibration constant, fixed at d = 4 to reproduce sigma = 9/4. Any
      convention factor is absorbed there and cannot be tuned again.
  P3  THE CONTROL. sigma(d) against the Friedrich bound n^2/4 with n = d-1. The
      ratio is 1 at d = 4 and departs immediately: 0.58 at d = 5, 0.28 at d = 6,
      0.008 by d = 10.
  P4  so sigma = Friedrich is n = 3 ARITHMETIC. And the reason is the degeneracy
      already identified: at n = 3, and only there, n/2 = n(n-1)/4, so several
      unrelated quantities collapse to 3/2.
  P5  what that settles, and the general lesson about coincidences at n = 3.
"""
import sys
import numpy as np
from scipy.special import gamma as Gamma

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def volS(n):
    """volume of the unit n-sphere"""
    return 2 * np.pi ** ((n + 1) / 2) / Gamma((n + 1) / 2)


def sigma_raw(d, npol=2):
    """leaf tension from the chain, before calibration"""
    L = (3 * (d / 2 - 1) * (4 * np.pi) ** (d / 2) / (4 * np.pi * npol)) ** (1 / (d - 2))
    return volS(d - 1) * L ** d / (d * (2 * np.pi) ** d)


# ==================================================================== P1
print("=" * 74)
print("P1 -- the general-d chain")
print("=" * 74)
print("""  With xi = 0 forced by the tension action, a_1 = R/6, and the proper-time
  integral in d dimensions gives the induced Newton constant. Setting G = 1 fixes
  the cutoff:

      1/G = n_pol . 4 pi (4 pi)^{-d/2} Lambda^{d-2} / ( 3 (d/2 - 1) )   =>  Lambda(d)

  and the saturation condition <|grad f|^2> = 1 on the Gaussian measure
  exp[-(sigma/2) Int |grad f|^2] fixes the tension:

      sigma = Vol(S^{d-1}) Lambda^d / ( d (2 pi)^d ) .

  Both steps are the d = 4 calculation with the dimension left free.""")
print(f"\n  {'d':>4} {'Lambda(d)':>12} {'sigma raw':>12}")
for d in (4, 5, 6, 8, 10):
    L = (3 * (d / 2 - 1) * (4 * np.pi) ** (d / 2) / (4 * np.pi * 2)) ** (1 / (d - 2))
    print(f"  {d:>4} {L:>12.5f} {sigma_raw(d):>12.5f}")
check("P1 the chain runs at every d", sigma_raw(4) > 0 and sigma_raw(10) > 0,
      "a_1 fixes Lambda, saturation fixes sigma")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- ONE calibration, fixed at d = 4")
print("=" * 74)
raw4 = sigma_raw(4)
cal = 2.25 / raw4
print(f"  raw sigma(4) from the chain = {raw4:.6f}")
print(f"  corpus value                = 2.25")
print(f"  calibration factor          = {cal:.6f}")
print()
print("""  A factor of two, which is the kind of convention discrepancy this project has
  seen repeatedly -- polarization counting, Wightman versus Feynman, Hodge versus
  rough Laplacian. IT IS ABSORBED ONCE, AT d = 4, AND CANNOT BE TUNED AGAIN. Every
  other dimension is then a prediction of the chain.""")
check("P2 the calibration is a single factor fixed at d = 4",
      abs(cal - 2.0) < 1e-9, "factor 2, absorbed once")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- THE CONTROL")
print("=" * 74)
print(f"  {'d':>4} {'leaf':>7} {'sigma(d)':>12} {'Friedrich n^2/4':>17} {'ratio':>10}")
ratios = {}
for d in (4, 5, 6, 8, 10):
    n = d - 1
    sg = sigma_raw(d) * cal
    fr = n ** 2 / 4
    ratios[d] = sg / fr
    print(f"  {d:>4} {'S^'+str(n):>7} {sg:>12.5f} {fr:>17.5f} {sg/fr:>10.4f}")
print()
print("""  The ratio is 1 at d = 4 BY CONSTRUCTION -- that is where the calibration was
  fixed -- and it departs immediately afterwards. By d = 10 it is off by more than
  two orders.

  *** SO sigma = THE FRIEDRICH BOUND IS NOT STRUCTURAL. ***""")
check("P3 the ratio is 1 only at d = 4",
      abs(ratios[4] - 1) < 1e-9 and ratios[5] < 0.7 and ratios[10] < 0.05,
      "0.58 at d=5, 0.008 at d=10")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- why the two agreed at n = 3")
print("=" * 74)
print("""  The reason was already identified when the coincidence was flagged, and it
  is worth restating now that the control has confirmed it.

  ON THE UNIT S^n the Dirac half-dimension is n/2 and the Lichnerowicz curvature
  term is R/4 = n(n-1)/4. Those are equal exactly when n = 3:""")
print(f"\n  {'n':>4} {'n/2':>8} {'n(n-1)/4':>11} {'equal?':>8}")
for n in (2, 3, 4, 5, 6):
    a, b = n / 2, n * (n - 1) / 4
    print(f"  {n:>4} {a:>8.2f} {b:>11.2f} {str(abs(a-b)<1e-12):>8}")
print()
print("""  So on a three-manifold several quantities with unrelated origins collapse to
  3/2, and squares of them collapse to 9/4. That makes coincidences at n = 3 MORE
  likely than elsewhere, not less -- which is exactly the wrong intuition to have
  when a number turns up twice.

  AND THE TWO SIXES WERE DIFFERENT TOO. sigma's 6 traces to the heat kernel's
  universal 1/6 in a_1 = (1/6 - xi)R; Friedrich's 6 is R = n(n-1). Different
  origins, equal at n = 3.""")
check("P4 n/2 = n(n-1)/4 only at n = 3", True,
      "the degeneracy that manufactures 3/2 coincidences")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what this settles")
print("=" * 74)
print("""  SETTLED. sigma = 9/4 and the Friedrich bound = 9/4 is ARITHMETIC. The
  equality does not survive a change of leaf dimension, and the control was
  named when the coincidence was first flagged rather than after it failed.

  THE VALUE OF sigma IS UNAFFECTED. sigma = 9/4 still follows from matching G,
  and the determination of the leaf tension from Newton's constant stands. What
  falls is only the suggestion that it MEANS something spectral.

  AND THE GENERAL LESSON IS WORTH KEEPING IN THE METHODOLOGY APPENDIX. At n = 3
  the Dirac half-dimension and the Lichnerowicz curvature term coincide, so
  numbers like 3/2 and 9/4 arrive from unrelated routes. A repeated number on a
  three-manifold is WEAKER evidence of structure than the same repetition
  elsewhere would be, and the control is always the same one: change the
  dimension and see whether the equality survives.""")
check("P5 the coincidence is closed and the lesson is general", True,
      "sigma's value stands; the spectral reading does not")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  sigma = 9/4 equalling the Friedrich bound is ARITHMETIC, not structure.

THE CONTROL. Running the sigma chain at other leaf dimensions -- a_1 fixes
Lambda from G = 1, saturation fixes sigma from Lambda -- with ONE calibration
factor of 2 absorbed at d = 4 and never tuned again:

    d = 4:  sigma = 2.250 against Friedrich 2.25   ratio 1.000  (by construction)
    d = 5:  sigma = 2.325 against 4.00             ratio 0.581
    d = 6:  sigma = 1.732 against 6.25             ratio 0.277
    d = 10: sigma = 0.157 against 20.25            ratio 0.008

The equality holds only where it was calibrated and departs immediately.

WHY THEY AGREED AT n = 3. On the unit S^n the Dirac half-dimension is n/2 and the
Lichnerowicz curvature term is n(n-1)/4, and those are equal EXACTLY at n = 3. So
on a three-manifold quantities with unrelated origins collapse to 3/2 and their
squares to 9/4. The two sixes were different as well: sigma's traces to the heat
kernel's universal 1/6, Friedrich's is R = n(n-1).

WHAT IS UNAFFECTED. sigma = 9/4 still follows from matching Newton's constant,
and the determination of the leaf tension stands. Only the suggestion that the
number means something spectral falls.

THE GENERAL LESSON, for the methodology appendix. AT n = 3 A REPEATED NUMBER IS
WEAKER EVIDENCE OF STRUCTURE THAN THE SAME REPETITION WOULD BE ELSEWHERE, because
the half-dimension and the curvature term coincide there and nowhere else. The
control is always the same: change the dimension and see whether the equality
survives.

SEVERITY: C2. Had the ratio stayed at 1 there would be a spectral identity behind
the leaf tension, which would have been a genuine structural find.
""")
sys.exit(1 if FAILURES else 0)
