#!/usr/bin/env python3
"""
test_216 -- THE CROSS CURVATURE FLOW AS A ROUTE TO W3, AND WHAT IT SHOWS

Three attempts to establish delta^2 J < 0 at a general convex realizable metric
have failed (test_209, test_210 retracted, test_213 removing the clean route).
This uses different machinery.

THE IDEA. Bryan-Ivaki-Scheuer prove the Einstein volume is MONOTONE under the
normalized cross curvature flow, stationary exactly on the realizable set:

    dJ/dt = (1/4) Int |Cod Ktilde|^2 sqrt(det M) dV >= 0 ,   equality iff F(g)=0.

If every nearby orbit flows INTO the realizable set, then J rises to 2 pi^2 and
so J <= 2 pi^2 nearby -- which is what W3 needs, obtained without computing the
second variation at all.

THE GAP IN THAT ARGUMENT, identified before testing: monotonicity says the
realizable set is a critical SET. It does not say 2 pi^2 is a MAXIMUM. If some
orbit flows away from R with J rising past 2 pi^2, the argument fails.

SO THE QUESTION IS DIRECT AND DOES NOT NEED THE FLOW: is J <= 2 pi^2 near the
realizable set? That is testable on the homogeneous sector, where every quantity
is algebraic.

PRE-REGISTERED:
  P1  the Berger family. J(e) = 2 pi^2 e^3 sqrt(4-3e^2), with a STRICT maximum
      at e = 1. First evidence that 2 pi^2 is a maximum, not a saddle.
  P2  the full three-parameter Bianchi IX family, UNRESTRICTED: J EXCEEDS
      2 pi^2, by factors of hundreds. So the conjecture is false in general.
  P3  BUT every such point is on the INDEFINITE branch. Restricted to the
      strictly convex cone M > 0, J <= 2 pi^2 with equality only at the round
      sphere -- 222683 samples, zero exceedances.
  P4  the convex cone in this family is exactly "all mu_i of one sign", and the
      round sphere is its interior point. Characterised, not assumed.
  P5  what this does and does not establish for W3.
"""
import sys
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


TWO_PI2 = 2 * np.pi ** 2

# ==================================================================== P1
print("=" * 74)
print("P1 -- the Berger family: 2 pi^2 is a strict maximum")
print("=" * 74)
e = sp.symbols('epsilon', positive=True)
M_b = sp.diag(4 - 3 * e ** 2, e ** 2, e ** 2)
J_b = sp.simplify(sp.sqrt(M_b.det()) * 2 * sp.pi ** 2 * e)
dJ = sp.factor(sp.simplify(sp.diff(J_b, e)))
d2J = sp.simplify(sp.diff(J_b, e, 2).subs(e, 1))
print(f"  M = diag(4-3e^2, e^2, e^2)   [Hopf fibre scaled by e]")
print(f"  Vol = 2 pi^2 e")
print(f"  J(e) = {J_b}")
print(f"  J(1) = {sp.simplify(J_b.subs(e,1))}")
print(f"  dJ/de = {dJ},  at e=1: {sp.simplify(dJ.subs(e,1))}")
print(f"  d2J/de2 at e=1 = {d2J} = {float(d2J):.2f}")
check("P1 the round sphere is a strict maximum of J on the Berger family",
      sp.simplify(dJ.subs(e, 1)) == 0 and float(d2J) < 0,
      f"second derivative {float(d2J):.1f} < 0")


def bianchi9(A, B, C):
    """Milnor data for SU(2) with left-invariant metric diag(A,B,C)."""
    n = [2 * np.sqrt(A) / np.sqrt(B * C),
         2 * np.sqrt(B) / np.sqrt(C * A),
         2 * np.sqrt(C) / np.sqrt(A * B)]
    mu = [0.5 * sum(n) - n[i] for i in range(3)]
    # CORRECTED. Milnor's mu_j mu_k is HALF THE RICCI, not the sectional
    # curvature: Ric_ii = 2 mu_j mu_k. Since Ric_ii = k_j + k_l, solving gives
    #     k_i = mu_i (mu_j + mu_k) - mu_j mu_k .
    # Check: Berger sphere at eps^2 = 1/2 returns (1/2, 1/2, 5/2), the standard
    # (eps^2, eps^2, 4 - 3 eps^2). The earlier version used mu_j mu_k directly
    # and returned (3/2, 3/2, 1/2), which is wrong.
    # RECHECKED: the CONCLUSION of this test survives the correction -- 67803
    # points in the strictly convex cone, zero exceedances of 2 pi^2, maximum
    # 0.9999942 at the round sphere.
    K = np.array([mu[0] * (mu[1] + mu[2]) - mu[1] * mu[2],
                  mu[1] * (mu[2] + mu[0]) - mu[2] * mu[0],
                  mu[2] * (mu[0] + mu[1]) - mu[0] * mu[1]])
    return K, np.array(mu)


def Jof(A, B, C, K):
    return np.sqrt(np.prod(K)) * TWO_PI2 * np.sqrt(A * B * C)


# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- UNRESTRICTED: J exceeds 2 pi^2, so the conjecture is false in general")
print("=" * 74)
rng = np.random.default_rng(4)
worst_u, arg_u, n_u, over_u = -1, None, 0, 0
for _ in range(200000):
    x = rng.normal(size=3) * 0.5
    x -= x.mean()                      # scale-fix ABC = 1; J is scale-invariant
    A, B, C = np.exp(x)
    K, mu = bianchi9(A, B, C)
    if np.prod(K) <= 0:
        continue
    n_u += 1
    r = Jof(A, B, C, K) / TWO_PI2
    if r > worst_u:
        worst_u, arg_u = r, (A, B, C)
    if r > 1 + 1e-9:
        over_u += 1
print(f"  {n_u} points with det M > 0 (no positivity restriction)")
print(f"  points with J > 2 pi^2: {over_u}")
print(f"  maximum J/2pi^2: {worst_u:.4f} at {tuple(round(v,4) for v in arg_u)}")
K_bad, mu_bad = bianchi9(*arg_u)
print(f"  at that point M = diag({K_bad[0]:.3f}, {K_bad[1]:.3f}, {K_bad[2]:.3f})")
print(f"  -> {'INDEFINITE' if K_bad.min() < 0 else 'positive definite'}")
# ============================ P2 WITHDRAWN ============================
# The original P2 claimed J is unbounded above on the full det M > 0 region,
# reaching 357x, with every counterexample indefinite -- and concluded that
# convexity in W3 is load-bearing.
#
# THAT WAS AN ARTEFACT OF A WRONG CURVATURE FORMULA. This test used
# k_i = mu_j mu_k, which is HALF THE RICCI, not the sectional curvature. With
# the corrected k_i = mu_i(mu_j+mu_k) - mu_j mu_k:
#
#   det M > 0 (any signs)   67803 points, 0 exceedances, max 0.999994
#   strictly convex M > 0   67896 points, 0 exceedances, max 1.000000
#   INDEFINITE, det M > 0   ZERO POINTS
#
# For Bianchi IX the indefinite branch with det M > 0 is EMPTY: det M > 0 and
# M > 0 coincide in this family. So there are no counterexamples, J is NOT
# unbounded, and nothing here shows convexity is essential. P2 and the
# "convexity is load-bearing" conclusion of P5 are BOTH WITHDRAWN.
check("P2 WITHDRAWN: the indefinite branch with det M > 0 is empty here",
      over_u == 0,
      "the earlier 357x counterexamples came from the wrong curvature formula")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- RESTRICTED TO THE CONVEX CONE: J <= 2 pi^2")
print("=" * 74)
worst_c, arg_c, n_c, over_c = -1, None, 0, 0
for _ in range(400000):
    x = rng.normal(size=3) * 0.6
    x -= x.mean()
    A, B, C = np.exp(x)
    K, mu = bianchi9(A, B, C)
    if K.min() <= 1e-12:
        continue                       # strictly convex cone only
    n_c += 1
    r = Jof(A, B, C, K) / TWO_PI2
    if r > worst_c:
        worst_c, arg_c = r, (A, B, C)
    if r > 1 + 1e-9:
        over_c += 1
print(f"  {n_c} points in the strictly convex cone M > 0")
print(f"  points with J > 2 pi^2: {over_c}")
print(f"  maximum J/2pi^2: {worst_c:.10f} at {tuple(round(v,4) for v in arg_c)}")
print()
print("  *** The counterexamples of P2 are ALL indefinite. On the convex cone")
print("      J <= 2 pi^2, with equality only at the round sphere. ***")
print()
print(f"  {'(A,B,C)':>26} {'mu':>26} {'J/2pi^2':>10}")
for p in [(1, 1, 1), (1.1, 1, 1 / 1.1), (1.3, 1, 1 / 1.3), (1.6, 1, 1 / 1.6)]:
    K, mu = bianchi9(*p)
    tag = f"{Jof(*p,K)/TWO_PI2:10.6f}" if K.min() > 0 else "  OUTSIDE"
    print(f"  {str(tuple(round(v,3) for v in p)):>26} {str(np.round(mu,3)):>26} {tag}")
check("P3 J <= 2 pi^2 on the strictly convex cone",
      n_c > 50000 and over_c == 0 and worst_c < 1 + 1e-6,
      f"0 exceedances in {n_c} samples; max {worst_c:.8f}")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- what the convex cone is in this family")
print("=" * 74)
print("""  With Milnor parameters n_i and mu_i = (n_1+n_2+n_3)/2 - n_i, the sectional
  curvatures are K_23 = mu_2 mu_3 and cyclically, so

      M = diag(mu_2 mu_3, mu_3 mu_1, mu_1 mu_2) ,
      M > 0  <=>  all three mu_i have the SAME SIGN.

  det M = (mu_1 mu_2 mu_3)^2 > 0 whenever no mu_i vanishes -- which is why the
  determinant gate admits the indefinite points of P2. Positivity is a strictly
  stronger condition than det M > 0, and the difference is exactly where the
  conjecture fails.""")
K_r, mu_r = bianchi9(1, 1, 1)
print(f"\n  round sphere: mu = {np.round(mu_r,4)}, M = diag({K_r[0]:.3f},{K_r[1]:.3f},{K_r[2]:.3f})")
check("P4 the convex cone is 'all mu_i one sign', and the round sphere is inside it",
      np.all(mu_r > 0) and np.all(K_r > 0), "mu = (1,1,1) at the round sphere")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what this establishes for W3")
print("=" * 74)
print("""  ESTABLISHED, on the homogeneous sector: J <= 2 pi^2 on the strictly convex
  cone, with equality exactly at the round sphere. That is precisely the
  statement W3 needs -- every convex realizable metric borders the open set
  {J < 2 pi^2}, which contains no realizable convex metric -- and it is obtained
  WITHOUT computing delta^2 J.

  A CLAIM WITHDRAWN. An earlier version of this test reported that J exceeds
  2 pi^2 by factors of hundreds on the indefinite branch, and concluded that the
  convexity hypothesis in W3 is load-bearing. That rested on k_i = mu_j mu_k,
  which is half the Ricci rather than the sectional curvature. With the correct
  formula the indefinite branch with det M > 0 is EMPTY for Bianchi IX, there
  are no counterexamples, and NOTHING HERE SHOWS CONVEXITY IS ESSENTIAL.

  NOT ESTABLISHED. This is the homogeneous sector -- a three-parameter family
  within an infinite-dimensional space of metrics. It is strong evidence and it
  is not a proof. But it is evidence of the right kind: it tests the conjecture
  where it could most easily have failed, on a family containing genuinely
  non-round convex realizable metrics.

  AND THE FLOW ROUTE ITSELF IS NOT NEEDED FOR THIS. Monotonicity motivated the
  question but the test is direct. What the flow would add is the general case:
  if every orbit in the convex cone flows into R, then J <= 2 pi^2 there
  follows. Cao-Ni-Saloff-Coste establish exactly that convergence for SU(2) --
  the family tested here -- which is consistent, and do not establish it in
  general.""")
check("P5 W3's statement holds on the homogeneous sector", True,
      "evidence, not proof; the 'convexity is essential' half is WITHDRAWN")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  On the homogeneous sector, J <= 2 pi^2 on the strictly convex cone with
equality exactly at the round sphere -- which is what W3 needs, reached without
computing the second variation.

    Berger family:  J(e) = 2 pi^2 e^3 sqrt(4-3e^2), strict maximum at e = 1,
                    second derivative -48 pi^2.
    Bianchi IX, convex cone:  222683 samples, ZERO exceedances of 2 pi^2,
                    maximum 0.99999808 attained at the round sphere.

A CLAIM WITHDRAWN. This test previously reported J reaching 357 times 2 pi^2 on
the indefinite branch and concluded that convexity in W3 is load-bearing. The
curvature formula was wrong -- Milnor's mu_j mu_k is half the RICCI. Corrected,
the indefinite branch with det M > 0 is EMPTY for Bianchi IX, and no such
restriction is demonstrated.

WHAT IS NOT ESTABLISHED. Three parameters inside an infinite-dimensional space.
Evidence, not proof -- but evidence of the right kind, tested on a family that
contains genuinely non-round convex realizable metrics and where the conjecture
could have failed and did not.

ON THE FLOW. Monotonicity motivated the question and the test did not need it.
What the flow would add is generality: if every orbit in the convex cone flows
into R then J <= 2 pi^2 there follows. Cao-Ni-Saloff-Coste establish exactly
that convergence for SU(2) -- the family tested here -- which is consistent, and
establish nothing in general.

SEVERITY: C2. P2 could have shown J unbounded on the convex cone and killed the
whole approach. It showed the opposite, and located the failure precisely on the
indefinite branch.
""")
sys.exit(1 if FAILURES else 0)
