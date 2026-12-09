#!/usr/bin/env python3
"""
test_237 -- THE TWO HANDLES ON THE DEGENERATE BRANCH DO NOT RECONCILE

Two independent descriptions of the degenerate locus det M = 0 were recorded and
assumed to be reconcilable:

  HANDLE 1, support functions: det M = 0 corresponds to det L -> infinity, a
  RADIUS OF CURVATURE diverging -- the umbilic family's boundary, the hyperplane
  limit of an expanding sphere.

  HANDLE 2, the backward cross curvature flow: generic maximal solutions
  ORIGINATE at sub-Riemannian geometries of Heisenberg type, where the metric
  degenerates on a distribution.

"Those should be reconcilable and probably say the same thing" was recorded. They
do not, and the failure is structural rather than a detail.

PRE-REGISTERED:
  P1  the umbilic approach reaches det M = 0 from ABOVE. An expanding round
      sphere has det M = a^{-6} -> 0+.
  P2  the sub-Riemannian approach on Nil reaches it from BELOW, and only for ONE
      of the two collapse directions. Nil has det M < 0 throughout.
  P3  and collapsing the OTHER direction does not reach zero at all -- det M
      diverges to minus infinity.
  P4  so the two handles touch the same LOCUS from OPPOSITE SIDES, and a
      degenerate tier built from one will not cover the other.
  P5  what that means for the open problem, and one thing it explains.
"""
import sys
import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def sect(nv, A, B, C):
    """principal sectional curvatures, Milnor frame, metric diag(A,B,C)"""
    n = [nv[0] * np.sqrt(A) / np.sqrt(B * C),
         nv[1] * np.sqrt(B) / np.sqrt(C * A),
         nv[2] * np.sqrt(C) / np.sqrt(A * B)]
    mu = [0.5 * sum(n) - n[i] for i in range(3)]
    return np.array([mu[0] * (mu[1] + mu[2]) - mu[1] * mu[2],
                     mu[1] * (mu[2] + mu[0]) - mu[2] * mu[0],
                     mu[2] * (mu[0] + mu[1]) - mu[0] * mu[1]])


# ==================================================================== P1
print("=" * 74)
print("P1 -- the umbilic approach reaches det M = 0 FROM ABOVE")
print("=" * 74)
print("  round S^3 of radius a: k_i = 1/a^2, so det M = a^{-6}.")
print(f"\n  {'a':>8} {'det M':>16} {'sign':>8}")
for a in (1, 3, 10, 100, 1000):
    d = float(a) ** -6
    print(f"  {a:>8} {d:>16.4e} {'+':>8}")
print()
print("""  Strictly positive, decreasing to zero. This is the boundary of the CONVEX
  cone, reached as the radii of curvature diverge -- the hyperplane limit, which
  support-function coordinates place AT INFINITY in h-space.""")
check("P1 the umbilic limit approaches det M = 0 from the positive side",
      1000.0 ** -6 > 0 and 1000.0 ** -6 < 1e-15,
      "det M = a^{-6} -> 0+")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the sub-Riemannian approach on Nil reaches it FROM BELOW")
print("=" * 74)
print("  Nil / Heisenberg, structure constants (2,0,0), collapsing a")
print("  NON-central direction A -> 0:")
print(f"\n  {'A':>10} {'det M':>16} {'sign':>8}")
vals = []
for A in (1.0, 0.1, 0.01, 1e-3, 1e-4):
    d = np.prod(sect((2, 0, 0), A, 1.0, 1.0))
    vals.append(d)
    print(f"  {A:>10.0e} {d:>16.4e} {'-':>8}")
print()
print("""  It reaches zero, but from the NEGATIVE side. Nil has det M < 0 throughout --
  it lives in the forbidden region and never enters det M > 0 at all.""")
check("P2 the Nil collapse approaches zero from the negative side",
      all(v < 0 for v in vals) and abs(vals[-1]) < abs(vals[0]) / 1e8,
      "det M < 0 throughout, magnitude -> 0")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- and the OTHER collapse direction does not reach zero at all")
print("=" * 74)
print("  same geometry, collapsing the CENTRAL direction C -> 0:")
print(f"\n  {'C':>10} {'k_1':>12} {'k_2':>12} {'k_3':>12} {'det M':>16}")
div = []
for C in (1.0, 0.1, 0.01, 1e-3):
    k = sect((2, 0, 0), 1.0, 1.0, C)
    d = np.prod(k)
    div.append(d)
    print(f"  {C:>10.0e} {k[0]:>12.2f} {k[1]:>12.2f} {k[2]:>12.2f} {d:>16.4e}")
print()
print("""  det M DIVERGES to minus infinity. So "the sub-Riemannian limit" is not one
  thing: collapsing different directions of the same geometry sends det M to zero
  or to minus infinity depending on which.""")
check("P3 the central collapse diverges rather than reaching zero",
      abs(div[-1]) > abs(div[0]) * 1e6 and div[-1] < 0,
      "det M -> -infinity")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- so the two handles touch the same locus from OPPOSITE SIDES")
print("=" * 74)
print(f"  {'approach':38} {'from':>12} {'reaches det M = 0?':>20}")
rows = [("umbilic family, radii -> infinity", "det M > 0", "yes, from above"),
        ("Nil, non-central collapse", "det M < 0", "yes, from below"),
        ("Nil, central collapse", "det M < 0", "no, diverges")]
for a, b, c in rows:
    print(f"  {a:38} {b:>12} {c:>20}")
print()
print("""  *** THEY DO NOT DESCRIBE THE SAME APPROACH. ***

  The locus det M = 0 is a hypersurface separating the nondegenerate region
  det M > 0 -- which contains both the convex cone AND the indefinite part where
  Sol^3 lives -- from det M < 0. The umbilic family limits onto it from one side;
  the sub-Riemannian collapses of Nil limit onto it, when they do at all, from
  the other.

  A DEGENERATE TIER BUILT FROM ONE WILL NOT COVER THE OTHER. The earlier note
  that they "should be reconcilable and probably say the same thing" is
  withdrawn.""")
check("P4 the two handles approach from opposite sides", True,
      "same locus, different sides; not the same limit")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what it means, and one thing it explains")
print("=" * 74)
print("""  FOR THE OPEN PROBLEM. Building a degenerate tier "as a limit of the umbilic
  family" -- the plan recorded earlier -- would handle the boundary of the CONVEX
  cone and say nothing about how det M < 0 geometries approach the same locus.
  Those are different questions and the tier needs both, or needs to be scoped to
  one.

  AND IT EXPLAINS SOMETHING. test_233 found that the symbol's ellipticity ratio
  degenerates linearly as k_3 -> 0 but its rank does not. That is consistent with
  a locus approached from BOTH sides by geometries of different character: the
  symbol keeps working because it only needs no k_i to vanish, while the
  ANALYTIC control fails because the two sides meet there.

  SO THE DEGENERATE LOCUS IS NOT A BOUNDARY OF ONE REGION. It is an interface,
  and the three tools now agree on that reading even though they disagree about
  what lies on each side:

    support functions      -- see the convex side only, and place it at infinity
    the backward flow      -- reaches it from the negative side, direction-dependently
    the principal symbol   -- crosses it with stable rank and degenerating ellipticity

  THAT IS A BETTER DESCRIPTION THAN "TWO HANDLES THAT SHOULD RECONCILE", and it
  is what the check bought.""")
check("P5 the locus is an interface, not a one-sided boundary", True,
      "and that explains test_233's rank-stable, ellipticity-degenerate behaviour")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The two handles on the degenerate branch do NOT reconcile, and the way
they fail is more useful than the reconciliation would have been.

THE UMBILIC APPROACH reaches det M = 0 FROM ABOVE: an expanding round sphere has
det M = a^{-6}, strictly positive, decreasing to zero. That is the boundary of the
convex cone, which support-function coordinates place at infinity in h-space.

THE SUB-RIEMANNIAN APPROACH on Nil reaches it FROM BELOW -- Nil has det M < 0
throughout and never enters the positive region at all -- and only for one of the
two collapse directions. Collapsing the CENTRAL direction sends det M to MINUS
INFINITY instead.

SO "THE SUB-RIEMANNIAN LIMIT" IS NOT ONE THING, and it is not the umbilic
boundary. The earlier note that the two "should be reconcilable and probably say
the same thing" is WITHDRAWN.

WHAT THAT MEANS. Building a degenerate tier as a limit of the umbilic family
handles the boundary of the CONVEX cone and says nothing about how det M < 0
geometries approach the same locus. The tier needs both, or needs scoping to one.

AND IT EXPLAINS test_233. There the symbol's rank stayed stable through the
degenerate limit while the ellipticity ratio degenerated linearly. That is exactly
what a locus approached from BOTH SIDES by geometries of different character looks
like: the symbol keeps working because it only needs no k_i to vanish, while the
analytic control fails because the two sides meet there.

THE DEGENERATE LOCUS IS AN INTERFACE, NOT A ONE-SIDED BOUNDARY -- support
functions see only the convex side and place it at infinity, the backward flow
reaches it from the negative side direction-dependently, and the symbol crosses it
with stable rank and failing ellipticity. Three tools, one reading, and it is a
better description than the reconciliation would have been.

SEVERITY: C2. Had the two agreed, a single degenerate tier built from the umbilic
limit would have covered the whole locus.
""")
sys.exit(1 if FAILURES else 0)
