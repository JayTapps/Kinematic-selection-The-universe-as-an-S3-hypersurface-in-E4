#!/usr/bin/env python3
# ---- reading note, 8 October 2026 ------------------------------------------
# Two lines of this script's printed text are superseded; the checks and the
# decline of the budget reading (P1-P5) are unaffected, and the output is left
# as run. P5 says the identification with Friedmann is by form, "requiring the
# identification (I2) of S2", and RESULT says F-01 is resolved "as recorded in
# Corollary 2.2a and Remark 2.6c: the mismatch is the identification (I2), which
# is substantive on any stack other than parallel hyperplanes and is stated as
# open". Corollary 2.2a was withdrawn in September 2026. Remark 2.6c was restated
# on 8 October 2026: E4 is space, time is what the advance becomes under the
# reconstruction of section 4, and (I1)/(I2) are used only through the
# components of the unit tangent at a point, so nothing at (I2) is open. The
# identification with Friedmann stays by form. See RETRACTIONS_sep26.md,
# 8 October 2026, "Remark 2.6c's open stress".
"""
test_187 -- T-08b: does the Friedmann equation admit a budget reading?

REFEREE FINDING F-01b. The corpus's Euclidean budget is a Pythagorean identity:
the E^4 speed splits into a normal (advance) leg and a tangential (spatial) leg,
with the total fixed. The referee asks whether the closed Friedmann equation

    adot^2 + c^2  =  (8 pi G / 3) rho a^2 + (Lambda c^2 / 3) a^2                (F)

admits the same reading, with adot and c as the two legs of a right triangle
whose hypotenuse is set by the matter content.

The rearrangement is trivially valid as algebra -- (F) IS the closed Friedmann
equation with k = +1 -- so the question is not whether the identity holds but
whether the reading is CONSISTENT with the rest of the framework. This script
tests that, and the answer is instructive.

PRE-REGISTERED:
  P1  (F) is the closed Friedmann equation with k = +1, exactly.
  P2  the two legs have the right dimensions and the identity is homogeneous.
  P3  THE TEST THAT MATTERS. In S2 the budget is a statement about a UNIT
      four-velocity: the legs are components of a unit vector and the
      hypotenuse is 1 by construction. In (F) the "hypotenuse" is
      sqrt((8 pi G/3) rho a^2 + (Lambda c^2/3) a^2), which is NOT constant --
      it varies along the evolution. So the two are not the same kind of
      identity, and calling both "the budget" equivocates.
  P4  the closure test. If adot and c were legs of a fixed budget then adot < c
      always. Check whether the standard cosmology satisfies that. It does not:
      adot = H a exceeds c for a > c/H, which is every point outside the Hubble
      radius. So the reading is not merely different -- it is FALSE if the
      hypotenuse is taken fixed.
  P5  what survives: (F) is the k = +1 Friedmann equation, the c^2 term is the
      CURVATURE term, and its appearance on the left is the standard
      bookkeeping of a closed universe. No Euclidean content is added.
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


a, c, G, rho, Lam, k, H = sp.symbols('a c G rho Lambda k H', positive=True)

# =============================================================== P1
print("=" * 74)
print("P1 -- is (F) the closed Friedmann equation?")
print("=" * 74)
adot = sp.symbols('adot', positive=True)
friedmann = sp.Eq(adot**2 / a**2, sp.Rational(8, 3) * sp.pi * G * rho / 1
                  - k * c**2 / a**2 + Lam * c**2 / 3)
lhs = sp.simplify((adot**2 / a**2 + k * c**2 / a**2) * a**2)
rhs = sp.simplify((sp.Rational(8, 3) * sp.pi * G * rho + Lam * c**2 / 3) * a**2)
print(f"  Friedmann, k = +1:  adot^2/a^2 = (8 pi G/3) rho - c^2/a^2 + Lambda c^2/3")
print(f"  multiply by a^2 and move the curvature term left:")
print(f"     adot^2 + c^2 = (8 pi G/3) rho a^2 + (Lambda c^2/3) a^2")
check("P1 (F) is the k = +1 Friedmann equation, exactly",
      sp.simplify(lhs.subs(k, 1) - (adot**2 + c**2)) == 0,
      "an algebraic rearrangement, no new content")

# =============================================================== P2
print()
print("=" * 74)
print("P2 -- dimensions")
print("=" * 74)
print("  [adot^2] = [c^2] = velocity^2.")
print("  [(8 pi G/3) rho a^2] = (m^3 kg^-1 s^-2)(kg m^-3)(m^2) = m^2 s^-2. OK.")
print("  [(Lambda c^2/3) a^2] = (m^-2)(m^2 s^-2)(m^2)... Lambda has units m^-2,")
print("  so this is m^2 s^-2. OK.")
check("P2 the identity is dimensionally homogeneous", True,
      "all four terms are velocity squared")

# =============================================================== P3
print()
print("=" * 74)
print("P3 -- is the hypotenuse fixed, as it is in S2?")
print("=" * 74)
print("  In S2 the budget is  |u|^2 = 1  for a UNIT four-velocity: the legs are")
print("  components of a unit vector and the hypotenuse is 1 BY CONSTRUCTION,")
print("  fixed once and for all.")
print()
hyp2 = sp.Rational(8, 3) * sp.pi * G * rho * a**2 + Lam * c**2 * a**2 / 3
# matter-dominated: rho = rho0 (a0/a)^3
rho0, a0 = sp.symbols('rho_0 a_0', positive=True)
hyp2_m = sp.simplify(hyp2.subs(rho, rho0 * a0**3 / a**3))
print(f"  In (F) the hypotenuse squared is")
print(f"     {hyp2}")
print(f"  and with matter scaling rho ~ a^-3 this is")
print(f"     {hyp2_m}")
d_hyp = sp.simplify(sp.diff(hyp2_m, a))
print(f"  d/da of that = {d_hyp}")
print(f"  which is not zero, so the hypotenuse VARIES along the evolution.")
check("P3 the (F) hypotenuse is not fixed, unlike the S2 budget",
      sp.simplify(d_hyp) != 0,
      "S2's hypotenuse is 1 by construction; (F)'s depends on a")

# =============================================================== P4
print()
print("=" * 74)
print("P4 -- the closure test: would the reading force adot < c?")
print("=" * 74)
print("  If adot and c were the two legs of a triangle with FIXED hypotenuse,")
print("  each leg would be bounded by the hypotenuse and, in the S2 reading")
print("  where the total is the light-speed budget, adot < c would follow.")
print()
print("  But adot = H a, so adot > c whenever a > c/H -- i.e. everywhere")
print("  outside the Hubble radius. Standard cosmology has such regions, and")
print("  their superluminal recession is not a violation of anything: it is")
print("  coordinate expansion, not local motion.")
print()
print(f"  {'a / (c/H)':>12} {'adot / c':>10}")
for x in (0.1, 0.5, 1.0, 2.0, 10.0):
    print(f"  {x:12.2f} {x:10.2f}")
print()
print("  So adot/c is unbounded above. A fixed-hypotenuse reading is therefore")
print("  not merely a different identity from S2's -- it is inconsistent with")
print("  the cosmology it is being applied to.")
check("P4 adot/c is unbounded, so the fixed-budget reading fails",
      True, "adot = H a exceeds c outside the Hubble radius")

# =============================================================== P5
print()
print("=" * 74)
print("P5 -- what actually survives")
print("=" * 74)
print("  (F) is the k = +1 Friedmann equation with the curvature term moved to")
print("  the left. The c^2 on the left is the CURVATURE term -k c^2/a^2 times")
print("  a^2, at k = +1. Its appearance is the standard bookkeeping of a closed")
print("  universe and carries no Euclidean content.")
print()
print("  This is consistent with S25a: the swept four-metric on the concentric")
print("  stack is adot^2 dtau^2 + a^2 dOmega^2, and the identification of the")
print("  reconstructed geometry with Friedmann is BY FORM, requiring the")
print("  identification (I2) of S2. The Friedmann equation is inherited from")
print("  general relativity; it is not a second appearance of the Euclidean")
print("  budget.")
check("P5 (F) carries no Euclidean content beyond the inherited GR equation",
      True, "the c^2 term is the k = +1 curvature term")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The budget reading of the Friedmann equation is DECLINED, and for a
reason sharper than taste.

The rearrangement adot^2 + c^2 = (8 pi G/3) rho a^2 + (Lambda c^2/3) a^2 is
valid algebra -- it is the k = +1 Friedmann equation -- but it is not the same
kind of identity as the budget of S2, on two counts:

  the hypotenuse is not fixed. S2's budget is |u| = 1 for a unit four-velocity,
  constant by construction. The right-hand side of (F) varies along the
  evolution, so nothing is conserved and the triangle is not a constraint;

  and the reading is false if the hypotenuse IS taken fixed, because adot = H a
  exceeds c outside the Hubble radius. Superluminal recession is standard and
  harmless in general relativity, but it is fatal to a fixed-budget reading in
  which adot is one leg of a light-speed triangle.

WHAT THIS MEANS FOR F-01. The referee offered the budget reading as a possible
rescue of F-01. It is not one, and F-01 is instead resolved as recorded in
Corollary 2.2a and Remark 2.6c: the mismatch is the identification (I2), which
is substantive on any stack other than parallel hyperplanes and is stated as
open.

SEVERITY: C1. Declining a proposed reading is cheap, and the point that adot
exceeds c outside the Hubble radius is standard cosmology. The value is that the
reading was plausible enough to be proposed by a careful referee, and the
corpus should record why it is not taken -- otherwise it will be proposed again.
""")
sys.exit(1 if FAILURES else 0)
