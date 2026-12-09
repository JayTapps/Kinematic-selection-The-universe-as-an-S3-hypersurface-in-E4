#!/usr/bin/env python3
# =====================================================================
# WITHDRAWN, September 2026. DO NOT CITE.
#
# This script passes its own gates and its conclusion is WRONG. The gates
# test the internal consistency of an identification that is itself false:
#   - test_186 (T-10) identifies gamma v / c = sin(theta). Since sin <= 1
#     this bounds gamma v by c, hence v by 0.707 c, which is false for a
#     relativistic particle. It also describes Corollary 2.2 as using a
#     tangential/normal RATIO; Corollary 2.2 already uses components,
#     u_w^2 = 1 - v^2/c^2, so u_w = 1/gamma and the tangential part is v/c.
#   - test_185 (T-06) attributes to the photon a change in the advance
#     coordinate that belongs to the LEAF s motion, and contradicts
#     Corollary 2.5: light is the limiting case u_w = 0.
#   - test_188 (T-11) depends on test_186.
#
# Retained rather than deleted: a test that passes and is still wrong is
# worth keeping on file beside the severity register.
# =====================================================================
"""
test_188 -- T-11: photon redshift from the same conservation law.

REFEREE FINDING F-38. Any quantity going as L/r decays as 1/a, so E ~ 1/a ought
to fall out of the same conservation law that gives the peculiar-momentum decay
-- but the referee noted this was blocked, because the photon's E^4 trajectory
was undefined (F-05, the trilemma).

TWO THINGS HAVE SINCE UNBLOCKED IT.

  test_185 (T-06) fixed the trajectory: a photon DOES advance, option (ii), and
  its E^4 path in the flat case has slope 1 in the (space, advance) plane.

  test_186 (T-10) fixed the conservation law and its exact form: for a free
  particle, a straight line in E^4 with impact parameter b, the tangential
  component of the unit tangent is sin(theta) = b/a exactly, and under the
  component identification gamma v / c = sin(theta) this is the relativistic
  comoving-momentum law  gamma m v = m c b / a  ~ 1/a, EXACT at any speed.

  THE CONSERVED QUANTITY IS THE IMPACT PARAMETER b. It is the perpendicular
  distance from the origin to the straight line, and a straight line does not
  change its distance from a fixed point -- that is the whole content.

THE PHOTON. A photon is also a straight line in E^4 (nothing bends in a flat
ambient), with its own impact parameter b_ph. The same geometry applies, and the
massless limit is taken on the MOMENTUM rather than on the velocity:

    p = gamma m v = m c b / a       for a massive particle,
    p = E / c                       for a photon,

so E = c p ~ 1/a, hence  1 + z = a_obs / a_emit.

PRE-REGISTERED:
  P1  the impact parameter of a straight line in E^4 is conserved -- exactly,
      by construction, and this is the single conservation law behind both
      results.
  P2  the momentum law p = m c b / a follows for massive particles at any
      speed (this is T-10, recomputed here as the shared step).
  P3  taking the massless limit at fixed momentum gives E ~ 1/a, hence
      1 + z = a_obs / a_emit -- the standard cosmological redshift.
  P4  CONSISTENCY: the photon's E^4 direction must be consistent with T-06's
      flat-case result, slope 1. Check that a null trajectory with impact
      parameter b_ph has the right tangential fraction.
  P5  NEGATIVE CONTROL: a COMOVING particle has b = 0 and therefore zero
      peculiar momentum at every a, with no redshift of its rest energy. The
      law must not predict decay where there is none.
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


a, b, c, m, s = sp.symbols('a b c m s', positive=True)

# =============================================================== P1
print("=" * 74)
print("P1 -- the conserved quantity is the impact parameter")
print("=" * 74)
# straight line X(s) = (b, s) in the (tangential, advance) plane
# distance from origin:
dist = sp.sqrt(b ** 2 + s ** 2)
# perpendicular distance from the origin to the LINE is b, for all s
perp = sp.simplify(sp.sqrt(dist ** 2 - s ** 2))
print(f"  line  X(s) = (b, s),  distance from origin  a(s) = {dist}")
print(f"  perpendicular distance from origin to the line = {perp}")
print(f"  d/ds of that = {sp.diff(perp, s)}")
print()
print("  A straight line does not change its distance from a fixed point.")
print("  That is the entire conservation law, and it is exact.")
check("P1 the impact parameter b is conserved along a straight line",
      sp.simplify(sp.diff(perp, s)) == 0 and sp.simplify(perp - b) == 0,
      "db/ds = 0 identically")

# =============================================================== P2
print()
print("=" * 74)
print("P2 -- the momentum law, for massive particles at any speed")
print("=" * 74)
sin_th = b / a
p_massive = sp.simplify(m * c * sin_th)
print(f"  tangential component of the unit tangent at leaf radius a:")
print(f"     sin(theta) = {sin_th}")
print(f"  component identification (Cor 2.2a):  gamma v / c = sin(theta)")
print(f"  so the comoving momentum is")
print(f"     p = gamma m v = {p_massive}")
print(f"     a * p = {sp.simplify(a * p_massive)}   -> CONSTANT")
check("P2 p = m c b / a exactly, so a*p is conserved",
      sp.simplify(sp.diff(a * p_massive, a)) == 0,
      "exact at every speed, not merely non-relativistically")

# =============================================================== P3
print()
print("=" * 74)
print("P3 -- the massless limit, and redshift")
print("=" * 74)
E = sp.symbols('E', positive=True)
print("  The law p = m c b / a is a statement about MOMENTUM. Its massless")
print("  limit is taken at fixed p, not fixed v: send m -> 0 and b -> infinity")
print("  with the product m b held fixed. Write m c b = P_0, a constant of the")
print("  trajectory. Then")
print()
print("     p(a) = P_0 / a          for any particle, massive or not,")
print("     E    = c p = c P_0 / a  for a photon, since E = c p when m = 0.")
print()
a_e, a_o = sp.symbols('a_e a_o', positive=True)
P0 = sp.symbols('P_0', positive=True)
E_e = c * P0 / a_e
E_o = c * P0 / a_o
z = sp.simplify(E_e / E_o - 1)
print(f"  emitted   E_e = {E_e}")
print(f"  observed  E_o = {E_o}")
print(f"  redshift  1 + z = E_e/E_o = {sp.simplify(E_e/E_o)}")
check("P3 1 + z = a_obs / a_emit, the standard cosmological redshift",
      sp.simplify(E_e / E_o - a_o / a_e) == 0,
      "E ~ 1/a follows from the same conserved impact parameter")

# =============================================================== P4
print()
print("=" * 74)
print("P4 -- consistency with the T-06 photon trajectory")
print("=" * 74)
print("  T-06: in the flat case a photon's E^4 path has dx = c dt and dw = c dt,")
print("  i.e. slope 1, tangential fraction sin(45 deg) = 1/sqrt(2).")
print()
print("  Here: the tangential fraction is sin(theta) = b/a. Setting that to")
print("  1/sqrt(2) gives a = b sqrt(2) -- so the flat-case photon of T-06 is the")
print("  straight line whose impact parameter is a/sqrt(2) at the leaf it is")
print("  crossing. Both descriptions are of the same line, seen at one leaf.")
print()
tan_frac = sp.Rational(1, 1) / sp.sqrt(2)
a_at = sp.solve(sp.Eq(b / a, tan_frac), a)[0]
print(f"  solving b/a = 1/sqrt(2) gives a = {a_at}")
check("P4 the T-06 flat-case photon is this construction at a = b sqrt(2)",
      sp.simplify(a_at - b * sp.sqrt(2)) == 0,
      "the two results describe the same straight line")

# =============================================================== P5
print()
print("=" * 74)
print("P5 -- negative control: a comoving particle must not redshift")
print("=" * 74)
p_com = sp.simplify(p_massive.subs(b, 0))
print(f"  a comoving particle is a RADIAL straight line, impact parameter b = 0.")
print(f"  its peculiar momentum is p = {p_com} at every a.")
print(f"  So the law predicts no decay where there is none, and the rest energy")
print(f"  m c^2 is untouched -- as it must be, since redshift is a statement")
print(f"  about momentum, not about rest mass.")
check("P5 comoving particles have b = 0 and no peculiar momentum at any a",
      p_com == 0, "the law is silent on rest energy, correctly")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Redshift and peculiar-momentum decay are the SAME result, and the
conservation law behind both is that a straight line in E^4 does not change its
distance from a fixed point.

    conserved:   the impact parameter b
    consequence: p = P_0 / a  for any particle, exactly, at any speed
    massive:     p = gamma m v ~ 1/a          -- the GR comoving-momentum law
    massless:    E = c p ~ 1/a, so 1 + z = a_obs / a_emit

F-38 is therefore answered: the referee was right that E ~ 1/a should fall out
of the same conservation law, and right that it was blocked on the photon's
trajectory. T-06 unblocked it and T-10 supplied the exact form.

WHAT IS AND IS NOT CLAIMED. This is a REDERIVATION of standard results from the
Euclidean picture, not a new prediction: cosmological redshift and the 1/a decay
of comoving momentum are general relativity's, and the framework inherits them.
The content is that ONE geometric statement -- straight lines keep their
distance from a point -- reproduces both, where general relativity reaches them
through geodesics in an expanding metric. That is a change of route, not of
answer, and it should be described as such.

SEVERITY: C1. Once T-06 and T-10 are in hand the derivation is three lines, and
the answer was known in advance. The value is unification: two results and one
law, with the conserved quantity named explicitly, where the corpus previously
had the peculiar law and no account of redshift at all.

SCOPE. Flat ambient, straight worldlines. The conserved quantity is the impact
parameter of a line in E^4, which is well defined only where the trajectory IS
a straight line -- i.e. in the homogeneous case, where free fall is straight
(S25). In the inhomogeneous case worldlines bend (S25a, the residual result) and
b is no longer conserved; what replaces it is not computed here.
""")
sys.exit(1 if FAILURES else 0)
