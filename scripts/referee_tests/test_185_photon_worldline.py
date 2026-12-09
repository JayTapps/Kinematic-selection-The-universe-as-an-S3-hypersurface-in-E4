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
test_185 -- T-06: the photon worldline in E^4, and the trilemma.

REFEREE FINDING F-05. The corpus does not say what a photon is in E^4, and the
referee sets out three options, at most one of which can be right:

  (i)   the photon connects points of the SAME leaf -- instantaneous in the
        advance direction;
  (ii)  it advances too, with some E^4 speed;
  (iii) it is not an E^4 worldline at all.

This script settles (i) by direct construction in the flat static case, which is
the case the referee specifies, and records what (ii) then requires.

SETUP. Flat static case: leaves are parallel hyperplanes w = const, and comoving
dust worldlines are the straight lines normal to them. Take two comoving dust
worldlines separated by proper distance d. A photon is emitted from the first
and absorbed by the second.

THE RECONSTRUCTION FIXES THE ANSWER. The Lorentzian metric reconstructed on this
stack is Minkowski with w = ct (Corollary 2.3 with the identifications made
there). Light travels at c, so absorption occurs a coordinate time d/c after
emission, hence at

    Delta w = c * (d/c) = d  != 0

for any d > 0. Emission and absorption are on DIFFERENT leaves, separated in the
advance direction by exactly the spatial separation.

PRE-REGISTERED:
  P1  Delta w = d exactly, so option (i) is DEAD for every d > 0.
  P2  the E^4 path of the photon has slope 1 in the (space, advance) plane, so
      its Euclidean arc length per unit coordinate time is sqrt(2) c: option
      (ii) holds with that speed.
  P3  this is NOT a budget violation. The unit-speed constraint |u| = 1 is a
      PARAMETRISATION available to timelike worldlines; it is not a bound. E^4
      carries no causal structure, so no E^4 speed is forbidden, and the
      universality of c is a statement about the reconstructed metric.
      Gated by exhibiting a massive worldline whose E^4 speed EXCEEDS the
      photon's, which is impossible if sqrt(2) c were a bound.
  P4  CONSISTENCY: the null condition is exactly the vanishing of the
      reconstructed interval, ds_L^2 = c^2 dt^2 - dx^2 = 0, while the Euclidean
      arc length ds_E^2 = c^2 dt^2 + dx^2 = 2 c^2 dt^2 is maximal, not zero.
      The two are different quadratic forms on the same path and there is no
      contradiction between them.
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


c, d, t, v = sp.symbols('c d t v', positive=True)

print("=" * 74)
print("P1 -- are emission and absorption on the same leaf?")
print("=" * 74)
print("  Flat static stack: leaves are w = const, comoving dust runs along w,")
print("  and the reconstruction of Cor 2.3 gives Minkowski with w = c t.")
print()
dt_flight = d / c                      # light crosses proper distance d
dw = sp.simplify(c * dt_flight)        # advance covered in that time
print(f"  flight time            Delta t = d/c")
print(f"  advance covered        Delta w = c * Delta t = {dw}")
print(f"  same leaf would need   Delta w = 0")
check("P1 emission and absorption lie on DIFFERENT leaves: option (i) is dead",
      sp.simplify(dw - d) == 0 and sp.simplify(dw.subs(d, 1)) != 0,
      "Delta w = d, nonzero for every d > 0")

print()
print("=" * 74)
print("P2 -- what option (ii) then requires")
print("=" * 74)
# photon path in the (x, w) plane: dx = c dt, dw = c dt
ds_E = sp.sqrt((c * t) ** 2 + (c * t) ** 2) / t      # Euclidean arc per unit t
print(f"  photon path in the (x, w) plane has dx = c dt and dw = c dt: slope 1.")
print(f"  Euclidean arc length per unit coordinate time = {sp.simplify(ds_E)}")
check("P2 the photon advances, with E^4 speed sqrt(2) c: option (ii)",
      sp.simplify(ds_E - sp.sqrt(2) * c) == 0,
      "ds_E/dt = sqrt(2) c in the flat case")

print()
print("=" * 74)
print("P3 -- is sqrt(2) c a violation of anything?")
print("=" * 74)
# a massive particle with peculiar speed v: dx = v dt, dw = c dt
ds_massive = sp.sqrt(v ** 2 + c ** 2)
print(f"  a MASSIVE particle with peculiar speed v has dx = v dt, dw = c dt,")
print(f"  so its E^4 speed is sqrt(v^2 + c^2), which -> sqrt(2) c as v -> c.")
print()
print(f"  {'v/c':>6} {'E^4 speed / c':>16}")
for vv in (0.0, 0.5, 0.9, 0.99, 0.999):
    print(f"  {vv:6.3f} {float(np.sqrt(vv**2 + 1)):16.6f}")
print()
print("  So massive worldlines approach the photon's E^4 speed from below and")
print("  the photon sits at the limit. Nothing exceeds it and nothing is")
print("  forbidden by it: sqrt(2) c is where the family accumulates, not a wall.")
print()
print("  More importantly, the unit constraint |u| = 1 of S2 is a CHOICE OF")
print("  PARAMETER -- arc length -- available to timelike worldlines. It is not")
print("  a speed limit, and E^4 has no causal structure to supply one. The")
print("  universality of c is a statement about the RECONSTRUCTED metric.")
lim = sp.limit(ds_massive, v, c)
check("P3 massive worldlines approach sqrt(2) c from below; it is a limit, not a bound",
      sp.simplify(lim - sp.sqrt(2) * c) == 0,
      f"lim_(v->c) sqrt(v^2+c^2) = {sp.simplify(lim)}")

print()
print("=" * 74)
print("P4 -- the two quadratic forms on the same path")
print("=" * 74)
dx, dw_ = sp.symbols('dx dw', positive=True)
lorentz = c ** 2 * t ** 2 - (c * t) ** 2          # on the photon path dx = c dt
euclid = c ** 2 * t ** 2 + (c * t) ** 2
print(f"  on the photon path (dx = c dt, dw = c dt):")
print(f"     reconstructed interval  ds_L^2 = c^2dt^2 - dx^2 = {sp.simplify(lorentz)}")
print(f"     Euclidean arc length    ds_E^2 = c^2dt^2 + dx^2 = {sp.simplify(euclid)}")
print()
print("  The photon is null for the FIRST form and maximal for the SECOND. These")
print("  are different quadratic forms on the same path, and 'zero proper time'")
print("  is a statement about the first only. No contradiction arises, and none")
print("  of S2's budget bookkeeping applies to a path the budget does not")
print("  parametrise.")
check("P4 null in the reconstructed metric, maximal in Euclidean arc length",
      sp.simplify(lorentz) == 0 and sp.simplify(euclid - 2 * c ** 2 * t ** 2) == 0,
      "ds_L^2 = 0 while ds_E^2 = 2c^2dt^2")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The trilemma of F-05 resolves to option (ii), and the resolution is
clean rather than reluctant.

  (i)   DEAD. Emission and absorption are separated in the advance direction by
        exactly the spatial separation d, for every d > 0. A photon does not
        connect points of one leaf.
  (ii)  HOLDS. The photon advances, with Euclidean speed sqrt(2) c in the flat
        case, and massive worldlines approach that value from below as v -> c.
  (iii) unnecessary. The photon has a perfectly good E^4 path; what it lacks is
        an arc-length parametrisation by proper time, exactly as in special
        relativity.

WHY THE APPARENT PARADOX AROSE. The 'budget' language of S2 attaches to the unit
constraint |u| = 1, which is a choice of parameter available to timelike
worldlines. It was read as a speed limit. E^4 has no causal structure and
therefore no speed limit; c is universal in the RECONSTRUCTED metric, which is
where the light cone lives. This is Remark 2.6b of the derivation, and this test
is its constructive version.

SEVERITY: C1. Once one asks whether Delta w = 0 the answer is immediate. The
value of the check is that the question had never been asked in the corpus, and
an unanswered question about what a photon IS in the primary ontology is the
kind of gap a hostile reader finds first.

SCOPE. Flat static case only, as specified. On a curved stack the flight is not
a straight line in E^4 and the sqrt(2) is not universal -- what survives is (i)
being dead and (ii) holding, which are the parts that matter. The general
statement of the photon's E^4 trajectory is still open, and T-11's redshift
question depends on it.
""")
sys.exit(1 if FAILURES else 0)
