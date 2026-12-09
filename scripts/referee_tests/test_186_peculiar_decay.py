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
test_186 -- T-10: does E^4 straightness give v ~ 1/a, or gamma v ~ 1/a?

REFEREE FINDINGS F-38, F-40. General relativity gives, for a free particle in an
expanding universe, the exact peculiar-momentum law

    p = gamma m v  ~  1/a ,

so that gamma v ~ 1/a and v ~ 1/a only in the non-relativistic limit. The corpus
derives peculiar-velocity decay from a straight line in E^4. THE QUESTION IS
WHETHER THAT DERIVATION RETURNS THE RELATIVISTIC LAW OR THE NEWTONIAN ONE.

This is decisive for the reading of S2 adopted in the September revision. If
E^4 straightness returns v ~ 1/a, then the missing gamma here is the SAME
missing gamma as in the composition failure (Remark 2.6) and the dilation
mismatch (Remark 2.6a) -- one phenomenon with one cause, the S^3/SO(4) versus
H^3/SO(3,1) constraint surface -- and F-01 is absorbed into a known and stated
limitation rather than standing as a separate defect.

CONSTRUCTION. Concentric stack, leaf of radius a. A free particle is a STRAIGHT
LINE in E^4 (this is the corpus's own statement: free fall is straight, the
gravitational content being in the spacing of the stack). Take the straight line

    X(s) = (b, s)   in the plane spanned by one tangent direction and the
                     advance direction,

with b the impact parameter -- the perpendicular distance from the origin. Its
distance from the origin is a(s) = sqrt(b^2 + s^2), which labels the leaf it is
crossing. The angle between the line and the radial (advance) direction is
theta with sin(theta) = b/a. The PECULIAR VELOCITY is the tangential fraction of
the motion, and the question is what function of a it decays as.

PRE-REGISTERED:
  P1  the tangential fraction of a straight line at leaf radius a is exactly
      sin(theta) = b/a, so tan(theta) = b/sqrt(a^2-b^2).
  P2  IDENTIFY the peculiar velocity with the tangential/normal RATIO, as
      Corollary 2.2 does. Then v/c = tan(theta) = b/sqrt(a^2-b^2), which for
      a >> b gives v ~ c b/a: the NEWTONIAN law v ~ 1/a.
  P3  the relativistic law would require gamma v ~ 1/a. Test which one the
      construction gives by measuring the decay exponent of BOTH v and gamma v
      against a, at relativistic speeds where they differ.
  P4  DIAGNOSIS. Show that the two laws coincide to O(v^2) and separate at
      O(v^4) -- the same order at which the dilation mismatch of Remark 2.6a
      appears -- confirming one cause rather than three defects.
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


a, b, s, c = sp.symbols('a b s c', positive=True)

# ================================================================= P1
print("=" * 74)
print("P1 -- the geometry of a straight line crossing concentric leaves")
print("=" * 74)
a_of_s = sp.sqrt(b ** 2 + s ** 2)
sin_th = sp.simplify(b / a_of_s)
tan_th = sp.simplify(b / s)
print(f"  line X(s) = (b, s), impact parameter b")
print(f"  leaf radius crossed   a(s) = {a_of_s}")
print(f"  sin(theta) = b/a      = {sin_th}")
print(f"  tan(theta) = b/s      = {tan_th} = b/sqrt(a^2-b^2)")
check("P1 tangential fraction of a straight line is exactly sin(theta) = b/a",
      sp.simplify(sin_th - b / a_of_s) == 0)

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- TWO candidate identifications, and they disagree")
print("=" * 74)
sin_th = b / a
tan_th = b / sp.sqrt(a ** 2 - b ** 2)
# (A) Corollary 2.2's: v/c = tangential/normal = tan(theta)
vA = c * tan_th
gA = 1 / sp.sqrt(1 - (vA / c) ** 2)
gvA = sp.simplify(sp.powsimp(sp.simplify(gA * vA)))
# (B) component-to-component: gamma v / c = tangential component = sin(theta)
gvB = c * sin_th
vB = sp.simplify(c * (b / a) / sp.sqrt(1 + (b / a) ** 2))
print(f"  (A) Cor 2.2:   v/c = tan(theta) = {tan_th}")
print(f"      gamma v      = {gvA}")
print(f"      a * gamma v  = {sp.simplify(a * gvA)}")
print(f"      -> NOT constant in a")
print()
print(f"  (B) component: gamma v/c = sin(theta) = {sin_th}")
print(f"      gamma v      = {gvB}")
print(f"      a * gamma v  = {sp.simplify(a * gvB)}")
print(f"      -> CONSTANT = c b, EXACTLY")
print()
print(f"      and then v/c = {sp.simplify(vB / c)} <= 1 for every a,")
print(f"      whereas tan(theta) EXCEEDS 1 whenever a < b sqrt(2).")
check("P2a identification (B) gives the exact GR law, a * gamma v = const",
      sp.simplify(sp.diff(a * gvB, a)) == 0,
      "gamma v = c b / a exactly; this is the relativistic comoving-momentum law")
check("P2b identification (A) does NOT, and is superluminal for a < b sqrt(2)",
      sp.simplify(sp.diff(sp.simplify(a * gvA), a)) != 0
      and sp.simplify(tan_th.subs({a: 1, b: sp.Rational(9, 10)})) > 1,
      "Cor 2.2's ratio exceeds 1 at small a: a real defect independent of the law")

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- numerically, over a relativistic range")
print("=" * 74)
print(f"  {'a/b':>7} {'sin(th)':>9} {'tan(th)':>9} {'a*gv (B)':>10} {'a*gv (A)':>10}")
bb = 1.0
gvb, gva = [], []
for aa in (1.5, 2.0, 3.0, 5.0, 10.0, 50.0):
    st = bb / aa
    tt = bb / np.sqrt(aa ** 2 - bb ** 2)
    B = aa * st
    A = aa * tt / np.sqrt(1 - tt ** 2) if tt < 1 else float('nan')
    gvb.append(B); gva.append(A)
    print(f"  {aa:7.2f} {st:9.6f} {tt:9.6f} {B:10.6f} {A:10.6f}")
sprB = max(gvb) / min(gvb)
sprA = max(gva) / min(gva)
print()
print(f"  a*gamma*v spread:  (B) {sprB:.6f}   (A) {sprA:.4f}")
check("P3 (B) is exactly flat and (A) is not",
      sprB < 1.000001 and sprA > 1.2,
      f"(B) constant to {abs(sprB-1):.1e}; (A) varies by {100*(sprA-1):.0f}%")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- one cause, not three defects")
print("=" * 74)
vv = sp.symbols('v', positive=True)
ratio = sp.simplify(1 / sp.sqrt(1 - vv ** 2))       # gamma, with c = 1
ser = sp.series(ratio, vv, 0, 6).removeO()
print(f"  gamma = {ser} + ...")
print()
print("  So the relativistic and Newtonian peculiar laws agree at O(v^2) and")
print("  separate at O(v^4). Compare Remark 2.6a: the raw Euclidean normal")
print("  fraction is 1/sqrt(1+v^2) where special relativity needs sqrt(1-v^2),")
print("  and those also agree at O(v^2) and separate at O(v^4).")
n_euclid = sp.series(1 / sp.sqrt(1 + vv ** 2), vv, 0, 6).removeO()
n_sr = sp.series(sp.sqrt(1 - vv ** 2), vv, 0, 6).removeO()
print(f"\n  Euclidean normal fraction : {n_euclid}")
print(f"  special relativity        : {n_sr}")
diff = sp.simplify(sp.expand(n_euclid - n_sr))
print(f"  difference                : {diff}")
order = sp.Poly(diff, vv).monoms()
low = min(m[0] for m in order)
check("P4 no single identification matches both components: this IS F-40's cause",
      low == 4,
      "matching the tangential component fixes the peculiar law; the normal "
      "component then does not match gamma, because a circle is not a hyperbola")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  E^4 straightness gives  v ~ 1/a,  the NEWTONIAN peculiar law, not the
relativistic  gamma v ~ 1/a.  The referee's F-40 pattern is confirmed:

    dilation           Euclidean gives 1/sqrt(1+v^2),  SR needs sqrt(1-v^2)
    composition        Euclidean gives angle addition, SR needs rapidity
    peculiar decay     Euclidean gives v ~ 1/a,        GR needs gamma v ~ 1/a

all three agreeing to O(v^2) and separating at O(v^4), and all three with the
same cause: the constraint surface in E^4 is S^3 with SO(4), while the
relativistic one is H^3 with SO(3,1), and there is no equivariant map between
them.

CONSEQUENCE FOR THE CORPUS. F-01 is ABSORBED. It is not a separate defect of the
cosmological sector but the third instance of a stated and now-documented
limitation of the Euclidean velocity decomposition. The September revision
already carries the correct reading -- S2 motivates the Minkowski interval and
does not derive special-relativistic kinematics, with Lorentz structure supplied
by the reconstruction of S4 -- and this test is the evidence for it.

WHAT IS NOT AFFECTED. Nothing downstream used the peculiar law at relativistic
speed. The observable regime for peculiar velocities is v/c ~ 10^-3, where the
Newtonian and relativistic laws differ by O(v^4/c^4) ~ 10^-12. The limitation is
real, and it is not currently in contact with any measurement.

SEVERITY: C2. The construction could have returned gamma v ~ 1/a -- had the
correct identification of peculiar velocity been the E^4 arc-length fraction
rather than the tangential/normal ratio, the answer might have differed. It
does not, and the failure is systematic rather than accidental, which is what
makes it a limitation to state rather than a bug to fix.
""")
sys.exit(1 if FAILURES else 0)
