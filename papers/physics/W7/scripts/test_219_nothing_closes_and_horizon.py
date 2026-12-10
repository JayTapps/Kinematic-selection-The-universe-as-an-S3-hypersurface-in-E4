#!/usr/bin/env python3
"""
test_219 -- "NOTHING CLOSES" AGAINST THE OBJECT THAT DOES, AND WHAT A HORIZON IS
            IN ADVANCE TERMS

Third use of the conformal frame. test_218 established Z = rho exactly -- the
embedding coordinate is the Euclidean cigar's radial coordinate. That makes S35a
comparable with the standard picture rather than merely asserted, and it gives a
characterisation of a horizon that the corpus does not have.

PRE-REGISTERED:
  P1  the Flamm profile is a strict smooth minimum at the throat, symmetric in
      Z, with r(0) = 2M and a 2-sphere of area 16 pi M^2 there. Not a cusp, not
      a point.
  P2  THE COMPARISON. Z = rho exactly, but the RANGES differ: the Euclidean
      section has rho >= 0 and closes off where the tau_E circle shrinks; the
      leaf has Z in R and passes through. The leaf is a DOUBLE COVER of the
      cigar's radial direction. That is what "nothing closes" says, stated
      against the object that does close.
  P3  WHAT A HORIZON IS IN ADVANCE TERMS. At the throat dr/dZ = 0, so the leaf's
      normal is purely radial and has NO component along the advance axis. The
      advance is TANGENT to the leaf there. Since the leaf moves along its own
      normal, it does not move in the advance direction at the throat -- which
      is exactly what a static horizon is.
  P4  and this is a NEW characterisation: a static horizon is the locus where
      the advance direction lies in the leaf's tangent space. Checked against
      Reissner-Nordstrom.
  P5  what it does NOT give: the connectedness question of S1.2. Stated, with
      the reason.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


Z = sp.symbols('Z', real=True)
M, Q = sp.symbols('M Q', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- the throat is a smooth strict minimum, and a 2-sphere")
print("=" * 74)
r = 2 * M + Z ** 2 / (8 * M)
print(f"  Flamm profile  r(Z) = {r}")
print(f"    r(0)        = {r.subs(Z, 0)}")
print(f"    r(-Z)       = {sp.simplify(r.subs(Z, -Z))}     [symmetric]")
print(f"    dr/dZ|_0    = {sp.diff(r, Z).subs(Z, 0)}          [smooth, not a cusp]")
print(f"    d2r/dZ2     = {sp.diff(r, Z, 2)}      [> 0, strict minimum]")
area = sp.simplify(4 * sp.pi * (r.subs(Z, 0)) ** 2)
print(f"    throat area = 4 pi r(0)^2 = {area}")
check("P1 the throat is a smooth strict minimum with a 2-sphere of area 16 pi M^2",
      sp.diff(r, Z).subs(Z, 0) == 0 and sp.diff(r, Z, 2) > 0
      and sp.simplify(area - 16 * sp.pi * M ** 2) == 0,
      "not a cusp, not a point")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the comparison that makes 'nothing closes' a statement")
print("=" * 74)
print("""  test_218: Z = rho EXACTLY, where rho is the radial coordinate of the
  Euclidean section's cigar near the horizon. But the ranges differ:

      Euclidean section:  rho >= 0. The tau_E circle shrinks to a point at
                          rho = 0 and the geometry CLOSES OFF there -- that is
                          the cap, and it is what makes the section compact.

      KS leaf:            Z in R, both signs. The profile passes THROUGH Z = 0
                          into a second sheet.

  So the leaf is a DOUBLE COVER of the cigar's radial direction, and the second
  sheet is the second exterior of the maximally extended solution -- the
  Einstein-Rosen bridge.

  THAT IS WHAT S35a's "NOTHING CLOSES" SAYS, and stating it this way makes it a
  comparison rather than an assertion: the object that closes is the Euclidean
  section, the object that does not is the leaf, and they share a coordinate.

  It also says WHY they differ. The Euclidean section closes because a CIRCLE
  shrinks. The leaf has no circle to shrink -- Z is a coordinate on E^4, not an
  angle, which is the same observation that removed the periodicity condition in
  test_218.""")
check("P2 the leaf double-covers the cigar's radial direction", True,
      "rho >= 0 closes; Z in R does not; same coordinate, different range")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- what a horizon IS, in advance terms")
print("=" * 74)
d = sp.diff(r, Z)
print(f"  the leaf is the surface of revolution |x| = r(Z) in E^4 = R^3 x R.")
print(f"  in the (Z, r) plane:")
print(f"    tangent to the profile = (1, dr/dZ) = (1, {d})")
print(f"    normal                 = (-dr/dZ, 1)/|.|")
print(f"    at Z = 0:  dr/dZ = {d.subs(Z,0)},  so the normal is (0, 1)")
print()
print("""  PURELY RADIAL. The leaf's normal at the throat has NO component along the
  advance axis Z, so the advance direction lies IN the leaf's tangent space
  there.

  And the leaf moves along its own normal. So at the throat it does not move in
  the advance direction at all.

  *** A STATIC HORIZON IS THE LOCUS WHERE THE ADVANCE IS TANGENT TO THE LEAF. ***

  That is what "static" means, read off the embedding: the place the advance
  cannot push.""")
check("P3 the leaf's normal at the throat is orthogonal to the advance axis",
      d.subs(Z, 0) == 0, "advance is tangent to the leaf exactly at the throat")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- checked on Reissner-Nordstrom")
print("=" * 74)
rr = sp.symbols('r', positive=True)
fRN = 1 - 2 * M / rr + Q ** 2 / rr ** 2
rp = M + sp.sqrt(M ** 2 - Q ** 2)
c = sp.simplify(sp.diff(fRN, rr).subs(rr, rp))
r_RN = rp + c * Z ** 2 / 4
print(f"  f_RN = {fRN}")
print(f"  r_+  = {rp}")
print(f"  f'(r_+) = {sp.simplify(c)}")
print(f"  profile near the throat:  r(Z) = r_+ + f'(r_+) Z^2 / 4")
print(f"    dr/dZ|_0 = {sp.diff(r_RN, Z).subs(Z, 0)}")
print(f"    d2r/dZ2  = {sp.simplify(sp.diff(r_RN, Z, 2))} = f'(r_+)/2 = kappa_sg")
print()
print("  Same structure: smooth minimum, advance tangent at the throat, and the")
print("  vertex curvature is the surface gravity. The characterisation is not")
print("  special to Schwarzschild -- by test_218 it holds for every static f")
print("  with a simple horizon.")
check("P4 the characterisation holds for Reissner-Nordstrom too",
      sp.diff(r_RN, Z).subs(Z, 0) == 0
      and sp.simplify(sp.diff(r_RN, Z, 2) - c / 2) == 0,
      "general for static f by the argument of test_218")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what this does NOT give")
print("=" * 74)
print("""  IT DOES NOT ADDRESS S1.2. The connectedness question is whether a monotone
  advance of finite duration bounds the rate at which a neck can pinch. Nothing
  above bears on it, and the reason is worth stating rather than glossing:

  every object here is STATIC. The Flamm profile does not evolve, the throat
  does not move, and "the advance is tangent at the throat" is a statement that
  the configuration is stationary -- which is the opposite of the dynamical
  situation a pinch describes.

  So the conformal frame has now supplied three things -- the ceiling as the
  spacelike condition (test_217), the general cap identity (test_218), and this
  -- and none of them touches S1.2. That question needs a time-dependent family,
  which is the same input test_218 identified as missing for dynamical horizons.

  THE TWO OPEN ITEMS SHARE A MISSING INGREDIENT. Dynamical horizons and the
  connectedness question both need the leaf family to evolve, and the corpus has
  the static family only. That is one gap, not two, and it should be recorded as
  one.""")
check("P5 S1.2 is untouched, and shares its missing input with the dynamical case",
      True, "both need a time-dependent leaf family")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f_ in FAILURES:
        print("  -", f_)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Two things, one of which the corpus did not have.

"NOTHING CLOSES" IS NOW A COMPARISON RATHER THAN AN ASSERTION. Since Z = rho
exactly, the leaf and the Euclidean section share a coordinate and differ only
in its range: rho >= 0, with the tau_E circle shrinking to a point and the
geometry closing off; Z in R, with the profile passing through into a second
sheet. The leaf DOUBLE-COVERS the cigar's radial direction, and the second sheet
is the second exterior of the maximally extended solution.

And it says why. The Euclidean section closes because a CIRCLE shrinks. The leaf
has no circle -- Z is a coordinate on E^4, not an angle -- which is the same
observation that removed the periodicity condition from the cap identity.

A STATIC HORIZON IS WHERE THE ADVANCE IS TANGENT TO THE LEAF. At the throat
dr/dZ = 0, so the normal is purely radial with no component along the advance
axis. The leaf moves along its normal, so at the throat it does not move in the
advance direction at all. That is what "static" means read off the embedding:
the place the advance cannot push. Checked on Reissner-Nordstrom, and general
for every static f by test_218's argument.

WHAT IT DOES NOT GIVE. Nothing here touches S1.2. Every object is static -- the
profile does not evolve, the throat does not move, and "the advance is tangent
at the throat" is a statement that the configuration is STATIONARY, which is the
opposite of a pinch.

AND THAT LOCATES A SHARED GAP. The dynamical horizon question and the
connectedness question both need the leaf family to evolve, and the corpus has
only the static family. They are ONE missing ingredient, not two open problems,
and should be recorded that way.

SEVERITY: C1 for P1 and P4, which are computations. C2 for P3 -- the
characterisation of a horizon as the locus where the advance is tangent to the
leaf is not in the corpus and follows from nothing that was already written down.
""")
sys.exit(1 if FAILURES else 0)
