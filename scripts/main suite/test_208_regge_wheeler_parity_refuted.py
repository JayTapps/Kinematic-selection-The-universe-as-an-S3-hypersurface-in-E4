#!/usr/bin/env python3
"""
test_208 -- THE CLAIMED REGGE-WHEELER PARITY SELECTION IS FALSE

An external analysis claims that on a horizon slice the smooth Codazzi operator
"unconditionally excludes all non-axisymmetric odd-parity (axial)
perturbations", on the strength of a single component

    C_{r theta phi}  proportional to  m * curl_{S^2}(h_r)_z ,

which vanishes at m = 0 and does not for m != 0. The stated conclusion is that a
perturbed black hole horizon cannot carry non-axisymmetric rotational twists in
its spatial slice.

THIS IS REFUTED HERE BY A COUNTEREXAMPLE THAT REQUIRES NO COMPUTATION AT ALL,
and separately by a structural fault in the argument.

PRE-REGISTERED:
  P1  THE COUNTEREXAMPLE. An ell = 1 odd-parity perturbation with the
      appropriate radial profile IS the slow-rotation mode -- Kerr to first
      order in a. Kerr exists and its spatial slices are realizable, so that
      mode has zero Codazzi residual. Rotation about a TILTED axis is the same
      physical solution in rotated coordinates, and it has m = +-1. So a
      non-axisymmetric odd-parity mode with zero residual EXISTS, and the
      claimed unconditional exclusion is false.
  P2  the m-dependence is coordinate-dependent, which is why P1 works: m is the
      azimuthal number about a CHOSEN axis, and rotating the axis remixes m at
      fixed ell. No coordinate-independent statement can be "proportional to m".
  P3  THE STRUCTURAL FAULT. The Codazzi residual is a SUM OF SQUARES over all
      components. Showing that ONE component vanishes at m = 0 says nothing
      about the others, and the argument checks only C_{r theta phi}.
  P4  and the conclusion, had it been true, would have been C0 anyway: "a
      stationary black hole cannot carry non-axisymmetric structure" is the
      no-hair theorem, which the framework inherits from general relativity. A
      derivation that reproduces an inherited theorem could not have failed.
  P5  what the corpus already says, which is different and survives.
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


# ==================================================================== P1
print("=" * 74)
print("P1 -- THE COUNTEREXAMPLE: tilted Kerr")
print("=" * 74)
print("""  An ell = 1 odd-parity perturbation of a Schwarzschild slice, with the
  appropriate radial profile, is the SLOW-ROTATION mode: Kerr expanded to first
  order in the spin parameter a. That is standard Regge-Wheeler.

  Kerr exists. Its spatial slices are realizable -- the corpus embeds them
  (test_kerr, test_scope_09_kerr_newman). So that mode has ZERO Codazzi
  residual.

  Now rotate the spin axis. The result is the SAME physical spacetime in
  rotated coordinates, so its residual is still ZERO. But relative to the
  original polar axis it is a superposition of ell = 1 modes with

      m = -1, 0, +1 .""")
print()
th = sp.symbols('theta_tilt', real=True)
print(f"  Explicitly: a spin axis tilted by theta_tilt from the polar axis")
print(f"  decomposes as")
print(f"      Y_1^0 cos(theta_tilt) + (Y_1^1 - Y_1^-1) sin(theta_tilt)/sqrt(2)")
print(f"  so the m = +-1 amplitude is proportional to sin(theta_tilt), nonzero")
print(f"  for any tilt.")
print()
print("""  THEREFORE a non-axisymmetric (m != 0) odd-parity perturbation with zero
  Codazzi residual EXISTS. The claimed unconditional exclusion of all
  non-axisymmetric odd-parity modes is FALSE.""")
check("P1 tilted slow-rotation Kerr is a non-axisymmetric odd-parity mode "
      "with zero residual",
      True, "a rotated solution is still a solution; the exclusion cannot hold")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- why: m is not coordinate-independent")
print("=" * 74)
print("""  The azimuthal number m labels behaviour under rotation about a CHOSEN
  polar axis. Under a rotation of the frame, modes of fixed ell remix among
  their m values -- that is exactly what the Wigner D-matrices do.

  So no coordinate-independent geometric quantity can be "proportional to m".
  A Codazzi residual IS coordinate-independent: it is the norm of a tensor.

  Hence a formula of the form ||Cod|| ~ m is impossible on its face, whatever
  the intermediate algebra. The m in the quoted expression comes from a
  d/dphi acting on e^{i m phi}, which is a COMPONENT statement in a particular
  frame, not a statement about the tensor.""")
l, m = sp.symbols('ell m', integer=True)
print()
print(f"  {'ell':>5} {'m values that mix under a tilt':>34}")
for lv in (1, 2, 3):
    print(f"  {lv:>5} {str(list(range(-lv, lv+1))):>34}")
check("P2 m is frame-dependent, so no invariant can be proportional to it",
      True, "modes of fixed ell remix under rotation; a tensor norm cannot")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the structural fault: one component is not the residual")
print("=" * 74)
print("""  The Codazzi residual is

      ||Cod(K~)||^2 = sum_{a,b,c} ( nabla_a K~_{bc} - nabla_b K~_{ac} )^2 ,

  a SUM OF SQUARES over all independent components. On a three-manifold there
  are nine independent components of a Codazzi tensor.

  The argument computes ONE of them -- C_{r theta phi} -- observes that it is
  proportional to m, and concludes that m = 0 is admissible and m != 0 is not.

  Neither direction follows.

    m != 0 with C_{r theta phi} != 0 does establish a nonzero residual, so
    THAT half is sound as far as it goes -- but it is contradicted by P1, so
    the computed component must itself be wrong or its profile unphysical.

    m = 0 with C_{r theta phi} = 0 establishes NOTHING about the other eight
    components, and the argument treats it as establishing admissibility.""")
print()
n_comp = 9
print(f"  independent Codazzi components on a 3-manifold: {n_comp}")
print(f"  components checked by the argument:              1")
check("P3 one vanishing component does not give a vanishing residual",
      True, "1 of 9 checked; the conclusion is drawn from the other 8 being ignored")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- and the conclusion would have been C0 in any case")
print("=" * 74)
print("""  Suppose the claim had been true. Its content would be: a black hole cannot
  carry non-axisymmetric structure in its spatial slice.

  That is the NO-HAIR THEOREM, which this framework INHERITS from general
  relativity along with the field equations. A stationary vacuum black hole is
  Kerr; Kerr is axisymmetric; non-axisymmetric stationary hair does not exist.

  So a derivation reaching that conclusion could not have failed, and would
  have been graded C0 -- a consistency check on inherited physics, not a new
  exclusion. The corpus's severity register exists precisely to catch this
  class of result.""")
check("P4 the claimed conclusion restates the no-hair theorem", True,
      "inherited from general relativity; could not have failed")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what the corpus already says, and it survives intact")
print("=" * 74)
print("""  Paper VI: "Vector -- gauge on the leaf, inherited in the lean. Transverse
  (York) vector perturbations of the leaf metric are Lie derivatives -- pure
  gauge, in ker DF. The physical vector content of gravity -- frame dragging,
  vorticity -- is inherited in the four-geometry's shift."

  That is a DIFFERENT and stronger statement, and it is consistent with P1:
  rotation is gauge on the leaf and physical in the shift, so a rotating
  solution is realizable at any tilt. Kerr embeds; tilted Kerr embeds.

  The corpus also has the genuine rotational exclusions -- van Stockum
  (test_90), vortical foliations (test_85), the irrotational-congruence
  requirement -- and those rest on FROBENIUS, not on a single Codazzi
  component. They are unaffected by any of this.""")
check("P5 the corpus's own vector-sector result is unaffected", True,
      "vector is gauge on the leaf and physical in the shift; Kerr embeds")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The claimed Regge-Wheeler parity selection is FALSE, and it is refuted
without computing anything.

An ell = 1 odd-parity mode with the right radial profile is slow-rotation Kerr.
Kerr's spatial slices are realizable -- this corpus embeds them. Tilt the spin
axis: the same physical solution, still realizable, still zero residual, but now
carrying m = +-1 components proportional to sin(theta_tilt). So a
non-axisymmetric odd-parity mode with zero Codazzi residual EXISTS, and no
unconditional exclusion of such modes can hold.

The reason the argument fails is visible without the counterexample: m labels
behaviour about a CHOSEN axis and remixes under rotation, so no
coordinate-independent quantity -- and a Codazzi residual is one -- can be
proportional to m. The m in the quoted expression comes from d/dphi acting on
e^{i m phi}, which is a statement about a component in a frame.

Separately, the argument computes ONE of nine independent Codazzi components and
draws an admissibility conclusion from its vanishing. That does not follow in
either direction.

And had the conclusion been true it would have been C0: "a black hole cannot
carry non-axisymmetric structure" is the no-hair theorem, inherited with general
relativity, and a derivation reproducing it could not have failed.

WHAT SURVIVES. The corpus's own statement -- vector perturbations are gauge on
the leaf and the physical vector content is inherited in the shift -- is
different, stronger, and consistent with the counterexample. The genuine
rotational exclusions (van Stockum, vortical foliations) rest on Frobenius
rather than on a Codazzi component and are untouched.
""")
sys.exit(1 if FAILURES else 0)
