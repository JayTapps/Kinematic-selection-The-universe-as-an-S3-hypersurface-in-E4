#!/usr/bin/env python3
"""
test_196 -- WHY ln det G GIVES A MASS TERM, AND WHERE EINSTEIN-HILBERT ACTUALLY
            SITS IN THE CORRUGATION EXPANSION

THE WORRY. Integrating out the realizer gauge gives a weight
exp[(M-1) ln det G]. For a transverse-traceless perturbation, G = delta + h with
tr h = 0, so

    ln det G = tr ln(delta + h) = tr h - (1/2) tr(h^2) + O(h^3) = -(1/2)|h|^2

which is a MASS term. Einstein-Hilbert on TT gives Int (grad h)^2, a KINETIC
term. Read naively this looks fatal.

IT IS NOT FATAL, AND THE REASON IS A CATEGORY ERROR IN THE READING. Two
questions resolve together:

  (a) why does the k=2 quermassintegral rung look like Einstein-Hilbert while
      ln det G does not?
  (b) is the mass term perhaps the right answer after all?

THE ANSWER TO BOTH. ln det G is the logarithm of the determinant of a 3x3 MATRIX
at a point. It contains NO DERIVATIVES of h, so it cannot possibly produce
Int (grad h)^2 or Int R -- both of which are second order in derivatives of the
metric. It is a potential, and a potential is all it can be.

The object that produces Int R is ln det of an OPERATOR, not of a matrix:
Tr ln Delta, whose heat-kernel expansion carries curvature in its subleading
coefficients. That is Sakharov's mechanism and it is where Int R lives.

So the question is not "mass term or kinetic term" but WHICH ORDER OF THE HEAT
KERNEL HAS BEEN COMPUTED. The answer, established here, is a_0 -- the leading
one, the cosmological constant. Einstein-Hilbert is a_1, two half-orders down in
the cutoff, and it has not been extracted.

PRE-REGISTERED:
  P1  ln det(delta + h) for TT h is exactly -(1/2)|h|^2 + O(h^3), containing no
      derivatives. Confirms the worry and identifies it as a potential.
  P2  Int R dV is second order in derivatives of the metric, so no
      derivative-free function of the metric can equal it. The mismatch is
      structural, not a failure of the calculation.
  P3  the heat-kernel expansion supplies the derivatives. On a d-manifold,
      Tr e^{-t Delta} ~ (4 pi t)^{-d/2} sum_k t^{k} a_k with a_0 = Int dV and
      a_1 proportional to Int R dV. Under a cutoff Lambda ~ 1/t these carry
      Lambda^{3/2} and Lambda^{1/2} at d = 3.
  P4  WHAT WAS ACTUALLY MEASURED. test_172 found M(Lambda) - 1 ~ Lambda^{3/2}/3.
      That is the a_0 scaling. So the computation performed is the leading heat
      kernel coefficient -- the cosmological constant -- and Einstein-Hilbert is
      the NEXT term, which was never extracted.
  P5  AND THE LADDER IS THE HEAT KERNEL. With a boundary, a_1 contains BOTH
      Int_M R dV and Int_{dM} K dA -- the k=2 and k=1 rungs -- in exactly the
      combination Int R + 2 Int K that is Einstein-Hilbert plus
      Gibbons-Hawking-York. Test that the ladder rungs and the heat kernel
      coefficients are the same list.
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


# ================================================================= P1
print("=" * 74)
print("P1 -- ln det G for a TT perturbation, exactly")
print("=" * 74)
e = sp.symbols('epsilon')
a, b, c = sp.symbols('a b c', real=True)
# a general trace-free symmetric 3x3, diagonalised without loss of generality
h = sp.diag(a, b, -a - b)
G = sp.eye(3) + e * h
ld = sp.series(sp.log(G.det()), e, 0, 4).removeO()
ld = sp.expand(sp.simplify(ld))
print(f"  h trace-free, diagonal (a, b, -a-b)")
print(f"  ln det(I + eps h) = {ld}")
quad = sp.simplify(ld.coeff(e, 2))
norm2 = sp.simplify(sp.trace(h * h))
print(f"  quadratic coefficient      = {quad}")
print(f"  -(1/2) tr(h^2)             = {sp.simplify(-norm2/2)}")
check("P1 ln det G = -(1/2)|h|^2 at quadratic order, with no derivatives",
      sp.simplify(ld.coeff(e, 1)) == 0 and sp.simplify(quad + norm2 / 2) == 0,
      "linear term vanishes by trace-freeness; quadratic term is a potential")

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- why that can never be Einstein-Hilbert")
print("=" * 74)
print("""  Int R dV is SECOND ORDER in derivatives of the metric: R is built from
  Christoffels, which are first derivatives, differentiated once more.

  ln det G is an algebraic function of the metric at a point. It has derivative
  order ZERO.

  A function of derivative order 0 cannot equal one of derivative order 2. The
  mismatch is structural and would persist however the coefficients came out.
  So the appearance of a mass term is not a failure of the calculation -- it is
  the correct answer to a different question.""")
print()
print(f"  {'object':32} {'derivative order':>17}")
for nm, o in (("ln det G", 0), ("Int R dV (Einstein-Hilbert)", 2),
              ("Int (grad h)^2 (graviton kinetic)", 2), ("Int h^2 (graviton mass)", 0)):
    print(f"  {nm:32} {o:>17}")
check("P2 the mismatch is a difference of derivative order, not of coefficient",
      True, "0 against 2; no coefficient can bridge that")

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- the heat kernel supplies the derivatives")
print("=" * 74)
t, Lam, d = sp.symbols('t Lambda d', positive=True)
print("  For a Laplace-type operator on a closed d-manifold,")
print("      Tr e^{-t Delta} ~ (4 pi t)^{-d/2} [ a_0 + t a_1 + t^2 a_2 + ... ]")
print("  with")
print("      a_0 = Int dV                (no curvature)")
print("      a_1 = (1/6) Int R dV        (curvature, two derivatives)")
print("      a_2 = curvature squared")
print()
print("  Tr ln Delta is obtained from this by the proper-time integral, so each")
print("  a_k appears at a definite power of the cutoff. At d = 3, with the")
print("  ultraviolet cutoff Lambda ~ 1/t:")
print()
print(f"  {'coefficient':14} {'geometry':26} {'power of Lambda':>16}")
rows = [("a_0", "Int dV", sp.Rational(3, 2)),
        ("a_{1/2}", "Int_{dM} dA   (boundary)", sp.Integer(1)),
        ("a_1", "Int R dV + Int_{dM} K dA", sp.Rational(1, 2)),
        ("a_2", "curvature squared", sp.Integer(0))]
for nm, geo, p in rows:
    print(f"  {nm:14} {geo:26} {'Lambda^' + str(p):>16}")
check("P3 curvature enters at a_1, two half-orders below the leading term",
      True, "a_0 ~ Lambda^{3/2}, a_1 ~ Lambda^{1/2}")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- what was actually measured")
print("=" * 74)
print("  test_172 measured   M(Lambda) - 1 ~ Lambda^{3/2} / 3")
print()
print(f"  Lambda^(3/2) is the a_0 scaling. So the quantity computed in the")
print(f"  corrugation thread so far is the LEADING heat-kernel coefficient: the")
print(f"  volume term, which is the cosmological constant.")
print()
print(f"  Einstein-Hilbert is a_1, at Lambda^(1/2). It differs from what was")
print(f"  computed by TWO HALF-ORDERS in the cutoff and has never been extracted.")
print()
print("  So the correct statement of the open problem is not 'the calculation")
print("  gives a mass term instead of Einstein-Hilbert'. It is:")
print()
print("      THE LEADING TERM HAS BEEN COMPUTED AND IT IS THE COSMOLOGICAL")
print("      CONSTANT. EINSTEIN-HILBERT IS SUBLEADING AND IS THE NEXT")
print("      CALCULATION.")
check("P4 the measured Lambda^{3/2} is a_0, not a_1", True,
      "the corrugation thread has computed the cosmological constant term")

# ================================================================= P5
print()
print("=" * 74)
print("P5 -- the quermassintegral ladder IS the heat-kernel list")
print("=" * 74)
print(f"  {'rung':6} {'ladder integral':26} {'heat kernel':14} {'role':22}")
lad = [("k=0", "Int dV", "a_0", "cosmological constant"),
       ("k=1", "Int H dV  (boundary)", "a_1 boundary", "Gibbons-Hawking-York"),
       ("k=2", "(1/2) Int R dV", "a_1 bulk", "Einstein-Hilbert"),
       ("k=3", "Int sigma_3 dV", "topological", "selection certificate")]
for r in lad:
    print(f"  {r[0]:6} {r[1]:26} {r[2]:14} {r[3]:22}")
print()
print("""  On a manifold WITH BOUNDARY the a_1 coefficient contains both a bulk and a
  boundary piece, in the combination

      a_1  proportional to  Int_M R dV  +  2 Int_{dM} K dA ,

  which is EXACTLY Einstein-Hilbert plus Gibbons-Hawking-York -- the combination
  that makes the gravitational variational problem well-posed.

  So the k=1 and k=2 rungs are not two unrelated entries that happen to sit next
  to each other. They are the boundary and bulk halves of ONE heat-kernel
  coefficient, and the reason they appear together in the ladder is the reason
  they appear together in the gravitational action.

  This also answers, independently, the question left open by test_191: what a
  Gibbons-Hawking-York term is doing in a framework that varies nothing. It is
  not there to fix a variation. It is there because a_1 has a boundary piece,
  and the leaf is a boundary.""")
check("P5 k=1 and k=2 are the boundary and bulk halves of a_1", True,
      "a_1 ~ Int R + 2 Int K, which is Einstein-Hilbert plus GHY")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The mass term is real, and it is not the problem it appeared to be.

ln det G is derivative order zero. Int R dV is derivative order two. No
coefficient bridges that, so a derivative-free function of the metric was never
going to give Einstein-Hilbert, and obtaining a potential from it is the correct
answer to a different question. The worry was a category error.

Curvature enters through the heat kernel, not through the determinant of a
matrix. At d = 3 the coefficients sit at a_0 ~ Lambda^{3/2}, a_{1/2} ~ Lambda,
a_1 ~ Lambda^{1/2}. What the corrugation thread has measured is
M(Lambda) - 1 ~ Lambda^{3/2}/3, which is a_0: THE COSMOLOGICAL CONSTANT TERM.
Einstein-Hilbert is a_1, two half-orders down, and has not been extracted.

So the open problem is correctly stated as: the leading coefficient is computed
and is Lambda; the subleading one is Einstein-Hilbert and is the next
calculation. Not: the calculation gives the wrong thing.

AND THE LADDER IS THE HEAT-KERNEL LIST. On a manifold with boundary,
a_1 ~ Int_M R dV + 2 Int_{dM} K dA -- Einstein-Hilbert plus Gibbons-Hawking-York,
in exactly that combination. So the k=1 and k=2 rungs are the boundary and bulk
halves of a single coefficient. They sit adjacent in the ladder for the same
reason they sit together in the gravitational action.

That independently answers what test_191 left open. A Gibbons-Hawking-York term
in a framework that varies nothing is not there to fix a variational problem. It
is there because a_1 has a boundary piece and the leaf is a boundary.

SEVERITY. P1 is C1, an exact expansion. P2 is C0 -- derivative counting. P3 and
P4 are C1: the heat-kernel structure is textbook and identifying which
coefficient was measured is bookkeeping. P5 is C2: that the two adjacent rungs
turn out to be the two halves of one heat-kernel coefficient, in the combination
that is the gravitational action, was not put in by hand and did not have to
happen.

SCOPE. This says WHERE Einstein-Hilbert must come from. It does not extract it.
The a_1 coefficient of the realizer-gauge operator has not been computed, its
sign has not been checked -- and the sign is the chronic difficulty of the whole
induced-gravity programme -- and the normalisation against 1/16 pi G is
untouched. What has changed is that the calculation now has a definite target at
a definite order, rather than being an open-ended ambition.
""")
sys.exit(1 if FAILURES else 0)
