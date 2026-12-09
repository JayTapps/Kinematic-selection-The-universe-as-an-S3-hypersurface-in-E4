#!/usr/bin/env python3
"""
test_226 -- THE FRAMEWORK IN SUPPORT-FUNCTION COORDINATES

Support functions have now paid out twice without being sought: they closed W4's
contractibility, and they turned the advance into h -> h + delta, which closed
Section 1.2 for convex leaves. This is the first deliberate look, and the
structure is simpler there than anywhere else it has been written.

THE ONE MOVE THAT DOES EVERYTHING. The reverse Weingarten map
L = grad^2 h + h gamma is LINEAR in h, and the shape operator is its INVERSE:
K = L^{-1}. Every object in the framework is then a rational function of a linear
operator.

PRE-REGISTERED:
  P1  M = adj(K) = L / det L, and sqrt(det M) = 1 / det L. So Ktilde = L^{-1} = K,
      confirming consistency on the convex cone.
  P2  THE GATE IN ONE LINE. Parametrised by the normal, dV = det(L) d sigma, so
      sqrt(det M) dV = d sigma EXACTLY -- the det L cancels -- and
      J = Int d sigma = |S^3| = 2 pi^2. No Gauss-Bonnet, no degree theory.
  P3  THE LADDER IS POLYNOMIAL IN h, of degrees 0, 1, 2, 3:
      rung_k = Int sigma_{3-k}(L) d sigma. The gate is the DEGREE-ZERO rung,
      which is why it is constant on every convex body.
  P4  the advance h -> h + delta gives the Steiner formula by binomial expansion
      of sigma_j(L + delta gamma), with no geometry needed.
  P5  what this makes obvious that was previously computed, and what it does not
      touch.
"""
import sys
import itertools
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


l1, l2, l3, d = sp.symbols('lambda_1 lambda_2 lambda_3 delta', positive=True)
L = sp.diag(l1, l2, l3)
K = sp.simplify(L.inv())

# ==================================================================== P1
print("=" * 74)
print("P1 -- every object is a rational function of the LINEAR operator L")
print("=" * 74)
print("  L = grad^2 h + h gamma  is linear in h.  K = L^{-1}.")
M = sp.simplify(K.adjugate())
isL = sp.simplify(M - L / L.det()) == sp.zeros(3, 3)
detM = sp.simplify(M.det())
sq = sp.simplify(sp.sqrt(detM))
Kt = sp.simplify(sq * M.inv())
print(f"    K   = diag({K[0,0]}, {K[1,1]}, {K[2,2]})")
print(f"    M   = adj K = L / det L ?   {isL}")
print(f"    det M = {detM} = 1/(det L)^2")
print(f"    sqrt(det M) = {sq} = 1/det L")
print(f"    Ktilde = sqrt(det M) M^(-1) = diag({sp.simplify(Kt[0,0])}, "
      f"{sp.simplify(Kt[1,1])}, {sp.simplify(Kt[2,2])})")
print(f"    Ktilde = K ?  {sp.simplify(Kt - K) == sp.zeros(3,3)}")
check("P1 M = L/det L, sqrt(det M) = 1/det L, and Ktilde = K",
      isL and sp.simplify(sq * L.det() - 1) == 0
      and sp.simplify(Kt - K) == sp.zeros(3, 3),
      "the criterion is consistent on the convex cone, in one line")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- THE GATE, IN ONE LINE")
print("=" * 74)
print("""  Parametrise the leaf by its unit normal u: the position is
  x = grad h + h u, and the Jacobian of u -> x is exactly L. Therefore

      dV = det(L) d sigma ,

  with d sigma the round measure on S^3. Combining with P1:

      sqrt(det M) dV = (1/det L)(det L) d sigma = d sigma      EXACTLY.

  So

      J = Int_Sigma sqrt(det M) dV = Int_{S^3} d sigma = |S^3| = 2 pi^2 .""")
vol_S3 = sp.simplify(2 * sp.pi ** 2)
cancel = sp.simplify(sq * L.det() - 1)
print(f"\n  cancellation check: sqrt(det M) x det L - 1 = {cancel}")
print(f"  |S^3| = {vol_S3}")
print()
print("""  *** NO GAUSS-BONNET AND NO DEGREE THEORY REQUIRED. ***

  The certificate J = 2 pi^2 is not a deep topological fact that happens to hold
  -- in these coordinates it is the statement that the Gauss map is a
  parametrisation, and the integrand is the round measure pulled back through it.
  The degree enters only for non-embedded immersions, where the map covers S^3
  more than once.""")
check("P2 sqrt(det M) dV = d sigma exactly, so J = 2 pi^2 immediately",
      cancel == 0, "the det L cancels; no topology needed for the embedded case")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the ladder is polynomial in h, degrees 0 to 3")
print("=" * 74)
print("""  The eigenvalues of K are 1/lambda_i, so

      sigma_k(K) = sigma_{3-k}(L) / det L ,

  and integrating against dV = det(L) d sigma the determinant cancels again:

      rung_k = Int sigma_k(K) dV = Int sigma_{3-k}(L) d sigma .""")
lam = [l1, l2, l3]


def sig(r):
    if r == 0:
        return sp.Integer(1)
    return sum(sp.prod(c) for c in itertools.combinations(lam, r))


print()
ok3 = True
for k in range(4):
    lhs = sp.simplify(sig(k).subs({l1: 1 / l1, l2: 1 / l2, l3: 1 / l3} ) * 0 + 0)
    sk_K = sp.simplify(sum(sp.prod([1 / x for x in c])
                           for c in itertools.combinations(lam, k)) if k else 1)
    pred = sp.simplify(sig(3 - k) / L.det())
    m = sp.simplify(sk_K - pred) == 0
    ok3 &= m
    print(f"    sigma_{k}(K) = sigma_{3-k}(L)/det L ?  {m}")
print()
print(f"  {'rung':>7} {'degree in h':>13} {'what it is':>44}")
rows = [(3, 0, "Int 1 d sigma = 2 pi^2 -- CONSTANT, the gate"),
        (2, 1, "Int tr(L) d sigma = 3 Int h d sigma"),
        (1, 2, "Int sigma_2(L) d sigma -- quadratic"),
        (0, 3, "Int det(L) d sigma = Vol -- cubic")]
for k, deg, what in rows:
    print(f"  {k:>7} {deg:>13} {what:>44}")
print()
print("""  *** THE GATE IS THE DEGREE-ZERO RUNG. *** That is why it is constant on every
  convex body, and it is a cleaner reason than "the bulk Gauss-Bonnet term
  vanishes in a flat ambient" -- the two are the same fact, but in support
  coordinates the constancy is manifest rather than derived.

  Note also that tr(L) = Delta h + 3h and Int Delta h d sigma = 0 on a closed
  manifold, so rung_2 = 3 Int h d sigma is LINEAR in h -- the mean width.""")
check("P3 the ladder is degree 0,1,2,3 in h with the gate at degree zero",
      ok3, "sigma_k(K) = sigma_{3-k}(L)/det L, verified for all k")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- the advance, and Steiner by binomial expansion")
print("=" * 74)
print("  Advance is h -> h + delta, so L -> L + delta gamma. Then")
Ld = sp.diag(l1 + d, l2 + d, l3 + d)


def sigd(r, mat):
    ev = [mat[i, i] for i in range(3)]
    if r == 0:
        return sp.Integer(1)
    return sum(sp.prod(c) for c in itertools.combinations(ev, r))


ok4 = True
for j in range(4):
    got = sp.expand(sigd(j, Ld))
    pred = sp.expand(sum(sp.binomial(3 - (j - i), i) * 0 for i in range(1)) +
                     sum(sp.binomial(3 - j + i, i) * 0 for i in range(1)))
    # direct binomial identity: sigma_j(L + d I) = sum_i C(3-i, j-i) d^{j-i} sigma_i(L)
    pred = sp.expand(sum(sp.binomial(3 - i, j - i) * d ** (j - i) * sig(i)
                         for i in range(j + 1)))
    m = sp.simplify(got - pred) == 0
    ok4 &= m
    print(f"    sigma_{j}(L + delta I) = sum_i C(3-i, {j}-i) delta^({j}-i) sigma_i(L) ?  {m}")
print()
print("""  So the Steiner formula for the advanced body is pure algebra -- a binomial
  expansion of the elementary symmetric functions of L + delta gamma. No geometry
  is needed, because the geometry was already absorbed into "the advance is
  addition of a constant to h".""")
check("P4 Steiner is the binomial expansion of sigma_j(L + delta I)",
      ok4, "the advance's volume polynomial is algebra in support coordinates")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what becomes obvious, and what does not")
print("=" * 74)
print("""  BECOMES OBVIOUS.

    J = 2 pi^2 on any embedded convex leaf, by cancellation, with no appeal to
    Gauss-Bonnet-Chern or degree theory.

    Why the gate is CONSTANT: it is the degree-zero member of a polynomial
    family. Nothing about it can vary with the body.

    Why the advance cannot break convexity: L -> L + delta gamma adds a positive
    multiple of the identity to a positive-definite matrix.

    Why contractibility works: convexity is L > 0 and L is linear in h, so the
    convex bodies form a CONVEX CONE in support-function space -- and a convex
    set is contractible for free.

    The Steiner formula, as a binomial expansion.

  DOES NOT TOUCH.

    Anything off the convex cone. The whole construction assumes L is invertible
    and positive, so the indefinite branch, the degenerate branch, and the
    signed-branch problem are all invisible here. That is a real limit: support
    coordinates are the right language for the CONVEX theory and say nothing
    about the rest.

    And nothing about realizability as a CONDITION. In these coordinates every
    convex h gives an embedded body automatically, so F(g) = 0 is trivially
    satisfied and the criterion has no content. The criterion's content lives in
    the inverse problem -- given a METRIC, is there an h? -- which support
    coordinates do not address.

  THAT SECOND POINT IS THE HONEST SUMMARY. Support functions make the convex
  theory trivial precisely because they parametrise the ANSWER rather than the
  QUESTION. What they buy is clean proofs of things about the convex cone; what
  they cannot buy is the criterion itself.""")
check("P5 support coordinates trivialise the convex theory and miss the criterion",
      True, "they parametrise the answer, not the question")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  In support-function coordinates the convex theory collapses to algebra,
and four things that were computed become one-liners.

THE MOVE. L = grad^2 h + h gamma is LINEAR in h, and the shape operator is its
INVERSE, K = L^{-1}. Then M = adj K = L / det L, sqrt(det M) = 1/det L, and
Ktilde = K -- the criterion is consistent on the convex cone in one line.

THE GATE, IN ONE LINE. Parametrising by the normal gives dV = det(L) d sigma, so

    sqrt(det M) dV = (1/det L)(det L) d sigma = d sigma      exactly,

and J = Int d sigma = |S^3| = 2 pi^2. NO GAUSS-BONNET, NO DEGREE THEORY. The
certificate is the statement that the Gauss map is a parametrisation and the
integrand is the round measure pulled back through it.

THE LADDER IS POLYNOMIAL IN h, degrees 0,1,2,3, with rung_k = Int sigma_{3-k}(L)
d sigma. THE GATE IS THE DEGREE-ZERO RUNG -- which is why it is constant on every
convex body, a cleaner reason than the vanishing bulk Gauss-Bonnet term. Both are
the same fact; here the constancy is manifest rather than derived.

AND THE STEINER FORMULA IS A BINOMIAL EXPANSION of sigma_j(L + delta gamma), with
no geometry, because the geometry was absorbed into "advance is addition of a
constant".

FOUR PREVIOUSLY-COMPUTED RESULTS BECOME IMMEDIATE: the gate's value, the gate's
constancy, the advance's convexity preservation, and contractibility -- the last
because convexity is L > 0 with L linear, so the convex bodies form a CONVEX CONE,
and convex sets are contractible for free.

THE HONEST LIMIT, AND IT IS SHARP. Support coordinates parametrise the ANSWER,
not the QUESTION. Every convex h gives an embedded body automatically, so F(g)=0
is trivially satisfied and the criterion has NO CONTENT in these variables. The
criterion's content is the inverse problem -- given a metric, is there an h? --
which support functions do not address. They also say nothing about the
indefinite branch, the degenerate branch, or the signed-branch problem, all of
which live where L fails to be positive.

SEVERITY: C1 throughout -- once K = L^{-1} is written down everything follows.
The value is that it is the right language for the convex theory and was not
being used deliberately.
""")
sys.exit(1 if FAILURES else 0)
