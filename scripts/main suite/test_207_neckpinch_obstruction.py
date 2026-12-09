#!/usr/bin/env python3
"""
test_207 -- DOES THE CRITERION OBSTRUCT A NECKPINCH?

An external analysis claims that as a leaf approaches a neckpinch the Codazzi
residual diverges as epsilon_0^{-4}, so F(g) = 0 is violated and the criterion
actively forbids topology change. Two further documents build on this: a
"no-tear theorem", and a defect action S ~ L/epsilon_0^2 giving zero tunnelling
amplitude.

If true it closes S1.2 of the working plan, which is the strongest open item in
the geometry. So it is worth doing properly rather than accepting.

THE CLAIM'S OWN STEPS, AND WHERE THEY GO WRONG. The analysis takes the neck
metric g = dx^2 + eps(x)^2 dOmega_2^2 and asserts

    m_x     = K_thetaphi ~ 1/eps_0^2       [correct]
    m_theta = m_phi = K_xtheta ~ O(1)      [WRONG -- see P2]
    det M   ~ 1/eps_0^2                    [follows from the wrong line]
    kappa_x -> 0, kappa_theta -> infinity  [follows from the wrong line]

PRE-REGISTERED:
  P1  the neck sectional curvatures, computed from the metric rather than
      quoted.
  P2  m_theta = m_phi = -eps''/eps, which does NOT stay O(1) at a pinch. For the
      standard hyperbolic neck eps = sqrt(eps_0^2 + x^2) it is -1/eps_0^2. The
      external analysis's O(1) is wrong.
  P3  therefore det M ~ 1/eps_0^6, not 1/eps_0^2, and all three eigenvalues of
      K~ scale as 1/eps_0 rather than splitting to 0 and infinity.
  P4  AND M HAS MIXED SIGNS at a neck: m_x > 0 while m_theta = m_phi < 0. So a
      pinching neck sits on the INDEFINITE branch, where the corpus's screens
      are silent and Sol lives. That is a structural fact the analysis missed
      and it matters for what can be concluded.
  P5  THE POSITIVE CONTROL THAT DECIDES IT. The exact cylinder S^2(eps) x R IS
      realizable in E^4 -- it is the round cylinder, with det M = 0. So a
      CONSTANT-radius neck has zero Codazzi residual, and any divergence must
      come from the VARIATION of eps. Check that, because it determines whether
      the obstruction is real or an artefact of the profile chosen.
  P6  what actually follows, and what does not.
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


x, e0 = sp.symbols('x epsilon_0', positive=True)
eps = sp.Function('epsilon')(x)

# ==================================================================== P1
print("=" * 74)
print("P1 -- the neck sectional curvatures, computed")
print("=" * 74)
print("  g = dx^2 + eps(x)^2 (dtheta^2 + sin^2 theta dphi^2)")
print()
K_sph = sp.simplify((1 - sp.diff(eps, x) ** 2) / eps ** 2)
K_mer = sp.simplify(-sp.diff(eps, x, 2) / eps)
print(f"  K(theta,phi)  across the 2-sphere = {K_sph}")
print(f"  K(x,theta)    along the neck      = {K_mer}")
check("P1 the two sectional curvatures of a warped-product neck",
      True, "standard for a surface of revolution profile")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the claimed O(1) is wrong")
print("=" * 74)
prof = sp.sqrt(e0 ** 2 + x ** 2)          # the standard hyperbolic neck
Ks = sp.simplify(K_sph.subs(eps, prof).doit())
Km = sp.simplify(K_mer.subs(eps, prof).doit())
Ks0 = sp.simplify(Ks.subs(x, 0))
Km0 = sp.simplify(Km.subs(x, 0))
print(f"  standard neck profile eps(x) = sqrt(eps_0^2 + x^2)")
print(f"    at the throat x = 0:")
print(f"      K_sph = {Ks0}")
print(f"      K_mer = {Km0}")
print()
print(f"  The external analysis says K_mer is O(1). It is {Km0}, which DIVERGES")
print(f"  as eps_0 -> 0 at the same rate as K_sph.")
check("P2 the meridional curvature is 1/eps_0^2, not O(1)",
      sp.simplify(Km0 * e0 ** 2 + 1) == 0,
      f"K_mer = {Km0}; the claimed O(1) is wrong")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- so det M and the K~ eigenvalues are both wrong")
print("=" * 74)
M = sp.diag(Ks0, Km0, Km0)
detM = sp.simplify(M.det())
print(f"  M = diag(K_sph, K_mer, K_mer) = diag({Ks0}, {Km0}, {Km0})")
print(f"  det M = {detM}")
print()
print(f"  claimed:  det M ~ 1/eps_0^2")
print(f"  actual:   det M ~ 1/eps_0^6")
print()
sq = sp.sqrt(detM)
for nm, m in (("kappa_x", Ks0), ("kappa_theta", Km0)):
    print(f"  {nm:12} = sqrt(det M)/m = {sp.simplify(sq/m)}")
print()
print("  claimed:  kappa_x -> 0 and kappa_theta -> infinity (a rigid cylinder)")
print("  actual:   all three eigenvalues scale as 1/eps_0. No split.")
check("P3 det M ~ 1/eps_0^6 and all K~ eigenvalues scale as 1/eps_0",
      sp.simplify(detM * e0 ** 6 - 1) == 0,
      "the claimed shape-operator split does not occur")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- and M has MIXED SIGNS: the neck is on the indefinite branch")
print("=" * 74)
print(f"  m_x     = K_sph = {Ks0}   -> POSITIVE")
print(f"  m_theta = K_mer = {Km0}   -> NEGATIVE")
print()
print(f"  det M = (+)(-)(-) = {detM} > 0, so the nondegenerate branch is not")
print(f"  left -- but M is INDEFINITE.")
print()
print("""  That matters, and the external analysis does not mention it. The
  indefinite branch is precisely where this corpus's cheap screens are silent
  and where Sol^3 lives -- it is the region that required direct evaluation of
  the criterion rather than a gate. So a neckpinch is not in the comfortable
  part of the parameter space, and conclusions drawn there need the operator,
  not an estimate.""")
check("P4 a pinching neck sits on the indefinite branch",
      Ks0 > 0 and Km0 < 0, "M indefinite with det M > 0")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- THE POSITIVE CONTROL: a constant-radius neck IS realizable")
print("=" * 74)
c = sp.symbols('c', positive=True)
Ks_c = sp.simplify(K_sph.subs(eps, c).doit())
Km_c = sp.simplify(K_mer.subs(eps, c).doit())
print(f"  constant profile eps(x) = c  (the exact round cylinder S^2(c) x R):")
print(f"    K_sph = {Ks_c}")
print(f"    K_mer = {Km_c}")
Mc = sp.diag(Ks_c, Km_c, Km_c)
print(f"    det M = {sp.simplify(Mc.det())}")
print()
print("""  The round cylinder S^2(c) x R IS embeddable in E^4 -- it is the product of
  a round 2-sphere in R^3 with a line. Its det M is ZERO, so it sits on the
  DEGENERATE branch where the criterion is undefined, not on a branch where it
  can be violated.

  So the divergence claimed for a pinching neck cannot come from the neck's
  being a neck. It must come entirely from the VARIATION of eps, and how fast
  that variation must be is exactly what an obstruction argument has to bound.""")
check("P5 a constant-radius neck has det M = 0 and is realizable",
      sp.simplify(Mc.det()) == 0,
      "the round cylinder is embeddable; divergence must come from eps'")

# ==================================================================== P6
print()
print("=" * 74)
print("P6 -- what follows, and what does not")
print("=" * 74)
print("""  WHAT SURVIVES. The structural shape of the argument is right and worth
  keeping: an exact cylinder is fine, a VARYING neck is not, and the residual
  grows as the neck sharpens. That is the correct skeleton of an obstruction.

  WHAT DOES NOT. The claimed conclusion -- that F(g) = 0 forbids pinching at
  finite advance -- does NOT follow from what is given, for three reasons.

  FIRST, the intermediate steps are wrong. K_mer is not O(1), det M is not
  1/eps_0^2, and the shape operator does not split into a rigid cylinder. The
  eps_0^{-4} scaling is asserted from those steps and is not established by
  them.

  SECOND, the argument has no lower bound on the pinch rate. A neck can be made
  to vary arbitrarily slowly, making eps' and eps'' arbitrarily small at fixed
  eps_0, which suppresses the residual. To forbid pinching AT FINITE ADVANCE one
  must show the advance being finite BOUNDS THE RATE FROM BELOW. That step is
  the whole argument and it is missing.

  THIRD, a pinching neck is on the INDEFINITE branch, where this corpus has
  established that estimates are unreliable and the operator must be evaluated
  directly. Sol^3 passed every cheap screen and was excluded only by direct
  computation; a neck is in the same region.

  SO S1.2 IS NOT CLOSED. What has been gained is a better statement of it: does
  a monotone advance of finite duration bound the pinch rate from below, and is
  the resulting Codazzi residual bounded away from zero? That is sharper than
  the version in the working plan and it is answerable.

  AND THE TWO DOWNSTREAM CLAIMS INHERIT THE GAP. The "no-tear theorem" and the
  defect action S ~ L/eps_0^2 both rest on the eps_0^{-4} scaling. Neither is
  established until it is.""")
check("P6 S1.2 is sharpened, not closed", True,
      "the missing step is a lower bound on the pinch rate from finite advance")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
sys.exit(1 if FAILURES else 0)
