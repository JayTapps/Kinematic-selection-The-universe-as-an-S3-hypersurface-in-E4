#!/usr/bin/env python3
"""
test_293 -- THE NODE-TO-LIFT MAP ON THE LEAF: THE GAUSS-LAW GREEN FUNCTION

Write-up: KS_extensions_writeup_oct26.md, E5 (with G2). Built from Gemini's test_293 (intake
15 October). Its conjugation identity is kept. Its Green function is replaced: both intake
versions miss the point-source normalisation by a factor pi, and the pass-2 version does not
solve its own equation.

SETTING [E4]. G2: (-Delta_S3 - 3) zeta = 4 pi G a^2 delta rho, with the l = 1 part (the
restacking gauge, no net dipole on a closed leaf) removed. A node of mass m at a point has
delta rho = m delta_S3 / a^3, so zeta = (4 pi G m / a) G(chi), with G the pseudo-Green function
  (-Delta - 3) G = delta - 1/(2 pi^2) - (2/pi^2) cos chi,
orthogonal to l = 1. This is the map from node positions to the lift: a change of variables in
the E4 measure. E4 has no dynamics; OS reconstruction supplies them.

PRE-REGISTERED (unit S^3, zonal functions of chi):
  P1 [E4] sin chi (-Delta - 3)(g/sin chi) = -(g'' + 4 g): the leaf's Gauss operator is the
          one-dimensional -(d^2 + 4) after the radial (s-wave) conjugation.
  P2 [E4] on sin(n chi), n = l + 1, the multiplier is n^2 - 4 = (l - 1)(l + 3) (G2); the
          homogeneous solutions are sin 2chi -> 2 cos chi (l = 1) and cos 2chi -> cos2chi/sin chi.
  P3 [E4] G = (pi - chi) cos2chi / (4 pi^2 sin chi) + 1/(6 pi^2) + c cos chi solves the equation on
          (0, pi) for every c.
  P4 [E4] normalisation: the flux -4 pi sin^2 chi G' -> 1 at chi -> 0 (unit point source), the
          pole is 1/(4 pi chi), and G is finite at the antipode.
  P5 [E4] G is orthogonal to l = 0 automatically, and l = 1 orthogonality fixes c = -1/(8 pi^2).
  P6 [E4] one node's lift is zeta -> G m / r near the node (r = a chi): Newton, exactly.
  P7 [E4] the intake's two Green functions fail: pass 1, cos2chi/(4 pi^2 sin chi), does not solve
          the equation; pass 2, (1 - chi/pi) cos2chi/(4 pi^2 sin chi) + ..., leaves a residual
          2(pi - 1) cos chi / pi^3, and both have the pole 1/(4 pi^2 chi), a factor pi short.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi = sp.Symbol('chi', positive=True)
gfun = sp.Function('g')(chi)


def lap(f):
    return sp.diff(sp.sin(chi) ** 2 * sp.diff(f, chi), chi) / sp.sin(chi) ** 2


def gauss(f):
    return -lap(f) - 3 * f


src = -1 / (2 * sp.pi ** 2) - 2 / sp.pi ** 2 * sp.cos(chi)        # delta's complement on (0, pi)

check("P1 [E4] sin chi (-Delta - 3)(g/sin chi) = -(g'' + 4g)",
      sp.simplify(sp.sin(chi) * gauss(gfun / sp.sin(chi)) + sp.diff(gfun, chi, 2) + 4 * gfun) == 0)

n = sp.Symbol('n', positive=True, integer=True)
mult = sp.simplify(-(sp.diff(sp.sin(n * chi), chi, 2) + 4 * sp.sin(n * chi)) / sp.sin(n * chi))
l = n - 1
check("P2 [E4] multiplier n^2 - 4 = (l - 1)(l + 3)", sp.expand(mult - (l - 1) * (l + 3)) == 0, f"{mult}")
check("P2 [E4] homogeneous: 2 cos chi (l = 1) and cos 2chi / sin chi",
      sp.simplify(sp.sin(2 * chi) / sp.sin(chi) - 2 * sp.cos(chi)) == 0
      and sp.simplify(gauss(sp.cos(chi))) == 0 and sp.simplify(gauss(sp.cos(2 * chi) / sp.sin(chi))) == 0)

c = sp.Symbol('c', real=True)
G = (sp.pi - chi) * sp.cos(2 * chi) / (4 * sp.pi ** 2 * sp.sin(chi)) + 1 / (6 * sp.pi ** 2) + c * sp.cos(chi)
check("P3 [E4] G solves (-Delta - 3) G = -1/(2 pi^2) - (2/pi^2) cos chi on (0, pi), for every c",
      sp.simplify(gauss(G) - src) == 0)

flux = sp.limit(-4 * sp.pi * sp.sin(chi) ** 2 * sp.diff(G, chi), chi, 0, '+')
pole = sp.limit(chi * G, chi, 0, '+')
anti = sp.limit(G, chi, sp.pi, '-')
check("P4 [E4] unit point source: flux -> 1, pole 1/(4 pi chi), finite at the antipode",
      sp.simplify(flux - 1) == 0 and sp.simplify(pole - 1 / (4 * sp.pi)) == 0 and anti.is_finite,
      f"flux {flux}, pole {pole}, G(pi) = {sp.simplify(anti)}")

ov0 = sp.simplify(sp.integrate(G * sp.sin(chi) ** 2, (chi, 0, sp.pi)))
cval = sp.solve(sp.integrate(G * sp.cos(chi) * sp.sin(chi) ** 2, (chi, 0, sp.pi)), c)
check("P5 [E4] orthogonal to l = 0 automatically; l = 1 orthogonality gives c = -1/(8 pi^2)",
      ov0 == 0 and len(cval) == 1 and sp.simplify(cval[0] + 1 / (8 * sp.pi ** 2)) == 0, f"c = {cval}")

Gn, m, a, r = sp.symbols('G_N m a r', positive=True)
zeta = 4 * sp.pi * Gn * m / a * G.subs(c, cval[0])
near = sp.limit(zeta.subs(chi, r / a) * r, r, 0, '+')
check("P6 [E4] one node's lift: zeta -> G m / r near the node (Newton)", sp.simplify(near - Gn * m) == 0, f"r zeta -> {near}")

G1 = sp.cos(2 * chi) / (4 * sp.pi ** 2 * sp.sin(chi))
G2 = (1 - chi / sp.pi) * sp.cos(2 * chi) / (4 * sp.pi ** 2 * sp.sin(chi)) + 1 / (6 * sp.pi ** 2) + c * sp.cos(chi)
r1 = sp.simplify(gauss(G1) - src)
r2 = sp.simplify(gauss(G2) - src)
p1, p2 = sp.limit(chi * G1, chi, 0, '+'), sp.limit(chi * G2, chi, 0, '+')
check("P7 [E4] the intake's Green functions fail the equation, with the pole a factor pi short",
      r1 != 0 and sp.simplify(r2 - 2 * (sp.pi - 1) * sp.cos(chi) / sp.pi ** 3) == 0
      and sp.simplify(p1 - 1 / (4 * sp.pi ** 2)) == 0 and sp.simplify(p2 - 1 / (4 * sp.pi ** 2)) == 0,
      f"pass-1 residual {r1}; pass-2 residual {r2}")

print(f"\ntest_293: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
