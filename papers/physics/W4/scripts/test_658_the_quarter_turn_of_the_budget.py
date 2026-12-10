#!/usr/bin/env python3
"""
test_658 -- THE FOUR-SPEED BUDGET UNDER THE QUARTER TURN: THE WORLDLINE'S TILT CONTINUES TO THE RAPIDITY.

Ledger rows 82 and 3; derivation §2 (Proposition 2.1a, Corollaries 2.2-2.5, Remarks 2.6, 2.6a); cleanup list item 5.

In E^4 a worldline parametrised by arc length has a unit tangent, so |u| = 1 says nothing; the one datum at a point
is the tilt alpha against the advance. The reconstruction continues the advance by the quarter turn w = i c t
(derivation §46). Exact symbolic checks (sympy), units c = 1 where stated.

Pre-registered checks (written before the first run):

  P1 [exact] The tilt continues to the rapidity. With w = i t, a worldline's displacement (dw, dx) = ds (cos a, sin a)
     and ds = i dtau give cos a = dt/dtau and tan a = dx/dw = -i v. So a = -i eta with
     cos a = cosh eta = gamma, sin a = -i sinh eta = -i gamma beta, tan a = -i tanh eta = -i beta, and
     |v| = |tanh eta| < 1 for every real eta.

  P2 [exact] The unit circle becomes the unit hyperboloid: cos^2 a + sin^2 a = 1 is cosh^2 - sinh^2 = 1, i.e.
     u.u = -1 for u = (gamma, gamma beta) in (-,+,+,+); the Euclidean metric diag(1,1) on (w, x) pulls back under
     w = i t to diag(-1, 1).

  P3 [exact] Rotations become boosts and angles add to rapidities. The rotation by a in the (w, x) plane, written
     on (t, x) with w = i t, is the boost of rapidity eta when a = -i eta (real entries); rotations compose by adding
     angles, so boosts compose by adding rapidities, and the tangent addition formula becomes Einstein's:
     tan(a1 + a2) -> -i (b1 + b2)/(1 + b1 b2).

  P4 [exact] One metric, one cone. The complex zero set of w^2 + x^2 is w = +-i x, and with w = i t it is the
     light cone x = +-t, the same for every field because E^4 has one metric.

  P5 [exact] The mass shell is the budget. The Euclidean propagator 1/(k_w^2 + k^2 + m^2) has its poles at
     k_w = +-i E, E = sqrt(k^2 + m^2); divided by E^2 the shell is (m/E)^2 + (k/E)^2 = 1, the budget's circle with
     u_w = m/E; u_w = 0 for m = 0. And u_w = m/E = 1/gamma = dtau/dt for a particle (E = gamma m).

  P6 [exact] Reflection positivity orients the cone. The advance kernel int dk_w e^{i k_w w}/(k_w^2 + E^2) is
     (pi/E) e^{-E|w|}, positive and decaying for E > 0; continued with w = i t it is e^{-i E t}, positive frequency,
     with E >= |k|.

  P7 [exact] The same cone on the leaf and on the stack.
     (a) A graph leaf w = f(x) has induced metric delta + grad f grad f; under the turn it becomes
         delta - grad f grad f, whose determinant is 1 - |grad f|^2: spacelike exactly when |grad f| < 1, the
         ceiling (Condition 18.1).
     (b) The concentric stack dr^2 + r^2 dOmega_3^2 = r^2 (du^2 + dOmega_3^2) with u = ln r; the turn u = i eta gives
         r^2(-d eta^2 + d chi^2 + ...), so radial null lines have |d chi| = |d eta|.

  P8 [exact] The two angles. The budget's ratio circle has the real angle theta with cos theta = dtau/dt = sech eta
     and sin theta = v = tanh eta (W4 Proposition 5.2, theta = gd(eta)); the E^4 tilt continues to cos a = cosh eta.
     So cos theta cos a = 1, tan theta = sinh eta, and the ratio circle (dtau/dt)^2 + v^2 = 1 is u.u = -1 divided
     by gamma^2.

  Controls (must fail):
  C1 Without the turn (a real), tan a is unbounded on (0, pi/2) and tangents do not add to a bounded result: no
     limiting speed.
  C2 Remark 2.6a's normal fraction read without the turn, 1/sqrt(1 + v^2), agrees with sqrt(1 - v^2) only to
     O(v^2) and differs at O(v^4); with the turn (v_E = -i v) it is gamma exactly.

[Re-posed after the first run, 2 December 2026. P5 and P8 failed as first written, on how sympy writes results, not
on the claims: P5's poles came back as -i sqrt(k^2 + m^2) and sqrt(-k^2 - m^2), which the set comparison did not match
to +-i E; P8's identities need sqrt(cosh^2 eta) = cosh eta, which sympy does not simplify. Now P5 checks
q^2 = -E^2 and the imaginary parts at a point; P8 checks cos(atan s) = 1/sqrt(1 + s^2), sin(atan s) = s/sqrt(1 + s^2)
and 1 + sinh^2 = cosh^2 exactly, and the three identities at seven points to 1e-14. The claims are unchanged.]

The first run stopped in P3 on a coding slip (a sympy matrix has no .rewrite; now applied entrywise). No check was
changed.

Exits 0 if every check passes, 1 otherwise.
"""

import sys

import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


eta, eta1, eta2, t, x, w = sp.symbols("eta eta1 eta2 t x w", real=True)
b1, b2, v = sp.symbols("beta1 beta2 v", real=True)
a = -sp.I * eta
Z = lambda e: sp.simplify(sp.expand(e.rewrite(sp.exp))) == 0


def p1():
    gam = sp.cosh(eta)
    ok = (Z(sp.cos(a) - sp.cosh(eta)) and Z(sp.sin(a) + sp.I * sp.sinh(eta)) and Z(sp.tan(a) + sp.I * sp.tanh(eta)))
    # the map: dw = ds cos a, ds = i dtau, w = i t  =>  i dt = i dtau cos a  =>  cos a = dt/dtau = gamma
    dtau = sp.symbols("dtau", positive=True)
    dt = sp.cos(a) * dtau
    ok_map = Z(dt / dtau - gam)
    bound = sp.limit(sp.tanh(eta), eta, sp.oo) == 1 and sp.limit(sp.tanh(eta), eta, -sp.oo) == -1
    check("P1 the tilt continues to the rapidity: cos a = gamma, sin a = -i gamma beta, tan a = -i beta, |v| < 1",
          ok and ok_map and bound, "a = -i eta")


def p2():
    ok = Z(sp.cos(a) ** 2 + sp.sin(a) ** 2 - 1) and Z(sp.cosh(eta) ** 2 - sp.sinh(eta) ** 2 - 1)
    u = sp.Matrix([sp.cosh(eta), sp.sinh(eta)])
    eta_m = sp.diag(-1, 1)
    uu = sp.simplify((u.T * eta_m * u)[0])
    J = sp.Matrix([[sp.I, 0], [0, 1]])        # d(w, x)/d(t, x) with w = i t
    pulled = sp.simplify(J.T * sp.eye(2) * J)
    check("P2 the unit circle continues to the unit hyperboloid, u.u = -1; the metric diag(1,1) becomes diag(-1,1)",
          ok and uu == -1 and pulled == sp.diag(-1, 1), f"u.u = {uu}, pulled back metric = {list(pulled)}")


def p3():
    R = lambda ang: sp.Matrix([[sp.cos(ang), -sp.sin(ang)], [sp.sin(ang), sp.cos(ang)]])
    # act on (w, x) = (i t, x); express as a map on (t, x)
    S = sp.Matrix([[sp.I, 0], [0, 1]])
    ex = lambda M: M.applyfunc(lambda e: sp.simplify(sp.expand(e.rewrite(sp.exp))))
    B = ex(S.inv() * R(a) * S)
    boost = ex(sp.Matrix([[sp.cosh(eta), sp.sinh(eta)], [sp.sinh(eta), sp.cosh(eta)]]))
    is_boost = ex(B - boost) == sp.zeros(2) or ex(B - boost.subs(eta, -eta)) == sp.zeros(2)
    compose = ex(R(-sp.I * eta1) * R(-sp.I * eta2) - R(-sp.I * (eta1 + eta2)))
    t1, t2 = -sp.I * b1, -sp.I * b2
    einstein = sp.simplify((t1 + t2) / (1 - t1 * t2) - (-sp.I) * (b1 + b2) / (1 + b1 * b2))
    check("P3 rotations in the (w, x) plane continue to boosts, angles to rapidities, tangent addition to Einstein's",
          is_boost and compose == sp.zeros(2) and einstein == 0,
          "R(-i eta) on (t, x) = boost(eta); tan addition -> (b1 + b2)/(1 + b1 b2)")


def p4():
    sols = sp.solve(sp.Eq(w**2 + x**2, 0), w)
    cone = [sp.simplify(s_.subs(x, x)) for s_ in sols]
    ok = set(cone) == {sp.I * x, -sp.I * x}
    lc = [sp.solve(sp.Eq(sp.I * t, c), x) for c in cone]
    ok2 = set(sum(lc, [])) == {t, -t}
    check("P4 the complex null cone of w^2 + x^2 becomes the light cone x = +-t", ok and ok2,
          f"w = {cone}; with w = i t: x = {sum(lc, [])}")


def p5():
    kw, k, m = sp.symbols("k_w k m", positive=True)
    E = sp.sqrt(k**2 + m**2)
    q = sp.Symbol("q")
    poles = sp.solve(sp.Eq(q**2 + k**2 + m**2, 0), q)
    ok_poles = len(poles) == 2 and all(sp.simplify(p_**2 + E**2) == 0 for p_ in poles) and \
               sorted(complex(p_.subs({k: 0.7, m: 1.3})).imag for p_ in poles) == sorted([-float(E.subs({k: 0.7, m: 1.3})), float(E.subs({k: 0.7, m: 1.3}))])
    circle = sp.simplify((m / E) ** 2 + (k / E) ** 2)
    gam = sp.symbols("gamma", positive=True)
    ratio = sp.simplify(m / (gam * m))
    check("P5 the Euclidean pole continues to the mass shell; divided by E^2 it is the budget circle, u_w = m/E",
          ok_poles and circle == 1 and ratio == 1 / gam,
          f"poles {poles}; (m/E)^2 + (k/E)^2 = {circle}; u_w = m/(gamma m) = {ratio}")


def p6():
    kw = sp.symbols("k_w", real=True)
    E = sp.symbols("E", positive=True)
    ww = sp.symbols("w", positive=True)
    I = sp.integrate(sp.exp(sp.I * kw * ww) / (kw**2 + E**2), (kw, -sp.oo, sp.oo))
    I = sp.simplify(I)
    ok = sp.simplify(I - sp.pi / E * sp.exp(-E * ww)) == 0
    cont = sp.simplify((sp.pi / E * sp.exp(-E * ww)).subs(ww, sp.I * t))
    check("P6 the advance kernel is (pi/E) e^{-E w}; continued it is a positive frequency e^{-i E t}",
          ok and sp.simplify(cont - sp.pi / E * sp.exp(-sp.I * E * t)) == 0, f"kernel = {I}")


def p7():
    fx, fy, fz = sp.symbols("f_x f_y f_z", real=True)
    g = sp.Matrix([fx, fy, fz])
    eucl = sp.eye(3) + g * g.T
    turned = sp.eye(3) - g * g.T
    det_t = sp.factor(turned.det())
    ok_a = sp.simplify(det_t - (1 - fx**2 - fy**2 - fz**2)) == 0 and sp.simplify(eucl.det() - (1 + fx**2 + fy**2 + fz**2)) == 0
    # (b): radial null lines on the turned stack
    r = sp.symbols("r", positive=True)
    # metric coefficient check: dr = r du, so dr^2 + r^2 dchi^2 = r^2 (du^2 + dchi^2); turn du -> i d eta
    du, dchi, deta = sp.symbols("du dchi deta", real=True)
    m_e = r**2 * (du**2 + dchi**2)
    m_t = sp.expand(m_e.subs(du, sp.I * deta))
    null = sp.solve(sp.Eq(m_t, 0), dchi)
    ok_b = set(null) == {deta, -deta}
    check("P7 the turned graph leaf is spacelike iff |grad f| < 1 (the ceiling); on the stack |d chi| = |d eta|",
          ok_a and ok_b, f"det = {det_t}; radial null: d chi = {null}")


def p8():
    theta = sp.atan(sp.sinh(eta))          # gd(eta)
    s_ = sp.symbols("s", real=True)
    exact = (sp.simplify(sp.cos(sp.atan(s_)) - 1 / sp.sqrt(1 + s_**2)) == 0
             and sp.simplify(sp.sin(sp.atan(s_)) - s_ / sp.sqrt(1 + s_**2)) == 0
             and Z(1 + sp.sinh(eta) ** 2 - sp.cosh(eta) ** 2))       # and cosh > 0, so sqrt(1 + sinh^2) = cosh
    pts = (-2.3, -0.4, 0.0, 0.2, 0.9, 1.7, 3.1)
    num_ok = all(abs(complex(f.subs(eta, e_).evalf())) < 1e-14
                 for e_ in pts for f in (sp.cos(theta) - 1 / sp.cosh(eta), sp.sin(theta) - sp.tanh(eta),
                                         sp.cos(theta) * sp.cos(a) - 1))
    ok = exact and num_ok and Z(sp.tan(theta) - sp.sinh(eta))
    gd_alt = sp.simplify((2 * sp.atan(sp.tanh(eta / 2)) - theta).rewrite(sp.exp))
    circ = sp.simplify((1 / sp.cosh(eta)) ** 2 + sp.tanh(eta) ** 2)
    hyper_over = sp.simplify((sp.cosh(eta) ** 2 - sp.sinh(eta) ** 2) / sp.cosh(eta) ** 2 - (1 / sp.cosh(eta)) ** 2)
    num = float(gd_alt.subs(eta, 0.73).evalf())
    check("P8 the ratio circle's angle theta = gd(eta) and the E^4 tilt a = -i eta: cos theta cos a = 1; the ratio "
          "circle is u.u = -1 over gamma^2",
          ok and abs(num) < 1e-12 and circ == 1 and hyper_over == 0,
          "cos theta = sech eta, sin theta = tanh eta, tan theta = sinh eta")


def controls():
    al = sp.symbols("alpha", real=True)
    unb = sp.limit(sp.tan(al), al, sp.pi / 2, dir="-") == sp.oo
    add = sp.N(sp.tan(sp.Rational(6, 5)))
    check("C1 [control] without the turn tan a is unbounded and tangent addition has no limit speed",
          unb and add > 2, f"tan(0.6 + 0.6) = {add:.3f} > 1")
    raw = sp.series(1 / sp.sqrt(1 + v**2), v, 0, 6).removeO()
    sr = sp.series(sp.sqrt(1 - v**2), v, 0, 6).removeO()
    diff = sp.expand(raw - sr)
    turned = sp.simplify(1 / sp.sqrt(1 + (-sp.I * v) ** 2) - 1 / sp.sqrt(1 - v**2))
    check("C2 [control] read without the turn, 1/sqrt(1 + v^2) differs from sqrt(1 - v^2) at O(v^4); with the "
          "turn it is gamma exactly",
          diff.coeff(v, 2) == 0 and diff.coeff(v, 4) != 0 and turned == 0,
          f"difference = {diff}")


def main():
    print("=== test_658: the quarter turn of the budget ===")
    p1(); p2(); p3(); p4(); p5(); p6(); p7(); p8(); controls()
    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - n_fail} pass, {n_fail} fail")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
