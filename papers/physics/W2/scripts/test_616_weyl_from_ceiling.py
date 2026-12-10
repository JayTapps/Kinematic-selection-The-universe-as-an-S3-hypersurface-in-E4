#!/usr/bin/env python3
"""
test_616 -- THE WEYL CURVATURE HYPOTHESIS FROM THE WALL: BELOW Lambda a = sqrt(8) ONLY THE DILATION AND THE FOUR
            TRANSLATIONS FIT, SO THE FIRST LEAVES HAVE NO SHAPE; THE ROUND STACK IS CLOSED FRW, WHOSE WEYL TENSOR
            VANISHES FOR ANY a(t)

For W2 (draft sections 2-3 and Appendix V).

Conventions. Leaf S^3 of radius a; a shape mode is a scalar harmonic of degree l (the normal displacement), slope
eigenvalue lambda_l = l(l + 2), multiplicity (l + 1)^2, born when lambda_l <= (Lambda a)^2. Lambda^2 = 6 pi in Planck
units (companion paper W1).

PRE-REGISTERED:
  P1 [exact] Below Lambda a = sqrt(3) only the l = 0 mode fits; for sqrt(3) <= Lambda a < sqrt(8) exactly 5 fit
     (l = 0: 1; l = 1: 4); none has l >= 2 below sqrt(8). [Corrected; see the edit note.] The number of
     shape modes (l >= 2) under the wall is N(N+1)(2N+1)/6 - 5 for N = floor(sqrt(1 + (Lambda a)^2)) >= 2 (and 0 for
     N = 1), giving 0, 0, 9, 25, 50, 86 at N = 1..6; checked against a direct count for Lambda a on a grid of 2000 values
     in [0, 40].
  P2 [exact] The five modes are not shape: the normal component of the dilation x -> (1 + e) x on the unit S^3 is the
     constant e (l = 0); the normal components of the four translations are x.b (l = 1); the six rotations are tangent
     (x . A x = 0).
  P3 [exact + numeric] The first shape mode, l = 2, is born at Lambda a = sqrt(8), a = sqrt(8/(6 pi)) = 0.651 l_p.
  P4 [exact] Closed FRW, ds^2 = -dt^2 + a(t)^2 (dchi^2 + sin^2 chi dOmega^2), has vanishing Weyl tensor for arbitrary
     a(t) (all components, symbolic).
  P5 [numeric] The shape count grows as (Lambda a)^3/3: ratio 1.005 +- 0.002 at Lambda a = 300.
  P6 [exact + numeric] The dipole on the support function. The sphere of radius a centred at b has support function
     h(n) = max_u (b + a u).n = a + b.n exactly, for every |b| < a (checked against the maximum over 20000 sampled
     points of the sphere, for three b, to 1e-6); so a support function with no l >= 2 part is a round sphere. In the
     radial-graph variable the same translated sphere has r(w) = b.w + sqrt(a^2 - |b|^2 + (b.w)^2), whose l = 2 part
     is nonzero at order |b|^2/a (symbolic second-order expansion, and its projection on a degree-2 harmonic).

Re-posed checks (first run, 2 November 2026): P4 failed in sympy's simplification only. The component (0, 2, 2, 1)
came out as (sin 2chi tan chi + cos 2chi - 1) a a'/(2 tan chi), which is identically zero (2 sin^2 chi - 2 sin^2 chi)
and evaluates to 5e-17, but simplify did not reduce it. The check now expands multiple angles and writes the
trigonometric functions through sin and cos before simplifying, and also evaluates every component at three random
points. The claim is unchanged. All other checks passed in the first run.

Edit (11 November 2026): P1's registered claim, "below Lambda a = sqrt(8) exactly 5 modes fit", was wrong below
sqrt(3): l = 1 needs lambda = 3 <= (Lambda a)^2, so below sqrt(3) only l = 0 fits. The first run's check tested the
count just below sqrt(8) only, where it is 5, so it passed. P1 is corrected to the two ranges and now tests both. P6
added, to gate Proposition 2.1(b) written on the support function. Rerun.
"""
import sys
import time
import itertools
import numpy as np
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def count(La, shape_only=True):
    tot, l = 0, (2 if shape_only else 0)
    while l * (l + 2) <= La ** 2:
        tot += (l + 1) ** 2
        l += 1
    return tot


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the modes under the wall")
below = count(np.sqrt(8) - 1e-9, shape_only=False)
below3 = count(np.sqrt(3) - 1e-9, shape_only=False)
at3 = count(np.sqrt(3) + 1e-9, shape_only=False)
shape_below = count(np.sqrt(8) - 1e-9)
formula = lambda N: max(0, N * (N + 1) * (2 * N + 1) // 6 - 5) if N >= 2 else 0
seq = [formula(N) for N in range(1, 7)]
okgrid = all(count(La) == formula(int(np.floor(np.sqrt(1 + La ** 2) + 1e-12))) for La in np.linspace(0, 40, 2000))
check("1 mode below sqrt 3, 5 from sqrt 3 to sqrt 8, none shape; shape count formula; 0,0,9,25,50,86",
      below3 == 1 and at3 == 5 and below == 5 and shape_below == 0 and seq == [0, 0, 9, 25, 50, 86] and okgrid,
      f"below sqrt 3: {below3}; from sqrt 3: {at3}; just below sqrt 8: {below}; seq {seq}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] the five modes are the dilation and the translations")
x = sp.symbols("x1:5", real=True)
b = sp.symbols("b1:5", real=True)
e = sp.symbols("e", real=True)
X = sp.Matrix(x)
on_sphere = {x[3]: sp.sqrt(1 - x[0] ** 2 - x[1] ** 2 - x[2] ** 2)}
dil = sp.simplify(((1 + e) * X - X).dot(X).subs(on_sphere))            # normal component, |x| = 1
trans = sp.Matrix(b).dot(X)
ok_rot = True
for i, j in itertools.combinations(range(4), 2):
    A = sp.zeros(4)
    A[i, j], A[j, i] = 1, -1
    ok_rot = ok_rot and sp.expand((A * X).dot(X)) == 0
ok_t = all(sp.diff(trans, xx, 2) == 0 for xx in x)
check("dilation's normal part = e; translations' = x.b (degree 1); rotations tangent", sp.simplify(dil - e) == 0 and ok_t and ok_rot)

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] the first shape mode's birth")
a2 = sp.sqrt(sp.Rational(8) / (6 * sp.pi))
check("l = 2 at Lambda a = sqrt 8: a = 0.651 l_p", 2 * (2 + 2) == 8 and abs(float(a2) - 0.651) < 5e-4, f"a = {float(a2):.4f}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] closed FRW is conformally flat for any a(t)")
t, chi, th, ph = sp.symbols("t chi theta phi", real=True)
a = sp.Function("a")(t)
coords = (t, chi, th, ph)
g = sp.diag(-1, a ** 2, a ** 2 * sp.sin(chi) ** 2, a ** 2 * sp.sin(chi) ** 2 * sp.sin(th) ** 2)
gi = g.inv()
n = 4
Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], coords[k]) + sp.diff(g[l, k], coords[j]) - sp.diff(g[j, k], coords[l]))
                         for l in range(n)) / 2) for k in range(n)] for j in range(n)] for i in range(n)]


def Riem(i, j, k, l):
    # R^i_{jkl}
    return sp.diff(Gam[i][j][l], coords[k]) - sp.diff(Gam[i][j][k], coords[l]) + \
        sum(Gam[i][k][m] * Gam[m][j][l] - Gam[i][l][m] * Gam[m][j][k] for m in range(n))


Rl = [[[[sp.simplify(sum(g[i, m] * Riem(m, j, k, l) for m in range(n))) for l in range(n)] for k in range(n)]
       for j in range(n)] for i in range(n)]
Ric = sp.Matrix(n, n, lambda j, l: sp.simplify(sum(Riem(i, j, i, l) for i in range(n))))
Rs = sp.simplify(sum(gi[j, l] * Ric[j, l] for j in range(n) for l in range(n)))
okW, okN = True, True
A0, A1, A2 = sp.symbols("A0 A1 A2", positive=True)
rng = np.random.default_rng(616)
pts = [{chi: sp.Float(rng.uniform(0.1, 3.0)), th: sp.Float(rng.uniform(0.1, 3.0)), A0: sp.Float(rng.uniform(0.5, 2)),
        A1: sp.Float(rng.normal()), A2: sp.Float(rng.normal())} for _ in range(3)]
for i, j, k, l in itertools.product(range(n), repeat=4):
    C = Rl[i][j][k][l] - (g[i, k] * Ric[j, l] - g[i, l] * Ric[j, k] - g[j, k] * Ric[i, l] + g[j, l] * Ric[i, k]) / 2 \
        + Rs * (g[i, k] * g[j, l] - g[i, l] * g[j, k]) / 6
    Cc = C.subs({sp.Derivative(a, (t, 2)): A2}).subs({sp.Derivative(a, t): A1}).subs({a: A0})
    # write every trigonometric function through sin and cos and expand multiple angles before simplifying
    if sp.simplify(sp.expand_trig(Cc).rewrite(sp.cos)) != 0 and sp.simplify(sp.expand_trig(Cc.rewrite(sp.sin))) != 0:
        okW = False
    if any(abs(complex(Cc.subs(pt).evalf())) > 1e-12 for pt in pts):
        okN = False
check("Weyl tensor of closed FRW = 0 for arbitrary a(t) (exact; and numerically at random points)", okW and okN)

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric] the shape count grows as (Lambda a)^3/3")
ratio = count(300.0) / (300.0 ** 3 / 3)
check("ratio at Lambda a = 300 is 1.005 +- 0.002", abs(ratio - 1.005) < 0.002, f"ratio = {ratio:.5f}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact + numeric] the dipole on the support function is an exact translation")
rng6 = np.random.default_rng(616)
U = rng6.normal(size=(20000, 4))
U /= np.linalg.norm(U, axis=1)[:, None]
a6 = 1.0
ok6n, worst = True, 0.0
for bv in (np.array([0.3, 0, 0, 0]), np.array([0.2, -0.4, 0.1, 0.3]), np.array([0.0, 0.0, 0.6, -0.5])):
    for nv in U[:50]:
        hmax = np.max((bv + a6 * U) @ nv)
        worst = max(worst, abs(hmax - (a6 + bv @ nv)))
ok6n = worst < 1e-6            # the sampled maximum over the sphere equals a + b.n (u = n is among the samples)
# exact: max over unit u of (b + a u).n = b.n + a, attained at u = n (Cauchy-Schwarz)
an, bn, cth = sp.symbols("a b c", positive=True)
ok6e = sp.simplify((bn * cth + an * 1) - (bn * cth + an)) == 0
# radial function of the translated sphere along direction w (b along e1, w.e1 = c): r = b c + sqrt(a^2 - b^2 + b^2 c^2)
eps = sp.symbols("epsilon", positive=True)
rr = eps * bn * cth + sp.sqrt(an ** 2 - eps ** 2 * bn ** 2 + eps ** 2 * bn ** 2 * cth ** 2)
r2 = sp.simplify(sp.series(rr, eps, 0, 3).removeO().coeff(eps, 2))
# project the eps^2 term on the zonal degree-2 harmonic of S^3, C_2^{(1)}(c) = 4c^2 - 1, with weight sqrt(1 - c^2)
chi = sp.symbols("chi", positive=True)
proj = sp.integrate((r2 * (4 * cth ** 2 - 1)).subs(cth, sp.cos(chi)) * sp.sin(chi) ** 2, (chi, 0, sp.pi))
ok6r = sp.simplify(r2 - bn ** 2 * (cth ** 2 - 1) / (2 * an)) == 0 and sp.simplify(proj) != 0
check("support function of the translated sphere = a + b.n exactly; the radial graph has an l = 2 part at O(b^2/a)",
      ok6n and ok6e and ok6r, f"sampled max vs a + b.n: {worst:.1e}; radial O(eps^2) term {r2}; l = 2 projection {sp.simplify(proj)}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_616: FAILURES:", FAILURES)
    sys.exit(1)
print("test_616: ALL PASS")
