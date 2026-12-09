#!/usr/bin/env python3
"""
test_301 -- WHY THE WHOLE LEAF CANNOT BE FLEXIBLE: THE WALL KEEPS EVERY CONFIGURATION SMOOTH, AND
ONLY DECAYING CONTENT HIDES IN CORRUGATIONS

Derivation: Remark 17.5a (17 October 2026 paragraph), answering the second external review's
question of what stops the whole immersion living in the flexible C^(1,alpha) regime. Canon used:
§34j Route 2 (the measure leaf by leaf, the wall on the leaf slope), Condition 18.1, Theorem 18.2
(zero average) and §18.4, §38.5 (the weak limit).

PRE-REGISTERED:
  P1 [E4] the measure's derivative variances. On a leaf, level n (lambda = n^2 - 1, multiplicity
          n^2) carries variance proportional to 1/n (Route 2, same leaf). Without a wall the sum
          for <|grad^k f|^2>, sum n^2 lambda^k / n, diverges already at k = 1; with the wall (hard,
          lambda <= (Lambda a)^2, or a smooth wall exp(-lambda/(Lambda a)^2)) it is finite for every
          k checked (k <= 8). Finite variance of every derivative is what makes the samples of a
          Gaussian field smooth (cited, not tested): the measure carries smooth configurations only.
  P2 [E4] the corrugation regime. For f = (s/k) sin(k x) the coarse-grained metric gain <f'^2> =
          s^2/2 does not depend on k, while the curvature amplitude max|f''| = s k and the
          alpha-Holder seminorm of f' grow with k. At fixed slope the coarse-grained effect is
          C^1 data; the C^(1,alpha) object is the limit k -> infinity at fixed slope, which the
          wall (k <= Lambda) excludes. Convex integration needs infinitely many stages at unbounded
          frequency (cited, not tested), so no configuration in the measure is a Nash-Kuiper
          immersion.
  P3 [E4] Theorem 18.2's split. The ball average of a far field r^(-p) is 3 L^(-p)/(3 - p) for
          0 <= p < 3: it vanishes as L grows for every p > 0 and stays at 1 for p = 0. Homogeneous
          or global content cannot be a zero-mean corrugation; it belongs to the coarse-grained
          background, which is C^2 and obeys §§14-16 and §26a.
"""
import sys
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 30

# ---------------------------------------------------------------- P1
print("P1  the measure's derivative variances, with and without the wall")
La = 40   # Lambda * a


def S(k, N, wall):
    tot = mp.mpf(0)
    for n in range(2, N + 1):
        lam = n * n - 1
        w = 1 if wall == 'none' else (mp.e**(-mp.mpf(lam) / La**2) if wall == 'smooth' else (1 if lam <= La**2 else 0))
        tot += mp.mpf(n)**2 * mp.mpf(lam)**k / n * w
    return tot


grow = [S(1, N, 'none') for N in (200, 400, 800)]
check("no wall: <|grad f|^2> grows without bound (about N^4)", grow[1] / grow[0] > 12 and grow[2] / grow[1] > 12,
      f"ratios {mp.nstr(grow[1]/grow[0],4)}, {mp.nstr(grow[2]/grow[1],4)}")
ok1 = True
for k in range(0, 9):
    a1, a2 = S(k, 40 * La, 'smooth'), S(k, 80 * La, 'smooth')
    h1, h2 = S(k, 40 * La, 'hard'), S(k, 80 * La, 'hard')
    ok1 &= mp.almosteq(a1, a2, 1e-20) and h1 == h2 and mp.isfinite(a1)
check("with the wall (smooth or hard): finite for every k = 0..8, unchanged by raising the sum's range", ok1)

# ---------------------------------------------------------------- P2
print("P2  slope against curvature in a corrugation")
x, s, k = sp.symbols('x s k', positive=True)
f = s / k * sp.sin(k * x)
gain = sp.simplify(sp.integrate(sp.diff(f, x)**2, (x, 0, 2 * sp.pi / k)) / (2 * sp.pi / k))
check("<f'^2> = s^2/2, independent of k", sp.simplify(gain - s**2 / 2) == 0, str(gain))
curv = sp.simplify(sp.diff(f, x, 2).subs(x, sp.pi / (2 * k)))
check("max |f''| = s k: curvature grows with frequency at fixed slope", sp.simplify(sp.Abs(curv) - s * k) == 0)
al = sp.Rational(1, 7)
holder = 2 * s / (sp.pi / k)**al        # oscillation 2s of f' over half a period
check("the alpha-Holder seminorm of f' grows as k^alpha (alpha = 1/7): only C^1 data survives k -> oo",
      sp.limit(holder, k, sp.oo) == sp.oo and sp.limit(gain, k, sp.oo) == s**2 / 2)

# ---------------------------------------------------------------- P3
print("P3  only decaying content averages away")
r, L, p = sp.symbols('r L p', positive=True)
avg = sp.simplify(3 / L**3 * sp.integrate(r**(-p) * r**2, (r, 0, L), conds='none'))
check("ball average of r^-p = 3 L^-p/(3 - p) for p < 3", sp.simplify(avg - 3 * L**(-p) / (3 - p)) == 0, str(avg))
ok3 = all(sp.limit(avg.subs(p, pv), L, sp.oo) == 0 for pv in (sp.Rational(1, 2), 1, 2))
check("vanishes as L grows for p = 1/2, 1, 2 (Theorem 18.2)", ok3)
check("stays at 1 for p = 0: homogeneous content is background", sp.simplify(avg.subs(p, 0)) == 1)

print()
print(f"test_301: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
