#!/usr/bin/env python3
"""test_651 -- OpenAI's tripod rate gives the conformal Fisher ladder d^2/(d+1).

Source: OpenAI, "The matrix multiplication exponent is nine fourths" (24 November 2026),
github.com/openai/math, preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026,
build/boundary.tex, Proposition "Tripod principle": three sites at pairwise distances a_i + a_j have
common-label rate D(a) >= D_*(a) = a_1 + a_2 + a_3 - (1/a_1 + 1/a_2 + 1/a_3)^(-1). Equal arms give
D = 3 - 1/3 = 8/3, and the three wires of the matrix multiplication tensor (total length 6) give
omega >= 6/(8/3) = 9/4 (intro.tex, motion.tex). The companion paper ("Euclidean geometry in the
asymptotic spectrum of tensors") prices a bit shared among sites at the normalized mean width of their
convex hull: Kubota's quantity, the one KS's F5 dictionary uses for the leaf's energy.

What this script shows, with the same D_* on d legs and one wire between every pair of sites:
  P1  the total wire length is (d-1) * sum(a) for every arm vector a;
  P2  at equal arms the ratio wires / D_* is d^2/(d+1) exactly: the KS conformal Fisher ladder
      (derivation v4, ledger row 130; section 34 of the atlas: 4/3 shells, 9/4 leaf, 16/5 instanton);
  P3  d = 3 reproduces OpenAI's numbers: D_* = 8/3, ratio 6/(8/3) = 9/4;
  P4  Euclidean placement (rate = half the perimeter = sum(a) at d = 3) gives OpenAI's ratio 2;
  P5  for every arm vector the ratio is at most d^2/(d+1), with equality only at equal arms (AM-HM):
      the round configuration is the unique extremum, as the round leaf is in Alexandrov-Fenchel;
  P6  the two d = 3 coincidences of the ladder hold here and only at d = 3:
      d^2/(d+1) = (d/2)^2, and rung(d-1) * rung(d) = d (OpenAI's 9/4 = 3/(4/3); the October upper
      bound omega <= 3/gamma with gamma = 4/3).
Exit 0 only if all PASS.
"""
import random
import sympy as sp

ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond)
    print(("PASS " if cond else "FAIL ") + name)

d, a, k = sp.symbols("d a k", positive=True)

def Dstar(arms):
    return sum(arms) - 1 / sum(1 / x for x in arms)

def wires(arms):
    n = len(arms)
    return sum(arms[i] + arms[j] for i in range(n) for j in range(i + 1, n))

# P1, symbolic for d = 2..6
p1 = True
for n in range(2, 7):
    xs = sp.symbols(f"x1:{n+1}", positive=True)
    p1 &= sp.simplify(wires(list(xs)) - (n - 1) * sum(xs)) == 0
check("P1 total wire length = (d-1) * sum(a), d = 2..6", p1)

# P2, general d at equal arms
ratio_equal = sp.simplify(((d - 1) * d * a) / (d * a - a / d))
check("P2 equal-arm ratio = d^2/(d+1) for all d", sp.simplify(ratio_equal - d**2 / (d + 1)) == 0)
ladder = {2: sp.Rational(4, 3), 3: sp.Rational(9, 4), 4: sp.Rational(16, 5)}
p2b = all(sp.nsimplify(wires([1] * n) / Dstar([sp.Integer(1)] * n)) == v for n, v in ladder.items())
check("P2 rungs 4/3, 9/4, 16/5 at d = 2, 3, 4 (shells, leaf, instanton)", p2b)

# P3
one = sp.Integer(1)
check("P3 D_*(1,1,1) = 8/3 and 6/(8/3) = 9/4",
      Dstar([one, one, one]) == sp.Rational(8, 3) and wires([one] * 3) / Dstar([one] * 3) == sp.Rational(9, 4))

# P4
check("P4 Euclidean rate sum(a) = 3 gives ratio 2", wires([one] * 3) / 3 == 2)

# P5: proof by AM-HM, then a numeric sweep
# (sum 1/a)^(-1) <= sum(a)/d^2, so D_* >= sum(a)(1 - 1/d^2) and ratio <= (d-1)/(1 - 1/d^2) = d^2/(d+1).
bound = sp.simplify((d - 1) / (1 - 1 / d**2) - d**2 / (d + 1))
random.seed(651)
worst = 0.0
for _ in range(20000):
    n = random.randint(2, 6)
    arms = [random.uniform(0.01, 10.0) for _ in range(n)]
    r = wires(arms) / Dstar(arms)
    worst = max(worst, r - n * n / (n + 1))
near_equal = wires([1.0, 1.0, 1.0 + 1e-6]) / Dstar([1.0, 1.0, 1.0 + 1e-6]) < 9 / 4
check(f"P5 ratio <= d^2/(d+1) for every arm vector (AM-HM bound identity {bound}; max excess {worst:.2e})",
      bound == 0 and worst <= 1e-12 and near_equal)

# P6
sol1 = sp.solve(sp.Eq(k**2 / (k + 1), (k / 2) ** 2), k)
sol2 = sp.solve(sp.Eq(((k - 1) ** 2 / k) * (k**2 / (k + 1)), k), k)
check(f"P6 d^2/(d+1) = (d/2)^2 only at d = 3 (solutions {sol1})", sol1 == [3])
check(f"P6 rung(d-1)*rung(d) = d only at d = 3 (solutions {sol2}); 3/(4/3) = 9/4",
      sol2 == [3] and sp.Integer(3) / sp.Rational(4, 3) == sp.Rational(9, 4))

print("ALL PASS" if ok else "SOME FAIL")
raise SystemExit(0 if ok else 1)
