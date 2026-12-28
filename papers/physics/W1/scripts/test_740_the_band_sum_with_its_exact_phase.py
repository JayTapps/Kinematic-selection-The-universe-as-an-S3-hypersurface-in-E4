#!/usr/bin/env python3
"""test_740: W1 Proposition 4.5 with the exact phase (Hexagon's note of 28 December 2026 on 2611.01410v3).

On a leaf whose great circles have lengths 2 pi a (1 - eps s), level n spreads into frequencies n(1 + eps s), and a
literal sharp cut keeps n(1 + eps s) <= X = sqrt(1 + K^2), so for fixed s the n-sum ends at X/(1 + eps s). The energy is
    E(X) = 1/2 sum_n n^3 < (1 + eps s) 1[n(1 + eps s) <= X] >_rho ,
and its smooth part is V (K^4/8 + K^2/4) + O(1) with V = <(1 + eps s)^-3>. The note: the remainder's phase is
2 pi k X/(1 + eps s), not its linearisation 2 pi k X(1 - eps s), and for the band rho = 1 - |s|, eps = 1/9,
X = 90(4j + 1), every factor chi(2 pi k eps X) of the linearised bound vanishes, while E = (81/80) X^4/8 - X/4 + 1/24.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  for the triangular band at eps = 1/9 and X = 90(4j + 1), j = 0..3, E equals the note's closed form exactly
      (exact rational arithmetic), and V = 81/80.
  P2  there the remainder E - V(K^4/8 + K^2/4) is -X/4 + 1/24 + V/8, linear in X: the X^2 term, which carries the
      Einstein-Hilbert coefficient, is exactly the smooth one.
  P3  at generic X (not on the note's progression) and for the parabolic band rho = (3/4)(1 - s^2), the remainder
      stays O(X): |R|/X < 1 at every X tried, so against the Einstein-Hilbert term V K^2/4 it is at most 4/X.
  P4  the corrected bound: with the exact phase, the k-th harmonic carries the transform of rho(s)(1 + eps s)^-2 at
      2 pi k X/(1 + eps s); for a band with kinks this falls as (k eps X)^-2, so |R| <= C X/eps^2. The computed
      |R| sits under 3 zeta(3) X/(8 pi^3 eps^2) times the kink count, for both bands at every X tried.
  C1  control: the linearised bound is zero on the note's progression while the remainder is not, which is the error
      the exact phase corrects.
"""
import math
from fractions import Fraction as Fr

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


def tri_AB(t):  # partial moments of rho = 1 - |s| on [-1, 1]: A = int rho, B = int s rho, from -1 to t
    if t <= -1:
        return Fr(0), Fr(0)
    if t >= 1:
        return Fr(1), Fr(0)
    if t <= 0:
        return (1 + t) ** 2 / 2, t * t / 2 + t ** 3 / 3 - Fr(1, 6)
    return Fr(1, 2) + t - t * t / 2, -Fr(1, 6) + t * t / 2 - t ** 3 / 3


def par_AB(t):  # rho = (3/4)(1 - s^2)
    if t <= -1:
        return Fr(0), Fr(0)
    if t >= 1:
        return Fr(1), Fr(0)
    A = Fr(3, 4) * (t - t ** 3 / 3) + Fr(1, 2)
    B = Fr(3, 4) * (t * t / 2 - t ** 4 / 4) - Fr(3, 16)
    return A, B


def energy(X, eps, AB):
    X = Fr(X)
    tot, n = Fr(0), 1
    while n * (1 - eps) <= X:
        A, B = AB((X / n - 1) / eps)
        tot += n ** 3 * (A + eps * B)
        n += 1
    return tot / 2


def V3(eps, rho, steps=4000):  # <(1 + eps s)^-3> by Simpson (exact value checked for the triangle below)
    h = 2 / steps
    s = [-1 + i * h for i in range(steps + 1)]
    f = [rho(x) * (1 + eps * x) ** -3 for x in s]
    return h / 3 * (f[0] + f[-1] + 4 * sum(f[1:-1:2]) + 2 * sum(f[2:-1:2]))


eps = Fr(1, 9)
# P1, P2: the note's example
Vt = Fr(81, 80)
vt_num = V3(float(eps), lambda x: 1 - abs(x))
p1, p2 = True, True
rows = []
for j in range(4):
    X = 90 * (4 * j + 1)
    E = energy(X, eps, tri_AB)
    p1 &= E == Fr(81, 80) * Fr(X) ** 4 / 8 - Fr(X, 4) + Fr(1, 24)
    K2 = Fr(X) ** 2 - 1
    R = E - Vt * (K2 * K2 / 8 + K2 / 4)
    p2 &= R == -Fr(X, 4) + Fr(1, 24) + Vt / 8
    rows.append((X, float(R)))
check("P1 the note's closed form holds exactly for X = 90(4j+1), j = 0..3, and V = 81/80", p1 and abs(vt_num - 81 / 80) < 1e-9,
      "V by quadrature %.12f" % vt_num)
check("P2 the remainder is -X/4 + 1/24 + V/8, linear in X: the Einstein-Hilbert (X^2) term is the smooth one", p2,
      ", ".join("R(%d) = %.3f" % r for r in rows))

# P3: generic X and the parabolic band
gen = []
for AB, rho, name in ((tri_AB, lambda x: 1 - abs(x), "triangle"), (par_AB, lambda x: .75 * (1 - x * x), "parabola")):
    V = V3(float(eps), rho)
    Xs = [Fr(1003, 10) * m for m in (1, 2, 4, 8, 10)]
    Rs = []
    for X in Xs:
        E = float(energy(X, eps, AB))
        K2 = float(X) ** 2 - 1
        Rs.append(E - V * (K2 * K2 / 8 + K2 / 4))
    gen.append((name, [abs(r) / float(X) for r, X in zip(Rs, Xs)], Xs, Rs))
# R = O(X) means the X^2 (Einstein-Hilbert) term V K^2/4 is the smooth one up to a relative O(1/X): check |R|/X bounded
# and |R| / (V K^2/4) <= 4/X at every X tried
p3 = True
info = []
for name, ratios, Xs, Rs in gen:
    rel = [abs(r) / (81 / 80 * (float(X) ** 2 - 1) / 4) * float(X) for r, X in zip(Rs, Xs)]
    p3 &= max(ratios) < 1 and max(rel) < 4
    info.append("%s: |R|/X <= %.3f, X |R|/(V K^2/4) <= %.2f" % (name, max(ratios), max(rel)))
check("P3 at generic X and for the parabolic band the remainder stays O(X), so the Einstein-Hilbert term is the smooth one to O(1/X)", p3, "; ".join(info))

# P4: the corrected bound C X / eps^2, with C = 3 zeta(3)/(8 pi^3) per kink; the triangle has three kinks (two ends and
# the apex), the parabola two (its ends)
z3 = 1.2020569031595942
C = 3 * z3 / (8 * math.pi ** 3)
p4 = True
info = []
for (name, ratios, Xs, Rs), kinks in zip(gen, (3, 2)):
    bound = kinks * C / float(eps) ** 2
    p4 &= max(ratios) <= bound
    info.append("%s: max |R|/X %.3f under %.3f" % (name, max(ratios), bound))
p4 &= all(abs(r) / X <= 3 * C / float(eps) ** 2 for X, r in rows)
check("P4 with the exact phase the remainder is under C X/eps^2 for both bands at every X tried", p4, "; ".join(info))

# C1: the linearised bound vanishes on the note's progression; the remainder does not
chi = lambda t: 2 * (1 - math.cos(t)) / t ** 2  # transform of the triangle
lin = max(abs(chi(2 * math.pi * k * float(eps) * X)) for X, _ in rows for k in range(1, 50))
check("C1 control: the linearised bound is zero there while the remainder is not", lin < 1e-12 and min(abs(r) for _, r in rows) > 20,
      "largest linearised factor %.1e; smallest |R| %.1f" % (lin, min(abs(r) for _, r in rows)))

print("%d/%d" % (sum(ok), len(ok)))
raise SystemExit(0 if all(ok) else 1)
