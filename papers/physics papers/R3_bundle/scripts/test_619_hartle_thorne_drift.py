#!/usr/bin/env python3
"""
test_619 -- F5 FOLLOW-UP: AROUND A SLOWLY ROTATING STAR (HARTLE-THORNE EXTERIOR, O(J^2)), DUST FALLING FREELY FROM REST AT
            INFINITY WITH ZERO ANGULAR MOMENTUM ACQUIRES A MERIDIONAL DRIFT PROPORTIONAL TO THE STAR'S EXCESS QUADRUPOLE
            Q - Q_Kerr, AND TO NOTHING ELSE; FOR KERR (Q = -J^2/M) IT VANISHES

For R3 (notes and FINDINGS F5). Follows test_604 (Kerr: no drift at any order, Boyer-Lindquist coordinates).

Setting (Jay, 2 November): the leaf outside the star is the dust free-fall slicing, S = t + W(r, theta), u = -dS,
E = -u_t = 1, L = 0, future-directed and ingoing (W0' > 0).
The Hartle-Thorne exterior to O(J^2) is Kerr's to O(a^2), a = J/M, plus a static quadrupole perturbation of
Schwarzschild with amplitude c = -(5/4)(Q - Q_Kerr)/M^3, Q the mass quadrupole, Q_Kerr = -J^2/M (Hartle and Thorne
1968, whose k1 carries (5/8)(Q_HT - J^2/M)/M^3 with Q_HT = -Q; the quadrupole terms in the form given by Abramowicz,
Almergren, Kluzniak and Thampan 2003, gr-qc/0312070), checked here against the vacuum equations (P1) and against
the Newtonian potential of a mass quadrupole (P5). Kerr's part has no drift (test_604 P2), so the O(J^2) drift is the quadrupole part's.

The quadrupole perturbation (x = r/M - 1, P2 = P2(cos theta), eps the bookkeeping parameter):
  g_tt = -f (1 + eps A P2),  g_rr = (1/f)(1 - eps A P2),  g_thth = r^2 (1 + eps K P2),  g_phph = sin^2 theta g_thth,
  A = Q22(x),  K = (2M/sqrt(r(r - 2M))) Q21(x) - Q22(x),
  Q21(x) = sqrt(x^2 - 1) [(3x^2 - 2)/(x^2 - 1) - (3x/2) ln((x+1)/(x-1))],
  Q22(x) = (3/2)(x^2 - 1) ln((x+1)/(x-1)) - (3x^3 - 5x)/(x^2 - 1).

PRE-REGISTERED:
  P1 [numeric, 30 digits] The perturbation solves the linearised vacuum equations: every component of the O(eps) Ricci
     tensor vanishes (relative to the size of its individual terms, below 1e-20) at five points (r/M, theta) outside 2M.
     Q22(x) ~ 8/(5 x^3) as x -> infinity.
  P2 [exact] Hamilton-Jacobi at O(eps) with S = t + W0(r) + eps w(r) P2(cos theta), W0' = sqrt(1 - f)/f: the
     theta-dependent part of g^{ab} dS dS + 1 is P2 [A/f + f A W0'^2 + 2 f W0' w'], so
     w' = -A (2 - f)/(2 f sqrt(1 - f)), which is nonzero wherever A is; K does not enter at this order. The meridional
     component u_theta = -d_theta S = (3/2) eps w(r) sin(2 theta) is therefore proportional to Q - Q_Kerr and vanishes
     iff Q = Q_Kerr.
  P3 [numeric] The Newtonian limit: at large r the GR w' tends to the Newtonian Hamilton-Jacobi value -A/(2 sqrt(2M/r))
     (ratio within 2e-4 of 1 at r = 10^4 M) [re-posed: the ratio is exactly (1 + 2M/r)/(1 - 2M/r)], i.e. the drift is the quadrupole potential's tangential pull on infalling
     dust, with general-relativistic corrections near the star.
  P4 [exact] The congruence is future-directed and ingoing: with u = -dS, u_t = -1 (E = 1), u^t = 1/f > 0 and
     u^r = -f W0' < 0 outside 2M.
  P5 [exact] The amplitude: with c = -(5/4)(Q - Q_Kerr)/M^3, r^3 times the g_tt perturbation -f c A P2 tends to
     +2(Q - Q_Kerr) P2, which is -2 dPhi for the Newtonian potential dPhi = -(Q - Q_Kerr) P2/r^3 of the excess mass
     quadrupole (Phi = -M/r - Q P2/r^3, Kerr's Q = -M a^2 = -J^2/M).

Re-posed checks (first run, 2 November 2026), both for implementation; the claims are unchanged. P1 gave a residual
of 2.7e-6 because the evaluation points were 15-digit floats fed into an expression with heavy cancellation; with
exact rational points the O(eps) Ricci components are 1e-168 or smaller at 30 digits and 1e-193 at 60 (all five
components), so the points are now exact rationals. P3's registered band (2e-4 at r = 1e4 M) was too tight: the ratio
is exactly (1 + 2M/r)/(1 - 2M/r) = 1 + 4M/r + ..., the first post-Newtonian correction, 1.0004 there. The check now
tests that closed form and its limit 1. P2 passed in the first run.

Edit (9 November 2026): the amplitude's normalisation is c = -(5/4)(Q - Q_Kerr)/M^3, not (5/8)(Q - Q_Kerr)/M^3,
which gave the far field -(Q - Q_Kerr)P2/r^3 instead of the Newtonian +2(Q - Q_Kerr)P2/r^3; P5 added to gate it. The
congruence is written S = t + W (future-directed); it was S = -t + W, past-directed with u = -dS; P4 added. P1-P3
concern the amplitude-free statements and are unchanged; rerun.
"""
import sys
import time
import itertools
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


t, r, th, ph, M, eps = sp.symbols("t r theta phi M epsilon", positive=True)
x = r / M - 1
L = sp.log((x + 1) / (x - 1))
Q21 = sp.sqrt(x ** 2 - 1) * ((3 * x ** 2 - 2) / (x ** 2 - 1) - sp.Rational(3, 2) * x * L)
Q22 = sp.Rational(3, 2) * (x ** 2 - 1) * L - (3 * x ** 3 - 5 * x) / (x ** 2 - 1)
f = 1 - 2 * M / r
P2 = (3 * sp.cos(th) ** 2 - 1) / 2
A = Q22
K = 2 * M / sp.sqrt(r * (r - 2 * M)) * Q21 - Q22

# ------------------------------------------------------------------------------------------------- P1
print("P1  [numeric] the quadrupole perturbation solves the linearised vacuum equations")
coords = (t, r, th, ph)
g = sp.diag(-f * (1 + eps * A * P2), (1 - eps * A * P2) / f, r ** 2 * (1 + eps * K * P2), r ** 2 * sp.sin(th) ** 2 * (1 + eps * K * P2))
gi = sp.diag(*[1 / g[i, i] for i in range(4)])
n = 4
Gam = [[[sum(gi[i, l] * (sp.diff(g[l, j], coords[k]) + sp.diff(g[l, k], coords[j]) - sp.diff(g[j, k], coords[l])) for l in range(n)) / 2
         for k in range(n)] for j in range(n)] for i in range(n)]


def ricci(j, k):
    return sum(sp.diff(Gam[i][j][k], coords[i]) for i in range(n)) - sum(sp.diff(Gam[i][j][i], coords[k]) for i in range(n)) \
        + sum(Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i] for i in range(n) for l in range(n))


pts = [(sp.Rational(3), sp.Rational(2, 5)), (sp.Rational(11, 2), sp.Rational(11, 10)), (sp.Rational(12), sp.Rational(7, 10)),
       (sp.Rational(40), sp.Rational(7, 5)), (sp.Rational(13, 5), sp.Rational(11, 5))]
worst = 0.0
for j, k in [(0, 0), (1, 1), (2, 2), (3, 3), (1, 2)]:
    R1 = sp.diff(ricci(j, k), eps).subs(eps, 0)
    for rv, tv in pts:
        val = sp.N(R1.subs({M: 1, r: rv, th: tv}), 30)
        # scale: the size of the O(eps) Ricci built from A alone at the same point (a rough term size)
        scale = abs(sp.N((A / r ** 2).subs({M: 1, r: rv}), 30)) + 1e-30
        worst = max(worst, float(abs(val) / scale))
large = sp.N((Q22 * x ** 3).subs({M: 1, r: 10 ** 6}), 30)
check("O(eps) Ricci = 0 at five points (relative < 1e-20); Q22 x^3 -> 8/5", worst < 1e-20 and abs(float(large) - 1.6) < 1e-5,
      f"worst relative {worst:.1e}; Q22 x^3 at r = 1e6 M: {float(large):.7f}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] the free-fall congruence: theta-dependent source proportional to A")
Af = sp.Function("A")(r)
Kf = sp.Function("K")(r)
W0 = sp.Function("W0")(r)
w = sp.Function("w")(r)
gg = sp.diag(-f * (1 + eps * Af * P2), (1 - eps * Af * P2) / f, r ** 2 * (1 + eps * Kf * P2), r ** 2 * sp.sin(th) ** 2 * (1 + eps * Kf * P2))
ggi = sp.diag(*[1 / gg[i, i] for i in range(4)])
Sfun = t + W0 + eps * w * P2
dS = [sp.diff(Sfun, c_) for c_ in coords]
HJ = sum(ggi[i, i] * dS[i] ** 2 for i in range(4)) + 1
o1 = sp.simplify(sp.diff(HJ, eps).subs(eps, 0))
W0p = sp.sqrt(1 - f) / f
o1s = sp.simplify(o1.subs(sp.Derivative(W0, r), W0p))
wp = sp.solve(sp.Eq(o1s, 0), sp.Derivative(w, r))
target = -Af * (2 - f) / (2 * f * sp.sqrt(1 - f))
o0 = sp.simplify(HJ.subs(eps, 0).subs(sp.Derivative(W0, r), W0p))
ok2 = o0 == 0 and len(wp) == 1 and sp.simplify(wp[0] - target) == 0 and not o1s.has(Kf)
uth = sp.simplify(-sp.diff(eps * w * P2, th))
ok2 = ok2 and sp.simplify(uth - sp.Rational(3, 2) * eps * w * sp.sin(2 * th)) == 0
check("w' = -A(2 - f)/(2 f sqrt(1 - f)); K absent; u_theta = (3/2) eps w sin 2theta", ok2, f"w' = {sp.simplify(wp[0]) if wp else None}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] the Newtonian limit: the quadrupole's tangential pull")
rv = 10 ** 4
ratio_s = sp.simplify(target / (-Af / (2 * sp.sqrt(2 * M / r))))
ratio = sp.N(ratio_s.subs({M: 1, r: rv}), 20)
ok3 = sp.simplify(ratio_s - (1 + 2 * M / r) / (1 - 2 * M / r)) == 0 and sp.limit(ratio_s, r, sp.oo) == 1 and abs(float(ratio) - 1.0004) < 1e-6
check("GR w' / Newtonian w' = (1 + 2M/r)/(1 - 2M/r) -> 1 (1.0004 at r = 1e4 M)", ok3, f"ratio {float(ratio):.6f}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] the congruence is future-directed and ingoing")
u_low = [-sp.diff(t + W0, c_) for c_ in coords]
u_low = [sp.simplify(e.subs(sp.Derivative(W0, r), W0p)) for e in u_low]
g0inv = sp.diag(-1 / f, f, 1 / r ** 2, 1 / (r ** 2 * sp.sin(th) ** 2))
ut_up = sp.simplify(g0inv[0, 0] * u_low[0])
ur_up = sp.simplify(g0inv[1, 1] * u_low[1])
rr = sp.Rational(3) * M
ok4 = u_low[0] == -1 and sp.simplify(ut_up - 1 / f) == 0 and sp.simplify(ur_up + f * W0p) == 0 \
    and (1 / f).subs(r, rr) > 0 and (f * W0p).subs(r, rr) > 0
check("u_t = -1 (E = 1); u^t = 1/f > 0; u^r = -f W0' < 0", ok4, f"u^t = {ut_up}, u^r = {ur_up}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact] the amplitude: the far field is the excess mass quadrupole's Newtonian potential")
xs = sp.symbols("x_s", positive=True)
dQ = sp.symbols("DeltaQ", real=True)
Q22x = Q22.subs(r, M * (xs + 1))
lim_A = sp.limit(sp.simplify((xs + 1) ** 3 * Q22x), xs, sp.oo)          # r^3 A / M^3 -> 8/5
c_phys = -sp.Rational(5, 4) * dQ / M ** 3
far = sp.simplify(-1 * c_phys * M ** 3 * lim_A)                         # r^3 (-f c A) -> -c M^3 (8/5), f -> 1
dPhi_coeff = -dQ                                                          # dPhi = -dQ P2 / r^3
ok5 = lim_A == sp.Rational(8, 5) and sp.simplify(far - (-2 * dPhi_coeff)) == 0
check("r^3 (-f c A) -> +2 (Q - Q_Kerr) = -2 x (Newtonian dPhi coefficient)", ok5, f"r^3 A/M^3 -> {lim_A}; far-field coefficient {far}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_619: FAILURES:", FAILURES)
    sys.exit(1)
print("test_619: ALL PASS")
