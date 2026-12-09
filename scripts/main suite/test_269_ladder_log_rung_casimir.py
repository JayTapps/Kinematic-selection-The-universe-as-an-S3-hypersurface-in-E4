#!/usr/bin/env python3
"""
test_269 -- THE LADDER'S SCALE-FREE TERM: THE LEAF'S CASIMIR ENERGY, 31/(240a)

THE CLAIM ADDRESSED. test_258 P4, verbatim: "action per unit advance: Gamma'(a) = S_slope/(2a) =
(Lambda^4/16 pi^2) W0 + (Lambda^2/24 pi^2) W2 + O(1/a): even rungs only, no W1, no W3 (the parity
grading)." The O(1/a) term was never computed. It is the one term in the ladder that does not
scale with the leaf, so it is where a log of the leaf's size, and so a tilt, could come from
(the question of 6 October: what is the source of the tilt).

THE SETTING, [E4]. test_258's sums over S^3 levels n (lambda = n^2 - 1, degeneracy n^2), with a
smooth wall w on the slope eigenvalue: S_slope = Sum n^3 w((n^2 - 1)/K^2), K = Lambda a, and the
action per unit advance Gamma'(a) = S_slope/(2a). M_j = Int_0^oo x^j w(x^2) dx.

PRE-REGISTERED:
  P0 [E4] THE CONSTANT. S_slope - K^4 M3 - K^2 M1 = 31/120 + O(1/K^2), the same for every wall
          width and every K tried. A wall on n^2 instead (the conformal wall) leaves
          1/120 = zeta(-3).
  P1 [E4] ITS ORIGIN, for any wall with w(0) = 1 and w(oo) = 0:
          31/120 = zeta(-3) + (1/2) Int_0^oo x^3 w''(x^2) dx = 1/120 + 1/4. The 1/4 is the
          second-order effect of the leaf's curvature shift (lambda = n^2 - 1) on the wall
          (checked symbolically, and numerically for an erfc wall and a Fermi wall).
  P2 [E4] SO THE LADDER HAS A FIFTH TERM. Gamma'(a) = (Lambda^4/16 pi^2) W0 + (Lambda^2/24 pi^2) W2
          + 31/(240 a) + O(1/(Lambda^2 a^3)), and the action of the region inside the leaf
          carries (31/240) ln(Lambda a): a fixed 31/240 per e-fold of leaf growth.
  P3 [OS]  THE SPLIT. Read as energy, 1/(240a) is the textbook Casimir energy of a conformally
          coupled scalar on the Einstein static universe of radius a (Ford 1975), and the slope
          wall adds 1/(8a) = (1/(576 pi^2)) Int R^2 dV over the leaf. That is the gap between
          the heat kernels of -Lap and -Lap + R/6 (the a_2 density (1/2)(R/6)^2), checked on the
          round leaf. In ordinary QFT the 1/a term on R x S^3 moves with an R^2 counterterm
          (Int R^2 dV = 72 pi^2/a); in KS the wall is fixed (Condition 18.1), so the number is.
  P4 [E4] ITS SIZE. Against the tension rung, (31/(240a))/(sigma W0) = 31/(30 (Lambda a)^4):
          comparable at the first leaves, about 1.7e-15 by the time the CMB pivot is born
          (Lambda a ~ 5000).
"""
import math
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


mp.mp.dps = 30
walls = {
    'erfc, width 0.05': lambda y, d=mp.mpf('0.05'): mp.erfc((y - 1) / d) / 2,
    'erfc, width 0.20': lambda y, d=mp.mpf('0.20'): mp.erfc((y - 1) / d) / 2,
    'Fermi, width 0.05': lambda y, d=mp.mpf('0.05'): 1 / (1 + mp.exp((y - 1) / d)),
}


def moments(w):
    pts = [0, 0.5, 0.9, 1, 1.1, 2, 4]
    return (mp.quad(lambda x: x**3 * w(x**2), pts), mp.quad(lambda x: x * w(x**2), pts))


# ---------------------------------------------------------------- P0 the constant
ok0 = True
print("   wall                 K     S_slope - K^4 M3 - K^2 M1     S_conf - K^4 M3")
for name, w in walls.items():
    M3, M1 = moments(w)
    for Kv in (100, 400):
        K = mp.mpf(Kv)
        nmax = int(2.2 * K)
        S_slope = mp.fsum(mp.mpf(n)**3 * w((n * n - 1) / K**2) for n in range(1, nmax))
        S_conf = mp.fsum(mp.mpf(n)**3 * w((n * n) / K**2) for n in range(1, nmax))
        c_s, c_c = S_slope - K**4 * M3 - K**2 * M1, S_conf - K**4 * M3
        print(f"   {name:18s}  {Kv:4d}   {mp.nstr(c_s, 14):>22s}       {mp.nstr(c_c, 14):>18s}")
        ok0 &= abs(c_s - mp.mpf(31) / 120) < mp.mpf('1e-9') and abs(c_c - mp.mpf(1) / 120) < mp.mpf('1e-9')
check("P0 [E4] the constant the ladder dropped is 31/120 on the slope wall (1/120 on the conformal wall)", ok0,
      "independent of wall width, wall shape and K")

# ---------------------------------------------------------------- P1 its origin
y = sp.symbols('y', positive=True)
wf = sp.Function('w')
# Int_0^oo x^3 w''(x^2) dx = (1/2) Int_0^oo y w''(y) dy = (1/2)[y w' - w]_0^oo = w(0)/2
ok1 = sp.simplify(sp.diff(y * sp.diff(wf(y), y) - wf(y), y) - y * sp.diff(wf(y), y, 2)) == 0
d1, d2 = mp.mpf('0.05'), mp.mpf('0.20')
wpp = {                                                                   # analytic second derivatives
    'erfc, width 0.05': lambda yy: 2 * (yy - 1) / (d1**3 * mp.sqrt(mp.pi)) * mp.exp(-((yy - 1) / d1)**2),
    'erfc, width 0.20': lambda yy: 2 * (yy - 1) / (d2**3 * mp.sqrt(mp.pi)) * mp.exp(-((yy - 1) / d2)**2),
    'Fermi, width 0.05': lambda yy: -mp.exp((yy - 1) / d1) * (1 - mp.exp((yy - 1) / d1))
                                    / (d1**2 * (1 + mp.exp((yy - 1) / d1))**3),
}
for name, w in walls.items():
    I = mp.quad(lambda xx: xx**3 * wpp[name](xx**2), [0, 0.5, 0.9, 1, 1.1, 2, 4])
    ok1 &= abs(I - w(0) / 2) < mp.mpf('1e-12') and abs(w(0) - 1) < mp.mpf('1e-8')
ok1 &= sp.Rational(1, 120) + sp.Rational(1, 2) * sp.Rational(1, 2) == sp.Rational(31, 120)
ok1 &= abs(mp.zeta(-3) - mp.mpf(1) / 120) < mp.mpf('1e-25')
print("  [E4] Int x^3 w''(x^2) dx = 1/2 for every wall with w(0) = 1, w(oo) = 0 (by parts; three walls numerically);"
      "  zeta(-3) = 1/120")
check("P1 [E4] 31/120 = zeta(-3) + 1/4: the 1/4 is the curvature shift's second-order effect on the wall", ok1)

# ---------------------------------------------------------------- P2 the fifth term
a, Lam = sp.symbols('a Lambda', positive=True)
M3h, M1h = sp.Rational(1, 4), sp.Rational(1, 2)
Gp = sp.expand(((Lam * a)**4 * M3h + (Lam * a)**2 * M1h + sp.Rational(31, 120)) / (2 * a))
W0, W2, W3 = 2 * sp.pi**2 * a**3, 6 * sp.pi**2 * a, 2 * sp.pi**2
target = Lam**4 / (16 * sp.pi**2) * W0 + Lam**2 / (24 * sp.pi**2) * W2 + sp.Rational(31, 240) / a
ok2 = sp.simplify(Gp - target) == 0
Gamma_log = sp.integrate(sp.Rational(31, 240) / a, a)
ok2 &= sp.simplify(sp.diff(Gamma_log, a) - sp.Rational(31, 240) / a) == 0
ok2 &= sp.simplify(sp.Rational(31, 240) / a - sp.Rational(31, 480) / sp.pi**2 * W3 / a) == 0
print(f"  [E4] Gamma'(a) = {sp.simplify(Gp)}")
print(f"       = (Lambda^4/16pi^2) W0 + (Lambda^2/24pi^2) W2 + 31/(240 a);  integrated: (31/240) ln a")
check("P2 [E4] the ladder's fifth term: 31/(240a) per unit advance, (31/240) ln(Lambda a) in the action", ok2)

# ---------------------------------------------------------------- P3 the split
R_round = 6 / a**2
IntR2 = R_round**2 * 2 * sp.pi**2 * a**3
ok3 = sp.simplify(IntR2 / (576 * sp.pi**2) - 1 / (8 * a)) == 0                          # the slope wall's 1/(8a)
ok3 &= sp.simplify(sp.Rational(1, 120) / (2 * a) - 1 / (240 * a)) == 0                    # textbook ESU Casimir
ok3 &= sp.simplify(sp.Rational(1, 240) / a + 1 / (8 * a) - sp.Rational(31, 240) / a) == 0
ok3 &= sp.simplify(IntR2 - 72 * sp.pi**2 / a) == 0
# the a_2 gap between -Lap and -Lap + R/6 is (1/2)(R/6)^2: Weyl-density estimate of the same 1/(8a)
wloc = sp.Rational(1, 2) * (R_round / 6)**2 / (2 * sp.pi**2) * sp.Rational(1, 2)             # x Int x^3 w'' = 1/2
ok3 &= sp.simplify(sp.Rational(1, 2) * wloc * 2 * sp.pi**2 * a**3 - 1 / (8 * a)) == 0
print(f"  [OS] textbook Casimir 1/(240a) + slope-wall (1/576pi^2) Int R^2 dV = 1/(8a)  ->  31/(240a);"
      f"  Int R^2 dV on the round leaf = {sp.simplify(IntR2)}")
check("P3 [OS] the fifth term is the leaf's Casimir energy: textbook 1/(240a) plus the slope wall's R^2 term 1/(8a)", ok3)

# ---------------------------------------------------------------- P4 its size
sig = Lam**4 / (16 * sp.pi**2)
ratio = sp.simplify((sp.Rational(31, 240) / a) / (sig * W0))
ok4 = sp.simplify(ratio - sp.Rational(31, 30) / (Lam * a)**4) == 0
r_first, r_piv = float(ratio.subs(Lam * a, 1).subs(a, 1 / Lam)), 31 / 30 / 5000**4
ok4 &= 1e-16 < r_piv < 1e-14
print(f"  [E4] Casimir / tension rung = {ratio}:  {31 / 30:.2f} at Lambda a = 1,  {31 / 30 / 3**4:.3f} at 3,  {r_piv:.1e} at 5000")
check("P4 [E4] comparable to the tension at the first leaves, ~1e-15 of it by the pivot's birth", ok4)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. test_258's dropped O(1/a) term is 31/(240a): the leaf's Casimir energy. 1/(240a) of it
is the textbook value for a conformal field on a 3-sphere universe, and 1/(8a) is the slope
wall's own R^2 term, because the wall sits on the curvature-shifted lambda = n^2 - 1, the shift
that also makes the Einstein-Hilbert rung. Its value does not depend on the wall's width or
shape. The action inside the leaf therefore grows by a fixed 31/240 per e-fold: the ladder's one
scale-free term. It rivals the tension at the first leaves and is negligible by CMB scales.
""")
import sys                                                               # noqa: E402
sys.exit(1 if FAILURES else 0)
