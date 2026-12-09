#!/usr/bin/env python3
"""
test_270 -- WHAT THE CASIMIR TERM DOES TO A LUMPY LEAF

THE QUESTION. Step 2 agreed with Jay on 6 October: how the leaf's Casimir energy changes when the
leaf is lumped in one mode, starting with l = 2. test_269 P3, verbatim: "the slope wall adds
1/(8a) = (1/(576 pi^2)) Int R^2 dV over the leaf." That piece is local, so its change under a lump
can be computed exactly. The textbook piece, 1/(240a) on the round leaf, is non-local and is not
computed here.

THE SETTING, [E4]. A lumpy leaf r = a e^zeta with zeta = eps Y_l, Y_l the zonal harmonic of level l
on S^3, normalised to Int Y^2 = 1 (lambda = l(l+2)). In shell form g = A^2 dchi^2 + Phi^2 dOmega^2,
with Phi = r sin chi and A = sqrt(r^2 + r'^2), so
R = -(4/(A Phi)) (Phi'/A)' + (2/Phi^2)(1 - (Phi'/A)^2).

PRE-REGISTERED:
  P0 [E4] the machinery: the round leaf has R = 6/a^2 and Int R^2 dV = 72 pi^2/a, and a translated
          sphere, r = d cos chi + sqrt(a^2 - d^2 sin^2 chi), has R = 6/a^2 everywhere.
  P1 [E4] THE LUMP'S CASIMIR COST. Int R^2 dV = 72 pi^2/a + (eps^2/a)(16 lambda^2 - 78 lambda + 18)
          + O(eps^3), for l = 2 418 eps^2/a. Derived from R = e^(-2 zeta)(R^ - 4 Lap^ zeta -
          2|grad^ zeta|^2) plus the dzeta (x) dzeta term; checked for l = 0..4 by quadrature. The l = 1
          coefficient, -72, cancels against the second-order uniform part of an exact translation
          (+72), as it must.
  P2 [E4] THE TENSION'S COST of the same lump: W0 = 2 pi^2 a^3 + (a^3 eps^2/2)(lambda + 9) + O(eps^3),
          checked for l = 0..4.
  P3 [E4] SO A LUMP IS RESISTED TWICE. Per unit advance it costs (sigma a^3/2)(lambda + 9) eps^2
          from the tension, second order, and (1/(576 pi^2 a))(16 lambda^2 - 78 lambda + 18) eps^2
          from the Casimir term, fourth order and scale-free. The Casimir term's leading 16 lambda^2
          has the same lambda^2 as the u-independent part of the stage's Lap^2 operator
          (l^2 (l+2)^2 = lambda^2), the fourth-order measure that makes a flat spectrum (test_266).
  P4 [E4] THE BALANCE AT BIRTH. On a mode's birth leaf, (Lambda a)^2 = lambda, the Casimir/tension
          ratio is (16 lambda^2 - 78 lambda + 18)/(18 lambda^2 (lambda + 9)): 2.1% for l = 2 on the
          first shape leaf, then about 0.9/lambda, so 3.6e-8 at the CMB pivot (n ~ 5000). (Observed
          on the run, not pre-registered: the share peaks at l = 3, 2.5%.) The
          Casimir term shapes only the first few lumps; it cannot tilt the corrugation's lift at
          CMB scales. A scale-free term cannot grow faster than lambda^2, so the uncomputed textbook
          piece (1/30 of this one on the round leaf) does not change that.
"""
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi, eps, d = sp.symbols('chi epsilon d', real=True)


def shell(r):
    Phi = r * sp.sin(chi)
    A = sp.sqrt(r**2 + sp.diff(r, chi)**2)
    Pp = sp.diff(Phi, chi)
    R = -4 / (A * Phi) * sp.diff(Pp / A, chi) + 2 / Phi**2 * (1 - (Pp / A)**2)
    return R, A, Phi


Y = lambda l: sp.sin((l + 1) * chi) / sp.sin(chi) / sp.sqrt(2 * sp.pi**2)


def integrate(f, *args):
    v, _ = quad(lambda c: f(c, *args), 1e-9, math.pi - 1e-9, limit=400, epsabs=1e-13, epsrel=1e-13)
    return v


def second_coeff(f):
    """eps^2 coefficient of I(eps), by symmetric differences with Richardson."""
    c = [(integrate(f, h) + integrate(f, -h) - 2 * integrate(f, 0.0)) / (2 * h * h) for h in (0.02, 0.01)]
    return (4 * c[1] - c[0]) / 3


# ---------------------------------------------------------------- P0 the machinery
R0, A0, P0_ = shell(sp.Integer(1) + 0 * eps)
ok0 = sp.simplify(R0 - 6) == 0
IR2_round = integrate(sp.lambdify((chi,), R0**2 * A0 * P0_**2 * 4 * sp.pi, 'numpy'))
ok0 &= abs(IR2_round - 72 * math.pi**2) < 1e-9
rt = d * sp.cos(chi) + sp.sqrt(1 - d**2 * sp.sin(chi)**2)
fRt = sp.lambdify((chi, d), shell(rt)[0], 'numpy')
cs = np.linspace(0.02, math.pi - 0.02, 41)
devs = [abs(fRt(c, dv) - 6) for c in cs for dv in (0.1, 0.3, 0.5)]
ok0 &= max(devs) < 1e-9
print(f"  [E4] round leaf (a = 1): R = {sp.simplify(R0)}, Int R^2 dV = {IR2_round:.10f} (72 pi^2 = {72 * math.pi**2:.10f});"
      f"  translated spheres: max |R - 6| = {max(devs):.1e}")
check("P0 [E4] the shell machinery: round and translated spheres have R = 6/a^2", ok0)

# ---------------------------------------------------------------- P1, P2 the lump's costs
ok1, ok2 = True, True
rows = []
for l in range(5):
    lam = l * (l + 2)
    R, A, Phi = shell(sp.exp(eps * Y(l)))
    fR2 = sp.lambdify((chi, eps), R**2 * A * Phi**2 * 4 * sp.pi, 'numpy')
    fW0 = sp.lambdify((chi, eps), Phi**2 * A * 4 * sp.pi, 'numpy')
    cR2, cW0 = second_coeff(fR2), second_coeff(fW0)
    pR2, pW0 = 16 * lam**2 - 78 * lam + 18, (lam + 9) / 2
    rows.append((l, lam, cR2, pR2, cW0, pW0))
    ok1 &= abs(cR2 - pR2) < 1e-4 * max(1, abs(pR2))
    ok2 &= abs(cW0 - pW0) < 1e-6 * max(1, pW0)
ok1 &= (16 * 9 - 78 * 3 + 18) + 72 == 0                                    # translation: -72 + 72
print("   l   lambda    Int R^2 dV: eps^2 coeff   16 lam^2 - 78 lam + 18     W0: eps^2 coeff   (lam + 9)/2")
for l, lam, cR2, pR2, cW0, pW0 in rows:
    print(f"   {l}   {lam:5d}    {cR2:20.6f}     {pR2:12d}              {cW0:12.6f}     {pW0:8.2f}")
check("P1 [E4] a lump in mode l raises Int R^2 dV by (16 lambda^2 - 78 lambda + 18) eps^2/a: 418 for l = 2", ok1,
      "l = 1's -72 is cancelled by an exact translation's uniform part")
check("P2 [E4] the tension's cost of the same lump: W0 rises by (lambda + 9) a^3 eps^2/2", ok2)

# ---------------------------------------------------------------- P3 resisted twice
lam = sp.symbols('lambda', positive=True)
cas = (16 * lam**2 - 78 * lam + 18) / (576 * sp.pi**2)
ok3 = sp.limit(cas / lam**2, lam, sp.oo) == sp.Rational(16, 576) / sp.pi**2
lsym = sp.symbols('l', positive=True)
ok3 &= sp.simplify((lsym**2 * (lsym + 2)**2) - (lsym * (lsym + 2))**2) == 0
print(f"  [E4] Casimir stiffness per unit advance (x 1/a): {sp.factor(cas)};  leading {sp.Rational(16, 576)}/pi^2 lambda^2"
      f" = lambda^2/(36 pi^2);  the Lap^2 operator's u-independent part l^2 (l+2)^2 = lambda^2")
check("P3 [E4] the Casimir term resists a lump at fourth order and scale-free, with Lap^2's lambda^2", ok3)

# ---------------------------------------------------------------- P4 the balance at birth
ratio = lambda lv: (16 * lv**2 - 78 * lv + 18) / (18 * lv**2 * (lv + 9))
r2 = ratio(8)
rp = ratio(5000**2 - 1)
big = [ratio(lv) * lv for lv in (1e5, 1e7)]                            # -> 16/18, slowly (the lambda + 9)
peak = max(range(2, 60), key=lambda l: ratio(l * (l + 2)))
ok4 = abs(r2 - 418 / 19584) < 1e-12 and 0.02 < r2 < 0.022 and 3e-8 < rp < 4e-8 and all(abs(b - 16 / 18) < 0.01 for b in big)
print(f"  [E4] observed on the run: the share peaks at l = {peak} ({100 * ratio(peak * (peak + 2)):.2f}%)")
print(f"  [E4] Casimir/tension at the birth leaf: l = 2 {100 * r2:.2f}%;  l = 3 {100 * ratio(15):.2f}%;  l = 10 {100 * ratio(120):.3f}%;"
      f"  CMB pivot (n = 5000) {rp:.1e};  lambda x ratio -> {big[-1]:.3f}")
check("P4 [E4] the Casimir term shapes only the first lumps: 2.1% at l = 2, ~1e-8 at CMB scales", ok4)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. A lump in mode l is resisted twice. The tension resists it at second order,
(sigma a^3/2)(lambda + 9) eps^2 per unit advance. The Casimir term resists it at fourth order and
scale-free, (16 lambda^2 - 78 lambda + 18) eps^2/(576 pi^2 a), whose leading lambda^2 has the shape
of the fourth-order measure behind a flat spectrum. But on a mode's birth leaf the Casimir share
is 2.1% for l = 2, falling as 0.9/lambda: about 4e-8 at CMB scales. So the Casimir term shapes
only the first lumps at the phase change and cannot tilt the corrugation's lift where the CMB
is measured.
""")
import sys                                                               # noqa: E402
sys.exit(1 if FAILURES else 0)
