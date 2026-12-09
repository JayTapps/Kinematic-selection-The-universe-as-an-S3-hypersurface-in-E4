#!/usr/bin/env python3
"""
test_260 -- THE PINCH FAMILY: WHAT STOPS A LEAF PINCHING

THE QUESTION. TODO 1.7 and derivation §35a, quoted verbatim: connectedness "would be
enforced if the criterion itself diverges as a leaf approaches a would-be pinch, at
finite advance ... Testable: take a family interpolating toward a pinch and watch
det M, the Codazzi residual and the advance parameter."

THE FAMILY, ALL [E4]. test_255's radial graph r = 1 + eps cos 2chi over S^3 in E^4,
embedded for every eps < 1. Its equatorial waist has radius 1 - eps, so it closes as
eps -> 1: the two lobes meet at the origin. Shell form g = A^2 dchi^2 + Phi^2 dOmega^2,
M = diag(Q, P, P), Q = kappa_sph^2, P = kappa_mer kappa_sph.

PRE-REGISTERED:
  P0 [E4] eps = 0 is the round S^3: Q = P = 1.
  P1 [E4] every member is an embedded radial graph (r >= 1 - eps > 0); waist radius 1 - eps.
  P2 [E4] at the waist Q = (1-eps)^-2 and P = (1-5eps)(1-eps)^-3, so det M there grows
          as 16 (1-eps)^-8: the neck's curvature diverges as the pinch is approached.
  P3 [E4] the degenerate spheres sit at cos 2chi = c*(eps) = (3 - 2 sqrt(3 + 6 eps^2))/(3 eps),
          for 1/5 < eps < 1, and close onto the waist (c* -> -1) as eps -> 1.
  P4 [E4] the criterion's Ktilde = sqrt(det M) M^-1 equals sign(det K) K at every point
          off the degenerate spheres, so Codazzi holds on each side and the criterion
          is satisfied all along the family; Ktilde flips sign across the degenerate
          spheres, which is why the criterion is silent there.
  P5 [E4] the topological rung W3 = Int det K dV = 2 pi^2 for every eps < 1 (the Gauss
          map has degree 1). Two separate lobes would need 4 pi^2, so W3 cannot get
          there continuously.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi, eps = sp.symbols('chi epsilon', real=True)
r = 1 + eps * sp.cos(2 * chi)
rp = sp.diff(r, chi)
Phi = r * sp.sin(chi)
A = sp.sqrt(r**2 + rp**2)
kmer = (r**2 + 2 * rp**2 - r * sp.diff(r, chi, 2)) / A**3
ksph = (r * sp.sin(chi) - rp * sp.cos(chi)) / (A * Phi)
Q, P = ksph**2, kmer * ksph

# ---------------------------------------------------------------- P0, P1
ok0 = sp.simplify(Q.subs(eps, 0)) == 1 and sp.simplify(P.subs(eps, 0)) == 1
eps_list = ['0.3', '0.6', '0.9', '0.99', '0.999']
fr = sp.lambdify((chi, eps), r, 'mpmath')
grid = [mp.pi * k / 2000 for k in range(2001)]
ok1 = all(min(fr(c, mp.mpf(e)) for c in grid) > 0 and
          abs(fr(mp.pi / 2, mp.mpf(e)) - (1 - mp.mpf(e))) < mp.mpf('1e-25') for e in eps_list)
check("P0 [E4] eps = 0 is the round S^3", ok0)
check("P1 [E4] every member is an embedded radial graph with waist radius 1 - eps", ok1)

# ---------------------------------------------------------------- P2
Qw = sp.simplify(Q.subs(chi, sp.pi / 2))
Pw = sp.simplify(P.subs(chi, sp.pi / 2))
detw = sp.simplify(Qw * Pw**2)
lead = sp.limit(detw * (1 - eps)**8, eps, 1, '-')
ok2 = sp.simplify(Qw - (1 - eps)**-2) == 0 and sp.simplify(Pw - (1 - 5 * eps) / (1 - eps)**3) == 0 and lead == 16
print(f"  [E4] waist: Q = {sp.factor(Qw)},  P = {sp.factor(Pw)},  det M (1-eps)^8 -> {lead}")
check("P2 [E4] the neck's curvature diverges as the waist closes", ok2)

# ---------------------------------------------------------------- P3
mp.mp.dps = 30                                                          # working precision for the roots
cstar = (3 - 2 * sp.sqrt(3 + 6 * eps**2)) / (3 * eps)
fk = sp.lambdify((chi, eps), sp.simplify(kmer * A**3), 'mpmath')        # numerator of kappa_mer
ok3, rows = True, []
for e in ['0.21', '0.3', '0.6', '0.9', '0.99', '0.999']:
    ev = mp.mpf(e)
    root = mp.findroot(lambda c: fk(c, ev), (mp.mpf('0.2'), mp.pi / 2 - mp.mpf('1e-9')), solver='bisect')
    c_num = mp.cos(2 * root)
    c_cf = mp.mpf(sp.N(cstar.subs(eps, sp.Rational(e)), 30))
    rows.append((e, c_num, c_cf))
    ok3 &= abs(c_num - c_cf) < mp.mpf('1e-15')
ok3 &= sp.simplify(cstar.subs(eps, 1)) == -1 and sp.simplify(cstar.subs(eps, sp.Rational(1, 5))) == -1
print("   eps     cos2chi* (root)        closed form")
for e, cn, cc in rows:
    print(f"   {e:>5}   {mp.nstr(cn, 12):>18}   {mp.nstr(cc, 12):>18}")
check("P3 [E4] the degenerate spheres close onto the waist as eps -> 1", ok3, "c* -> -1")

# ---------------------------------------------------------------- P4
fQ = sp.lambdify((chi, eps), Q, 'numpy')
fP = sp.lambdify((chi, eps), P, 'numpy')
fkm = sp.lambdify((chi, eps), kmer, 'numpy')
fks = sp.lambdify((chi, eps), ksph, 'numpy')
cg = np.linspace(0.01, np.pi - 0.01, 4001)
ok4, flips = True, []
for e in (0.3, 0.6, 0.9):
    Qv, Pv, km, ks = fQ(cg, e), fP(cg, e), fkm(cg, e), fks(cg, e)
    off = np.abs(Pv) > 1e-6
    Kt = np.stack([np.abs(Pv) / np.sqrt(Qv), np.sqrt(Qv) * np.sign(Pv)])     # sqrt(det M) M^-1 = diag(|P|/sqrt Q, sgn P sqrt Q, ...)
    sK = np.sign(km * ks * ks) * np.stack([km, ks])                         # sign(det K) K
    ok4 &= np.allclose(Kt[:, off], sK[:, off], rtol=1e-10, atol=1e-12)
    flips.append(int(np.sum(np.diff(np.sign(Pv)) != 0)))
print(f"  [E4] Ktilde = sign(det K) K off the degenerate spheres; sign flips per member: {flips}")
check("P4 [E4] the criterion is satisfied all along the family, silent only on the degenerate spheres",
      ok4 and all(f == 2 for f in flips))

# ---------------------------------------------------------------- P5
mp.mp.dps = 20
integrand = sp.lambdify((chi, eps), sp.simplify(kmer * ksph**2 * A * Phi**2), 'mpmath')
W3s, ok5 = [], True
for e in ['0', '0.3', '0.6', '0.9', '0.99']:
    ev = mp.mpf(e)
    half = mp.pi / 2
    W3 = 4 * mp.pi * mp.quad(lambda c: integrand(c, ev), [0, half - 0.2, half - 0.02, half, half + 0.02, half + 0.2, mp.pi])
    W3s.append((e, W3))
    ok5 &= abs(W3 / (2 * mp.pi**2) - 1) < mp.mpf('1e-8')
print("   eps     W3/(2 pi^2)")
for e, v in W3s:
    print(f"   {e:>5}   {mp.nstr(v / (2 * mp.pi**2), 12)}")
check("P5 [E4] the topological rung is pinned at 2 pi^2 along the whole family", ok5,
      "two lobes would need 4 pi^2")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. Along an embedded family closing toward a neck pinch, the criterion stays
satisfied: Ktilde = sign(det K) K, so Codazzi holds on each side and is silent only
on the degenerate spheres, which close onto the waist. What diverges is the neck's
curvature, det M ~ 16 (1-eps)^-8. And what forbids a continuous pinch is the
topological rung: W3 = 2 pi^2 for every member, and two lobes need 4 pi^2.

So TODO 1.7's strong version, the criterion diverging, does not happen on this
family. Connectedness is protected by W3's integrality and the curvature blow-up. Whether
the advance can drive a leaf to a pinch at finite advance is a question about the
advance, not the criterion.
""")
sys.exit(1 if FAILURES else 0)
