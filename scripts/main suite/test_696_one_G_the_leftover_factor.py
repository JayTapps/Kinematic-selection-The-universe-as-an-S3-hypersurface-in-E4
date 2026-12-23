"""test_696 (numbered 23 December 2026 when its results went into canon; first written as o04 in working docs/current/opus_5.6_december_work). o04: the leftover factor (2d-3)/d of o03, read; and the energy rung on every shape. Working script for
NOTE_one_G_in_any_dimension.md (Claude, Opus 5.6, 23 December 2026).

Z is the leaf's zero-point sum (1/2) Tr B under the wall -Delta <= Lambda^2, with B half the sum of the two ambient
Dirichlet-to-Neumann maps (Route 2's frequency on the round leaf). Curvature reaches Z two ways: it changes how many modes
lie under the wall (the heat kernel's R/6), and it shifts each frequency, B^2 = -Delta + Q.
P1 [exact] On S^d the curvature term of Z is proportional to [(d-2) R/6 + rho^2]/(d-1), rho^2 = ((d-1)/2)^2 the shift. In
   units of R/6 that is g(d) = (2d-3)(d+1)/(2d(d-1)), so Z/N = r(d) g(d).
P2 [exact] g(d) = 1 exactly when rho^2 = R/6, that is on a sphere that is a group: d = 3. So
   (2d-3)/d = g(d)/w(d), the group factor over the nats per mode, each 1 only at d = 3; and
   G_act/G_en = ((d-2)/2) r(d) g(d)/w(d), which at d = 3 is (1/2)(2)(1)(1).
P3 [exact] On any closed leaf the curvature term of Z is proportional to the integral of
   [(d-2) R/6 + <Q>]/(d-1), <Q> = (d-1)R/4d - (d-3)|K_tf|^2/4(d+2) (Theorem 112.7's cosphere average). So it is
   g(d) R/6 - (d-3)|K_tf|^2/(4(d-1)(d+2)): the Einstein-Hilbert term alone, for every shape, only at d = 3.
P4 [direct sums] Mode sums with Bessel functions under a smooth wall, on S^1 x R^(d-1), d = 2, 3, 4, 5 (R = 0, all tilt), and
   on S^2 x R in E^4, agree with P3.
C1 [control, must differ] At d = 4 on S^1 x R^3 the energy's curvature term is nonzero though R = 0.
C2 [control, must differ] With -Delta in place of B^2 (no shift) g(3) would be 1/2.
First run: P4 returned nan because I_nu underflows at small argument; the series there replaces it. Second run: every direct sum was
exactly half the prediction, whose prefactor missed d rho = dy/2 sqrt(y); it is now anchored to o03's round-leaf value.
"""
import sys
import numpy as np
import sympy as sp
from scipy.special import ive, kve

ok = True
def gate(name, cond, info=""):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (f"   [{info}]" if info else ""), flush=True)

d, lam = sp.symbols('d lambda', positive=True)
R, rho2 = d*(d - 1), (d - 1)**2/4
g = (2*d - 3)*(d + 1)/(2*d*(d - 1))
w = (d + 1)/(2*(d - 1))
# count n(lam) = c [lam^(d/2) + (R/6)(d/2) lam^(d/2-1)]; Z = 1/2 int sqrt(lam + rho^2) dn, curvature term at Lambda = 1
half = sp.Rational(1, 2)
many = half*(R/6)*(d/2)*(d/2 - 1)*(2/(d - 1))             # 1/2 int lam^(1/2) d[lam^(d/2-1)] (R/6)(d/2)
shift = half*half*rho2*(d/2)*(2/(d - 1))                  # 1/2 int rho^2/(2 sqrt lam) d[lam^(d/2)]
unit = (d/4)*(R/6)                                        # what d-1 equal shares of R/6 would give
gate("P1 Z's curvature term is (d-2) shares of R/6 and one of rho^2, over d-1: g(d)",
     sp.simplify((many + shift)/unit - ((d - 2)*R/6 + rho2)/((d - 1)*R/6)) == 0
     and sp.simplify((many + shift)/unit - g) == 0,
     f"at d = 3 the two parts are {sp.simplify((many/unit).subs(d, 3))} and {sp.simplify((shift/unit).subs(d, 3))}")
D = sp.symbols('D')
gm = sp.factor(sp.simplify(g - 1))
gate("P2 g = 1 iff rho^2 = R/6 (d = 3); (2d-3)/d = g/w; the four factors at d = 3 are 1/2, 2, 1, 1",
     sp.simplify(gm - (rho2 - R/6)/((d - 1)*R/6)) == 0 and sp.solve(gm, d) == [3]
     and sp.simplify(g/w - (2*d - 3)/d) == 0 and (g.subs(d, 3), w.subs(d, 3)) == (1, 1), f"g - 1 = {gm}")
Rs, T2 = sp.symbols('R_s T2')
Q = (d - 1)*Rs/(4*d) - (d - 3)*T2/(4*(d + 2))
dens = sp.expand(((d - 2)*Rs/6 + Q)/(d - 1))
gate("P3 on every shape: g(d) R/6 - (d-3)|K_tf|^2/(4(d-1)(d+2)); Einstein-Hilbert alone only at d = 3",
     sp.simplify(dens - g*Rs/6 + (d - 3)*T2/(4*(d - 1)*(d + 2))) == 0
     and sp.simplify(dens.subs(d, 3) - Rs/6) == 0)

# ---- P4: S^p(1) x R^q, unit volume of R^q. B = 1/(2 I K) in scaled Bessels, -Delta = l(l+p-1) + k^2
h = lambda y: np.exp(-y*y)
def area(m): return float(2*sp.pi**sp.Rational(m + 1, 2)/sp.gamma(sp.Rational(m + 1, 2)))
XG, WG = np.polynomial.legendre.leggauss(1500)
def Z(p, q, L):
    top = 2.7*L
    k = (XG + 1)/2*top; wk = WG/2*top*k**(q - 1)*area(q - 1)/(2*np.pi)**q
    tot = 0.
    for l in range(0, int(top) + 2):
        nu = l + (p - 1)/2
        m = (1 if l == 0 else 2) if p == 1 else 2*l + 1
        with np.errstate(all='ignore'):
            B = 1/(2*ive(nu, k)*kve(nu, k))
        small = k < 1e-2*nu                                # there I_nu underflows: 2 I K = (1/nu)(1 - k^2/2(nu^2-1) + ...)
        if small.any():
            B = np.where(small, nu*(1 + k*k/(2*(nu*nu - 1))) if nu > 1 else B, B)
        tot += m*float((wk*B*h((l*(l + p - 1) + k*k)/L**2)).sum())/2
    return tot
def second(p, q):
    n = p + q
    Ls = np.linspace(14, 36, 12)
    pw = [n + 1, n - 1, n - 3, n - 5, n - 2, n - 4] if n > 2 else [3, 1, -1, 0, -2]
    M = np.array([[L**e for e in pw] for L in Ls]); sc = np.abs(M).max(0)
    return (np.linalg.lstsq(M/sc, np.array([Z(p, q, L) for L in Ls]), rcond=None)[0]/sc)[1]
def predicted(p, q):
    n = p + q
    H = p; K2 = p; Rv = H*H - K2; tf = K2 - sp.Rational(H*H, n)
    x = float(dens.subs({d: n, Rs: Rv, T2: tf}))
    # per volume: (1/2)(2 pi)^-n int d^n xi <Q>/(2|xi|) h, with d rho = dy/2 sqrt(y): 1/8 area(S^(n-1)) int y^((n-3)/2) h dy
    mom = float(sp.gamma(sp.Rational(n - 1, 4))/2)
    return area(p)*area(n - 1)/(2*np.pi)**n*(n - 1)/8*x*mom, x
rows = []
good = True
for p, q in [(1, 1), (1, 2), (1, 3), (1, 4), (2, 1)]:
    got, (want, x) = second(p, q), predicted(p, q)
    scale = area(p)*area(p + q - 1)/(2*np.pi)**(p + q)*(p + q - 1)/8*float(sp.gamma(sp.Rational(p + q - 1, 4))/2)
    good &= abs(got - want) < 2e-3*scale*max(abs(x), .05)
    rows.append(f"S^{p}xR^{q}: {got/scale:+.6f} against {x:+.6f}")
ar = lambda m: 2*sp.pi**sp.Rational(m + 1, 2)/sp.gamma(sp.Rational(m + 1, 2))
ZR = lambda n: sp.Rational((2*n - 3)*(n + 1), 12*n*(n - 1))/sp.factorial(n - 1)/ar(n)      # o03 P4, direct sums there
gate("P4 the normalisation, fixed on round leaves by o03: Z per W_2 = area(S^(d-1)) g(d)/12(2 pi)^d, 1/24 pi^2 at d = 3",
     all(sp.simplify(ZR(n) - ar(n - 1)*g.subs(d, n)/(12*(2*sp.pi)**n)) == 0 for n in range(2, 12))
     and sp.simplify(ZR(3) - 1/(24*sp.pi**2)) == 0)
gate("P4 direct Bessel sums agree on five leaves with K_tf nonzero", good, "; ".join(rows))
gate("C1 control: at d = 4 the energy sees the tilt though R = 0", abs(predicted(1, 3)[1]) > 1e-3 and predicted(1, 2)[1] == 0)
gate("C2 control: without the shift g(3) = 1/2", sp.simplify((many/unit).subs(d, 3)) == half)
print("OVERALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
