#!/usr/bin/env python3
"""Checks for S7 that no numbered test makes. (Draft bundle, 23 December 2026.)

P1  Theorem 3.4: on a hypersurface of a four-manifold with operator -D + V, the t^(-1/2) coefficient of Tr exp(-t B^2) is
    (1/8 pi^(3/2)) int (Rbar/6 - V). Four exact cases: T^3 in R x T^3 with a mass; S^3 in R x S^3 with V = 0 and with V = 1 (conformal);
    the equator of S^4 with V = 2 (conformal); S^3 in R x S^3 with V = 1 + m^2.
P2  Proposition 6.1: for every odd d = 2k + 1 >= 5 a prime of c_2 to the power -1, so the k-th power of the least value is a rational that is not a
    k-th power. k = 2..5000, and the closed form at d = 3 and 5.
P3  Theorem A's items by direct count for n = 2..60.
P4  (3.1) at n = 3, 4, 5 on a function of the polar angle, by quadrature.
P5  so(4): the six generators, paired by the star, give two commuting copies of su(2); no pairing at n = 4.
C1  Control for P1: with the wrong coefficient 1/8 for 1/6 the cylinder fails.
"""
import numpy as np, sympy as sp
from math import pi, sqrt, comb
ok = []
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)
def coef(sq, mult, vol, n0=1):                                                            # fit t^(3/2) Tr = c0 + c1 t + c2 t^2 at small t
    t = np.linspace(.002, .02, 12); n = np.arange(n0, 4000); y = [t_**1.5*np.sum(mult(n)*np.exp(-t_*sq(n))) for t_ in t]; return np.polyfit(t, y, 5)[-2]
f = lambda R, V, vol: (R/6 - V)*vol/(8*pi**1.5); vS = 2*pi**2; sqr = lambda n: n**2.
cyl0 = coef(lambda n: n*n - 1., sqr, vS); cyl1 = coef(lambda n: n*n + 0., sqr, vS); cylm = coef(lambda n: n*n + .7, sqr, vS)
th = np.arange(-400, 401); t = np.linspace(.002, .02, 12); tor = np.polyfit(t, [x**1.5*np.sum(np.exp(-x*th**2))**3*np.exp(-x*.5) for x in t], 5)[-2]; vT = (2*pi)**3
# equator of S^4 with V = 2: hemispheres; the conformal map to flat space gives B = n on degree n - 1, checked from the hypergeometric solution
import mpmath as mp
def dtn(l):                                                                               # regular solution of -D u + 2 u = 0 on the unit S^4: sin^l(t) F(l+1, l+2; l+2; (1-cos t)/2) form; differentiate at the equator
    u = lambda t: mp.sin(t)**l*mp.hyp2f1(l + 1, l + 2, l + 2, (1 - mp.cos(t))/2); return mp.diff(u, mp.pi/2)/u(mp.pi/2)
eq = [float(dtn(l)) for l in range(6)]
check("P1 the coefficient is (Rbar/6 - V)", np.isclose(cyl0, f(6, 0, vS), rtol=1e-4) and abs(cyl1) < 1e-4 and np.isclose(cylm, f(6, 1.7, vS), rtol=1e-4) and np.isclose(tor, f(0, .5, vT), rtol=1e-4) and np.allclose(eq, np.arange(1, 7)),
      f"cylinder {cyl0:.4f} = {f(6, 0, vS):.4f}, conformal {cyl1:.0e}, massive {cylm:.4f} = {f(6, 1.7, vS):.4f}, torus {tor:.3f} = {f(0, .5, vT):.3f}; S^4 equator B = {np.round(eq, 6)}")
def v(m, p): c = 0; 
def val(m, p):
    c = 0
    while m % p == 0: m //= p; c += 1
    return c
fac = lambda m, p: sum(m//p**i for i in range(1, 40) if p**i <= m)
good = True
for k in range(2, 5001):
    p = sp.prevprime(2*k + 2)
    if 3*p == 4*k - 1: p = sp.prevprime(p)
    good &= p > k + 1 and val(4*k - 1, p) + val(2*k + 2, p) + fac(k, p) - val(k, p) - fac(2*k + 1, p) - val(48, p) == -1
def I(d):
    S = 2*sp.pi**sp.Rational(d + 1, 2)/sp.gamma(sp.Rational(d + 1, 2)); c0 = sp.Rational(2, d + 1)/(2*sp.factorial(d - 1)*S); c2 = sp.Rational(2, d - 1)*(2*d - 3)*(d + 1)/(24*d*sp.factorial(d - 1)*S); return sp.simplify(c0*(4*sp.pi*c2)**(-sp.Rational(d + 1, d - 1)))
check("P2 rational only at d = 3", good and I(3) == sp.Rational(9, 4) and sp.simplify(I(5) - 20*sp.sqrt(105)/147) == 0, f"9/4 at d = 3, {I(5)} at d = 5")
N = range(2, 61); items = {"tilts = turns": [n for n in N if comb(n, 2) == n], "Gauss square": [n for n in N if n*n*(n*n - 1)//12 == n*(n + 1)//2], "adj degree": [n for n in N if n - 1 == 2], "linear": [n for n in N if n - 2 == 1], "group shift": [n for n in N if 3*(n - 1)**2 == 2*n*(n - 1)], "2-forms": [n for n in N if n + 1 - 2 == 2]}
check("P3 Theorem A by count", all(x == [3] for x in items.values()))
res = []
for n in (3, 4, 5):
    x = np.linspace(0, pi, 20001); r = np.exp(.3*np.cos(x) + .1*np.cos(2*x)); z = np.log(r); zp = np.gradient(z, x, edge_order=2); zpp = np.gradient(zp, x, edge_order=2); s = np.maximum(np.sin(x), 1e-12); w = np.sin(x)**(n - 1)
    lapz = zpp + (n - 1)*np.cos(x)/s*zp; Rg = r**-2*(n*(n - 1) - 2*(n - 1)*lapz - (n - 1)*(n - 2)*zp**2); F = r**(n - 2); Fp = np.gradient(F, x, edge_order=2)
    a = np.trapezoid(.5*Rg*r**n*w, x); b = np.trapezoid((comb(n, 2)*F + (n - 1)/(2*(n - 2))*Fp**2/F)*w, x); res.append(abs(a/b - 1))
check("P4 action = mass + Fisher information", max(res) < 1e-5, f"to {max(res):.0e}")
def E(i, j, m): A = np.zeros((m, m)); A[i, j] = 1; A[j, i] = -1; return A
J = [E(1, 2, 4), E(2, 0, 4), E(0, 1, 4)]; K = [E(0, 3, 4), E(1, 3, 4), E(2, 3, 4)]; c = lambda a, b: a@b - b@a
Pp = [(a + b)/2 for a, b in zip(J, K)]; Pm = [(a - b)/2 for a, b in zip(J, K)]
check("P5 two commuting halves", all(np.allclose(c(a, b), 0) for a in Pp for b in Pm) and all(np.allclose(np.linalg.norm(c(Pp[i], Pp[(i+1) % 3])), np.linalg.norm(Pp[0])) for i in range(3)) and comb(4, 2) != 4)
check("C1 with 1/8 the cylinder fails", not np.isclose(cyl0, (6/8)*vS/(8*pi**1.5), rtol=1e-2))
print(f"{sum(ok)}/{len(ok)} pass")
