#!/usr/bin/env python3
"""test_763. Ledger row 48 (derivation §50): the minimally coupled scalar's full action per unit advance on the de Sitter stack.

Written by Claude (Opus 5.6) as working note o63, 29 December 2026; into canon on Jay's go the same day,
and tightened the same evening after Gemini's audit (the board's `seven_rows_29dec26.md`).
The heat-kernel coefficients of the two scalars on S^4 are the known landing.

Level n on the leaf at sigma (a = l sech sigma): L = leaf gradient, A = advance part, in S = (1/2) int l^2 sech^2 [phi'^2 + |grad phi|^2]; u = Lam^2/16 pi^2 l^2 = 3/8 pi G l^2.
P1  L = (n^2 - 1 + s^2)/2n and A = -(n^2 - 1)/2n, s = sech sigma: the advance part is the same on every leaf. For n >= 2; n = 1 is the zero mode, L = A = 0.
P2  the well raises both by s^2/2n: the advance part carries exactly what section 50 found in the leaf part.
P3  the full action is (L + A)/2 = s^2/4n, with no Lam^4 term; it is a quarter of a total derivative along the advance.
P4  under the leaf's own wall its density is u on every leaf, coefficient one; the energy (L - A)/2 is the flat rung plus u on every leaf.
P5  after the turn: de Sitter's own modes give the same energy on every leaf, a > l included.
P6  the whole history: -ln Z beyond the flat rung is u times de Sitter's volume; exactly, level n adds (1/2) ln((n-1)/(n+1)) to the conformal field's.
P7  what is left is a logarithm, coefficient -1/3 = -(29/90 + 1/90), the heat-kernel coefficients of the two scalars on S^4.
C1  control: a wall on frequency is not constant from leaf to leaf.   C2  control: the conformal field's rung is 2u (l/a)^2, not constant.   C3  control: u is what a de Sitter of radius l needs, at every l, so no l is picked.
"""
import numpy as np, sympy as sp, math
from scipy.integrate import solve_ivp, quad
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
n, T = sp.symbols('n T', positive=True); s = 1 - T**2; W = 2*n*(n**2 - 1); zero = lambda e: sp.simplify(e) == 0       # T = tanh sigma, T' = s = sech^2 sigma
d = lambda f, rate: rate*f + sp.diff(f, T)*s                              # derivative of e^{rate sigma} f(T), the exponential divided out
um, up = n - T, n + T; op = lambda f, r: -d(d(f, r), r) + (n**2 - 2*s)*f; L0, A0 = (n**2 - 1 + s)/(2*n), -(n**2 - 1)/(2*n)
def parts(f, g, w): return (n**2 - 1)*f*g/w, (d(f, n) + T*f)*(d(g, -n) + T*g)/w      # phi = cosh(sigma) f: phi' sech = f' + T f; the pair's two exponentials cancel on the leaf
Lf, Ad = parts(um, up, W); l0, a0 = parts(sp.Integer(1), sp.Integer(1), 2*n)
check("P1 leaf and advance parts, level by level", zero(op(um, n)) and zero(op(up, -n)) and zero(d(um, n)*up - um*d(up, -n) - W) and zero(Lf - L0) and zero(Ad - A0), "L = (n^2 - 1 + s^2)/2n, A = -(n^2 - 1)/2n")
x_ = sp.symbols('x_'); g = sp.Rational(3, 4)*(x_ - x_**3/3 + sp.Rational(2, 3)); left, right = g/(1 - x_**2)**2, -(1 - g)/(1 - x_**2)**2        # n = 1, the constant taken out: -((1-x^2)^2 G')' = delta - (3/4)(1-x^2)
check("P1 level one carries nothing: its field is constant on the leaf, and its Green function's slope does not depend on the other leaf", zero(-sp.diff((1 - x_**2)**2*left, x_) + sp.Rational(3, 4)*(1 - x_**2)) and zero(-sp.diff((1 - x_**2)**2*right, x_) + sp.Rational(3, 4)*(1 - x_**2)) and zero((left - right)*(1 - x_**2)**2 - 1) and g.subs(x_, -1) == 0 and g.subs(x_, 1) == 1, "L_1 = A_1 = 0")
check("P2 the well raises both by s^2/2n", zero(Lf - l0 - s/(2*n)) and zero(Ad - a0 - s/(2*n)))
flow = d(um*up/W, 0) + 2*T*um*up/W                                       # sech^2 d<phi^2>/d sigma
check("P3 the full action is s^2/4n, a quarter of a total derivative", zero((Lf + Ad)/2 - s/(4*n)) and zero(d(flow, 0)/4 - s/(4*n)))
def leaf_sums(sig, Lam=50., ell=1000., wall=lambda k: k*k - 1):
    a = ell/math.cosh(sig); N2 = (Lam*a)**2; k = np.arange(1., 7.5*math.sqrt(N2)); w = np.exp(-wall(k)/N2)*k*k/(2*math.pi**2*a**4); c = (a/ell)**2; u = Lam**2/(16*math.pi**2*ell**2)
    l, ad = (k*k - 1 + c)/(2*k), -(k*k - 1)/(2*k); flat = N2**2/4/(2*math.pi**2*a**4); conf = k/2; l[0] = ad[0] = 0; return ((l + ad)/2*w).sum()/u, (((l - ad)/2*w).sum() - flat)/u, ((conf*w).sum() - flat)/u, (ell/a)**2
sig = (0, .5, 1., 2.); T = [leaf_sums(v) for v in sig]
check("P4 full action density = u on every leaf", all(abs(t[0] - 1) < 1e-5 for t in T), [round(float(t[0]), 6) for t in T]); check("P4 energy density = the flat rung + u on every leaf", all(abs(t[1] - 1) < 1e-4 for t in T), [round(float(t[1]), 6) for t in T])
eta = np.array([0., .6, 1.2, 1.4]); ok = []                              # Lorentzian: a = l/cos eta, f'' + (n^2 - 2 sec^2 eta) f = 0, f = e^{-i n eta}(n + i tan eta)/sqrt(2n(n^2-1)), phi = f/a
for k in (2, 3, 7):
    f = lambda e: np.exp(-1j*k*e)*(k + 1j*np.tan(e))/math.sqrt(2*k*(k*k - 1)); ph = lambda e: f(e)*np.cos(e); h = 1e-4; d = (8*(ph(eta + h) - ph(eta - h)) - ph(eta + 2*h) + ph(eta - 2*h))/(12*h); d2 = (f(eta + h) - 2*f(eta) + f(eta - h))/h**2
    c = 1/np.cos(eta)**2; ok += [abs(d2 + (k*k - 2*c)*f(eta)).max() < 1e-4*k**3*c.max(), abs((abs(d)**2 + (k*k - 1)*abs(ph(eta))**2)*c/2 - (k - 1/k + c/(2*k))/2).max() < 1e-7]
check("P5 de Sitter's modes: energy (n - 1/n + (a/l)^2/2n)/2 at every a >= l", all(ok))
s2, s4 = quad(lambda z: 1/math.cosh(z)**2, -40, 40)[0], quad(lambda z: 1/math.cosh(z)**4, -40, 40)[0]        # in units (Lam l)^2: conformal rung N^2/4, well -s^2 N^2/4
check("P6 the history's rung is u times Vol(S^4)", abs((s2 - s4)/4 - (1/(16*math.pi**2))*8*math.pi**2/3) < 1e-12, f"{(s2 - s4)/4:.6f} (Lam l)^2")
jost = []
for k in (1.5, 2, 3, 5): r = solve_ivp(lambda z, v: [v[1], (k*k - 2/math.cosh(z)**2)*v[0]], (-14, 14), [1, k], rtol=1e-11, atol=1e-14).y[0, -1]*math.exp(-28*k); jost.append(abs(r - (k - 1)/(k + 1)))
check("P6 the determinant's ratio is (n - 1)/(n + 1)", max(jost) < 1e-8)
k = np.arange(2., 4e6); t = np.cumsum(k*k*(np.log1p(-2/(k + 1))/2 + 1/k)); i, j = 3999, 3999997; slope = (t[j] - t[i])/math.log(k[j]/k[i]); check("P7 the remainder runs as -(1/3) ln", abs(slope + 1/3) < 1e-3 and sp.Rational(29, 90) + sp.Rational(1, 90) == sp.Rational(1, 3), f"{slope:.5f}")
F = [leaf_sums(v, wall=lambda k: k*k)[1] for v in sig]; check("C1 control: a frequency wall drifts from leaf to leaf", max(F) - min(F) > 1, [round(float(v), 3) for v in F])
check("C2 control: the conformal field's curvature rung is 2u (l/a)^2", all(abs(t[2]/(2*t[3]) - 1) < 1e-4 for t in T), [round(float(t[2]), 3) for t in T])
Lam, ell, g = sp.symbols('Lambda ell G', positive=True); check("C3 control: u = 3/8 pi G l^2 for every l", sp.simplify((Lam**2/(16*sp.pi**2*ell**2) - 3/(8*sp.pi*g*ell**2)).subs(g, 6*sp.pi/Lam**2)) == 0)
from scipy.special import exp1
def cut4(e): l = np.arange(1., 12/math.sqrt(e)); lam = l*(l + 3); return -.5*((l + 1)*(l + 2)*(2*l + 3)/6*(exp1(e*lam) - exp1(e*(lam + 2)))).sum()*e
c4 = [cut4(e) for e in (1e-3, 1e-4)]; check("C4 control: a cut on the four-dimensional Laplacian gives -1/6, so the sign is the leaf's wall's", abs(c4[1] + 1/6) < 1e-3 and abs(c4[1] + 1/6) < abs(c4[0] + 1/6), [round(float(v), 5) for v in c4])
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
