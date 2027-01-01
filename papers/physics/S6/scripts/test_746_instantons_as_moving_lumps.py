#!/usr/bin/env python3
"""test_746 (o49): cell 19.10 (derivation §114.3): the transport metric on instantons.

e = (1/4) F^a_mn F^a_mn is an instanton's action density, S = int e. Move the instanton along any family with velocity
a = dA/dt (in the gauge D_m a_m = 0 its length int |a|^2 is the L2 metric of the moduli space). The question is how far the
density e itself travels, in Wasserstein distance.

P1  the pointwise law: j_m = F^a_mn a^a_n obeys |j|^2 <= e |a|^2 for every self-dual F, any gauge group, because
    F^a_ml F^a_nl = e delta_mn, which is self-duality's zero stress (row 19, Prop 40.4). F = eta^i_mn B^{ia}, exact rationals.
P2  the density's own continuity equation, d_t e = d_m j_m, on a moving two-instanton family ('t Hooft's), and the bound there.
P3  one instanton on R^4: W2^2 = |dX|^2 + 2 (ds)^2 exactly, at any separation, which is the L2 metric over S.
P4  a gauge rotation moves nothing: its current is divergence-free.
P5  one instanton on S^4, the stack's own space: the L2 metric over S is the W2 metric at every size; 4/5 of hyperbolic
    space at the round point, a quarter of Fisher's 16/5, and dX^2 + 2 ds^2 for a small instanton.
P6  a shrinking instanton is a finite distance from a point, sqrt2 s in W2, and infinitely far in Fisher's metric.
C1  control: a field with stress breaks the law, by up to 2.
C2  control: with the sign of duality mixed in, isotropy fails by exactly the stress tensor.
C3  control: Fisher's metric is not this one: the ratio starts at a quarter and runs to zero as the instanton shrinks.
"""
import numpy as np, sympy as sp, random
from scipy.integrate import quad
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
random.seed(4); R = lambda: sp.Rational(random.randint(-9, 9), random.randint(1, 5))
def eta(i, sgn=1):                                                    # 't Hooft symbols, i = 0, 1, 2; index 3 is the fourth direction
    m = sp.zeros(4)
    for j in range(3):
        for k in range(3): m[j, k] = sp.LeviCivita(i, j, k)
    m[i, 3] = sgn; m[3, i] = -sgn; return m
E, Eb = [eta(i) for i in range(3)], [eta(i, -1) for i in range(3)]

# P1, C1, C2
ok, ratio = True, []
for colours in (3, 8, 24):
    B = sp.Matrix(3, colours, lambda i, c: R()); F = [sum((E[i]*B[i, c] for i in range(3)), sp.zeros(4)) for c in range(colours)]
    e = sum((f.T*f).trace() for f in F)/4; T = sum((f*f.T for f in F), sp.zeros(4)); ok &= T == e*sp.eye(4)
    for _ in range(3):
        a = [sp.Matrix(4, 1, lambda m, _: R()) for c in range(colours)]; j = sum((F[c]*a[c] for c in range(colours)), sp.zeros(4, 1))
        ratio.append(float(j.dot(j)/(e*sum(v.dot(v) for v in a))))
check("P1a F^a_ml F^a_nl = e delta_mn for self-dual F, 3, 8 and 24 colours", ok)
check("P1b so |j|^2 <= e |a|^2, and F X attains it", max(ratio) <= 1 and (lambda X: sum((F[c]*F[c].T*X for c in range(colours)), sp.zeros(4, 1)) == e*X)(sp.Matrix([1, 2, -1, 3])), f"largest of 9 random: {max(ratio):.3f}")
F1 = sp.zeros(4); F1[0, 1], F1[1, 0] = 1, -1
check("C1 control: one bare plane of field has stress and reaches 2", (F1*F1.T)[0, 0]/((F1.T*F1).trace()/4) == 2)
Bb = sp.Matrix(3, 3, lambda i, c: R()); B = sp.Matrix(3, 3, lambda i, c: R())
Fm = [sum((E[i]*B[i, c] + Eb[i]*Bb[i, c] for i in range(3)), sp.zeros(4)) for c in range(3)]
em = sum((f.T*f).trace() for f in Fm)/4; dev = sum((f*f.T for f in Fm), sp.zeros(4)) - em*sp.eye(4)
cross = sum(((sum((E[i]*B[i, c] for i in range(3)), sp.zeros(4)))*(sum((Eb[i]*Bb[i, c] for i in range(3)), sp.zeros(4))).T for c in range(3)), sp.zeros(4))
check("C2 control: mixed duality fails by the stress tensor, traceless and dual times antidual", dev == cross + cross.T and dev.trace() == 0 and dev != sp.zeros(4))

# P2: 't Hooft's two-instanton family, A^a_m = -etabar^a_mn d_n ln(phi), sizes and places moving with t
X = sp.symbols('x0:4', real=True); T_ = sp.symbols('t', real=True)
c1 = [sp.Rational(3, 5) + T_, T_/2, 0, -T_/3]; c2 = [-sp.Rational(1, 2), sp.Rational(1, 4) - T_, T_, sp.Rational(1, 5)]
phi = 1 + (sp.Rational(4, 5) + T_/2)**2/sum((X[m] - c1[m])**2 for m in range(4)) + (sp.Rational(11, 10) - T_)**2/sum((X[m] - c2[m])**2 for m in range(4))
# high-precision central differences on phi's own derivatives
import mpmath as mp; mp.mp.dps = 50; h = mp.mpf('1e-8')
lnf = sp.log(phi); d1 = [sp.lambdify((*X, T_), sp.diff(lnf, X[n]), 'mpmath') for n in range(4)]
eb = [[[int(Eb[c][m, n]) for n in range(4)] for m in range(4)] for c in range(3)]
def A(p): g = [d(*p) for d in d1]; return [[-sum(eb[c][m][n]*g[n] for n in range(4)) for m in range(4)] for c in range(3)]
def shift(p, k, s): q = list(p); q[k] += s; return q
def D(f, p, k):                                                       # 4th-order central difference of nested lists
    f1, f2, f3, f4 = f(shift(p, k, h)), f(shift(p, k, -h)), f(shift(p, k, 2*h)), f(shift(p, k, -2*h))
    w = lambda u, v, s, r: [w(*z) for z in zip(u, v, s, r)] if isinstance(u, list) else (8*(u - v) - (s - r))/(12*h)
    return w(f1, f2, f3, f4)
lc = [[[int(sp.LeviCivita(i, j, k)) for k in range(3)] for j in range(3)] for i in range(3)]
def Fld(p):
    a = A(p); da = [D(A, p, m) for m in range(4)]                    # da[m][c][n]
    return [[[da[m][c][n] - da[n][c][m] + sum(lc[c][b][d]*a[b][m]*a[d][n] for b in range(3) for d in range(3) if lc[c][b][d]) for n in range(4)] for m in range(4)] for c in range(3)]
def dens(p): f = Fld(p); return sum(f[c][m][n]**2 for c in range(3) for m in range(4) for n in range(4))/4
def cur(p): f = Fld(p); v = D(A, p, 4); return [sum(f[c][m][n]*v[c][n] for c in range(3) for n in range(4)) for m in range(4)]
mp.mp.dps = 60; h = mp.mpf('1e-7'); worst_c = worst_b = worst_i = mp.mpf(0)
for p in ([.3, -.7, .4, .9], [1.1, .2, -.6, .1], [-.9, .8, .5, -.4]):
    p = [mp.mpf(str(q)) for q in p] + [mp.mpf(0)]
    f = Fld(p); e = dens(p); jj = cur(p); v = D(A, p, 4)
    iso = max(abs(sum(f[c][m][l]*f[c][n][l] for c in range(3) for l in range(4)) - (e if m == n else 0)) for m in range(4) for n in range(4))/e
    div = sum(D(lambda q: cur(q), p, m)[m] for m in range(4)); det = D(lambda q: [dens(q)], p, 4)[0]
    worst_i = max(worst_i, iso); worst_c = max(worst_c, abs(det - div)/abs(det)); worst_b = max(worst_b, sum(u*u for u in jj)/(e*sum(v[c][n]**2 for c in range(3) for n in range(4))))
check("P2a the two-instanton field is self-dual at its points: zero stress", worst_i < 1e-20, mp.nstr(worst_i, 3))
check("P2b d_t e = d_m (F^a_mn a^a_n) while both instantons move and change size", worst_c < 1e-12, mp.nstr(worst_c, 3))
check("P2c and |j|^2 <= e |a|^2 there", worst_b <= 1, mp.nstr(worst_b, 4))

# P3: e/S = (6/pi^2) s^4/(|x - X|^2 + s^2)^4
r, s, s1, s2 = sp.symbols('r s s1 s2', positive=True)
rho = 6/sp.pi**2*s**4/(r**2 + s**2)**4; vol = 2*sp.pi**2*r**3
m0, m2 = (sp.simplify(sp.integrate(rho*vol*r**k, (r, 0, sp.oo))) for k in (0, 2))
check("P3a mass 1 and <|x|^2> = 2 s^2", m0 == 1 and sp.simplify(m2 - 2*s**2) == 0)
push = sp.simplify(rho.subs(s, s1) - (s2/s1)**4*rho.subs(s, s2).subs(r, r*s2/s1))      # x -> X2 + (s2/s1)(x - X1), gradient of a convex function
W = sp.expand(sp.simplify(((s2/s1 - 1)**2*m2.subs(s, s1))))
check("P3b x -> X2 + (s2/s1)(x - X1) carries one to the other: W2^2 = |dX|^2 + 2(s2 - s1)^2", push == 0 and sp.expand(W - 2*(s2 - s1)**2) == 0)
check("P3c the L2 metric over S is the same: |F X|^2 = e |X|^2 with X = 1 and X = x/s", sp.simplify(m2/s**2) == 2)

# P4: gauge rotation. BPST in regular gauge, A^a_m = 2 eta^a_mn x_n/(x^2 + s^2), rotated by Lambda^a = f(r^2) n^a
sv = sp.Rational(7, 10); q2 = sum(x**2 for x in X); Ab = [[2*sum(E[c][m, n]*X[n] for n in range(4))/(q2 + sv**2) for m in range(4)] for c in range(3)]
Fb = [[[sp.diff(Ab[c][n], X[m]) - sp.diff(Ab[c][m], X[n]) + sum(lc[c][b][d]*Ab[b][m]*Ab[d][n] for b in range(3) for d in range(3)) for n in range(4)] for m in range(4)] for c in range(3)]
Lam = [k*q2/(q2 + sv**2) for k in (1, -2, 3)]
DL = [[sp.diff(Lam[c], X[n]) + sum(lc[c][b][d]*Ab[b][n]*Lam[d] for b in range(3) for d in range(3)) for n in range(4)] for c in range(3)]
jg = [sum(Fb[c][m][n]*DL[c][n] for c in range(3) for n in range(4)) for m in range(4)]; pt = dict(zip(X, (sp.Rational(1, 3), -sp.Rational(2, 5), sp.Rational(3, 7), sp.Rational(1, 2))))
check("P4 a gauge rotation's current has no divergence, and is not zero", sum(sp.diff(jg[m], X[m]) for m in range(4)).subs(pt) == 0 and any(v.subs(pt) != 0 for v in jg))

# P5: S^4. e/S = u_b^4/vol, u_b = sqrt(1-b^2)/(1 - b cos chi), b = tanh xi. Boosts are gradients of the coordinate functions
def avg(f, xi):
    b = np.tanh(xi); w = lambda c: ((1 - b*b)**2/(1 - b*c)**4)*(1 - c*c)*.75          # dvol ~ sin^3 chi dchi = (1-c^2) dc
    return quad(lambda c: w(c)*f(c), -1, 1, epsabs=1e-12, epsrel=1e-12, limit=400)[0]
radial = lambda xi: avg(lambda c: 1 - c*c, xi); tang = lambda xi: avg(lambda c: 1 - (1 - c*c)/4, xi)/np.cosh(xi)**2
norm = max(abs(avg(lambda c: 1, xi) - 1) for xi in (0, 1, 2)); fisher = 16/5
# independent: W2 speed from the radial continuity equation itself, by quantiles
def quant(xi, n=4000):
    c = np.cos(np.linspace(0, np.pi, 200001)); b = np.tanh(xi); w = ((1 - b*b)**2/(1 - b*c)**4)*np.sin(np.linspace(0, np.pi, 200001))**3*.75
    F = np.concatenate([[0], np.cumsum((w[1:] + w[:-1])/2)])*np.pi/200000; return np.interp((np.arange(n) + .5)/n, F/F[-1], np.linspace(0, np.pi, 200001))
dq = 1e-3; spd = [((quant(xi + dq) - quant(xi - dq))**2).mean()/(2*dq)**2 for xi in (0, .8, 1.6)]
check("P5a at the round point both are 4/5 of hyperbolic space, a quarter of Fisher's 16/5", norm < 1e-10 and abs(radial(0) - .8) < 1e-10 and abs(tang(0) - .8) < 1e-10 and abs(4*radial(0) - fisher) < 1e-9)
check("P5b away from it the W2 speed, from the quantiles, is the L2 metric over S", max(abs(u/radial(x) - 1) for u, x in zip(spd, (0, .8, 1.6))) < 2e-3, [f"{u:.4f}/{radial(x):.4f}" for u, x in zip(spd, (0, .8, 1.6))])
xi = 5.; sm = 2*np.exp(-xi)
check("P5c a small instanton there is R^4's: 2 ds^2 along its size and dX^2 along its place", abs(radial(xi)/(2*sm**2) - 1) < 5e-3 and abs(tang(xi)*np.sinh(xi)**2 - 1) < 5e-3, f"{radial(xi)/sm**2:.4f}, {tang(xi)*np.sinh(xi)**2:.4f}")
zz = np.linspace(0, 14, 1401); C0 = np.polynomial.legendre.leggauss(400)                # t = tan(chi/2) carries b exactly: chi = 2 atan(e^-xi t)
def radial2(z):                                                        # <sin^2 chi> over the shrunk density, pulled back to the round one
    ch = (C0[0] + 1)*np.pi/2; w = C0[1]*np.pi/2*.75*np.sin(ch)**3; return (w*np.sin(2*np.arctan(np.exp(-z)*np.tan(ch/2)))**2).sum()
g = np.sqrt([radial2(z) for z in zz]); Ltot = ((g[1:] + g[:-1])/2).sum()*(zz[1] - zz[0])
chi2 = quad(lambda c: c**2*np.sin(c)**3*.75, 0, np.pi)[0]
check("P6 from the round point to a point: finite, and longer than the straight W2 distance", max(abs(radial2(z) - radial(z)) for z in (0, 1, 2)) < 1e-9 and np.sqrt(chi2) < Ltot < 2, f"length {Ltot:.4f}, W2 distance {np.sqrt(chi2):.4f}, in radii of S^4")
rat = [radial2(z)/fisher for z in (0, .8, 1.6, 5)]
check("C3 control: Fisher's metric is a different one, its ratio to this runs to zero", abs(rat[0] - .25) < 1e-9 and rat[0] > rat[1] > rat[2] > 40*rat[3], [f"{u:.4f}" for u in rat])
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
