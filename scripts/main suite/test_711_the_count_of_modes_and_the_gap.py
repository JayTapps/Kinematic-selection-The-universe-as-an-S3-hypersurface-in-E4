#!/usr/bin/env python3
"""test_711 -- filed from P11's p11_checks, whose result numbers it uses.


p11_checks -- the checks written for P11: what two positions of the leaf share in its own field, in light and in gravity.

Setting. A free field on the leaf is a set of modes with frequencies w_j (unit leaf); between two positions a distance u apart
along the advance (u = ln b/a) each mode has correlation exp(-w_j u), and the positions share
I(u) = -1/2 sum_j ln(1 - exp(-2 w_j u)). Z(s) = sum_j w_j^-s. On the round leaf the two polarisations of helicity h have
w = n > h with multiplicity 2(n^2 - h^2); the leaf's own field (h = 0) has multiplicity n^2.

  P1 [numeric] Theorem 1: the small-u expansion has the logarithm -1/2 Z(0) ln 2u and the constant 1/2 Z'(0), for h = 0, 1, 2, 3.
  P2 [exact]   Z(0) = 0, 1, 10, 35, 84 for h = 0..4, equal to h(4h^2 - 1)/3 and to the dimension of so(5)'s representation
               (h-1, h-1) from Weyl's formula.
  P3 [exact]   the tangential part on S^3 of a Killing field A x + b of E^4 is a conformal Killing field with factor -(b.x),
               and the ten of them are linearly independent on the leaf.
  P4 [numeric] light on other closed spaces counts b_0 - b_1: 1 on RP^3 = S^3/{+-1} (exact), -2 on the flat three-torus (direct
               lattice sum: the coefficient of ln u is +1).
  P5 [exact]   the powers of u in the slope for the conformal scalar on S^d: one power only at d = 3. Odd d = 2m + 1 has m powers
               (m = 1..6) and d = 1 has a logarithm; for even d = 2, 4, 6, 8 the coefficients Z_d(-2k), k = 0..8, are all non-zero.
  P6 [numeric] ln[f(pi^2/u)/f(u)]/ln(u/pi) with f = E - I' is 4 at every u for d = 3 and is not constant for d = 1, 2, 4, 5, 7
               or for light.
  P7 [numeric] the expansions of I_1 and I_2 in closed form at u = 0.4, 1, 2.3 (to 1e-30), and I_1' = 11/120 - E_4/120 - E_2/12.
  P8 [exact + numeric] the self-dual point: each term of d^2/dt^2 e^(2t - x) is (x - 1)(x - 4) e^(2t - x), t = ln(u/pi), and
               x >= 2 pi > 4 for t >= 0; the minimum value, I'(pi) and I''(pi) from Gamma(1/4).
  P9 [numeric] sum sigma_3(m)(1/m + 1/(2 pi m^2)) e^(-2 pi m) = pi/1440; the Mellin transform by quadrature at real and complex s
               equals pi^s (s^2 - 1) Lambda(2+s) Lambda(2-s)/8; the only poles are s = +-2.
  P10 [numeric] (second pass) distance is mass: I_0(u) from the masses pi k/u at u = 0.7, 1.3 and pi; at u = pi they are the leaf's frequencies.
  P11 [numeric] (second pass) a chain of five positions at unequal separations: minus half the log determinant of the correlations, summed over the modes,
               is the sum of I over neighbours, for h = 0, 1, 2.
  C1 [control] a minimally coupled scalar (w^2 = n^2 - 1, one zero mode) has Z(0) = -1 and a logarithm; the conformal one has none.
  C2 [control] the shape modes alone (n >= 3) have Z(0) = -5.
  C3 [control] sigma_2 in place of sigma_3 misses pi/1440; removing s^2 - 1 breaks the Mellin identity.

Runs under python3 -I with mpmath, numpy and sympy, in under a minute.
"""
import sys, itertools
import mpmath as mp, sympy as sp, numpy as np
mp.mp.dps = 40; R = []
def check(tag, ok, msg):
    R.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}", flush=True)
pi, z3 = mp.pi, mp.zeta(3)
top = lambda u: int(100/u) + 10
def I(h, u):
    if h == 0: return -mp.fsum(n*n*mp.log(1 - mp.exp(-2*n*u)) for n in range(1, top(u)))/2
    return -mp.fsum((n*n - h*h)*mp.log(1 - mp.exp(-2*n*u)) for n in range(h + 1, top(u)))
def Z(h, s):
    if h == 0: return mp.zeta(s - 2)
    return 2*(mp.zeta(s - 2) - h*h*mp.zeta(s)) - 2*mp.fsum(mp.mpf(n*n - h*h)/mp.mpf(n)**s for n in range(1, h + 1))
# P1: subtract the poles at s = 3, 1 and the log and constant; what is left must be linear in u
bad = 0
for h in range(4):
    A = pi**4/720*(1 if h == 0 else 2); B = -h*h*pi**2/12; Z0, Z1 = Z(h, 0), mp.diff(lambda s: Z(h, s), 0); E = Z(h, -1)/2
    for u in (mp.mpf('.02'), mp.mpf('.01')):
        rest = I(h, u) - (A/u**3 + B/u - Z0*mp.log(2*u)/2 + Z1/2 + E*u); bad = max(bad, abs(rest)/u**2)
check("P1", bad < 40, f"after the poles, the logarithm, the constant and the linear term, the remainder is below {mp.nstr(bad, 3)} u^2 for h = 0..3 (zero for h = 0, 1)")
cnt = [sp.Integer(0)] + [2*(sp.zeta(-2) - h*h*sp.zeta(0)) - 2*sum(n*n - h*h for n in range(1, h + 1)) for h in range(1, 5)]
weyl = lambda a, b: sp.Rational((2*a + 3)*(2*b + 1)*(a - b + 1)*(a + b + 2), 6)
check("P2", cnt == [0, 1, 10, 35, 84] and all(cnt[h] == sp.Rational(h*(4*h*h - 1), 3) == weyl(h - 1, h - 1) for h in range(1, 5)), f"counts {cnt} for h = 0..4")
# P3
x = sp.Matrix(sp.symbols('x1:5')); aa = sp.symbols('a1:7'); b = sp.Matrix(sp.symbols('b1:5'))
A = sp.zeros(4); 
for (i, j), s in zip(itertools.combinations(range(4), 2), aa): A[i, j] = s; A[j, i] = -s
X = A*x + b - (b.dot(x))*x                                   # tangential on |x| = 1
v, w = sp.Matrix(sp.symbols('v1:5')), sp.Matrix(sp.symbols('w1:5')); J = X.jacobian(x)
lie = sp.expand((v.T*J.T*w + v.T*J*w)[0]); lie = lie - sp.expand(-2*b.dot(x)*v.dot(w))   # tangent v, w: v.x = w.x = 0
res = sp.expand(lie + v.dot(x)*b.dot(w) + w.dot(x)*b.dot(v)); res0 = sp.simplify(res + 0)
tang = sp.expand(lie.subs(v[3], -(v[0]*x[0] + v[1]*x[1] + v[2]*x[2])/x[3]).subs(w[3], -(w[0]*x[0] + w[1]*x[1] + w[2]*x[2])/x[3]))
pts = [sp.Matrix(p) for p in ([sp.Rational(3, 5), sp.Rational(4, 5), 0, 0], [0, sp.Rational(5, 13), sp.Rational(12, 13), 0], [sp.Rational(1, 2)]*4, [0, 0, sp.Rational(3, 5), -sp.Rational(4, 5)])]
M = sp.Matrix([[sp.diff(X[i], c).subs(dict(zip(x, p))) for c in list(aa) + list(b)] for p in pts for i in range(4)])
check("P3", sp.simplify(tang) == 0 and M.rank() == 10, f"L_X g = -2(b.x) g on the leaf; rank of the ten fields {M.rank()}")
# P4
rp3 = 2*(4*sp.zeta(-2) - sp.zeta(0))                         # coexact levels m even, multiplicity 2(m^2 - 1)
r2 = np.bincount((lambda q: (q[:, None, None] + q[None, :, None] + q[None, None, :]).ravel())(np.arange(-190, 191)**2), minlength=1)
def torus(u):                                                # two polarisations per non-zero k in Z^3
    k2 = np.arange(1, 190**2); r = np.sqrt(k2); y = -np.log1p(-np.exp(-2*r*u)); return float(np.sum(r2[1:190**2]*y))
g = lambda u: torus(u) - float(pi*mp.zeta(4))/u**3; us = [.10, .12, .15]
sol = np.linalg.solve(np.array([[np.log(u), 1, u] for u in us]), np.array([g(u) for u in us]))
check("P4", rp3 == 1 and abs(sol[0] - 1) < 1e-6, f"RP^3: {rp3} = b_0 - b_1; flat T^3: coefficient of ln u is {sol[0]:.8f}, so the count is -2 = 1 - 3")
# P5
n_ = sp.symbols('n'); terms = {}
for m in range(1, 7): terms[2*m + 1] = len([c for c in sp.Poly(sp.expand(sp.Rational(2)/sp.factorial(2*m)*sp.prod([n_**2 - k**2 for k in range(m)])), n_).coeffs() if c != 0])
zero_even = []
for d in (2, 4, 6, 8):
    l = n_ - sp.Rational(d - 1, 2); P = sp.Poly(sp.expand((2*l + d - 1)*sp.prod([l + i for i in range(1, d - 1)])/sp.factorial(d - 1)), n_)
    Zd = [sum(c*(-sp.bernoulli(e + 2*k + 1, sp.Rational(1, 2))/(e + 2*k + 1)) for (e,), c in P.terms()) for k in range(9)]; zero_even += [d for q in Zd if q == 0]
check("P5", terms == {3: 1, 5: 2, 7: 3, 9: 4, 11: 5, 13: 6} and 2*sp.zeta(0) == -1 and not zero_even,
      f"powers in the slope, odd d: {terms}; d = 1 has count {2*sp.zeta(0)}, a logarithm; even d = 2..8: every Z_d(-2k), k = 0..8, non-zero")
# P6
def slope(d, u):                                             # f = E - I'
    if d == 'light': return mp.mpf(11)/120 + 2*mp.fsum(n*(n*n - 1)/(mp.exp(2*n*u) - 1) for n in range(2, top(u)))
    if d % 2: 
        m = (d - 1)//2; deg = lambda n: (2*mp.fprod([n*n - k*k for k in range(m)])/mp.factorial(2*m)) if m else mp.mpf(2)
        co = sp.Poly(sp.expand(sp.Rational(2)/sp.factorial(2*m)*sp.prod([n_**2 - k**2 for k in range(m)])), n_).terms() if m else [((0,), 2)]
        E = sum(mp.mpf(sp.Rational(c).p)/sp.Rational(c).q*mp.zeta(-e - 1) for (e,), c in co)/2; ns = [mp.mpf(n) for n in range(1, top(u))]
    else:
        l = n_ - sp.Rational(d - 1, 2); P = sp.Poly(sp.expand((2*l + d - 1)*sp.prod([l + i for i in range(1, d - 1)])/sp.factorial(d - 1)), n_)
        E = sum(mp.mpf(c.p)/c.q*mp.zeta(-e - 1, mp.mpf(1)/2) for (e,), c in P.terms())/2; deg = lambda n: mp.fsum(mp.mpf(c.p)/c.q*n**e for (e,), c in P.terms()); ns = [mp.mpf(n) - mp.mpf(1)/2 for n in range(1, top(u))]
    return E + mp.fsum(deg(n)*n/(mp.exp(2*n*u) - 1) for n in ns)
ex = {}
for d in (3, 1, 2, 4, 5, 7, 'light'):
    ex[d] = [mp.log(abs(slope(d, pi**2/u)/slope(d, u)))/mp.log(u/pi) for u in (mp.mpf('.8'), mp.mpf('1.6'), mp.mpf('2.6'))]
spread = {d: max(v) - min(v) for d, v in ex.items()}
check("P6", spread[3] < 1e-30 and abs(ex[3][0] - 4) < 1e-30 and all(spread[d] > 1e-2 for d in ex if d != 3),
      "exponent at u = 0.8, 1.6, 2.6: " + "; ".join(f"{'d = %s' % d if d != 'light' else 'light'}: {', '.join(mp.nstr(q, 4) for q in v)}" for d, v in ex.items()))
# P7
E4 = lambda u: 1 + 240*mp.fsum(n**3/(mp.exp(2*n*u) - 1) for n in range(1, top(u))); E2 = lambda u: 1 - 24*mp.fsum(n/(mp.exp(2*n*u) - 1) for n in range(1, top(u)))
sig = lambda m, p: sum(q**p for q in range(1, m + 1) if m % q == 0)
Rm = lambda u: -mp.fsum(sig(m, 3)*(pi**2/(2*m*u**2) + 1/(2*m**2*u) + 1/(4*m**3*pi**2))*mp.exp(-2*m*pi**2/u) for m in range(1, 40))
Re = lambda u: mp.fsum(mp.log(1 - mp.exp(-2*m*pi**2/u)) for m in range(1, 40)); e7 = 0
for u in (mp.mpf('.4'), mp.mpf(1), mp.mpf('2.3')):
    c1 = pi**4/(360*u**3) - pi**2/(12*u) - mp.log(u/pi)/2 - z3/(4*pi**2) + mp.mpf(11)/120*u + 2*Rm(u) + Re(u)
    c2 = pi**4/(360*u**3) - pi**2/(3*u) - 2*mp.log(u/pi) - z3/(4*pi**2) + mp.mpf(401)/120*u - 3*mp.log(2*mp.sinh(u)) + 2*Rm(u) + 4*Re(u)
    e7 = max(e7, abs(I(1, u) - c1), abs(I(2, u) - c2), abs(slope('light', u) - E4(u)/120 - E2(u)/12))
check("P7", e7 < 1e-30, f"I_1, I_2 and the slope of I_1 in closed form, to {mp.nstr(e7, 2)}")
# P8
t, xx = sp.symbols('t x', positive=True); kk = sp.symbols('k', positive=True); ff = sp.exp(2*t - kk*sp.exp(t))
sec = sp.simplify(sp.diff(ff, t, 2)/ff - ((kk*sp.exp(t) - 1)*(kk*sp.exp(t) - 4)))
EE = lambda u: u**2*E4(u)/240; G8 = mp.gamma(mp.mpf(1)/4)**8
Ip = lambda u: (1 - E4(u))/240; Ipp = mp.diff(Ip, pi); e8 = max(abs(EE(pi) - G8/(5120*pi**4)), abs(Ip(pi) - (mp.mpf(1)/240 - G8/(5120*pi**6))), abs(Ipp - G8/(2560*pi**7)))
check("P8", sec == 0 and 2*mp.pi > 4 and e8 < 1e-18 and EE(pi) < min(EE(3), EE(mp.mpf('3.3'))), f"convex in ln u; minimum E(pi) = Gamma(1/4)^8/5120 pi^4 = {mp.nstr(EE(pi), 10)}; I'(pi) = {mp.nstr(Ip(pi), 10)}; errors {mp.nstr(e8, 2)}")
# P9
sr = lambda p: mp.fsum(sig(m, p)*(mp.mpf(1)/m + 1/(2*pi*m*m))*mp.exp(-2*pi*m) for m in range(1, 25)); Lam = lambda w: mp.pi**(-w/2)*mp.gamma(w/2)*mp.zeta(w)
rhs = lambda s: pi**s*(s*s - 1)*Lam(2 + s)*Lam(2 - s)/8
mp.mp.dps = 20
def mel(s): return mp.quad(lambda u: (EE(u) - u*u/240 - (pi**4/(240*u*u) if u < pi else 0))*u**(s - 1), [mp.mpf('.15'), 1, 2, pi]) + mp.quad(lambda u: (EE(u) - u*u/240)*u**(s - 1), [pi, 6, 12, 24]) + pi**4/240*pi**(s - 2)/(s - 2) - mp.mpf('.15')**(s + 2)/240/(s + 2)
e9 = max(abs(mel(s)/rhs(s) - 1) for s in (mp.mpf(3), mp.mpf('2.5'), mp.mpc(3, 2)))
mp.mp.dps = 40; eps = mp.mpf('1e-12')
poles = [abs(rhs(q + eps)) > 1e9 for q in (-2, -1, 0, 1, 2)]
check("P9", abs(sr(3) - pi/1440) < 1e-35 and e9 < 1e-12 and poles == [True, False, False, False, True], f"sum rule to {mp.nstr(abs(sr(3) - pi/1440), 2)}; Mellin by quadrature to {mp.nstr(e9, 2)}; poles at -2, -1, 0, 1, 2: {poles}")
# controls
Im = lambda u: -mp.fsum(n*n*mp.log(1 - mp.exp(-2*mp.sqrt(n*n - 1)*u)) for n in range(2, top(u)))/2
h1 = lambda u: Im(u) - pi**4/(720*u**3) - pi**2/(48*u); u1, u2 = mp.mpf('.02'), mp.mpf('.01')
lgm = (h1(u1) - h1(u2))/mp.log(2); h0 = lambda u: I(0, u) - pi**4/(720*u**3); lg0 = (h0(u1) - h0(u2))/mp.log(2)
check("C1", abs(lgm - .5) < .02 and abs(lg0) < 1e-3, f"coefficient of ln u: minimal {mp.nstr(lgm, 5)} (count -1), conformal {mp.nstr(lg0, 3)}")
check("C2", sp.zeta(-2) - 1 - 4 == -5, "the shape modes count -5: the dilation and the four translations are missing")
check("C3", abs(sr(2) - pi/1440) > 1e-6 and abs(mel(mp.mpf(3))/(rhs(mp.mpf(3))/8) - 1) > .5, f"sigma_2 misses by {mp.nstr(abs(sr(2) - pi/1440), 2)}; without s^2 - 1 the Mellin identity fails by a factor 8 at s = 3")
def R1(v):
    if v == 0: return z3/(4*pi**2)
    return mp.fsum((v**2/(2*j) + v/(2*pi*j**2) + 1/(4*pi**2*mp.mpf(j)**3))*mp.exp(-2*pi*j*v) for j in range(1, int(16/v) + 4))
e10 = max(abs(pi**4/(720*u**3) + u/240 - R1(0)/2 - mp.fsum(R1(pi*k/u) for k in range(1, int(16*u/pi) + 6)) - I(0, u)) for u in (mp.mpf('.7'), mp.mpf('1.3'), pi))
check("P10", e10 < mp.mpf(10)**-30, f"distance is mass: largest difference {mp.nstr(e10, 2)}")
us = [mp.mpf(v)/10 for v in (7, 12, 9, 15)]; pos = [mp.mpf(0)]
for v in us: pos.append(pos[-1] + v)
e11 = mp.mpf(0)
for h in range(3):
    tot = mp.mpf(0)
    for n in range(max(h + 1, 1), 60):
        mult = n*n if h == 0 else 2*(n*n - h*h)
        tot -= mp.mpf(mult)/2*mp.log(mp.det(mp.matrix(5, 5) + mp.matrix([[mp.exp(-n*abs(a_ - b_)) for b_ in pos] for a_ in pos])))
    e11 = max(e11, abs(tot - mp.fsum(I(h, v) for v in us)))
check("P11", e11 < mp.mpf(10)**-25, f"a chain of five positions shares the sum over its links, for all three fields: {mp.nstr(e11, 2)}")
print(f"\n{sum(R)}/{len(R)} checks pass"); sys.exit(0 if all(R) else 1)
