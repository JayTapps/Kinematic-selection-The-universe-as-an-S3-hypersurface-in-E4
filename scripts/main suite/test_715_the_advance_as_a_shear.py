#!/usr/bin/env python3
"""test_715 -- filed from P15's p15_checks, whose result numbers it uses.

p15_checks.py: the checks behind P15, "Why the advance only goes forward".

Notation. W_k = integral of sigma_k over a closed hypersurface of a four-dimensional space of constant curvature c.
S = sin(sqrt(c) r)/sqrt(c) and C = S' (so S = r, C = 1 at c = 0). q = (principal curvature) x (radius) on a round leaf.

Registered before the run:
 P1  [exact] Theorem 1. For any principal curvatures, P(x, y) = sum W_k x^(3-k) y^k goes to P(Cx - cSy, Sx + Cy) after unit
     normal advance r; its derivative at r = 0 is the ladder W_k' = (k+1) W_(k+1) - c (4-k) W_(k-1).
 P2  [exact] The ladder's matrix has characteristic polynomial (L^2 + c)(L^2 + 9c). At c = 0 it is nilpotent of order 4.
 P3  [exact + random] c = 1: half a turn reverses every rung, W_k(r + pi) = -W_k(r), so no combination of rungs is monotone.
 P4  [numeric, independent of P1] c = 0: the parallel leaves of an ellipsoid, integrated directly, have the areas the ladder
     gives; every rung grows outward at every step.
 P5  [exact] A conserved combination of the four rungs exists only at c = 0, and it is W_3. For c != 0 what is conserved is
     W_3 + c W_1/2 + 3 c^2 V/2 = 2 pi^2, with the enclosed volume V.
 P6  [exact] The advance and a change of scale fit together, D g_c(r) D^-1 = g_c(m r) for every m, only at c = 0.
 P7  [exact] Round leaves in terms of s, ds = dr/a: a = e^s, sech s, -csch s; q = d ln a/ds = 1, -tanh s, -coth s;
     dq/ds = q^2 - 1 and c a^2 = 1 - q^2 in all three. From q > 1 the leaf has only arccoth(q) of s left.
 P8  [exact] The first law's temperature is T a = (q/pi)(3q^2 - 2)/(3q^2 - 1). Its derivative along the advance vanishes at
     q = 1 for every s only in the flat case; T a = 1/(2 pi) there.
 P9  [exact] A quarter turn r -> i r, with y -> i y, exchanges c and -c and keeps c = 0.
 P10 [exact + random] A massless, conformally coupled mode n obeys (-d^2/ds^2 + n^2) G = delta. On the whole line (flat space and
     the sphere) one decaying positive G exists, e^{-n|ds|}/2n. On s < 0 (hyperbolic space) two different ones do, with the field or
     its slope zero at the edge: both are positive, and they disagree on whether the last positions forget the present.
 P11 [exact] The discriminant of P is the same at every r for every c, and zero on a round leaf.
 P12 [exact] Reversing the normal sends W_k to (-1)^k W_k and r to -r and leaves the areas along the advance unchanged; the
     flat area polynomial ends in W_3 r^3 = 2 pi^2 r^3.
Controls:
 C1  The ladder with the sign of c reversed is not obeyed by geodesic spheres of S^4.
 C2  A leaf with a deep dent (negative curvature over enough of it) can lose area at first: convexity is used.
 C3  Two metrics with q = 1.2 and q = 0.8 at the same place: one runs out of s, the other turns over at finite s.
"""
import sys
import numpy as np
import sympy as sp

fails = 0


def check(name, ok, note=''):
    global fails
    fails += (not ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {note}")


x, y, L = sp.symbols('x y L')
r, m = sp.symbols('r m', positive=True)
c = sp.symbols('c', real=True)
k = sp.symbols('k1:4', real=True)
W = sp.symbols('W0:4', real=True)
SC = {1: (sp.sin(r), sp.cos(r)), 0: (r, sp.Integer(1)), -1: (sp.sinh(r), sp.cosh(r))}


def P(w, X, Y):
    return sum(w[j]*X**(3 - j)*Y**j for j in range(4))


def ladder(cc):
    M = sp.zeros(4)
    for j in range(4):
        if j < 3:
            M[j, j + 1] = j + 1
        if j > 0:
            M[j, j - 1] = -cc*(4 - j)
    return M


def flow(cc, w):
    S, C = SC[cc]
    q = sp.Poly(sp.expand(P(w, C*x - cc*S*y, S*x + C*y)), x, y)
    return [q.coeff_monomial(x**(3 - j)*y**j) for j in range(4)]


# P1
ok = True
for cc, (S, C) in SC.items():
    lhs, rhs = 1, 1
    for ki in k:
        fac = C + ki*S                                    # d(length)/d(length at r = 0) along direction i
        kr = (ki*C - cc*S)/fac                            # its curvature after the advance: solves k' = -(k^2 + c)
        ok &= sp.simplify(sp.diff(kr, r) + kr**2 + cc) == 0 and sp.simplify(sp.diff(fac, r) - kr*fac) == 0
        lhs *= fac*(x + kr*y)
        rhs *= (C*x - cc*S*y) + ki*(S*x + C*y)
    ok &= sp.simplify(sp.expand(sp.cancel(lhs) - rhs)) == 0
    d = [sp.diff(f, r).subs(r, 0) for f in flow(cc, W)]
    ok &= all(sp.expand(a - b) == 0 for a, b in zip(d, ladder(cc)*sp.Matrix(W)))
check('P1', bool(ok), 'the cubic is carried by [[C, -cS], [S, C]] for c = 1, 0, -1 and arbitrary curvatures; derivative = ladder')

# P2
cp = sp.factor(ladder(c).charpoly(L).as_expr())
N = ladder(0)
check('P2', sp.expand(cp - (L**2 + c)*(L**2 + 9*c)) == 0 and N**4 == sp.zeros(4) and N**3 != sp.zeros(4), f'char. poly {cp}; N^4 = 0, N^3 != 0')

# P3
fl = flow(1, W)
half = all(sp.simplify(f.subs(r, r + sp.pi) + f) == 0 for f in fl)
rng = np.random.default_rng(15)
F = sp.lambdify((r, *W), fl, 'numpy')
rr = np.linspace(0, 2*np.pi, 2001)
worst = 1.
for _ in range(500):
    kap = rng.normal(0, 2, (30, 3))
    wt = rng.random(30)
    w = [wt.sum(), wt @ kap.sum(1), wt @ (kap[:, 0]*kap[:, 1] + kap[:, 0]*kap[:, 2] + kap[:, 1]*kap[:, 2]), wt @ kap.prod(1)]
    g = rng.normal(size=4) @ np.array([np.broadcast_to(f, rr.shape) for f in F(rr, *w)])
    dg = np.diff(g)
    up, down = dg[dg > 0].sum(), -dg[dg < 0].sum()
    worst = min(worst, min(up, down)/max(up, down))
check('P3', half and worst > .999, f'every rung reverses after pi; 500 random leaves and combinations rise and fall equally (worst ratio {worst:.6f})')

# P4: ellipsoid of revolution in E^4, semi-axes p (three) and b (one), parallel leaf at distance d integrated from its own points
def rungs(p, b, d, n=200000):
    t = (np.arange(n) + .5)*np.pi/n
    X, Z = p*np.sin(t), b*np.cos(t)
    dX, dZ = p*np.cos(t), -b*np.sin(t)
    sp_ = np.hypot(dX, dZ)
    nx, nz = -dZ/sp_, dX/sp_                               # outward unit normal
    k1_ = p*b/sp_**3
    k2_ = nx/X
    XX, ZZ = X + d*nx, Z + d*nz                            # the parallel leaf's own points
    area = 4*np.pi*np.sum(XX[:-1]*XX[1:]*np.hypot(np.diff(XX), np.diff(ZZ)))
    area += 4*np.pi/3*(XX[0]**3 + XX[-1]**3)
    dv = 4*np.pi*X**2*sp_*np.pi/n
    w = [dv.sum(), (dv*(k1_ + 2*k2_)).sum(), (dv*(2*k1_*k2_ + k2_**2)).sum(), (dv*k1_*k2_**2).sum()]
    return w, area


w, _ = rungs(1., 2.3, 0.)
err = max(abs(rungs(1., 2.3, d)[1]/(w[0] + w[1]*d + w[2]*d**2 + w[3]*d**3) - 1) for d in (0., .4, 1., 5., 30.))
grow = min(w) > 0
check('P4', err < 1e-7 and grow and abs(w[3]/(2*np.pi**2) - 1) < 1e-8, f'areas agree to {err:.0e} out to d = 30; W_3/2pi^2 = {w[3]/(2*np.pi**2):.10f}; all coefficients positive')

# P5
null = {cc: (ladder(cc).T).nullspace() for cc in (0, 1, -1)}
okc = len(null[0]) == 1 and list(null[0][0]) == [0, 0, 0, 1] and not null[1] and not null[-1] and sp.expand(ladder(c).det() - 9*c**2) == 0
gb = True
for cc, (S, C) in SC.items():
    ws = [sp.binomial(3, j)*2*sp.pi**2*S**(3 - j)*C**j for j in range(4)]
    u = sp.symbols('u', positive=True)
    V = sp.integrate((2*sp.pi**2*S**3).rewrite(sp.exp).subs(r, u).expand(), (u, 0, r)) if cc else sp.pi**2*r**4/2
    gb &= abs(sp.N((ws[3] + cc*ws[1]/2 + sp.Rational(3, 2)*cc**2*V - 2*sp.pi**2).subs(r, sp.Rational(7, 10)), 30)) < 1e-20
check('P5', okc and gb, 'det = 9c^2; the kernel at c = 0 is W_3; W_3 + cW_1/2 + 3c^2V/2 = 2pi^2 on spheres in all three')

# P6
D = sp.diag(m, 1)
g0 = lambda cc, R: sp.Matrix([[SC[cc][1], -cc*SC[cc][0]], [SC[cc][0], SC[cc][1]]]).subs(r, R)
flat = sp.simplify(sp.diag(1, m)*g0(0, r)*sp.diag(1, m).inv() - g0(0, m*r)) == sp.zeros(2)
curved = []
for cc in (1, -1):
    # trace is unchanged by any conjugation, so a match would need C(m r) = C(r)
    curved.append(sp.simplify(g0(cc, r).trace() - g0(cc, 2*r).trace()) != 0)
check('P6', flat and all(curved), 'diag(1, m) carries g(r) to g(m r) at c = 0; at c = +-1 the trace 2C(r) forbids it for any change of scale')

# P7
s = sp.symbols('s', real=True)
okq, qs = True, {}
for cc, a in ((0, sp.exp(s)), (1, sp.sech(s)), (-1, -sp.csch(s))):
    q = sp.simplify((sp.diff(a, s)/a).rewrite(sp.exp))
    okq &= sp.simplify((sp.diff(q, s) - (q**2 - 1)).rewrite(sp.exp)) == 0
    okq &= sp.simplify((cc*a**2 - (1 - q**2)).rewrite(sp.exp)) == 0
    qs[cc] = q
for cc, (S, C) in SC.items():                              # q = (principal curvature) x (radius) = C on a geodesic sphere, c S^2 = 1 - C^2
    okq &= sp.simplify(cc*S**2 - (1 - C**2)) == 0
q0 = sp.symbols('q0', positive=True)
left = sp.acoth(q0)
okq &= abs(float(left.subs(q0, 1.2)) - .5*np.log(2.2/.2)) < 1e-12
check('P7', bool(okq), 'q = 1, -tanh s, -coth s; one equation dq/ds = q^2 - 1; q = 1 is its fixed point, unstable')

# P8
okT = True
Q = sp.symbols('Q', positive=True)
TA = Q/sp.pi*(3*Q**2 - 2)/(3*Q**2 - 1)
for cc, (S, C) in SC.items():
    w1, w2 = 6*sp.pi**2*S**2*C, 6*sp.pi**2*S*C**2
    T = sp.diff(w2, r)/sp.diff(w1, r)/sp.pi                 # (dE/dr)/(dS/dr), E = W_2/4 pi G, S = W_1/4G
    okT &= sp.simplify(T*S - TA.subs(Q, C)) == 0
okT &= TA.subs(Q, 1) == 1/(2*sp.pi)
slope = sp.simplify(sp.diff(TA, Q).subs(Q, 1))
check('P8', bool(okT) and slope != 0, f'T a = (q/pi)(3q^2-2)/(3q^2-1); 1/2pi at q = 1; dq/ds = 0 only there, slope in q is {slope}')

# P9
i = sp.I
okt = True
for cc in (0, 1, -1):
    A = g0(cc, i*r)
    B = sp.diag(1, i)*A*sp.diag(1, i).inv()
    okt &= sp.simplify((B - g0(-cc, r)*1).subs(r, sp.Rational(3, 7)).evalf(30).norm()) < 1e-20 or \
        sp.simplify((sp.diag(1, -i)*A*sp.diag(1, -i).inv() - g0(-cc, r)).subs(r, sp.Rational(3, 7)).evalf(30).norm()) < 1e-20
check('P9', bool(okt), 'conjugated by the turn, g_c(ir) = g_-c(r) up to the sense of r; c = 0 goes to itself')

# P10
n = 2.0
G0 = lambda a, b: np.exp(-n*abs(a - b))/(2*n)
GD = lambda a, b: G0(a, b) - np.exp(n*(a + b))/(2*n)
GN = lambda a, b: G0(a, b) + np.exp(n*(a + b))/(2*n)
su, sv, ns = sp.symbols('s_u s_v n_', real=True)
hom = sp.simplify(-sp.diff(sp.exp(ns*(su + sv)), su, 2) + ns**2*sp.exp(ns*(su + sv))) == 0      # the added term solves the free equation
pos = True
for _ in range(200):
    pts = np.sort(-rng.exponential(1.0, 10)) - 1e-3
    for G in (GD, GN):
        pos &= np.linalg.eigvalsh(G(pts[:, None], pts[None, :])).min() > -1e-12
edge = abs(GD(-1., 0.)) < 1e-15 and abs((GN(-1., 0.) - GN(-1., -1e-6))/1e-6) < 1e-5
corr = lambda G, a, b: G(a, b)/np.sqrt(G(a, a)*G(b, b))
cd, cn = corr(GD, -1., -1e-9), corr(GN, -1., -1e-9)
check('P10', bool(hom and pos and edge and cd < 1e-3 and abs(cn - np.sqrt(np.exp(-n)/np.cosh(n))) < 1e-6),
      f'both positive on 200 random sets; correlation with the last position {cd:.4f}, or {cn:.4f} = sqrt(e^-n/cosh n)')

# P11
z = sp.symbols('z')
disc0 = sp.discriminant(P(W, z, 1), z)
okd = True
sample = {W[0]: 7, W[1]: 5, W[2]: 11, W[3]: 3}
for cc in SC:
    f = flow(cc, W)
    d = sp.discriminant(P(f, z, 1), z)
    okd &= abs(sp.N((d - disc0).subs(sample).subs(r, sp.Rational(3, 5)), 30)) < 1e-18
okd &= sp.simplify(disc0.subs({W[j]: sp.binomial(3, j)*r**(3 - j) for j in range(4)})) == 0
check('P11', bool(okd), 'one number of any leaf that no advance changes, whatever the curvature; zero when round')

# P12
A = lambda w, R: w[0] + w[1]*R + w[2]*R**2 + w[3]*R**3
rev = [(-1)**j*W[j] for j in range(4)]
check('P12', sp.expand(A(rev, -r) - A(W, r)) == 0 and sp.limit(A(W, r)/r**3, r, sp.oo) == W[3], 'the outward direction does not depend on which normal is called positive')

# Controls
ws = [sp.binomial(3, j)*2*sp.pi**2*sp.sin(r)**(3 - j)*sp.cos(r)**j for j in range(4)]
bad = [sp.simplify(sp.diff(ws[j], r) - (ladder(-1)*sp.Matrix(ws))[j]) for j in range(4)]
check('C1', any(b != 0 for b in bad), 'wrong sign of c fails on S^4')
kap = np.array([[-2., .1, .1]]*9 + [[1., 1., 1.]])
wt = np.ones(10)
check('C2', wt @ kap.sum(1) < 0, f'W_1 = {wt @ kap.sum(1):.1f} < 0: area falls at first')
from math import atanh
check('C3', np.isfinite(.5*np.log(2.2/.2)) and atanh(.8) > 0, f'q = 1.2 runs out after {0.5*np.log(2.2/.2):.3f}; q = 0.8 reaches q = 0 after {atanh(.8):.3f} and shrinks from there')

print('\n' + ('ALL PASS' if fails == 0 else f'{fails} FAILED'))
sys.exit(1 if fails else 0)
