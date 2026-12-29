#!/usr/bin/env python3
"""test_751 (o54): row 55 (derivation §114.2, §62): M_end/T_end = 1/12 from the sum over n itself.

Two questions from Gemini's audit of test_745 (28 December) are settled here. (a) With (1/2) ln det and a proper-time cutoff, one scalar gives G Lambda^2 = 12 pi and an entropy (1/12)(r_h Lambda)^2, half of test_745's.
(b) The tip term is blind to the wall, while M_end/T_end = m1/(12 sqrt(m3)) needs m1/sqrt(m3) = 1, which only the step has.

P1  (a): canon also gets G by counting the modes under the step (Remark 34j.11). On that count the curvature term gives G Lambda^2 = 6 pi,
    and the cone's tip gives (1/6)(r_h Lambda)^2: the same count does both, with nothing halved.
P2  checked by counting: modes of a cone's angular ladder under a step, disc of radius R, against the smooth disc.
P3  (b): m1/sqrt(m3) = 1 for the step because the leaf's ladder obeys 1^3 + ... + N^3 = (1 + ... + N)^2 (Nicomachus). It holds at every N, so
    M_end/T_end = (1/12) (sum n)/sqrt(sum n^3) = 1/12 from the sum over n itself, with no limit taken.
P4  the same identity is sigma G^2 = 9/4: canon's (9/2) M1/M0^2 is (9/4) sum n^3/(sum n)^2.
P5  it is the unit cell again: E[U^3] = E[U]^2 for U uniform on [0, 1].
P6  and only the step does it: w = 1 is the one positive weight with sum w n^3 = (sum w n)^2 at every N (Gemini, 28 December).
C1  control: the half ln det route does give 12 pi and 1/12, as Gemini says, and S = A/4G there too.
C2  control: a smooth ladder weight, a Gaussian or 1 - x, breaks P3.
C3  control: on a leaf of another dimension the two sums are not a square and its root.
"""
import sympy as sp, numpy as np
from scipy.special import jn_zeros, jv
from scipy.optimize import brentq
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
L, s, A, R, G, a, N, n, x, r = sp.symbols('Lambda s A R G a N n x r_h', positive=True)
# number of modes under Lambda^2 from a heat trace term C s^{-k}: C Lambda^{2k}/Gamma(k+1)
count = lambda C, k: C*L**(2*k)/sp.gamma(k + 1)
g_count = sp.solve(sp.Eq(1/(16*sp.pi*G), count(1/(16*sp.pi**2)/6, 1)), G)[0]
tip = (a - 1/a)/12; ent = lambda f: sp.simplify((f + a*sp.diff(f, a)).subs(a, 1))          # (1 - beta d/dbeta) at beta = 2 pi, a = 2 pi/beta
S_count = ent(count(tip*A/(4*sp.pi), 1))
check("P1 counting modes under the step: G Lambda^2 = 6 pi and S = (1/6)(r_h Lambda)^2 = A/4G", sp.simplify(g_count*L**2) == 6*sp.pi and sp.simplify(S_count.subs(A, 4*sp.pi*r**2) - (r*L)**2/6) == 0 and sp.simplify(S_count - A/(4*g_count)) == 0)
pt = lambda C, k: sp.Rational(1, 2)*C*sp.integrate(s**(-k - 1), (s, 1/L**2, sp.oo))
g_pt = sp.solve(sp.Eq(1/(16*sp.pi*G), pt(1/(16*sp.pi**2)/6, 1)), G)[0]; S_pt = ent(pt(tip*A/(4*sp.pi), 1))
check("C1 control: half ln det with a proper-time cutoff gives 12 pi and 1/12, and A/4G as well", sp.simplify(g_pt*L**2) == 12*sp.pi and sp.simplify(S_pt.subs(A, 4*sp.pi*r**2) - (r*L)**2/12) == 0 and sp.simplify(S_pt - A/(4*g_pt)) == 0)

# P2: Dirichlet disc sector closed up at angle 2 pi/a: angular modes nu = a|m|
def heat(al, t, top):                                                   # sum over nu = al|m| and Bessel zeros j < top of exp(-t j^2)
    tot, m = 0., 0
    while al*m < top:
        nu = al*m; z = []; g = np.linspace(max(nu, 1e-6) + 1e-9, top, max(60, int(8*(top - nu)))); v = jv(nu, g); i = np.where(v[:-1]*v[1:] < 0)[0]
        z = [brentq(lambda q: jv(nu, q), g[k], g[k + 1]) for k in i]; tot += (1 if m == 0 else 2)*np.exp(-t*np.array(z)**2).sum() if len(z) else 0; m += 1
    return tot
def const(al):                                                          # subtract area and rim terms of a disc of angle 2 pi/al, radius 1; the rim's curvature gives (1/12 pi) times its angle, 1/(6 al)
    out = []
    for t in (.004, .008): out.append(heat(al, t, np.sqrt(34/t)) - (np.pi/al)/(4*np.pi*t) + (2*np.pi/al)/(8*np.sqrt(np.pi*t)) - 1/(6*al))
    return 2**.5/(2**.5 - 1)*out[0] - out[1]/(2**.5 - 1)                 # remove the sqrt(t) correction
v = {al: const(al) for al in (1., 2., 3.)}
check("P2 counting modes on cones: what is left at the tip is (1/12)(a - 1/a)", all(abs(v[al] - (al - 1/al)/12) < 4e-3 for al in v), {al: (round(v[al], 4), round((al - 1/al)/12, 4)) for al in v})

S1, S3 = sp.summation(n, (n, 1, N)), sp.summation(n**3, (n, 1, N))
check("P3a the leaf's two sums: sum n^3 = (sum n)^2 at every N", sp.expand(S3 - S1**2) == 0)
# rungs of the zero-point energy (1/2) sum n^2 sqrt(n^2 - 1)/a: (1/2a) sum n^3 and -(1/4a) sum n; int R dV = 12 pi^2 a; the ceiling fixes (Lambda a)^4/4 = sum n^3
c = S1/(4*a)/(12*sp.pi**2*a); Gd = 1/(16*sp.pi*c); La2 = 2*sp.sqrt(S3); rat = sp.pi/(2*Gd*La2/a**2)
check("P3b M_end/T_end = (1/12)(sum n)/sqrt(sum n^3) = 1/12 for N = 1, 2, 3, 10, 1000", all(sp.simplify(rat.subs(N, k)) == sp.Rational(1, 12) for k in (1, 2, 3, 10, 1000)))
m = lambda k, w: sp.integrate(x**k*w, (x, 0, 1)); M = lambda p, w: 2*m(2*p + 1, w)
check("P4 sigma G^2 = (9/2) M1/M0^2 = (9/4) sum n^3/(sum n)^2 = 9/4", sp.Rational(9, 2)*M(1, 1)/M(0, 1)**2 == sp.Rational(9, 4) and sp.simplify(sp.Rational(9, 4)*S3/S1**2) == sp.Rational(9, 4))
check("P5 the unit cell: E[U^3] = 1/4 = E[U]^2", m(3, 1) == m(1, 1)**2 == sp.Rational(1, 4))
w, Tn = sp.symbols('w T_n', positive=True)
step = sp.solve(sp.Eq((Tn**2 + w*n**3), (Tn + w*n)**2).subs(Tn, n*(n - 1)/2), w)
check("P6 the step is the only positive weight: given 1, ..., 1 up to n - 1, the next is 1", step == [1] and sp.solve(sp.Eq(w, w**2), w) == [1])
gau = sp.integrate(x*sp.exp(-x**2), (x, 0, sp.oo))/sp.sqrt(sp.integrate(x**3*sp.exp(-x**2), (x, 0, sp.oo)))
check("C2 control: other walls miss it", sp.simplify(gau) == 1/sp.sqrt(2) and sp.simplify(m(1, 1 - x)/sp.sqrt(m(3, 1 - x))) != 1, (gau, sp.simplify(m(1, 1 - x)/sp.sqrt(m(3, 1 - x)))))
bad = [sp.expand(sp.summation(n**(d), (n, 1, N)) - sp.summation(n**(d - 2), (n, 1, N))**2) for d in (4, 5)]
check("C3 control: in four and five dimensions the pair fails", all(b != 0 for b in bad))
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
