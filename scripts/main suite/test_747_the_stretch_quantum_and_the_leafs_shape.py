#!/usr/bin/env python3
"""test_747 (o50): cells 36.3, 31.6 and 31.7 (derivation §114.4, §79.1): what the stretch quantum does to the leaf's shape.

Section 87.6 left these blank because KS had no tensor ensemble of its own. Remark 34k.4 gives one: the measure integrates the leaf's
metric, whose TT part h has action (1/64 pi G)(dh)^2. On the round leaf of radius a, level n = 3, 4, ... has 2(n^2 - 4) modes, and
P1 = n, P3 = n(n^2 - 1) (section 79). F is the realizability operator, J the certificate, J = 2 pi^2 + Q (MB Theorem 5.5).

P1  the leaf's covariance: <|h_n|^2> = 16 pi G/(a^2 P1), from the two-sided problem on the concentric stack, and by inverting a chain.
P2  Q = -(1/16) P1 P3 on level 3, from J itself on left-invariant metrics, and M's first variation is -(n^2 - 1)h/2.
P3  36.3: P1 cancels, <J> - 2 pi^2 = -(pi G/a^2) Tr P3, and Tr P3 up to level N is 240 C(N + 3, 6).
P4  with G Lambda^2 = 6 pi the six factorial cancels too: <J> = 2 pi^2 [1 - (N-2)(N-1)N(N+1)(N+2)(N+3)/(Lambda a)^2].
P5  so shape gives way to corrugation near N = (Lambda a)^{1/3}: there the ripples in M are as large as M. The rms is 2 N^3/(Lambda a).
P6  the finite part of Tr P3 is -191/252, a sum of the unit cell's cumulants (test_745).
P7  as a functional of the metric, J's second variation is massless times partially massless spin 2 in three dimensions, and the
    partially massless gauge symmetry is the lift. J is 2 pi^2 along a finite lift. In four dimensions the same rule is Weyl gravity's.
P8  31.6: the obstruction has an energy, U = (a/32 pi G) <F, (P1 P3)^{-1} F>. At temperature T, <|F_n|^2> = (8 pi G/a^2) n^2 (n^2 - 1)^{3/2}
    coth(w/2T), and 16 pi G (T/a) n^2 (n^2 - 1) when hot.
P9  31.7: F sees every ripple and no lift. A wave of N quanta differs from the vacuum by 2N nats at full swing, N on average.
P10 31.7: reading F instead of h shifts the entropy by ln det(P3/sqrt2) = -14.0372 - 5 ln 2.
C1  control: a static leaf's covariance, sqrt(n^2 - 1), does not cancel, and its trace is no polynomial.
C2  control: a Gaussian wall (G Lambda^2 = 6 sqrt2 pi) leaves sqrt2 where the step leaves 1.
C3  control: on lifts Q = 0 and F = 0, so none of this happens in the shape's own sector.
"""
import numpy as np, sympy as sp, mpmath as mp
from scipy.linalg import solve_banded
from scipy.integrate import quad
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
n, N, a, G, L, T, r, k = sp.symbols('n N a G Lambda T r k', positive=True)
mult, P1_, P3_ = 2*(n**2 - 4), n, n*(n**2 - 1)
R_ = sp.Rational

# P1. S = (1/64 pi G) int r^3 dr [h'^2 + (n^2 - 1) h^2/r^2] on level n (rough eigenvalue mu = n^2 - 3, frequency^2 = mu + 2)
s = sp.symbols('s'); roots = sp.solve(s*(s + 2) - (n**2 - 1), s)
stiff = (n - 1) + (n + 1)                                              # inner r^{n-1}, outer r^{-n-1}
cov = 32*sp.pi*G/(stiff*a**2)                                          # weight exp(-stiff a^2 h^2/(64 pi G)) => <h^2> = 32 pi G/(stiff a^2)
check("P1a the two solutions are r^(n-1), r^(-n-1), and <|h_n|^2> = 16 pi G/(n a^2)", set(sp.simplify(q) for q in roots) == {n - 1, -n - 1} and sp.simplify(cov - 16*sp.pi*G/(n*a**2)) == 0)
def chain(nn, M=40001, w=7.):                                          # u = ln r, S/(1/64 pi G) = int e^{2u}[h_u^2 + (n^2-1)h^2]du ; <h h>(0,0) = 32 pi G * inverse
    u = np.linspace(-w, w, M); d = u[1] - u[0]; e = np.exp(2*(u[1:] + u[:-1])/2)/d
    diag = np.zeros(M); diag[1:] += e; diag[:-1] += e; diag += np.exp(2*u)*(nn**2 - 1)*d
    ab = np.zeros((3, M)); ab[0, 1:] = -e; ab[1] = diag; ab[2, :-1] = -e; b = np.zeros(M); b[M//2] = 1
    return solve_banded((1, 1), ab, b)[M//2]
c3, c5 = chain(3), chain(5)
check("P1b the same from inverting a chain of leaves", abs(c3*2*3 - 1) < 1e-4 and abs(c5*2*5 - 1) < 1e-4, f"2n x inverse = {2*3*c3:.6f}, {2*5*c5:.6f}")

# P2. left-invariant metrics g = sum e^{2 b_i} s_i^2 with d s_1 = 2 s_2 s_3 (unit S^3 at b = 0), TT level 3 when sum b = 0
b1, b2, t = sp.symbols('b1 b2 t', real=True); bb = [t*b1, t*b2, -t*(b1 + b2)]
A = [sp.exp(q) for q in bb]; lam = [2*A[i]/(A[(i+1) % 3]*A[(i+2) % 3]) for i in range(3)]; m = [(sum(lam) - 2*l)/2 for l in lam]
Ric = [2*m[(i+1) % 3]*m[(i+2) % 3] for i in range(3)]; Rs = sum(Ric); Me = [Rs/2 - q for q in Ric]                      # Milnor 1976; M = (R/2) g - Ric
J = 2*sp.pi**2*A[0]*A[1]*A[2]*sp.sqrt(sp.expand(Me[0]*Me[1]*Me[2]))
Jt2 = sp.simplify(sp.diff(J, t, 2).subs(t, 0)/2); h2 = 2*sp.pi**2*4*(b1**2 + b2**2 + (b1 + b2)**2)
check("P2a M = 1 and J = 2 pi^2 at the round leaf", all(sp.simplify(q.subs(t, 0) - 1) == 0 for q in Me) and sp.simplify(J.subs(t, 0) - 2*sp.pi**2) == 0)
check("P2b J's second-order term on level 3 is -(1/16) P1 P3 = -9/2", sp.simplify(Jt2/h2 + R_(9, 2)) == 0 and (P1_*P3_/16).subs(n, 3) == R_(9, 2))
check("P2c M's first variation there is -(n^2 - 1)h/2 = -4h", all(sp.simplify(sp.diff(Me[i], t).subs(t, 0) + 4*2*[b1, b2, -b1 - b2][i]) == 0 for i in range(3)))

# P3, P4
one = sp.simplify(-P1_*P3_/16*16*sp.pi*G/(P1_*a**2))
Tr = sp.factor(sp.summation(sp.expand(mult*P3_), (n, 3, N))); Pi6 = sp.prod([N + q for q in range(-2, 4)])
check("P3a P1 cancels: each mode lowers J by (pi G/a^2) P3", sp.simplify(one + sp.pi*G/a**2*P3_) == 0)
check("P3b Tr P3 up to level N is 240 C(N+3, 6)", sp.expand(Tr - Pi6/3) == 0 and all(Tr.subs(N, q) == 240*sp.binomial(q + 3, 6) for q in range(3, 12)), Tr)
dJ = sp.simplify((sp.pi*G/a**2*Tr/(2*sp.pi**2)).subs(G, 6*sp.pi/L**2)*(L*a)**2)
check("P4 with G Lambda^2 = 6 pi the coefficient is exactly 1", sp.expand(dJ - Pi6) == 0)

# P5
lead = sp.integrate(2*n**2*n**4/4*16*6*sp.pi**2/(n*2*sp.pi**2), n)/n**6                        # leading power of the sum
num = lambda X: sum(2*(q*q - 4)*(q*q - 1)**2/4*16*6*np.pi**2/(q*2*np.pi**2) for q in range(3, X + 1))/X**6
check("P5 the ripples in M reach size 1 at N^3 = Lambda a/2: <|dM|^2> = 4 N^6/(Lambda a)^2", lead == 4 and abs(num(4000) - 4) < 1e-2, f"{num(4000):.4f}")

# P6
z = lambda q: sp.zeta(q); fin = 2*(z(-5) - 5*z(-3) + 4*z(-1)); K = sp.series(sp.log((sp.exp(t) - 1)/t), t, 0, 8).removeO(); kap = lambda q: sp.nsimplify(K.coeff(t, q)*sp.factorial(q))
check("P6 the finite part, -191/252, from the unit cell's cumulants", fin == R_(-191, 252) == -2*(kap(6) - 5*kap(4) + 4*kap(2)) and sum((mult*P3_).subs(n, q) for q in (1, 2)) == 0)

# P7. TT operator of a spin-2 field of mass m on the unit S^D: -Delta + 2 + m^2; partially massless at m^2 = D - 2 (Deser-Nepomechie, Higuchi)
mu = sp.symbols('mu'); op = lambda D: sp.expand((mu + 2)*(mu + 2 + D - 2))
check("P7a J's (mu+2)(mu+3) is massless x partially massless at D = 3; at D = 4 the rule gives Weyl gravity's (mu+2)(mu+4)", op(3) == sp.expand((mu + 2)*(mu + 3)) and op(4) == sp.expand((mu + 2)*(mu + 4)) and sp.expand(op(3).subs(mu, n**2 - 3) - P1_*P3_) == 0)
def Jgraph(eps, lev):                                                   # finite lift: r = 1 + eps * zonal harmonic of level lev; J = int sqrt(det M) dV with M from the surface's own metric
    f = lambda c: 1 + eps*np.sin(lev*c)/np.sin(c)/lev; H = 1e-3
    def g(c):
        R0, R1, R2 = f(c), (f(c - 2*H) - 8*f(c - H) + 8*f(c + H) - f(c + 2*H))/(12*H), (-f(c - 2*H) + 16*f(c - H) - 30*f(c) + 16*f(c + H) - f(c + 2*H))/(12*H*H)
        W = np.hypot(R0, R1); k1 = (R0*R0 + 2*R1*R1 - R0*R2)/W**3; k2 = (R0*np.sin(c) - R1*np.cos(c))/(W*R0*np.sin(c))
        m1, m2 = k2*k2, k1*k2; return np.sqrt(m1*m2*m2)*W*(R0*np.sin(c))**2*4*np.pi
    return quad(g, 5e-3, np.pi - 5e-3, limit=200)[0], 4*np.pi*2*(5e-3)**3/3
js = [(Jgraph(e, l), e, l) for e, l in ((0., 3), (.1, 3), (.08, 4))]
check("P7b along a finite lift J stays 2 pi^2: the lift is J's own gauge symmetry", max(abs(v[0] + v[1] - 2*np.pi**2) for v, _, _ in js) < 2e-4, [f"{v[0] + v[1]:.5f}" for v, _, _ in js])

# P8. static leaf S^3(a) x R at temperature T: frequency^2 = (n^2 - 1)/a^2, <|h_n|^2> = 16 pi G coth(w/2T)/(a^3 w)
w = sp.sqrt(n**2 - 1)/a; h2T = 16*sp.pi*G/(a**3*w)*sp.coth(w/(2*T)); F2 = sp.expand(P3_**2)/2
U = a**3*w**2/(64*sp.pi*G)                                             # potential energy per |h_n|^2
check("P8a U = (a/32 pi G)<F, (P1 P3)^-1 F>", sp.simplify(U - a/(32*sp.pi*G)*F2/(P1_*P3_)) == 0)
check("P8b heat: <|F_n|^2> -> 16 pi G (T/a) n^2 (n^2 - 1), and T/2 a mode in U", sp.simplify(sp.limit(h2T*F2/T, T, sp.oo) - 16*sp.pi*G/a*n**2*(n**2 - 1)) == 0 and sp.simplify(sp.limit(U*h2T/T, T, sp.oo) - R_(1, 2)) == 0)
check("P8d the exact law at any temperature", sp.simplify(h2T*F2 - 8*sp.pi*G/a**2*n**2*(n**2 - 1)**R_(3, 2)*sp.coth(w/(2*T))) == 0)
check("P8c the mode's whole energy, w/2 + w/(e^{w/T} - 1), is twice U", abs(float((2*U*h2T - w/2 - w/(sp.exp(w/T) - 1)).subs({n: 4, a: 2, G: 3, T: R_(7, 5)}))) < 1e-12)

# P9, P10
x = sp.symbols('x', real=True); q0 = 16*sp.pi*G/(a**3*w); quanta = U*x**2/w; D = x**2/(2*q0)
check("P9a relative entropy of a wave at full swing is 2 nats a quantum, and 1 averaged over its phase", sp.simplify(D/quanta) == 2)
check("P9b it is the same read through F: F is invertible on TT, singular values n(n^2-1)/sqrt2 > 0", all((P3_**2/2).subs(n, q) > 0 for q in range(3, 50)) and sp.simplify((sp.sqrt(F2)*x)**2/(2*F2*q0) - D) == 0)
mp.mp.dps = 30
def zeta3(sv, M=30):                                                    # sum_{n>=M} by expanding (1 - n^-2)^-s, the rest directly
    head = mp.fsum(2*(q*q - 4)*mp.mpf(q*(q*q - 1))**(-sv) for q in range(3, M))
    return head + mp.fsum(mp.rf(sv, j)/mp.factorial(j)*2*(mp.zeta(3*sv + 2*j - 2, M) - 4*mp.zeta(3*sv + 2*j, M)) for j in range(0, 14))
z0 = (zeta3(mp.mpf('1e-9')) + zeta3(mp.mpf('-1e-9')))/2; ld = -mp.diff(zeta3, mp.mpf(0), h=mp.mpf('1e-8'))
check("P10 the entropy shift is ln det(P3/sqrt2) = -14.0372 - 5 ln 2, with ten modes in the count, and ln det P3 = 3 zeta(3)/2 pi^2 - 4 ln 2 - 10 ln pi", abs(z0 - 10) < 1e-8 and abs(ld - (3*mp.zeta(3)/2/mp.pi**2 - 4*mp.log(2) - 10*mp.log(mp.pi))) < 1e-7 and abs(ld + mp.mpf('14.0371968')) < 1e-6, f"count {mp.nstr(z0, 8)}, ln det P3 = {mp.nstr(ld, 10)}, shift {mp.nstr(ld - 5*mp.log(2), 8)}")

# controls
st = [float(sum((mult*P1_*P3_/sp.sqrt(n**2 - 1)).subs(n, q) for q in range(3, X + 1))) for X in range(3, 13)]
d = np.array(st);
for _ in range(7): d = np.diff(d)
d2 = np.array([float(Tr.subs(N, q)) for q in range(3, 13)])
for _ in range(7): d2 = np.diff(d2)
check("C1 control: the static leaf's covariance doesn't cancel, and its trace is no polynomial", np.abs(d).max() > 1e-4 and np.abs(d2).max() < 1e-6, f"seventh difference {np.abs(d).max():.2e} against {np.abs(d2).max():.0e}")
check("C2 control: a Gaussian wall leaves sqrt2", sp.simplify((sp.pi*G/a**2/3/(2*sp.pi**2)).subs(G, 6*sp.sqrt(2)*sp.pi/L**2)*(L*a)**2) == sp.sqrt(2))
f1 = 2*sp.pi**2*sp.exp(3*t)*sp.sqrt(sp.exp(-2*t)**3)
check("C3 control: the uniform lift leaves J alone, exactly", sp.simplify(f1 - 2*sp.pi**2) == 0)
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
