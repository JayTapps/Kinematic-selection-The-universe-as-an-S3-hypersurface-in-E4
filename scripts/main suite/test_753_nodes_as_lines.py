#!/usr/bin/env python3
"""test_753 (o56): cells 5.9, 20.9 and 15.9 (derivation §114.9): nodes, the measure and the tension in twistor space.

A point x of E^4 is the line L_x = {(x pi, pi)} in CP^3, with x a quaternion written as a 2 x 2 matrix, det x = |x|^2.

P1  5.9: two nodes' distance is an incidence determinant, det(Z1, Z2, W1, W2) = |x - y|^2 <pi1 pi2><rho1 rho2>. Nodes collide when their lines meet.
P2  the leaf |x| = 1 is a symplectic form Om = d om1 ^ d om2 - d pi1 ^ d pi2 on C^4: a node is on the leaf when its line is null for Om.
P3  so six points of E^4 lie on one round leaf exactly when a 6 x 6 determinant vanishes.
P4  the ground state of five spinless fermions on the leaf (its filled shell n = 1, 2) vanishes exactly when the five nodes share a 2-sphere,
    which is their five lines being null for a second form as well.
P5  20.9: reflected in the leaf, the measure's covariance is 1/det(1 - X Y*), X and Y in the unit ball of 2 x 2 matrices.
P6  its powers det^(-lam) are positive only for lam = 0 and lam >= 1 (Wallach): the coefficient lam(lam - 1)/2 is the first to fail.
P7  the measure sits at lam = 1, and among these conformal powers there alone each harmonic has one exponential along the advance: the Markov
    property (row 167). A free field with a mass is Markov as well, and is not one of these powers.
P8  15.9, in E^4: a stress looks the same to every complex structure of the fibre only if it is a tension, T proportional to delta. The fibre
    average of |(T - J^T T J)/2|^2 is (2/3)|T traceless|^2, which is (rho + p)^2/2 for a fluid. (On the leaf alone the test passes every pressure:
    Gemini, 28 December.)
P9  the soap law Dp = sigma H is Dp = 6 sigma <tau>, tau the Levi trace of the leaf's twistor lift, averaged over the fibre.
C1  control: Gram matrices at lam = 1/2 have negative eigenvalues, at 1, 1.5 and 2 none.   C2  control: at lam = 2 the measure is not Markov.
C3  control: five generic nodes on the leaf share no 2-sphere.   C4  control: radiation and dust fail P8 in E^4 and pass it on the leaf.
"""
import numpy as np, sympy as sp
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
rng = np.random.default_rng(21); q = lambda v: np.array([[v[0] + 1j*v[3], 1j*v[1] + v[2]], [1j*v[1] - v[2], v[0] - 1j*v[3]]]); cv = lambda: rng.normal(size=2) + 1j*rng.normal(size=2)
unit = lambda v: v/np.linalg.norm(v); tw = lambda x, p: np.r_[q(x)@p, p]; w2 = lambda a, b: a[0]*b[1] - a[1]*b[0]; ok1 = ok2 = True
for _ in range(20):
    x, y, p1, p2, r1, r2 = rng.normal(size=4), rng.normal(size=4), cv(), cv(), cv(), cv()
    d = np.linalg.det(np.array([tw(x, p1), tw(x, p2), tw(y, r1), tw(y, r2)])); ok1 &= abs(d - ((x - y)@(x - y))*w2(p1, p2)*w2(r1, r2)) < 1e-9*max(1, abs(d))
    Om = lambda Z, W: w2(Z[:2], W[:2]) - w2(Z[2:], W[2:]); ok2 &= abs(Om(tw(x, p1), tw(x, p2)) - (x@x - 1)*w2(p1, p2)) < 1e-10 and abs(Om(tw(unit(x), p1), tw(unit(x), p2))) < 1e-12
J = np.zeros((4, 4)); J[0, 1], J[1, 0], J[2, 3], J[3, 2] = 1, -1, -1, 1
check("P1 the determinant of two nodes' lines is |x - y|^2", ok1)
check("P2 Om(L_x) = |x|^2 - 1, and Om is nondegenerate", ok2 and abs(np.linalg.det(J)) == 1)
P6 = lambda x: np.r_[1, x, x@x]; c, R = rng.normal(size=4), 1.7; on = [c + R*unit(rng.normal(size=4)) for _ in range(6)]; off = on[:5] + [c + 1.1*R*unit(rng.normal(size=4))]
check("P3 six points on one leaf: determinant zero; one moved off: not", abs(np.linalg.det([P6(x) for x in on])) < 1e-10 and abs(np.linalg.det([P6(x) for x in off])) > 1e-4)
def on_sphere(): m = unit(rng.normal(size=4)); h = .3; B = np.linalg.svd(m[None])[2][1:]; return [h*m + np.sqrt(1 - h*h)*(unit(rng.normal(size=3))@B) for _ in range(5)]
sl = lambda X: np.linalg.det([np.r_[1, x] for x in X]); gen = [[unit(rng.normal(size=4)) for _ in range(5)] for _ in range(50)]
check("P4 five fermions' ground state vanishes when the nodes share a 2-sphere", all(abs(sl(on_sphere())) < 1e-12 for _ in range(20)) and all(abs(np.linalg.matrix_rank([P6(x) for x in on_sphere()], tol=1e-9) - 4) == 0 for _ in range(5)))
check("C3 control: generic nodes: it does not", min(abs(sl(X)) for X in gen) > 1e-5 and np.linalg.matrix_rank([P6(x) for x in gen[0]]) == 5)

ball = lambda n, m=.9: [unit(rng.normal(size=4))*m*rng.random()**.25 for _ in range(n)]; ok = True
for _ in range(20):
    x, y = ball(2); D = np.linalg.det(np.eye(2) - q(x)@q(y).conj().T); yr = y/(y@y); ok &= abs(D - (1 - 2*x@y + (x@x)*(y@y))) < 1e-12 and abs(1/((x - yr)@(x - yr))/(y@y) - 1/D.real) < 1e-9
check("P5 the reflected covariance is 1/det(1 - X Y*)", ok)
lam, r, cc = sp.symbols('lambda r c'); ser = sp.series((1 - 2*r*cc + r**2)**(-lam), r, 0, 5).removeO(); U = lambda n: sp.chebyshevu(n, cc)
def coeff(n, m): f = sp.expand(ser.coeff(r, n)); return sp.factor(sp.integrate(sp.expand(f*U(m)*sp.Rational(2)/sp.pi)*sp.sqrt(1 - cc**2), (cc, -1, 1)))
c20, c31, c22, c40 = coeff(2, 0), coeff(3, 1), coeff(2, 2), coeff(4, 0)
check("P6 first coefficient to fail: lam(lam - 1)/2, negative just for 0 < lam < 1", sp.simplify(c20 - lam*(lam - 1)/2) == 0 and sp.simplify(c22 - lam*(lam + 1)/2) == 0, (c20, c31, c40))
check("P7 at lam = 1 every extra exponential is zero, r^l alone for harmonic l", all(sp.simplify(v.subs(lam, 1)) == 0 for v in (c20, c31, c40)) and sp.solve(sp.Eq(c20, 0), lam) == [0, 1])
pts = ball(60, .95); Gm = lambda s: np.array([[np.linalg.det(np.eye(2) - q(a)@q(b).conj().T).real**(-s) for b in pts] for a in pts]); mn = {s: np.linalg.eigvalsh(Gm(s)/np.sqrt(np.outer(np.diag(Gm(s)), np.diag(Gm(s))))).min() for s in (.5, 1, 1.5, 2)}
check("C1 control: lam = 1/2 is not positive, 1, 3/2 and 2 are", mn[.5] < -1e-3 and all(mn[s] > -1e-9 for s in (1, 1.5, 2)), {s: f"{v:.1e}" for s, v in mn.items()})
k0 = lambda s, u: float(sum((coeff(n, 0).subs(lam, s))*sp.exp(-n*u) for n in (0, 2, 4))); mk = lambda s: abs(k0(s, .5)*k0(s, .7) - k0(s, 1.2)*k0(s, 0))
check("C2 control: one harmonic's correlation multiplies along the advance at lam = 1 and not at 2", mk(1) < 1e-12 and mk(2) > .1)

T = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f't{min(i, j)}{max(i, j)}')); th, ph = sp.symbols('theta phi'); V = sp.Matrix([sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph), sp.cos(th)]); mean = lambda f: sp.simplify(sp.integrate(sp.integrate(sp.expand(f)*sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2*sp.pi))/(4*sp.pi))
J4 = sum((V[i]*sp.Matrix(np.array(L_).astype(int)) for i, L_ in enumerate((np.kron(np.array([[1, 0], [0, 1]]), np.array([[0, -1], [1, 0]])), np.array([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]), np.array([[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]])))), sp.zeros(4))
S4 = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f's{min(i, j)}{max(i, j)}')); dif = (S4 - J4.T*S4*J4)/2; S0 = S4 - S4.trace()/4*sp.eye(4)
av = mean(sp.expand(sum(sp.expand(v)**2 for v in dif)))
check("P8 fibre average (2/3)|T traceless|^2 in E^4: zero only for a tension", (J4*J4).applyfunc(sp.simplify) == -sp.eye(4) and sp.expand(av - sp.Rational(2, 3)*sum(v**2 for v in S0)) == 0)
rho, pr = sp.symbols('rho p'); fl = lambda P: sp.factor(sp.Rational(2, 3)*sum(v**2 for v in (sp.diag(-rho, P, P, P) - (3*P - rho)/4*sp.eye(4))))
sees = sp.expand((V.T*T*V)[0]); var3 = sp.simplify(mean(sees**2) - mean(sees)**2); gam = {T[i, j]: (pr if i == j else 0) for i in range(3) for j in range(i, 3)}
check("C4 control: (rho + p)^2/2, so radiation and dust fail in E^4; on the leaf every pressure passes", sp.expand(fl(pr) - (rho + pr)**2/2) == 0 and fl(-rho) == 0 and fl(rho/3) != 0 and fl(sp.Integer(0)) != 0 and sp.simplify(var3.subs(gam)) == 0)
k = sp.symbols('k1:4'); K = sp.diag(*k); T1 = sum(k)*sp.eye(3) - K
check("P9 the fibre mean of tau = V.T1(K).V/4 is H/6, so Dp = sigma H = 6 sigma <tau>", sp.simplify(mean(sp.expand((V.T*T1*V)[0]/4)) - sum(k)/6) == 0)
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
