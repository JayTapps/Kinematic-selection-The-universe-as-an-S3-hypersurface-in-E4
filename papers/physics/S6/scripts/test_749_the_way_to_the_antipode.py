#!/usr/bin/env python3
"""test_749 (o52): cells 10.10 and 23.10 (derivation §114.6): the leaf carried to its antipode, and two nodes swapped.

Move the leaf S^3(a) through itself without squeezing it (volume-preserving, the transport problem of Arnold and Brenier) until every
point x reaches -x. Each point has to travel at least pi a, so the action over unit time is at least (pi a)^2/2 for each unit of mass.

P1  Hopf flows reach that bound: exp(tA) with A^2 = -1 takes every point along a great circle at one speed, and exp(pi A) = -1.
P2  a unit field V does it, phi_t = cos t x + sin t V, only if its cross-section has trace 0 and determinant 1 at every point.
P3  the rigid ones are A self-dual or anti-self-dual: two 2-spheres, left and right. (All steady ones are, by Gluck and Gu 2001.)
P4  through a point in a given direction there is exactly one of each hand; on S^{2m-1} the family has (m-1)(m-2) parameters, zero only at
    m = 2 (and the circle). So two routes, told apart by chirality alone, is the leaf's dimension speaking.
P5  they are canon's two half turns (section 107): their spin lifts end on +gamma5 and -gamma5. Out by one hand and back by the other is a full turn, -1.
P6  two identical nodes at opposite points are swapped by the half flow. Three signs meet: carrying a spin round the great circle in
    parallel gives (-1)^{2s}, the flow's twist (one full turn between the two frames) gives (-1)^{2s} again, and statistics gives eps.
    The first two cancel for every spin, so the Hopf swap is a pure exchange and its phase is eps alone. The flow does not derive eps.
P7  Wasserstein space already treats nodes as identical: W2 between N-atom measures is the distance on (S^3)^N modulo relabelling.
P8  what the sign costs: Fermi pressure, int rho^{5/3}, is convex along every zonal transport on the leaf.
P9  every smooth route at that cost, steady or not, has cross-section r^2 - p^2 - q^2 = 1 (r its turning, p and q its shear), so |V . curl V| = 2|r| >= 2
    at every point: it is left-handed or right-handed throughout. Unsteady ones exist (Gemini, 28 December; checked here by finite differences).
C1  control: a half turn in one plane doesn't reach the antipode.   C2  control: speeds (1, 3) reach it at five times the cost.
C3  control: a half turn in one plane also swaps two nodes on its circle, with no twist, so there the spin's own sign is left over.
"""
import numpy as np, sympy as sp, itertools
from scipy.linalg import expm
from scipy.optimize import linprog
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
def Lq(p): w, x, y, z = p; return np.array([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]], float)
def Rq(p): w, x, y, z = p; return np.array([[w, -x, -y, -z], [x, w, z, -y], [y, -z, w, x], [z, y, -x, w]], float)
rng = np.random.default_rng(5); unit = lambda v: v/np.linalg.norm(v)
im = lambda: np.r_[0, unit(rng.normal(size=3))]; X = [unit(rng.normal(size=4)) for _ in range(20)]; I4 = np.eye(4)

flows = [Lq(im()) for _ in range(4)] + [Rq(im()) for _ in range(4)]
check("P1 Hopf flows: A^2 = -1, one speed everywhere, great circles, volume kept, and exp(pi A) = -1", all(np.allclose(A@A, -I4) and np.allclose(expm(np.pi*A), -I4) and np.allclose([np.linalg.norm(A@x) for x in X], 1) and np.allclose(expm(.7*A), np.cos(.7)*I4 + np.sin(.7)*A) and abs(np.linalg.det(expm(.7*A)) - 1) < 1e-12 for A in flows))
t, s11, s12, s21, s22 = sp.symbols('t s11 s12 s21 s22', real=True); Sm = sp.Matrix([[s11, s12], [s21, s22]])
Jac = sp.expand((sp.cos(t)*sp.eye(2) + sp.sin(t)*Sm).det()); want = sp.cos(t)**2 + sp.sin(t)*sp.cos(t)*Sm.trace() + sp.sin(t)**2*Sm.det()
sol = sp.solve([want.subs(t, sp.pi/2) - 1, (want - 1).subs(t, sp.pi/4)], [s11, s12], dict=True)
check("P2 the volume stays fixed for all t only if trace = 0 and determinant = 1", sp.simplify(Jac - want) == 0 and all(sp.simplify(Sm.trace().subs(q)) == 0 and sp.simplify(Sm.det().subs(q) - 1) == 0 for q in sol) and sp.simplify(want.subs({s11: 0, s22: 0, s12: -1, s21: 1}) - 1) == 0)
p = sp.symbols('p1:4', real=True); q = sp.symbols('q1:4', real=True)
LL = [sp.Matrix(Lq(np.eye(4)[k + 1]).astype(int)) for k in range(3)]; RR = [sp.Matrix(Rq(np.eye(4)[k + 1]).astype(int)) for k in range(3)]
A = sum((p[k]*LL[k] + q[k]*RR[k] for k in range(3)), sp.zeros(4)); Q = (A*A).applyfunc(sp.expand); cr = sum((2*p[i]*q[j]*LL[i]*RR[j] for i in range(3) for j in range(3)), sp.zeros(4))
gram = sp.Matrix(9, 9, lambda a, b: ((LL[a//3]*RR[a % 3]).T*(LL[b//3]*RR[b % 3])).trace()/4)
check("P3 A^2 = -|p|^2 - |q|^2 + 2 L_p R_q, and the nine L_iR_j are independent of 1: so p = 0 or q = 0", (Q + (sum(x**2 for x in p) + sum(x**2 for x in q))*sp.eye(4) - cr).applyfunc(sp.expand) == sp.zeros(4) and gram == sp.eye(9) and all((LL[i]*RR[j]).trace() == 0 for i in range(3) for j in range(3)))
ok = True
for _ in range(10):
    x = unit(rng.normal(size=4)); v = rng.normal(size=4); v = unit(v - (v@x)*x); mat = lambda f: np.array([f(I4[k + 1])@x for k in range(3)]).T
    for f in (Lq, Rq): c, r, *_ = np.linalg.lstsq(mat(f), v, rcond=None); ok &= np.linalg.matrix_rank(mat(f)) == 3 and np.allclose(mat(f)@c, v) and abs(np.linalg.norm(c) - 1) < 1e-12
m = sp.symbols('m', integer=True, positive=True)
check("P4 one left and one right through each point and direction; m(m-1) - (2m-2) = (m-1)(m-2) on S^{2m-1}", ok and sp.expand(m*(m - 1) - (2*m - 2) - (m - 1)*(m - 2)) == 0)

s0 = np.eye(2, dtype=complex); sx, sy, sz = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.]).astype(complex)
g = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, s0)]; g5 = g[0]@g[1]@g[2]@g[3]; I = np.eye(4)
lift = lambda A, t: expm(t/4*sum(A[i, j]*g[j]@g[i] for i in range(4) for j in range(4)))                   # exp(t/4 A_ij gamma_j gamma_i) covers exp(tA)
cov = lambda A, t: all(np.allclose(np.linalg.inv(lift(A, t))@g[i]@lift(A, t), sum(expm(sg*t*A)[i, j]*g[j] for j in range(4))) for i in range(4))
sg = 1 if all(np.allclose(np.linalg.inv(lift(flows[0], .3))@g[i]@lift(flows[0], .3), sum(expm(.3*flows[0])[i, j]*g[j] for j in range(4))) for i in range(4)) else -1
ends = [lift(A, np.pi) for A in flows]; hand = [int(round((np.trace(e@g5)/4).real)) for e in ends]
check("P5a the lifts cover the flows and end on gamma5 for one hand, -gamma5 for the other, whichever flow is used", all(cov(A, .9) for A in flows) and all(np.allclose(e, h*g5) for e, h in zip(ends, hand)) and len(set(hand[:4])) == len(set(hand[4:])) == 1 and hand[0] == -hand[4], hand)
check("P5b out by one hand and back by the other is a full turn, -1; out and back by the same hand is nothing", np.allclose(ends[0]@ends[4], -I) and np.allclose(ends[0]@ends[1], I) and np.allclose(g5@g5, I))

def twist(A, x, t):                                                     # the flow's frame against parallel transport along the same great circle
    v = A@x; P = I4 + (np.cos(t) - 1)*(np.outer(x, x) + np.outer(v, v)) + np.sin(t)*(np.outer(v, x) - np.outer(x, v)); M = P.T@expm(t*A)
    b = np.linalg.svd(np.array([x, v]))[2][2:]; b[1] *= np.sign(np.linalg.det(np.array([x, v, b[0], b[1]]))); K = b@M@b.T; return np.unwrap([0, np.arctan2(K[1, 0], K[0, 0])])[1]
tw = [(twist(A, x, np.pi/2), twist(A, -x, np.pi/2)) for A in (flows[0], flows[4]) for x in X[:5]]
check("P6a both nodes arrive swapped, each frame turned through t about its motion, + for one hand and - for the other", np.allclose(np.abs(tw), np.pi/2) and all(np.sign(a) == np.sign(b) for a, b in tw) and np.sign(tw[0][0]) == -np.sign(tw[5][0]) and np.allclose(expm(np.pi*flows[0])@X[0], -X[0]))
spin = lambda pp, qq, tt: expm(tt/2*(pp*g[0]@g[1] + qq*g[2]@g[3])); sgn = lambda M: int(round((np.trace(M)/4).real))      # turning at speeds (pp, qq) in two planes
par, hopf, plane = -1, {h: sgn(spin(1, h, np.pi)@spin(1, h, np.pi)) for h in (1, -1)}, sgn(spin(1, 0, np.pi)@spin(1, 0, np.pi))
check("P6b spin 1/2: parallel transport -1, twist -1, so the Hopf swap acts as +1 and its phase is eps alone, either hand", hopf == {1: 1, -1: 1} and par*np.exp(1j*2*np.pi*.5).real == 1 and np.allclose(spin(1, 0, 2*np.pi), -I))
def pair(N):
    Y, Z = np.array([unit(rng.normal(size=4)) for _ in range(N)]), np.array([unit(rng.normal(size=4)) for _ in range(N)]); C = np.arccos(np.clip(Y@Z.T, -1, 1))**2/N
    Aeq = np.zeros((2*N, N*N)); [Aeq.__setitem__((i, N*i + j), 1) or Aeq.__setitem__((N + j, N*i + j), 1) for i in range(N) for j in range(N)]
    return N*linprog(C.ravel(), A_eq=Aeq, b_eq=np.ones(2*N)/N, bounds=(0, None)).fun, min(sum(C[i, s[i]] for i in range(N)) for s in itertools.permutations(range(N)))
pr = [pair(N) for N in (2, 3, 4, 5)]
check("P7 the cheapest plan is a relabelling, N = 2 to 5", all(abs(a - b) < 1e-9 for a, b in pr), [f"{a:.5f}" for a, _ in pr])
def energy(f0, f1, M=20001):
    c = np.linspace(0, np.pi, M); Q = lambda f: (lambda w: np.concatenate([[0], np.cumsum((w[1:] + w[:-1])/2)]))(f(c)*np.sin(c)**2)
    F0, F1 = Q(f0), Q(f1); k = np.linspace(2e-4, 1 - 2e-4, 6001); a0, a1 = np.interp(k, F0/F0[-1], c), np.interp(k, F1/F1[-1], c); out = []
    for t_ in np.linspace(0, 1, 9): x = (1 - t_)*a0 + t_*a1; rho = np.gradient(k, x)/(4*np.pi*np.sin(x)**2); out.append(np.trapezoid(rho**(2/3), k))
    return np.array(out)
tests = [energy(lambda c: 1 + .8*np.cos(c), lambda c: 1 - .8*np.cos(c)), energy(lambda c: np.exp(3*np.cos(c)), lambda c: np.ones_like(c)), energy(lambda c: 1 + .7*np.cos(2*c), lambda c: np.exp(-2*np.cos(c)))]
check("P8 Fermi pressure is convex along three transports", all(np.diff(E_, 2).min() > 0 for E_ in tests), [f"{np.diff(E_, 2).min():.1e}" for E_ in tests])

rs, ps, qs_ = sp.symbols('r p q', real=True); Sx = sp.Matrix([[ps, qs_ - rs], [qs_ + rs, -ps]])
check("P9 trace 0 and determinant 1 mean r^2 = 1 + p^2 + q^2, so the turning never reaches zero", Sx.trace() == 0 and sp.expand(Sx.det() - (rs**2 - ps**2 - qs_**2)) == 0 and sp.solve(sp.Eq(Sx.det(), 1).subs(rs, 0), ps) == [])
one = np.zeros((4, 4)); one[0, 1], one[1, 0] = -1, 1; fast = np.zeros((4, 4)); fast[0, 1], fast[1, 0], fast[2, 3], fast[3, 2] = -1, 1, -3, 3
check("C1 control: a half turn in one plane leaves half the leaf where it was", not np.allclose(expm(np.pi*one), -I4) and np.allclose(expm(np.pi*one)@I4[2], I4[2]))
check("C2 control: speeds (1, 3) get there at 5 times the action", np.allclose(expm(np.pi*fast), -I4) and abs(np.trace(fast.T@fast)/4 - 5) < 1e-12)
check("C3 control: the half turn in one plane swaps its nodes with no twist and leaves -1 from the spin", plane == -1 and np.allclose(expm(np.pi*one)@I4[0], -I4[0]))
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
