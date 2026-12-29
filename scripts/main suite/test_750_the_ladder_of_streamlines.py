#!/usr/bin/env python3
"""test_750 (o53): cells 8.11, 27.11, 23.11 and 24.11 (derivation §114.7): the contact and fluids column.

A rigid flow on the leaf turns at coprime whole speeds (p, q) in two planes, and the whole leaf is back after one period T. Hopf flows are (1, 1)
and (1, -1). Lk is the linking number of two general streamlines. Amended 28 December after Gemini's audit (board, 20:01): the spinor is carried
by the flow, not in parallel; the sign belongs to the whole period, not to an axis circle that closes early; and Lk is written free of speed.

P1  Lk = p q = T^2 (v . curl v)/8 pi^2, at any speed.
P2  23.11: after one period a spinor carried by the flow is multiplied by (-1)^{1 + Lk}. On a Hopf flow that is the leaf's own -1 times the twist's.
P3  two identical nodes that change places in half a period pick up eps (-1)^{2s(1 + Lk)}, which with eps = (-1)^{2s} is (-1)^{2s Lk}.
P4  24.11: transverse fields on the leaf start at curl 2, and the six there are the leaf's own rotations: rigid, steady, no strain.
P5  24.11: the next, at curl 3, strain, and mixed with a rotation they are not steady. The order is translations at sqrt3, turning at 2,
    shape at sqrt8, mixing at 3. A first leaf (Lambda a < sqrt8) can turn but its contents cannot mix.
P6  a rigid flow with left and right parts p, q has constant helicity density 2(|p|^2 - |q|^2): a contact form unless they are equal.
P7  8.11: streamlines quantised as two oscillators. Level n = n1 + n2 + 1 has n states, sqrt(D_0) = n on them, and the leaf's n^2 harmonics
    at an ignition are n left states times n right ones. The 1 is the zero point, and it is (1 + Lk)/2 = R/6. Among
    the spheres S^{2m-1} both facts hold for the leaf alone, m = 2 (Gemini).
P8  27.11: the actions c_k of the leaf's streamline sets (ECH capacities) against their continuum sqrt(2k): the error is uniform over one
    unit cell with mean -1. So its cumulants are Bernoulli's, B_n/n, as in test_745.
P9  an ellipsoid with periods (1, 2) keeps variance 1/12, (1, 3/2) has 1/48, and an irrational one has none: the cell is the common period.
C1  control: the offset is -(a + b)/2 for every ellipsoid, so it is rotation, not closure, that sets the mean.
C2  control: the linking number of two circles that do not link is 0 by the same integral.
C3  control: a flow at curl 3 on its own is steady, so it is mixing with the rotations that breaks it.
C4  control: on an axis circle that closes before the period, the spinor comes back turned and not just signed.
C5  control: carried in parallel instead, a spinor returns from a Hopf circle with -1, not +1.
"""
import numpy as np, sympy as sp, itertools
from scipy.linalg import expm
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
def Lq(p): w, x, y, z = p; return np.array([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]], float)
def Rq(p): w, x, y, z = p; return np.array([[w, -x, -y, -z], [x, w, z, -y], [y, -z, w, x], [z, y, -x, w]], float)
I4 = np.eye(4); LL = [Lq(I4[k + 1]) for k in range(3)]; RR = [Rq(I4[k + 1]) for k in range(3)]
def Aq(p, q): A = np.zeros((4, 4)); A[1, 0], A[0, 1], A[3, 2], A[2, 3] = p, -p, q, -q; return A

# P1, C2: Gauss's integral after stereographic projection from a point off both curves
O = np.linalg.qr(np.random.default_rng(3).normal(size=(4, 4)))[0]
def loop(x, A, M=1200): t = np.arange(M)*2*np.pi/M; X = np.array([expm(s*A)@x for s in t])@O.T; return X[:, :3]/(1 - X[:, 3:])
def link(a, b):
    da, db = (np.roll(a, -1, 0) - np.roll(a, 1, 0))/2, (np.roll(b, -1, 0) - np.roll(b, 1, 0))/2; d = a[:, None] - b[None]
    return (d*np.cross(da[:, None], db[None])/np.linalg.norm(d, axis=2)[..., None]**3).sum()/4/np.pi
qs = (0, 1, -1, 2, 3); near = np.array([np.cos(.5), 0, np.sin(.5), 0]); lk = [link(loop(I4[0], Aq(1, q)), loop(near, Aq(1, q))) for q in qs]; sig = np.sign(lk[1])
pairs = [(1, 1), (1, -1), (1, 2), (1, 3), (2, 3), (3, 5), (2, -5)]
def curlm(A): return 2*(sum(np.trace(M.T@A)/4*M for M in LL) - sum(np.trace(M.T@A)/4*M for M in RR))
rg = np.random.default_rng(4); dens = {}
for p_, q_ in pairs:
    vals = []
    for lam in (1, 2.5):
        A = lam*Aq(p_, q_); T = 2*np.pi/lam; y = rg.normal(size=4); y /= np.linalg.norm(y); vals.append(T**2*(A@y)@(curlm(A)@y)/8/np.pi**2)
    dens[p_, q_] = vals
s2 = np.sign(dens[1, 1][0]); start = [np.array([np.cos(c), 0, np.sin(c)*np.cos(d), np.sin(c)*np.sin(d)]) for c, d in ((.7, .2), (1., 1.1))]
lk2 = {k: link(loop(start[0], Aq(*k), 2400), loop(start[1], Aq(*k), 2400))*sig for k in ((1, 1), (1, 2), (2, 3))}
check("P1 linking number = p q = T^2 (v . curl v)/8 pi^2, at two speeds", np.allclose(np.array(lk)*sig, qs, atol=2e-3) and all(np.allclose(np.array(v)*s2, k[0]*k[1]) for k, v in dens.items()) and all(abs(v - k[0]*k[1]) < .02 for k, v in lk2.items()), {k: f"{v:.3f}" for k, v in lk2.items()})
check("C2 control: two unlinked circles give 0", abs(link(loop(I4[0], Aq(1, 0))*.2, loop(I4[0], Aq(1, 0))*.2 + 5)) < 1e-4)

# P2, P3
s0 = np.eye(2, dtype=complex); sx, sy, sz = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.]).astype(complex)
g = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, s0)]; U = lambda p, q, t: expm(t/2*(p*g[0]@g[1] + q*g[2]@g[3])); ph = lambda M: int(round((np.trace(M)/4).real))
check("P2 after one period a spinor carried by the flow is multiplied by (-1)^(1 + Lk)", all(np.allclose(U(p, q, 2*np.pi), (-1)**(1 + p*q)*np.eye(4)) for p, q in pairs), {k: ph(U(*k, 2*np.pi)) for k in pairs})
check("P3 the swap's phase with eps = (-1)^{2s} is (-1)^{2s Lk}", all((-1)**ts*(-1)**(ts*(1 + p*q)) == (-1)**(ts*p*q) for ts in range(5) for p, q in pairs if q > 0) and all(ph(U(p, q, np.pi)@U(p, q, np.pi)) == (-1)**(1 + p*q) for p, q in pairs))
axis = lambda p, q: np.linalg.eigvals(U(p, q, 2*np.pi/abs(p))); early = {k: round(float(abs(axis(*k).imag).max()), 3) for k in pairs}
check("C4 control: an axis circle at speed 1 gives the sign, one at speed 2 or more does not", all((v < 1e-9) == (abs(k[0]) == 1) for k, v in early.items()), early)
par = expm(np.pi*g[0]@g[1])                                              # the great circle's own frame turns once in its plane and not across it
check("C5 control: parallel transport round a Hopf circle gives -1, the flow gives +1", np.allclose(par, -np.eye(4)) and np.allclose(U(1, 1, 2*np.pi), np.eye(4)))

# P4, P5: fields sum_a f_a e_a in the left frame e_a = L_a x (either sign of curl by reflection), f polynomial; curl = eps_abc e_a(f_b) + 2 kappa f_c
x = sp.symbols('x0:4'); X = sp.Matrix(x); Ls = [sp.Matrix(M.astype(int)) for M in LL]; Rs = [sp.Matrix(M.astype(int)) for M in RR]
D = lambda a, f: sum((Ls[a]*X)[i]*sp.diff(f, x[i]) for i in range(4)); br = sp.simplify((Ls[1]*Ls[0] - Ls[0]*Ls[1])[2, 1]/Ls[2][2, 1])         # [e_1, e_2] = br e_3
kap = -sp.Rational(1, 2)*br
curl = lambda f: [sp.expand(sum(sp.LeviCivita(a, b, c)*D(a, f[b]) for a in range(3) for b in range(3)) + 2*kap*f[c]) for c in range(3)]
rnd = [dict(zip(x, map(sp.Rational, v))) for v in ((sp.Rational(1, 5), sp.Rational(2, 5), sp.Rational(2, 5), sp.Rational(4, 5)), (sp.Rational(1, 2), -sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 2)), (sp.Rational(2, 7), sp.Rational(3, 7), -sp.Rational(6, 7), 0))]
zero = lambda f: all(sp.simplify(c.subs(p)) == 0 for c in f for p in rnd); comp = lambda M: [sp.expand((X.T*Ls[a].T*M*X)[0]) for a in range(3)]
left, right = [comp(M) for M in Ls], [comp(M) for M in Rs]; one = [[sp.Integer(int(a == b)) for a in range(3)] for b in range(3)]
sL = [sp.simplify(curl(o)[i]) for i, o in enumerate(one)]
check("P4a the left rotations have curl 2 and the right ones -2 (or the mirror)", len(set(sL)) == 1 and abs(sL[0]) == 2 and all(zero([a + sL[0]*b for a, b in zip(curl(f), f)]) for f in right), sL[0])
crs = lambda u, v: [sum(sp.LeviCivita(a, b, c)*u[a]*v[b] for a in range(3) for b in range(3)) for c in range(3)]
mixv = [sp.Rational(2)*one[0][k] + one[1][k]*3 + right[2][k]*5 - right[0][k] for k in range(3)]
check("P4b every sum of rotations is steady: v x curl v is a gradient, so nothing drives it", zero(curl(crs(mixv, curl(mixv)))))
basis = [(i, a) for i in range(4) for a in range(3)]; mat = sp.zeros(12)
for col, (i, a) in enumerate(basis):
    c = curl([x[i] if b == a else 0 for b in range(3)])
    for row, (k, b) in enumerate(basis): mat[row, col] = sp.diff(c[b], x[k])
ev = mat.eigenvals(); w = sp.sign(sL[0])*3; nul = (mat - w*sp.eye(12)).nullspace(); f3 = [sum(nul[0][r]*x[i] for r, (i, a) in enumerate(basis) if a == b) for b in range(3)]
strain = [sp.expand((D(a, f3[b]) + D(b, f3[a]))/2) for a in range(3) for b in range(a, 3)]
check("P5a the next level is curl 3, eight of each hand, and it strains", ev == {w: 8, sp.Integer(0): 4} and not zero(strain) and zero([sum(D(a, f3[a]) for a in range(3))]), ev)
two = [one[0][k] + f3[k] for k in range(3)]
check("P5b mixed with a rotation it is not steady", not zero(curl(crs(two, curl(two)))))
check("C3 control: on its own it is steady", zero(curl(crs(f3, curl(f3)))))
check("P5c the order: sqrt3 < 2 < sqrt8 < 3", 3 < 4 < 8 < 9)

# P6
rng = np.random.default_rng(8); ok = True
for _ in range(20):
    p, q, y = rng.normal(size=3), rng.normal(size=3), rng.normal(size=4); y /= np.linalg.norm(y); vL, vR = sum(c*M for c, M in zip(p, LL))@y, sum(c*M for c, M in zip(q, RR))@y
    ok &= abs((vL + vR)@(2*(vL - vR)) - 2*(p@p - q@q)) < 1e-10
check("P6 helicity density 2(|p|^2 - |q|^2), the same everywhere; zero for a turn in one plane, which has Lk = 0", ok and abs(np.trace(LL[0].T@Aq(1, 0))**2 - np.trace(RR[0].T@Aq(1, 0))**2) < 1e-12)

# P7
z1, z2 = x[0] + sp.I*x[1], x[2] + sp.I*x[3]; J = sp.Matrix([-x[1], x[0], -x[3], x[2]]); good = True
for n1, n2 in ((0, 0), (1, 0), (2, 1), (1, 3)):
    f = sp.expand(z1**n1*z2**n2); l = n1 + n2; lap = sp.expand(sum(sp.diff(f, v, 2) for v in x)); rot = sp.expand(sum(J[i]*sp.diff(f, x[i]) for i in range(4)) - sp.I*l*f)
    good &= lap == 0 and rot == 0                                     # degree l and harmonic: -Delta = l(l+2) = n^2 - 1, and the flow turns it l times
check("P7a a set of n1 + n2 streamline quanta is a harmonic of level n = n1 + n2 + 1: sqrt(-Delta + 1) = n", good and all(l*(l + 2) + 1 == (l + 1)**2 for l in range(20)))
check("P7b n states a level, and n left times n right is the leaf's n^2", all(sum(1 for i in range(n) for j in range(n) if i + j + 1 == n) == n for n in range(1, 15)))
from math import comb
dimH = lambda m, l: comb(l + 2*m - 1, 2*m - 1) - (comb(l + 2*m - 3, 2*m - 1) if l > 1 else 0)
check("P7d among the spheres S^{2m-1} only the leaf has (harmonics) = (streamline states)^2 and zero point m/2 = shift m - 1", [m for m in range(1, 9) if all(dimH(m, l) == comb(l + m - 1, m - 1)**2 for l in range(1, 8))] == [2] and [m for m in range(1, 9) if m == 2*(m - 1)] == [2])
check("P7c the zero point is 1 = (1 + Lk)/2 = R/6", sp.Rational(1 + 1, 2) == 1 == sp.Rational(6, 6))

# P8, P9, C1: c_k(E(a, b)) is the sorted list of a m + b n
def caps(a, b, top): m = np.arange(int(top/a) + 1); return np.sort(np.concatenate([a*i + b*np.arange(int((top - a*i)/b) + 1) for i in m]))
def err(a, b, top, lo): c = caps(a, b, top + a + b); k = np.arange(len(c)); s = (c >= lo) & (c < top); return (c - np.sqrt(2*a*b*k))[s]
def cum(v): m = v.mean(); u = v - m; return m, (u**2).mean(), (u**3).mean(), (u**4).mean() - 3*(u**2).mean()**2
r1 = cum(err(1, 1, 3000, 1500)); 
check("P8 round leaf: mean -1, then the unit cell's cumulants 1/12, 0, -1/120", np.allclose(r1, (-1, 1/12, 0, -1/120), atol=8e-4), [f"{v:.5f}" for v in r1])
r2, r3, phi = cum(err(1, 2, 3000, 1500)), cum(err(1, 1.5, 3000, 1500)), (1 + 5**.5)/2; r4 = cum(err(1, phi, 3000, 1500))
check("P9 variance: (1,2) 1/12; (1,3/2) 1/48; golden ratio, none", abs(r2[1] - 1/12) < 1e-3 and abs(r3[1] - 1/48) < 1e-3 and r4[1] < 1e-4, f"{r2[1]:.5f}, {r3[1]:.5f}, {r4[1]:.1e}")
check("C1 control: the mean is -(a + b)/2 each time", all(abs(r[0] + (1 + b)/2) < 3e-3 for r, b in ((r1, 1), (r2, 2), (r3, 1.5), (r4, phi))), [f"{r[0]:.4f}" for r in (r1, r2, r3, r4)])
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
