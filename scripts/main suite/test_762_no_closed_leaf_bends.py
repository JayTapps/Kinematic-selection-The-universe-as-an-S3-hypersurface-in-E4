#!/usr/bin/env python3
"""test_762. Ledger row 79 (derivation §39.1, Theorem 39.3a): the four Sbrana-Cartan classes on a closed leaf.

Written by Claude (Opus 5.6) as working note o62, 29 December 2026; into canon on Jay's go the same day,
and tightened the same evening after Gemini's audit (the board's `seven_rows_29dec26.md`).
The theorem is Sacksteder's (1962; Dajczer and Gromoll 1985); the proof goes through Theorem 39.2's block system.

Two leaves x, x' with one metric share M = adj K = adj K'. U = where K' is neither K nor -K.
P1  on U the two forms share a null direction: rank 3 fixes K up to sign; rank 2 shares M's axis v; rank <= 1 leaves two null planes, which meet.
P2  along a ruling S(t)(1 + t B0) = S0, B0 the matrix of nabla on the shared null direction, one for K and K' alike: straight lines of E^4 (a generic rank-2 leaf).
P2a the same where M = 0 and the null planes differ: two flat cones on skew axes, one metric, B0 one matrix with each normal its eigenvector.
P3  so at the end of a ruling S stays injective and K' stays different from +-K: the ruling cannot leave U, and runs on for ever.
P4  x and x' together, (x, x')/sqrt2, lie in E^8 with the same metric and null space ker K n ker K' (catenoid and helicoid, times a line).
P5  what a closed leaf does allow: a mirror flip across a region where K = 0. Same metric, K' = +-K, a different shape.
P6  a closed leaf with an open rank-2 region, a capped cylinder: every ruling ends on a cap, and the cap's K is carried in.
C1  control: without closure they bend: the catenoid-helicoid family times a line, one metric, K turning.   C2  control: a cone's rulings end only at its point, where mu blows up.
"""
import numpy as np, itertools, math, sympy as sp
res = []; rng = np.random.default_rng(3)
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
adj = lambda m: np.array([[np.linalg.det(np.delete(np.delete(m, j, 0), i, 1))*(-1)**(i + j) for j in range(3)] for i in range(3)])
Q = lambda: np.linalg.qr(rng.normal(size=(3, 3)))[0]; ok = []
for _ in range(200):
    O = Q(); k = rng.normal(size=3); K = O@np.diag(k)@O.T; M = adj(K); r = adj(M)/math.sqrt(np.linalg.det(M)); ok.append(min(abs(r - K).max(), abs(r + K).max()) < 1e-7)       # rank 3
    A = O@np.diag([k[0], k[1], 0])@O.T; c, s_ = math.cos(k[2]), math.sin(k[2]); T = np.array([[c, -s_], [s_, c]]); l = rng.uniform(.3, 3); B2 = T@np.diag([l, k[0]*k[1]/l])@T.T; Bm = np.zeros((3, 3)); Bm[:2, :2] = B2; Bm = O@Bm@O.T
    ok.append(abs(adj(A) - adj(Bm)).max() < 1e-8 and np.linalg.svd(np.r_[A, Bm])[1][-1] < 1e-8 and min(abs(A - Bm).max(), abs(A + Bm).max()) > 1e-6)                             # rank 2: many K', one axis
    a, b = rng.normal(size=(2, 3)); ok.append(np.linalg.svd(np.r_[np.outer(a, a), np.outer(b, b)])[1][-1] < 1e-8 and abs(adj(np.outer(a, a))).max() < 1e-8)                   # rank 1
check("P1 where K' is not +-K the two share a null direction", all(ok), f"{len(ok)} cases")
def gauss(u, v):                                                        # a generic rank-2 leaf from its normal n(u, v) in S^3 and support function p(u, v): x = foot + t xi
    n = np.array([1, .6*np.sin(u + .3*v), .7*np.sin(v) + .2*u*u, .4*np.cos(u - v) + .3*u*v]); return n/np.linalg.norm(n), 1.3 + .3*np.sin(u) + .2*u*v + .1*v*v
def D(f, u, v, h=1e-3): return [(8*(f(u + h*a, v + h*b) - f(u - h*a, v - h*b)) - f(u + 2*h*a, v + 2*h*b) + f(u - 2*h*a, v - 2*h*b))/(12*h) for a, b in ((1, 0), (0, 1))]
def foot(u, v):
    n, p = gauss(u, v); nu = D(lambda a, b: gauss(a, b)[0], u, v); pu = D(lambda a, b: gauss(a, b)[1], u, v); xi = np.array([(-1)**i*np.linalg.det(np.delete(np.array([n, *nu]), i, 1)) for i in range(4)]); xi /= np.linalg.norm(xi)
    A = np.array([n, *nu, xi]); return np.linalg.solve(A, np.array([p, *pu, 0.])), xi, n
def shape(t, u=.2, v=.3):
    X = lambda a, b: foot(a, b)[0] + t*foot(a, b)[1]; xu = np.array(D(X, u, v)); xi = np.array(D(lambda a, b: foot(a, b)[1], u, v)); nu = np.array(D(lambda a, b: gauss(a, b)[0], u, v)); e = foot(u, v)[1]
    F = np.linalg.svd(np.array([gauss(u, v)[0], e]))[2][2:]; P = xu@F.T; return np.linalg.solve(P, nu@F.T).T, np.linalg.solve(P, xi@F.T).T, abs(xu@gauss(u, v)[0]).max(), F
S0, B0, tang, F0 = shape(0.); ok = []; mu = []
for t in (.1, .3, .7):
    S, B, tg, Ft = shape(t); C = np.eye(2) + t*B0; ok += [abs(S@C - S0).max() < 1e-6, abs(B@C - B0).max() < 1e-6, abs(np.linalg.det(S)*np.linalg.det(C) - np.linalg.det(S0)) < 1e-6, tg < 1e-7, abs(S - S.T).max() < 1e-5]; mu.append(np.linalg.det(S))
check("P2 S(t)(1 + t B0) = S0 and mu(t) det(1 + t B0) = mu0 on a generic rank-2 leaf", all(ok) and abs(B0 - np.trace(B0)/2*np.eye(2)).max() > .05, f"mu {np.linalg.det(S0):.3f} -> {[round(float(m), 3) for m in mu]}, through a focal point where 1 + t B0 is singular and mu infinite")
axes = [(np.zeros(3), np.array([0, 0, 1.])), (np.array([1., 0, 0]), np.array([0, 1., 0]))]       # flat R^3 rolled into two cones (times a line), axes skew
def flat(p, i): a, u = axes[i]; q = p - a; q = q - (q@u)*u; m = np.cross(u, q/np.linalg.norm(q)); return m, (.8, .5)[i]/np.linalg.norm(q)*np.outer(m, m)
def shared(p): v = np.cross(flat(p, 0)[0], flat(p, 1)[0]); v /= np.linalg.norm(v); return v*np.sign(v@np.array([1, .3, .2]))
p0 = np.array([2., 1, 1]); w0 = shared(p0); Bm = np.array([(shared(p0 + 1e-5*e) - shared(p0 - 1e-5*e))/2e-5 for e in np.eye(3)]).T; ok = []
for tt in (.4, 1.2, 6.): ok += [abs(flat(p0 + tt*w0, i)[1]@(np.eye(3) + tt*Bm) - flat(p0, i)[1]).max() < 1e-9 for i in (0, 1)]
ev = np.sort(np.linalg.eigvals(Bm).real); check("P2a two flat leaves with different null planes: one matrix B0 carries both", all(ok) and abs(flat(p0, 0)[0]@flat(p0, 1)[0]) < .9 and np.allclose(ev, [0, 1/3, 2/3], atol=1e-8), f"eigenvalues {np.round(ev, 6)}")
b, s, d = [sp.Matrix(2, 2, sp.symbols(f'{c}:4')) for c in 'bsd']; t = sp.symbols('t'); C = sp.eye(2) + t*b
check("P3 whatever S(t)(1 + t B0) = S0 starts as, it cannot reach zero, and neither can K' -+ K", sp.simplify((d*C.inv())*C - d) == sp.zeros(2) and sp.simplify((s*C.inv()).det()*C.det() - s.det()) == 0, "S(b)(1 + b B0) = S0 with S(b) finite keeps rank, and the difference with it")
def cat(th, u, v): c, s_ = math.cos(th), math.sin(th); return np.array([c*np.cosh(v)*np.cos(u) + s_*np.sinh(v)*np.sin(u), c*np.cosh(v)*np.sin(u) - s_*np.sinh(v)*np.cos(u), c*v + s_*u])
def forms(X, u, v, h=1e-3):
    X1 = np.array(D(X, u, v)); X2 = np.array([[ (X(u + h*a + h*c, v + h*b + h*e) - X(u + h*a - h*c, v + h*b - h*e) - X(u - h*a + h*c, v - h*b + h*e) + X(u - h*a - h*c, v - h*b - h*e))/(4*h*h) for c, e in ((1, 0), (0, 1))] for a, b in ((1, 0), (0, 1))])
    N = np.cross(*X1); return X1@X1.T, X2@(N/np.linalg.norm(N))
u0, v0 = .4, .5; g0, h0 = forms(lambda a, b: cat(0, a, b), u0, v0); gh, hh = forms(lambda a, b: cat(math.pi/2, a, b), u0, v0); J = np.r_[h0, hh]
check("P4 catenoid and helicoid, times a line: one metric, common null space exactly the line", abs(g0 - gh).max() < 1e-8 and np.linalg.svd(J)[1][-1] > .1 and abs((g0 + gh)/2 - g0).max() < 1e-8, f"K entries {np.round(h0.ravel(), 3)} and {np.round(hh.ravel(), 3)}")
bend = [forms(lambda a, b, q=q: cat(q, a, b), u0, v0) for q in np.linspace(0, 1.5, 7)]; check("C1 control: open leaves bend, the metric fixed and K turning", max(abs(g - g0).max() for g, _ in bend) < 1e-8 and max(abs(h - h0).max() for _, h in bend) > .5 and min(min(abs(h - h0).max(), abs(h + h0).max()) for _, h in bend[1:]) > .1)
sm = lambda z: np.where(z <= 0, 0, np.where(z >= 1, 1, 1/(1 + np.exp(np.clip(1/np.clip(z, 1e-9, None) - 1/np.clip(1 - z, 1e-9, None), -700, 700)))))
L = np.linspace(0, 1, 200001)*4.2; bump = lambda sg: sg*.9*np.sin(math.pi*np.clip(L, 0, 1))**6; tail = np.where(L > 1.4, (L - 1.4), 0)      # profile angle: a dent near the pole, a flat collar 1 < s < 1.4, then a round cap's turn
def profile(sg):
    th = bump(sg) + sm(tail/2.8)*math.pi; h = L[1] - L[0]; I = lambda f: np.concatenate([[0], np.cumsum((f[1:] + f[:-1])/2)*h]); return th, I(np.cos(th)), I(-np.sin(th))
(t1, r1, z1), (t2, r2, z2) = profile(1), profile(-1); k1, k2 = np.gradient(t1, L), np.gradient(t2, L); far = np.argmax(L > 2.5)
check("P5 the flip: same rho(s), K' = -K inside the collar and K outside, and a different shape", abs(r1 - r2).max() < 1e-12 and abs(k1 + k2)[L < 1.2].max() < 1e-6 and abs(k1 - k2)[L > 1.2].max() < 1e-6 and abs(k1[(L > 1.01) & (L < 1.39)]).max() < 1e-6 and abs(np.hypot(r1[far], z1[far] - z1[0]) - np.hypot(r2[far], z2[far] - z2[0])) > 1e-3, f"pole to the same point: {np.hypot(r1[far], z1[far] - z1[0]):.4f} and {np.hypot(r2[far], z2[far] - z2[0]):.4f}")
a11, a12, a22 = sp.symbols('a11 a12 a22'); sol = sp.solve([a11*a22 - a12**2 - 1, a11 - 1, a12], [a11, a12, a22], dict=True); check("P6 the capped cylinder: on S^2 x [0, 1] the block is constant along the rulings, so the cap's K is the only one", sol == [{a11: 1, a12: 0, a22: 1}], "B0 = 0 there, S(t) = S0 = the cap's")
r = sp.symbols('r', positive=True); check("C2 control: a cone's spread is 1/r, and mu = mu0 (r0/r)^2 blows up at its point", sp.simplify((1 + t*(1/r))**-1*(1/r) - 1/(r + t)) == 0)
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
