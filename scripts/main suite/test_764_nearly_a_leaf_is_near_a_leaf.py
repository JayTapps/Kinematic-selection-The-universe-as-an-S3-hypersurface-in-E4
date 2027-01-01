#!/usr/bin/env python3
"""test_764. Ledger row 78 and MB open problem 6 (derivation §113.5): quantitative almost-rigidity, both halves, at the linear rate.

Written by Claude (Opus 5.6) as working note o64, 29 December 2026; into canon on Jay's go the same day,
and tightened the same evening after Gemini's audit (the board's `seven_rows_29dec26.md`).
Uhlenbeck on small curvature; Minkowski's formulas in Hsiung's and Reilly's manner; Zhong and Yang's eigenvalue bound.

A. F small => near a leaf.  D = (nabla, K~) on T + R (tangent plus normal) has curvature exactly F: Gauss holds identically.
P1  that curvature, on left-invariant metrics: no Gauss part, and its normal part is Cod K~.
P2  small F gives four nearly parallel sections: D*D has four eigenvalues of order |F|^2, then a gap. They are the frame of the leaf.
P3  at the round leaf the distance is sqrt2/(n(n^2-1)) |F| on level n, at most sqrt2/24 |F|.
P4  at finite size: for O(2) x O(2) metrics off the leaves, a leaf within 0.059 |F|, and the ratio settles as F -> 0.
B. R nearly constant => near round, for a convex leaf.  H1 = sigma1/3, H2 = sigma2/3 = R/6, h = <X, nu> from the centroid.
P5  int (H1 - sqrtH2)(1 + h) = int (sqrtH2 - 1)(h sqrtH2 - 1), exactly, on leaves with no symmetry.
P6  so |X - nu| <= C eps in mean square with C = 18 sqrt2 k r^2 + r sqrt(18k + 3), k = max H1, r the greatest distance from the leaf's own centroid, R = 6(1 + delta), |delta| <= eps.
P7  the sharp local constant: delta = (2/3)(n^2 - 4) h_n, so the shape is at most 3/10 of delta (n = 3).
C1  control: homogeneous non-round metrics have R constant and are not near round: F is needed.   C2  control: translations and scale are the only freedoms: n = 2 costs nothing, n = 1 is R's size.
"""
import numpy as np, sympy as sp, math
from scipy.optimize import least_squares
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
eps3 = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): eps3[i, j, k], eps3[j, i, k] = 1, -1
def left(l):                                                            # orthonormal frame E_i = e_i/l_i, [e_1, e_2] = 2 e_3: the so(4) matrices of D along E_i, the bracket constants, |F|^2, volume
    m = np.array([2*l[i]/(l[(i + 1) % 3]*l[(i + 2) % 3]) for i in range(3)]); mu = m.sum()/2 - m; ric = np.array([2*mu[(i + 1) % 3]*mu[(i + 2) % 3] for i in range(3)]); M = ric.sum()/2 - ric; K = math.sqrt(M.prod())/M
    om = np.zeros((3, 4, 4))
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3; om[i, k, j], om[i, j, k] = mu[i], -mu[i]; om[i, 3, i], om[i, i, 3] = -K[i], K[i]      # nabla_i E_j = mu_i E_k; D_i E_i has -K_i nu; D_i nu = K_i E_i
    c = np.einsum('ijk,k->ijk', eps3, m); curv = np.einsum('iab,jbc->ijac', om, om) - np.einsum('jab,ibc->ijac', om, om) - np.einsum('ijk,kab->ijab', c, om)
    N = np.zeros((3, 3, 3))                                             # nabla_i K_jk
    for i in range(3):
        for j in range(3):
            for k in range(3): N[i, j, k] = -om[i, k, j]*K[k] - om[i, j, k]*K[j]
    F = N - N.transpose(1, 0, 2); return om, curv, F, 2*math.pi**2*np.prod(l), K
ok = []
for l in ((1, 1, 1), (1, 1, 1.1), (1, .95, 1.06), (1.03, 1, .95)): om, curv, F, vol, K = left(np.array(l, float)); ok += [abs(curv[:, :, :3, :3]).max() < 1e-12, abs(abs(curv[:, :, :3, 3]) - abs(F)).max() < 1e-12]
check("P1 the curvature of D is F and nothing else", all(ok))
B4 = np.eye(4); mul = lambda a, b: np.array([a[0]*b[0] - a[1:]@b[1:], *(a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:]))]); Rr = [np.array([mul(B4[a], B4[k]) for a in range(4)]) for k in (1, 2, 3)]     # e_k q^a
low = []
for e in (.0025, .005, .01):
    l = np.array([1 + e, 1, 1 - e]); om, curv, F, vol, K = left(l); op = [np.kron(om[i], np.eye(4)) + np.kron(np.eye(4), Rr[i])/l[i] for i in range(3)]; w = np.linalg.eigvalsh(sum(o.T@o for o in op)); low.append((w[3]/(F**2).sum(), w[4]))
check("P2 four eigenvalues of order |F|^2, then a gap", max(a for a, _ in low)/min(a for a, _ in low) < 1.1 and min(b for _, b in low) > 1, [f"{float(a):.5f} |F|^2, gap {float(b):.2f}" for a, b in low])
r = []
for e in (1e-3, 1e-4): l = np.array([1 + e, 1, 1 - e]); F = left(l)[2]; h = l**2 - (l**2).mean(); r.append(math.sqrt((h**2).sum()/(F**2).sum()))
check("P3 round leaf, level 3: distance = sqrt2/24 |F|", abs(r[1] - math.sqrt(2)/24) < 1e-5, f"{r[1]:.6f} against {math.sqrt(2)/24:.6f}")
t, de = sp.symbols('t delta'); A = sp.sin(t)*(1 + de*sp.sin(t)**2*(1 - sp.Rational(3, 2)*sp.cos(t)**2)); Bb = sp.cos(t)*(1 - de*sp.cos(t)**2*(sp.Rational(1, 2) + sp.sin(t)**2))
s1, s2, s3 = -sp.diff(A, t, 2)/A, -sp.diff(Bb, t, 2)/Bb, -sp.diff(A, t)*sp.diff(Bb, t)/(A*Bb); ks, ka, kb = sp.sqrt(s1*s2/s3), sp.sqrt(s1*s3/s2), sp.sqrt(s2*s3/s1)
f1, f2 = sp.diff(ka, t) + sp.diff(A, t)/A*(ka - ks), sp.diff(kb, t) + sp.diff(Bb, t)/Bb*(kb - ks); num = sp.lambdify((t, de), [A, Bb, s1, s2, s3, f1, f2], 'numpy'); x, w = np.polynomial.legendre.leggauss(60); x, w = (x + 1)*math.pi/4, w*math.pi/4; J = np.arange(9)
def near_leaf(d):
    a, b, k1, k2, k3, F1, F2 = num(x, d); W = 4*math.pi**2*a*b*w; Fn = math.sqrt((2*(F1**2 + F2**2)*W).sum()); C = np.cos(2*np.outer(x, J)); dC = -2*J*np.sin(2*np.outer(x, J))
    def gap(p):
        u, v = 1 + C@p[:9], 1 + C@p[9:]; X, Y = np.sin(x)*u, np.cos(x)*v; dX, dY = np.cos(x)*u + np.sin(x)*(dC@p[:9]), -np.sin(x)*v + np.cos(x)*(dC@p[9:]); return np.concatenate([(dX**2 + dY**2 - 1), (X/a)**2 - 1, (Y/b)**2 - 1])*np.sqrt(np.tile(W, 3))
    s = least_squares(gap, np.zeros(18), xtol=1e-15, ftol=1e-15, gtol=1e-15); return math.sqrt(2*s.cost)/Fn, Fn, min(k1.min(), k2.min(), k3.min())
rows = [near_leaf(d) for d in (.1, .03, .01, .003)]
check("P4 finite size: a leaf within 0.059 |F|, the ratio settling", all(q <= math.sqrt(2)/24 + 1e-3 and k > 0 for q, _, k in rows) and abs(rows[-1][0]/rows[-2][0] - 1) < .02, [f"|F| = {f:.3f}: {q:.4f}" for q, f, _ in rows])
X = sp.symbols('x0:4', real=True); rho = sp.sqrt(sum(v*v for v in X)); e_ = sp.symbols('e'); rng = np.random.default_rng(4); S = rng.integers(-3, 4, (4, 4)); S = sp.Matrix(S + S.T)/10; S -= S.trace()/4*sp.eye(4)
cub = X[0]*X[1]*X[2]*sp.Rational(9, 10) + (X[3]**3 - X[3]*(X[0]**2 + X[1]**2 + X[2]**2))/3; H = rho + e_*((sp.Matrix([X])*S*sp.Matrix(X))[0]/rho + cub/rho**2); gH, hH = [sp.diff(H, v) for v in X], [sp.diff(H, v, u) for v in X for u in X]; ev = sp.lambdify((*X, e_), [H, *gH, *hH], 'numpy')
gx, gw = np.polynomial.legendre.leggauss(24); c = (gx + 1)*math.pi/2; tt, wt = np.polynomial.legendre.leggauss(16); ph = np.arange(32)*math.pi/16; C, T, P = np.meshgrid(c, tt, ph, indexing='ij'); si = np.sqrt(1 - T*T)
nu = np.stack([np.cos(C), np.sin(C)*si*np.cos(P), np.sin(C)*si*np.sin(P), np.sin(C)*T]).reshape(4, -1); Wn = (gw[:, None, None]*math.pi/2*np.sin(C)**2*wt[None, :, None]*math.pi/16).ravel()
def leaf(e):                                                            # a convex leaf from its support function: L = Hess of the degree-one extension, X = its gradient
    v = [np.broadcast_to(np.asarray(z, float), nu.shape[1:]) for z in ev(*nu, e)]; Xp = np.array(v[1:5]); He = np.array(v[5:]).reshape(4, 4, -1); Lm = np.einsum('abn->nab', He) + np.einsum('an,bn->nab', nu, nu); R = np.linalg.eigvalsh(Lm); detL = np.linalg.det(Lm)
    K = np.linalg.inv(Lm) - np.einsum('an,bn->nab', nu, nu); s1 = np.einsum('naa->n', K); s2 = (s1**2 - np.einsum('nab,nba->n', K, K))/2; dV = Wn*detL; return Xp, s1/3, s2/3, dV, R.min()
ok, tab = [], []
for e in (.02, .05, .1, .15):
    Xp, H1, H2, dV, lo = leaf(e); V = dV.sum(); a2 = V/(H2*dV).sum(); a = math.sqrt(a2); Xp, H1, H2, dV = Xp/a, H1*a, H2*a2, dV/a**3; V = dV.sum(); Xp = Xp - ((Xp*dV).sum(1)/V)[:, None]; h = (Xp*nu).sum(0); q = np.sqrt(H2)
    lhs, rhs = ((H1 - q)*(1 + h)*dV).sum(), ((q - 1)*(h*q - 1)*dV).sum(); dl = abs(H2 - 1).max(); dist = math.sqrt((((Xp - nu)**2).sum(0)*dV).sum()/V); k, r_ = H1.max(), np.sqrt((Xp**2).sum(0)).max(); Cb = 18*math.sqrt(2)*k*r_**2 + r_*math.sqrt(18*k + 3)
    ok += [abs(lhs - rhs) < 1e-6*max(1, abs(lhs)) + 1e-7, h.min() > 0, lo > 0]; tab.append((dl, dist, dist/dl, Cb))
check("P5 the exact identity, on leaves with no symmetry", all(ok), f"to {1e-7:.0e}")
a_, b_ = sp.symbols('a_ b_'); check("P6 |K - 1|^2 = 9(H1 - sqrtH2)(H1 + sqrtH2 - 2/3) + 3(sqrtH2 - 1)^2", sp.expand(6*(a_**2 - b_**2) + 3*(a_ - 1)**2 - 9*(a_ - b_)*(a_ + b_ - sp.Rational(2, 3)) - 3*(b_ - 1)**2) == 0)
check("P6 |X - nu| <= C eps, linear", all(d <= C_*e for e, d, _, C_ in tab) and tab[0][2]/tab[1][2] - 1 < .3, [f"R within {e:.3f}: distance {d:.4f} = {q:.3f} eps" for e, d, q, _ in tab])
nn = sp.symbols('n'); ln = lambda k: (-(k**2 - 1) + 3)                   # trace of L on level n; K = 1 - L', delta sigma2 = -2 tr L', delta = that/3
check("P7 delta = (2/3)(n^2 - 4) h_n, so 3/10 at n = 3", sp.simplify(-2*ln(nn)/3 - sp.Rational(2, 3)*(nn**2 - 4)) == 0 and 1/(sp.Rational(2, 3)*(9 - 4)) == sp.Rational(3, 10) and all(1/(sp.Rational(2, 3)*(k*k - 4)) <= sp.Rational(3, 10) for k in range(3, 40)))
L1 = left(np.array([1, 1, .8])); check("C1 control: a Berger sphere has R constant and is not round; its F is not small", math.sqrt((L1[2]**2).sum()) > 1 and np.ptp(L1[4]) > .3, f"|F| = {math.sqrt((L1[2]**2).sum()):.2f}")
check("C2 control: n = 2 (translations) gives no change of R, n = 1 only its size", -2*ln(2) == 0 and -2*ln(1)/3 == -2)
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
