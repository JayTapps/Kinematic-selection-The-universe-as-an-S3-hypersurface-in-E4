#!/usr/bin/env python3
"""
test_3103 -- M2 THEOREM 3.3(2) IN FULL: THE KERNEL IS THE RESTRICTION OF THE AMBIENT FIRST-ORDER TANGENT SPACE
             TO {rank D^2 F <= 1}, WITH THE EXTENSION BUILT ACROSS THE TANGENT RULINGS

Serves:
  - M2 (Definition 3.3, Lemmas 3.3a-3.3c, Theorem 3.3(2); see its Appendix V). Written for Hexagon's moderation of
    23 December 2026: the earlier proof built ambient extensions only near regular ruling points.

Conventions. R^4 with x = (x0, x1, x2, x3); S^3 the unit sphere. F0 is ruled over a convex open Omega > S^3: a smooth
submersion tau whose level sets are the slices H_t = {N(t).x = h(t)} of Omega, F0 affine on each. The three families
of [MB, Proposition 5.12] in the forms used here:
  family 1 (zonal included): F0 = g(x0) + b.x,            tau = x0,           N = e0,                     h = t;
  family 2 (cone):           F0 = v psi(x0/v), v = 1 + x1/3, tau = x0/v,     N = (1, -t/3, 0, 0)/|.|,    h = t/|.|;
  family 3 (tangent dev.):   F0 = t^2 + 2 t s over the circle (-3 + cos t, sin t), tau = t,
                             N = (cos t, sin t, 0, 0),    h = 1 - 3 cos t.

PRE-REGISTERED:
  P1 [symbolic] Lemma 3.3b: at a rank-one symmetric matrix lam n n^T (lam != 0; n = e0 and n = (1,2,2,4)/5) the
     eps-derivatives of all 2x2 minors of lam n n^T + eps U vanish iff P U P = 0, P the projector onto n-perp: the
     solution space has dimension 4 and is {n a^T + a n^T}.
  P2 [symbolic + numeric] Lemma 3.3a(1): D^2 F0 = lam N(tau) N(tau)^T with 1/lam affine on each slice, for family 2
     (psi(s) = s^2 + s^3/5, symbolic) and family 3 (numeric Hessian at 40 points: second singular value below 1e-6
     of the first, top eigenvector parallel to N(tau) to 1e-6, and 1/lam affine along a slice to 1e-6).
  P3 [numeric] Lemma 3.3a(2): for each family tau|S^3 has its extremes t_-, t_+ at points p_-, p_+ where
     |h| = 1 (to 1e-9) and H_t is tangent; |h(t)| < 1 strictly on (t_-, t_+); the Hessian of tau|S^3 at p_+- is
     definite; and on 200000 sample points of S^3 further than 0.1 from p_+-, |grad tau|S^3| stays above 1e-3.
  P4 [symbolic, family 1] Lemma 3.3c through the tangent rulings: with u = U0|S^3, U0 = a(x0) + sum b_i(x0) x_i,
     and the extension u~ = U0 + (|x|^2 - 1) Q (polynomial Q), Phi(t, r) and Psi_i(t, r) are even polynomials in r, and
     Phi^(t, 1 - t^2) = a(t), Psi^_i(t, 1 - t^2) = b_i(t) as polynomial identities in t, so the data extend through
     t = +-1 and beyond.
  P5 [numeric, families 2 and 3] Lemma 3.3c: with u = U0|S^3, U0 = A(tau) + B(tau).x and u~ = U0 + (|x|^2 - 1) Q, the
     extension U built from the symmetric formulas equals U0 at 400 points of slices with t in (t_-, t_+), including
     t within 1e-3 of t_+- (to 1e-8), and its Hessian along the slice vanishes (finite differences, below 1e-5).
  P6 [numeric] Lemma 3.3a(3): alpha = tr_gamma(D^2 F0|TS^3) = lam (1 - h^2) on Sigma_t (family 2, 200 points, 1e-10).
  P7 [symbolic] The polarised Saint-Venant identity: for arbitrary smooth F, U on R^4 the linearised Riemann tensor of
     dF (x) dU + dU (x) dF, in [MB, Proposition 5.12]'s formula, is the eps-derivative of the 2x2 minors of
     D^2(F + eps U) (all 21 components).
  C1 [control, must fail] u = x2^2 on family 1 is not affine on the latitude spheres: the U built from the symmetric
     formulas misses u on S^3 by more than 1e-2.
  C2 [control, must fail] The one-sided formula m1(t) = u~(o + r e1), without the symmetrisation, has t-derivative
     growing like (t_+ - t)^(-1/2) at the tangent ruling (ratio of derivatives at gaps 1e-4 and 1e-6 above 5): Whitney's
     even-function step is what carries the extension through t_+.

Re-posed checks: P7. It was first registered as "minus the eps-derivative", the sign printed in [MB, Proposition
5.12]'s proof, and failed on every component; MB's formula as printed gives the minors with a plus sign (the third
derivatives cancel and twice the minor is left, times one half). Re-posed with the sign the formula gives. The proof
uses only that the two vanish together, which holds with either sign.
"""
import functools
import itertools
import sys
import time
import numpy as np
import sympy as sp

print = functools.partial(print, flush=True)
T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def minors2(Mx):
    out = []
    for (i, j) in itertools.combinations(range(4), 2):
        for (k, l) in itertools.combinations(range(4), 2):
            out.append(Mx[i, k] * Mx[j, l] - Mx[i, l] * Mx[j, k])
    return out


# ------------------------------------------------------------------------------------------------- P1
print("P1  [symbolic] the tangent space of rank <= 1 at a rank-one matrix")
eps, lam = sp.symbols("epsilon lambda", nonzero=True)
us = sp.symbols("u0:10")
Usym = sp.Matrix(4, 4, lambda i, j: us[[0, 1, 2, 3, 1, 4, 5, 6, 2, 5, 7, 8, 3, 6, 8, 9][4 * i + j]])
okP1 = True
for nvec in (sp.Matrix([1, 0, 0, 0]), sp.Matrix([1, 2, 2, 4]) / 5):
    M0 = lam * nvec * nvec.T
    eqs = [sp.expand(sp.diff(m, eps).subs(eps, 0)) for m in minors2(M0 + eps * Usym)]
    eqs = [e for e in eqs if e != 0]
    A = sp.Matrix([[sp.diff(e, v) for v in us] for e in eqs])
    rank = A.rank()
    P = sp.eye(4) - nvec * nvec.T
    PUP = (P * Usym * P)
    B = sp.Matrix([[sp.diff(e, v) for v in us] for e in PUP if e != 0])
    same = (A.col_join(B)).rank() == rank == B.rank()
    okP1 = okP1 and rank == 6 and same
check("minors' eps-derivatives vanish iff P U P = 0 (solution space of dimension 10 - 6 = 4)", okP1)

# ------------------------------------------------------------------------------------------------- P2
print("P2  [symbolic + numeric] D^2 F0 = lam N N^T with 1/lam affine on slices")
x = sp.symbols("x0:4", real=True)
X = sp.Matrix(x)
v2 = 1 + x[1] / 3
tau2 = x[0] / v2
psi = lambda s: s ** 2 + s ** 3 / 5
F2 = v2 * psi(tau2)
H2 = sp.hessian(F2, x)
t = sp.symbols("t", real=True)
N2 = sp.Matrix([1, -t / 3, 0, 0])  # unnormalised normal of the slice (1 - t/3 b-direction)
# rank one: every 2x2 minor zero; and H2 parallel to N2 N2^T with factor lam*|N|^2
ok_rank = all(sp.simplify(m) == 0 for m in minors2(H2))
ratio = sp.simplify(H2[0, 0] / (N2[0] ** 2).subs(t, tau2))
ok_par = all(sp.simplify(H2[i, j] - ratio * (N2[i] * N2[j]).subs(t, tau2)) == 0 for i in range(4) for j in range(4))
# 1/ratio affine on the slice {x0 = t v2}: substitute x0 = t (1 + x1/3) and check linear in x1, x2, x3
inv_on_slice = sp.simplify((1 / ratio).subs(x[0], t * v2))
ok_aff = all(sp.simplify(sp.diff(inv_on_slice, a, b)) == 0 for a in x[1:] for b in x[1:])
fam2_ok = ok_rank and ok_par and ok_aff

# family 3, numerically
def tau3(p):
    rho = np.hypot(p[0] + 3, p[1])
    phi = np.arctan2(p[1], p[0] + 3)
    return phi - np.arccos(1 / rho)


def F3(p):
    tt = tau3(p)
    s = -(p[0] + 3) * np.sin(tt) + p[1] * np.cos(tt)
    return tt ** 2 + 2 * tt * s


def hess_fd(f, p, hh=1e-4):
    Hm = np.zeros((4, 4))
    E = np.eye(4) * hh
    for i in range(4):
        for j in range(4):
            Hm[i, j] = (f(p + E[i] + E[j]) - f(p + E[i] - E[j]) - f(p - E[i] + E[j]) + f(p - E[i] - E[j])) / (4 * hh * hh)
    return Hm


rng = np.random.default_rng(3103)
ok3 = True
worst = [0, 0, 0]
for _ in range(40):
    p = rng.normal(size=4)
    p *= rng.uniform(0.2, 1.2) / np.linalg.norm(p)
    Hm = hess_fd(F3, p)
    sv = np.linalg.svd(Hm, compute_uv=False)
    w_, V = np.linalg.eigh(Hm)
    top = V[:, np.argmax(abs(w_))]
    tt = tau3(p)
    Nn = np.array([np.cos(tt), np.sin(tt), 0, 0])
    par = 1 - abs(top @ Nn)
    # 1/lam along the slice: lam(q) for q = p + c e1(t), c in {-0.2, 0, 0.2}; second difference of 1/lam ~ 0
    e1 = np.array([-np.sin(tt), np.cos(tt), 0, 0])
    lams = [Nn @ hess_fd(F3, p + c * e1) @ Nn for c in (-0.2, 0.0, 0.2)]
    aff = abs(1 / lams[0] - 2 / lams[1] + 1 / lams[2]) / max(1e-12, abs(1 / lams[1]))
    worst = [max(worst[0], sv[1] / sv[0]), max(worst[1], par), max(worst[2], aff)]
ok3 = worst[0] < 1e-6 and worst[1] < 1e-6 and worst[2] < 1e-6
check("family 2 (symbolic) and family 3 (40 points): D^2 F0 = lam N N^T, 1/lam affine along slices", fam2_ok and ok3,
      f"family 3 worst: sv2/sv1 {worst[0]:.1e}, 1-|top.N| {worst[1]:.1e}, 1/lam curvature {worst[2]:.1e}")

# ------------------------------------------------------------------------------------------------- families (numeric)
def fam(name):
    if name == "1":
        tau = lambda p: p[..., 0]
        N = lambda tt: np.stack([np.ones_like(tt), 0 * tt, 0 * tt, 0 * tt], -1)
        h = lambda tt: tt
        E = lambda tt: [np.stack([0 * tt, 1 + 0 * tt, 0 * tt, 0 * tt], -1),
                        np.stack([0 * tt, 0 * tt, 1 + 0 * tt, 0 * tt], -1),
                        np.stack([0 * tt, 0 * tt, 0 * tt, 1 + 0 * tt], -1)]
    elif name == "2":
        tau = lambda p: p[..., 0] / (1 + p[..., 1] / 3)
        nrm = lambda tt: np.sqrt(1 + tt * tt / 9)
        N = lambda tt: np.stack([1 / nrm(tt), -tt / 3 / nrm(tt), 0 * tt, 0 * tt], -1)
        h = lambda tt: tt / nrm(tt)
        E = lambda tt: [np.stack([tt / 3 / nrm(tt), 1 / nrm(tt), 0 * tt, 0 * tt], -1),
                        np.stack([0 * tt, 0 * tt, 1 + 0 * tt, 0 * tt], -1),
                        np.stack([0 * tt, 0 * tt, 0 * tt, 1 + 0 * tt], -1)]
    else:
        def tau(p):
            rho = np.hypot(p[..., 0] + 3, p[..., 1])
            return np.arctan2(p[..., 1], p[..., 0] + 3) - np.arccos(1 / rho)
        N = lambda tt: np.stack([np.cos(tt), np.sin(tt), 0 * tt, 0 * tt], -1)
        h = lambda tt: 1 - 3 * np.cos(tt)
        E = lambda tt: [np.stack([-np.sin(tt), np.cos(tt), 0 * tt, 0 * tt], -1),
                        np.stack([0 * tt, 0 * tt, 1 + 0 * tt, 0 * tt], -1),
                        np.stack([0 * tt, 0 * tt, 0 * tt, 1 + 0 * tt], -1)]
    return tau, N, h, E


# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] tau|S^3: two nondegenerate critical points, transverse round spheres between")
S3 = rng.normal(size=(200000, 4))
S3 /= np.linalg.norm(S3, axis=1, keepdims=True)
okP3 = True
ends = {}
for name in ("1", "2", "3"):
    tau, N, h, E = fam(name)
    tv = tau(S3)
    imax, imin = int(np.argmax(tv)), int(np.argmin(tv))
    # refine the extremes by projected gradient ascent/descent on S^3
    def refine(p, sgn):
        for _ in range(4000):
            g = np.array([(tau(p + 1e-7 * e) - tau(p - 1e-7 * e)) / 2e-7 for e in np.eye(4)])
            g -= (g @ p) * p
            p = p + sgn * 0.05 * g
            p /= np.linalg.norm(p)
        return p
    pp, pm = refine(S3[imax].copy(), 1), refine(S3[imin].copy(), -1)
    tp, tm = float(tau(pp)), float(tau(pm))
    ends[name] = (tm, tp)
    ok_h = abs(abs(h(np.array(tp))) - 1) < 1e-9 and abs(abs(h(np.array(tm))) - 1) < 1e-9
    tg = np.linspace(tm, tp, 2001)[1:-1]
    ok_in = (np.abs(h(tg)) < 1).all()
    # tangential Hessian of tau|S^3 at p+-, by second differences along geodesics
    def tang_hess(p):
        B = np.linalg.svd(np.eye(4) - np.outer(p, p))[0][:, :3]
        Hm = np.zeros((3, 3))
        d = 1e-4
        exp = lambda q, w: np.cos(np.linalg.norm(w)) * q + np.sin(np.linalg.norm(w)) * w / max(np.linalg.norm(w), 1e-300)
        for i in range(3):
            for j in range(3):
                Hm[i, j] = (tau(exp(p, d * (B[:, i] + B[:, j]))) - tau(exp(p, d * (B[:, i] - B[:, j])))
                            - tau(exp(p, d * (-B[:, i] + B[:, j]))) + tau(exp(p, -d * (B[:, i] + B[:, j])))) / (4 * d * d)
        return np.linalg.eigvalsh(Hm)
    ep, em = tang_hess(pp), tang_hess(pm)
    ok_def = (ep < -1e-3).all() and (em > 1e-3).all()
    far = (np.linalg.norm(S3 - pp, axis=1) > 0.1) & (np.linalg.norm(S3 - pm, axis=1) > 0.1)
    Q = S3[far][:20000]
    G = np.stack([(tau(Q + 1e-7 * e) - tau(Q - 1e-7 * e)) / 2e-7 for e in np.eye(4)], -1)
    G -= np.sum(G * Q, axis=1, keepdims=True) * Q
    gmin = np.linalg.norm(G, axis=1).min()
    ok_f = ok_h and ok_in and ok_def and gmin > 1e-3
    okP3 = okP3 and ok_f
    print(f"      family {name}: t_- = {tm:.6f}, t_+ = {tp:.6f}; Hessians {np.round(em, 3)}, {np.round(ep, 3)};"
          f" min |grad| away from p+- = {gmin:.3e}")
check("each family: two critical points, |h| = 1 there, |h| < 1 between, definite Hessians, no other", okP3)

# ------------------------------------------------------------------------------------------------- P4
print("P4  [symbolic, family 1] the extension's data pass through the tangent rulings t = +-1")
r, s = sp.symbols("r s", real=True)
a_ = 1 + t - 2 * t ** 3 + t ** 5 / 7
b_ = [t ** 2 - 3, 2 * t ** 4 + t, sp.Rational(1, 3) - t ** 3]
U0 = a_.subs(t, x[0]) + sum(b_[i].subs(t, x[0]) * x[i + 1] for i in range(3))
Qp = x[0] * x[1] + x[2] ** 3 - sp.Rational(3, 10) * x[3] + x[0] ** 2 * x[3]
ut = U0 + (sum(xi ** 2 for xi in x) - 1) * Qp
o = sp.Matrix([t, 0, 0, 0])
ev = lambda vec: ut.subs({x[k]: vec[k] for k in range(4)}, simultaneous=True)
Phi = sp.expand((ev(o + r * sp.Matrix([0, 1, 0, 0])) + ev(o - r * sp.Matrix([0, 1, 0, 0]))) / 2)
okP4 = sp.expand(Phi - Phi.subs(r, -r)) == 0
PhiHat = sp.expand(Phi.subs(r, sp.sqrt(s)))
okP4 = okP4 and sp.expand(PhiHat.subs(s, 1 - t ** 2) - a_) == 0
for i in range(3):
    ei = sp.Matrix([0, 0, 0, 0]); ei[i + 1] = 1
    Psi = sp.expand(sp.cancel((ev(o + r * ei) - ev(o - r * ei)) / (2 * r)))
    okP4 = okP4 and sp.expand(Psi - Psi.subs(r, -r)) == 0
    okP4 = okP4 and sp.expand(sp.expand(Psi.subs(r, sp.sqrt(s))).subs(s, 1 - t ** 2) - b_[i]) == 0
check("Phi, Psi_i even polynomials in r; Phi^(t, 1 - t^2) = a(t), Psi^_i(t, 1 - t^2) = b_i(t) for all t", okP4)

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric, families 2 and 3] the extension equals U0 on the slices, and is affine on them")
A_ = lambda tt: np.sin(2 * tt) + tt ** 3
B_ = lambda tt: np.stack([np.cos(tt), tt ** 2, np.exp(tt / 2), 1 - tt], -1)
Qn = lambda p: p[..., 0] * p[..., 1] + p[..., 2] ** 3 - 0.3 * p[..., 3]


def make(name):
    tau, N, h, E = fam(name)
    U0n = lambda p: A_(tau(p)) + np.sum(B_(tau(p)) * p, -1)
    utn = lambda p: U0n(p) + (np.sum(p * p, -1) - 1) * Qn(p)

    def data(tt):
        tt = np.asarray(tt, float)
        oo = h(tt)[..., None] * N(tt)
        rr = np.sqrt(np.maximum(1 - h(tt) ** 2, 0))[..., None]
        es = E(tt)
        m = (utn(oo + rr * es[0]) + utn(oo - rr * es[0])) / 2
        g = [(utn(oo + rr * e) - utn(oo - rr * e)) / (2 * rr[..., 0]) for e in es]
        return oo, es, m, g

    def U(p):
        tt = tau(p)
        oo, es, m, g = data(tt)
        return m + sum(g[i] * np.sum(es[i] * (p - oo), -1) for i in range(3))
    return tau, N, h, E, U0n, utn, data, U


okP5 = True
for name in ("2", "3"):
    tau, N, h, E, U0n, utn, data, U = make(name)
    tm, tp = ends[name]
    ts = np.concatenate([rng.uniform(tm, tp, 360), tm + np.array([1e-3, 3e-4, 1e-4, 3e-5] * 5),
                         tp - np.array([1e-3, 3e-4, 1e-4, 3e-5] * 5)])
    oo = h(ts)[:, None] * N(ts)
    es = E(ts)
    W = sum(rng.uniform(-0.25, 0.25, (ts.size, 1)) * e for e in es)
    P = oo + W
    inside = np.abs(tau(P) - ts) < 1e-9
    err = np.max(np.abs(U(P) - U0n(P)))
    # Hessian of U along the slice directions at 40 points
    hmax = 0.0
    for k in range(40):
        p0 = P[k]
        e1, e2 = es[0][k], es[1][k]
        d = 1e-3
        f = lambda q: U(q[None, :])[0]
        hmax = max(hmax, abs(f(p0 + d * e1) - 2 * f(p0) + f(p0 - d * e1)) / d ** 2,
                   abs(f(p0 + d * (e1 + e2)) - f(p0 + d * (e1 - e2)) - f(p0 - d * (e1 - e2)) + f(p0 - d * (e1 + e2)))
                   / (4 * d * d))
    ok = inside.all() and err < 1e-8 and hmax < 1e-5
    okP5 = okP5 and ok
    print(f"      family {name}: max |U - U0| = {err:.2e} on 400 slice points (t within 3e-5 of t_+-);"
          f" max slice Hessian = {hmax:.1e}")
check("U from the symmetric formulas equals U0 on the slices and is affine on them", okP5)

# ------------------------------------------------------------------------------------------------- P6
print("P6  [numeric] alpha = lam (1 - h^2) on Sigma_t (family 2)")
F2n = sp.lambdify([x], F2, "numpy")
H2n = sp.lambdify([x], H2, "numpy")
tau, N, h, E = fam("2")
errs = []
for k in range(200):
    p = S3[k]
    Hm = np.array(H2n(p), float)
    alpha = np.trace(Hm) - p @ Hm @ p
    tt = tau(p)
    Nn = N(np.array(tt))
    lamv = Nn @ Hm @ Nn
    errs.append(abs(alpha - lamv * (1 - h(np.array(tt)) ** 2)) / max(1.0, abs(alpha)))
check("alpha = lam (1 - h^2) on 200 points of S^3", max(errs) < 1e-10, f"max rel. error {max(errs):.1e}")

# ------------------------------------------------------------------------------------------------- P7
print("P7  [symbolic] polarised Saint-Venant: linearised Riemann of dF dU + dU dF = (d/deps) minors")
Ff = sp.Function("F")(*x)
Uf = sp.Function("U")(*x)
Hs = sp.Matrix(4, 4, lambda i, j: sp.diff(Ff, x[i]) * sp.diff(Uf, x[j]) + sp.diff(Uf, x[i]) * sp.diff(Ff, x[j]))
Dt = sp.hessian(Ff + eps * Uf, x)
okP7 = True
for (i, j) in itertools.combinations(range(4), 2):
    for (k, l) in itertools.combinations(range(4), 2):
        R = sp.Rational(1, 2) * (sp.diff(Hs[i, l], x[j], x[k]) + sp.diff(Hs[j, k], x[i], x[l])
                                  - sp.diff(Hs[j, l], x[i], x[k]) - sp.diff(Hs[i, k], x[j], x[l]))
        mnr = Dt[i, k] * Dt[j, l] - Dt[i, l] * Dt[j, k]
        dm = sp.diff(mnr, eps).subs(eps, 0)
        okP7 = okP7 and sp.simplify(sp.expand(R - dm)) == 0
check("all 21 components: linRiem(dF dU + dU dF) = (d/deps) minors of D^2(F + eps U)", okP7)

# ------------------------------------------------------------------------------------------------- C1
print("C1  [control] u = x2^2 is not affine on the latitude spheres: the construction misses it")
tau1, N1, h1, E1 = fam("1")
u_bad = lambda p: p[..., 2] ** 2


def U_bad(p):
    tt = tau1(p)
    oo = h1(tt)[..., None] * N1(tt)
    rr = np.sqrt(np.maximum(1 - h1(tt) ** 2, 0))[..., None]
    es = E1(tt)
    m = (u_bad(oo + rr * es[0]) + u_bad(oo - rr * es[0])) / 2
    g = [(u_bad(oo + rr * e) - u_bad(oo - rr * e)) / (2 * rr[..., 0]) for e in es]
    return m + sum(g[i] * np.sum(es[i] * (p - oo), -1) for i in range(3))


miss = np.max(np.abs(U_bad(S3[:5000]) - u_bad(S3[:5000])))
check("control: max |U - u| on S^3 above 1e-2 for u = x2^2", miss > 1e-2, f"{miss:.3f}")

# ------------------------------------------------------------------------------------------------- C2
print("C2  [control] the one-sided formula is not smooth at the tangent ruling")
tau, N, h, E, U0n, utn, data, U = make("2")
tm, tp = ends["2"]


def m1(tt):
    tt = np.asarray(tt, float)
    oo = h(tt)[..., None] * N(tt)
    rr = np.sqrt(np.maximum(1 - h(tt) ** 2, 0))[..., None]
    return utn(oo + rr * E(tt)[0])


def m_sym(tt):
    return data(tt)[2]


def deriv(f, tt, d):
    return (f(np.array(tt + d / 2)) - f(np.array(tt - d / 2))) / d


g4, g6 = tp - 1e-4, tp - 1e-6
r1 = abs(deriv(m1, g6, 1e-8)) / abs(deriv(m1, g4, 1e-8))
r2 = abs(deriv(m_sym, g6, 1e-8)) / abs(deriv(m_sym, g4, 1e-8))
check("control: one-sided derivative grows (ratio > 5) while the symmetric one stays put (ratio < 1.1)",
      r1 > 5 and r2 < 1.1, f"one-sided ratio {r1:.2f}, symmetric ratio {r2:.4f}")

print()
print(f"{len(FAILURES)} failure(s); {time.time() - T0:.1f} s")
sys.exit(1 if FAILURES else 0)
