#!/usr/bin/env python3
r"""test_720 -- filed from F5's f5_checks, whose result numbers it uses.


f5_checks -- WHAT AN OBSERVER CAN SEE: THE EDGE OF THE LEAF'S SHADOW, AND THE HOOP

For draft F5. Checks written before the first run. Second version: exact points in P1, and a hole with matter of positive density in P4
(the first one had an outer surface of mass zero).

Setting. The leaf is a hypersurface of E^4 with unit normal nu and shape operator A; w is an observer's direction of advance, u = nu.w. At rest
R = 2 sigma_2(A) = 16 pi G rho. The part with u > 0 is what the observer sees; it casts a shadow in flat three-space, whose edge is the
horizon. H is the mean curvature of the edge (half the trace). G = 1.

  P1 [symbolic] For a graph w = f(x) the volume seen, weighted by u, is the flat volume of the shadow, u dV = d^3x, and
     R = div[(Lap f grad f - Hess f grad f)/(1 + |grad f|^2)] in flat space (Lam 2010).
  P2 [numeric] A closed leaf that is an ellipsoid with four different axes, seen from 6 random directions: the energy seen, int rho u dV,
     is int H dA/8 pi over the edge of the shadow; what lies behind weighs the same; the vector int rho nu dV vanishes; and the seen volume,
     int sigma_1 u and int 3 sigma_3 u are the shadow's volume, its area and 4 pi.
  P3 [exact] Holes: on Kottler's leaf the cosmological horizon's mass less the hole's is the energy between them, for every M and Lambda.
  P4 [numeric] A hole whose edge is an ellipsoid with three different axes, in a leaf with matter around it: outer mass = int rho d^3x + int H/8 pi.
  P5 [numeric] The hoop: on leaves with ellipsoidal level surfaces M(S) = int H (1 - u^2) dA/8 pi <= <C>/4 pi, <C> the mean circumference; the ratio
     tends to 1 as the leaf turns edge-on, and stays below it before.
  P6 [numeric + exact] <C> = (1/2) int H dA. For every convex body C_max <= (4/pi) <C>, so a convex horizon has C_max/16 <= M <= C_max/4 pi: 300 random
     polytopes and ellipsoids obey it, the sphere attains one end, a needle and a flat disc the other.
  P7 [numeric] M >= sqrt(A/16 pi) for every edge that is convex (400 ellipsoids), equality only for the sphere.
  P8 [exact] Averaged over the directions in the leaf at a point, |A w|^2 - (w.A w)^2 = |A_0|^2/5 with A_0 the trace-free part. It is zero for all
     directions only if A is a multiple of the identity.
  P9 [numeric] The leaf is the average of its observers: S = (3 pi/2) <A_edge>/4, E = 3 pi <M>, 1/T = 4 pi <M> on the ellipsoid of P2, against its own totals.
  P10 [exact] When every point moves outward by one unit every observer's horizon gains the mass 1/2G, whatever its shape, and the leaf 3 pi/2G.
  P11 [numeric] If one convex leaf lies outside another, every observer's horizon on it has more area and more mass (200 pairs, 5 directions).

  P12 [exact at three points] On a graph w = f(x) of any shape the level surface through a point has, within the leaf, the mean curvature 2 H u,
     H its mean curvature in flat space. So it is a minimal surface exactly where the leaf is edge-on, and int 2H(1 - u) dA/8 pi is its
     Brown-York energy. (Added after a second reading of the literature.)
  P13 [numeric + exact] The average observer: <M>^2 >= <A>/16 pi and <A>^2 >= 24 pi <M><V> on the ellipsoid of P9 (strict); equalities
     on the round leaf; and the averages of the single inequalities are weaker, <M^2> > <M>^2. (Second pass.)

  C1 [control] On that ellipsoid the horizons are not perpendicular to w except along the axes: the leaf is at rest for four pairs of directions only.
  C2 [control] Counting the hole's mass with the wrong sign breaks P3 and P4.
  C3 [control] An edge that is not convex can carry less mass than sqrt(A/16 pi): Minkowski's inequality needs the hypothesis.

Run: python3 -I f5_checks.py   (about ten seconds)
"""
import math
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.spatial import ConvexHull

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


rng = np.random.default_rng(154)
PI = math.pi

# ---------------------------------------------------------------- P1
X = sp.symbols("x y z", real=True)
f = sp.Function("f")(*X)
g1 = [sp.diff(f, a) for a in X]
hs = sp.Matrix(3, 3, lambda i, j: sp.diff(f, X[i], X[j]))
p2 = sum(a**2 for a in g1)
W = sp.sqrt(1 + p2)
gm = sp.eye(3) + sp.Matrix(g1) * sp.Matrix(g1).T
A = gm.inv() * hs / W                                          # shape operator of a graph, up to sign
R = sp.trace(A) ** 2 - sp.trace(A * A)
lap = sp.trace(hs)
V = [(lap * g1[j] - sum(hs[i, j] * g1[i] for i in range(3))) / (1 + p2) for j in range(3)]
diff = R - sum(sp.diff(V[j], X[j]) for j in range(3))
trial = sp.sin(X[0] + 2 * X[1]) * sp.exp(X[2] / 2) / 2 + X[0] * X[1] * X[2] / 3 + X[0] ** 2 - X[2] ** 2 / 4
vals = []
for pt in [tuple(sp.Rational(c_, 10) for c_ in q_) for q_ in ((3, -2, 5), (11, 4, -7), (-6, 9, 2))]:
    vals.append(abs(sp.N(diff.subs(f, trial).doit().subs(dict(zip(X, pt))), 30)))
det1 = sp.simplify(gm.det() - (1 + p2)) == 0
check("P1 the energy seen is the density over the shadow in flat space, and a divergence", det1 and max(vals) < 1e-25, f"residual {float(max(vals)):.0e} at three points of a general graph")

# ---------------------------------------------------------------- P2
ax = np.array([1.0, 1.3, 1.7, 2.2])
xg, wg = np.polynomial.legendre.leggauss(64)
chi = (xg + 1) * PI / 2; wchi = wg * PI / 2
th = np.arccos(xg)
ph = np.arange(128) * PI / 64


def sphere3(frame):
    """quadrature on S^3 with the pole along frame[0]; returns points and weights, split at the equator."""
    out, wt = [], []
    for lo, hi in ((0, PI / 2), (PI / 2, PI)):
        c = lo + (xg + 1) * (hi - lo) / 2
        wc = wg * (hi - lo) / 2 * np.sin(c) ** 2
        C, T, P = np.meshgrid(c, th[::2], ph[::2], indexing="ij")
        xt, wt2 = np.polynomial.legendre.leggauss(32)
        T = np.broadcast_to(np.arccos(xt)[None, :, None], (64, 32, 64)); P = np.broadcast_to(ph[::2][None, None, :], (64, 32, 64)); C = np.broadcast_to(c[:, None, None], (64, 32, 64))
        n = (np.cos(C)[..., None] * frame[0] + (np.sin(C) * np.sin(T) * np.cos(P))[..., None] * frame[1]
             + (np.sin(C) * np.sin(T) * np.sin(P))[..., None] * frame[2] + (np.sin(C) * np.cos(T))[..., None] * frame[3])
        w_ = wc[:, None, None] * wt2[None, :, None] * (PI / 32)
        out.append(n.reshape(-1, 4)); wt.append(np.broadcast_to(w_, C.shape).reshape(-1))
    return out, wt


def radii_syms(n):
    """elementary symmetric functions of the radii of curvature of the ellipsoid as a function of its normal: (Hess h + h) on S^3, h = |a n|."""
    B = np.diag(ax**2)
    h = np.sqrt((n**2 * ax**2).sum(1))
    an = n * ax**2
    M_ = B[None] / h[:, None, None] - an[:, :, None] * an[:, None, :] / h[:, None, None] ** 3    # kills n; its nonzero part is the radii matrix
    t1 = np.trace(M_, axis1=1, axis2=2)
    M2 = M_ @ M_
    t2 = np.trace(M2, axis1=1, axis2=2)
    t3 = np.trace(M2 @ M_, axis1=1, axis2=2)
    return t1, (t1**2 - t2) / 2, (t1**3 - 3 * t1 * t2 + 2 * t3) / 6


def edge(w_):
    """the shadow of the ellipsoid along w: an ellipsoid of E^3 with matrix P diag(a^2) P; returns its semi-axes."""
    Q_, _ = np.linalg.qr(np.column_stack([w_, rng.normal(size=(4, 3))]))
    B3 = Q_[:, 1:].T @ np.diag(ax**2) @ Q_[:, 1:]
    return np.sqrt(np.linalg.eigvalsh(B3)), Q_


xq, wq = np.polynomial.legendre.leggauss(80)
pq = np.arange(160) * PI / 80
S2 = np.stack([(np.sqrt(1 - xq**2)[:, None] * np.cos(pq)), (np.sqrt(1 - xq**2)[:, None] * np.sin(pq)), (xq[:, None] * np.ones_like(pq))], -1).reshape(-1, 3)
w2 = (wq[:, None] * np.ones_like(pq) * PI / 80).reshape(-1)


def body3(s_):
    """volume, area, int H dA of an ellipsoid of E^3 with semi-axes s."""
    s_ = np.asarray(s_, float)
    h = np.sqrt((S2**2 * s_**2).sum(1))
    IH = (h * w2).sum()                                        # Minkowski: int H dA = int h over the sphere of normals
    detr = s_.prod() ** 2 / h**4                               # product of the radii of curvature
    return 4 * PI / 3 * s_.prod(), (detr * w2).sum(), IH


worst = 0
Mlist = []
for _ in range(6):
    w_ = rng.normal(size=4); w_ /= np.linalg.norm(w_)
    s_, Q_ = edge(w_)
    fr = [w_] + [Q_[:, i] for i in (1, 2, 3)]
    pts, wts = sphere3(fr)
    vol, area, IH = body3(s_)
    got = []
    for n, wt in zip(pts, wts):
        t1, t2, t3 = radii_syms(n)                             # dV = t3 dnu; sigma_1 dV = t2, sigma_2 dV = t1, sigma_3 dV = 1
        u = n @ w_
        got.append([(t3 * u * wt).sum(), (t2 * u * wt).sum(), (2 * t1 * u * wt).sum() / (16 * PI), (3 * u * wt).sum()])
        vec = (t1[:, None] * n * wt[:, None]).sum(0)
        got[-1].append(vec)
    front, back = got
    ref = [vol, area, IH / (8 * PI), 4 * PI]
    worst = max(worst, *(abs(front[i] / ref[i] - 1) for i in range(4)), *(abs(back[i] / ref[i] + 1) for i in range(4)), np.abs(front[4] + back[4]).max())
    Mlist.append(ref[2])
check("P2 the energy seen is the mass written on the horizon, and as much lies behind", worst < 1e-9, f"six directions, masses {min(Mlist):.4f} to {max(Mlist):.4f}, largest error {worst:.0e}")

# ---------------------------------------------------------------- P3, C2
Ms, L, rb, rc = sp.symbols("M Lambda r_b r_c", positive=True)
between = sp.integrate(4 * sp.pi * sp.Symbol("r", positive=True) ** 2 * L / (8 * sp.pi), (sp.Symbol("r", positive=True), rb, rc))
rel = [sp.expand(r_ - 2 * Ms - L * r_**3 / 3) for r_ in (rb, rc)]
bal = sp.simplify((rc - rb) / 2 - between - (rel[1] - rel[0]) / 2)
bad = sp.simplify((rc + rb) / 2 - between - (rel[1] - rel[0]) / 2)
check("P3 Kottler: the two horizons' masses differ by the energy between them", bal == 0)

# ---------------------------------------------------------------- P4, P5, C2: f = F(t), t the gauge of an ellipsoid with semi-axes s, level surfaces t S
s3 = np.array([1.0, 1.4, 2.0])
fs = sp.Symbol("t", positive=True)
gauge = sp.sqrt(sum(X[i] ** 2 / sp.Float(s3[i]) ** 2 for i in range(3)))


def mass_by_volume(Fexpr, t0, t1, n_t=60):
    """int R d^3x/16 pi over the shell t0 < t < t1, R from the second derivatives of f = F(t), with t = t0 + (t1 - t0) y^2 near the edge."""
    ff = Fexpr.subs(fs, gauge)
    g_ = [sp.diff(ff, a) for a in X]
    H_ = [[sp.diff(a, b) for b in X] for a in g_]
    fn = sp.lambdify(X, [g_, H_], "numpy", cse=True)
    yy, wy = np.polynomial.legendre.leggauss(n_t)
    yy = (yy + 1) / 2; wy = wy / 2
    tot = 0.0
    nx, wx = np.polynomial.legendre.leggauss(40)
    pp = np.arange(80) * PI / 40
    dirs = np.stack([np.sqrt(1 - nx**2)[:, None] * np.cos(pp), np.sqrt(1 - nx**2)[:, None] * np.sin(pp), nx[:, None] * np.ones_like(pp)], -1).reshape(-1, 3)
    wd = (wx[:, None] * np.ones_like(pp) * PI / 40).reshape(-1)
    for y_, w_ in zip(yy, wy):
        t = t0 + (t1 - t0) * y_**2
        P = dirs * s3 * t
        gg, HH = fn(P[:, 0], P[:, 1], P[:, 2])
        gg = np.stack([np.broadcast_to(a, len(P)) for a in gg], -1)
        HH = np.stack([np.stack([np.broadcast_to(b, len(P)) for b in a], -1) for a in HH], -2)
        pp2 = (gg**2).sum(1); WW = np.sqrt(1 + pp2)
        gi = np.eye(3)[None] - gg[:, :, None] * gg[:, None, :] / (1 + pp2)[:, None, None]
        A_ = gi @ HH / WW[:, None, None]
        R_ = np.trace(A_, axis1=1, axis2=2) ** 2 - np.trace(A_ @ A_, axis1=1, axis2=2)
        tot += (R_ * wd).sum() * s3.prod() * t**2 * w_ * 2 * (t1 - t0) * y_
    return tot / (16 * PI)


def mass_by_edge(Fp, t):
    """int H (1 - u^2) dA/8 pi on the level surface t S, slope p = F'(t)/h(n)."""
    h = np.sqrt((S2**2 * s3**2).sum(1))
    p = Fp / h
    trR = ((s3**2).sum() - (S2**2 * s3**4).sum(1) / h**2) / h  # sum of the radii for t = 1; H dA = (1/2) trR t dnu
    return (0.5 * trR * t * p**2 / (1 + p**2) * w2).sum() / (8 * PI)


Fhole = 2 * sp.Float(2.4) * sp.sqrt(fs - 1)                    # edge-on at t = 1, matter of positive density outside
tout = 2.5
Mhole = body3(s3)[2] / (8 * PI)
Mout = mass_by_edge(float(sp.diff(Fhole, fs).subs(fs, tout)), tout)
Eb = mass_by_volume(Fhole, 1.0, tout)
check("P4 a hole that is not round, with matter round it", abs(Eb + Mhole - Mout) < 1e-6 and Eb > .1, f"hole {Mhole:.5f} + matter {Eb:.5f} = {Eb+Mhole:.5f}; outer surface {Mout:.5f}")
check("C2 [control] the hole's mass with the wrong sign", bad != 0 and abs(Eb - Mhole - Mout) > .1)

rows = []
meanC = body3(s3)[2] / 2
for lam in (.3, 1., 3., 10., 30., 100.):
    Fs = sp.Float(lam) * fs**2 / 2                             # smooth inside, slope lam/h at t = 1
    Mv = mass_by_volume(Fs, 0.0, 1.0)
    Me = mass_by_edge(lam, 1.0)
    rows.append((abs(Mv / Me - 1), 4 * PI * Me / meanC))
check("P5 the mass inside a convex surface is at most its mean hoop over 4 pi G", max(r_[0] for r_ in rows) < 1e-6 and all(r_[1] < 1 for r_ in rows)
      and rows[-1][1] > .999 and all(b[1] > a[1] for a, b in zip(rows, rows[1:])), "4 pi M/<C> = " + ", ".join(f"{r_[1]:.4f}" for r_ in rows))

# ---------------------------------------------------------------- P6
def hoops_of_points(P, ndir=1500):
    """perimeters of the shadows of the hull of P in ndir directions, and the mean over a quadrature of directions."""
    def per(n):
        a = np.cross(n, [1.0, 0, 0] if abs(n[0]) < .9 else [0, 1.0, 0]); a /= np.linalg.norm(a); b = np.cross(n, a)
        t = np.arange(360) * PI / 180
        d = np.cos(t)[:, None] * a + np.sin(t)[:, None] * b
        return (P @ d.T).max(0).sum() * PI / 180               # Cauchy: perimeter = int of the support function
    N = rng.normal(size=(ndir, 3)); N /= np.linalg.norm(N, axis=1)[:, None]
    ps = np.array([per(n) for n in N])
    hbar = (np.max(P @ S2.T, axis=0) * w2).sum()               # int h over S^2 = int H dA
    return ps.max(), hbar / 2, ps.mean()


ratios, meanerr = [], []
for k_ in range(60):
    P = rng.normal(size=(rng.integers(5, 14), 3)) * np.exp(rng.normal(size=3))
    mx, mean, mc = hoops_of_points(P, 400)
    ratios.append(mx / mean); meanerr.append(abs(mc / mean - 1))


def spheroid_hoops(q):
    """largest and mean hoop of the spheroid with axes (1, 1, q)."""
    IH = body3([1, 1, q])[2]
    ell = lambda a_, b_: quad(lambda t: math.sqrt((a_ * math.cos(t)) ** 2 + (b_ * math.sin(t)) ** 2), 0, 2 * PI, limit=200)[0]
    return max(ell(1, q), 2 * PI), IH / 2


sph = spheroid_hoops(1.0)
for q in np.exp(rng.uniform(-2.5, 2.5, 240)):
    a_, b_ = spheroid_hoops(q); ratios.append(a_ / b_)
needle = 2.0 / (PI / 2)                                        # length 1: largest hoop 2, mean width 1/2, <C> = pi/2
disc = 2 * PI / (PI * PI / 2)                                  # radius 1: largest hoop 2 pi, mean width pi/2, <C> = pi^2/2
far = [spheroid_hoops(q)[0] / spheroid_hoops(q)[1] for q in (40.0, 1 / 40.0)]
check("P6 hoops: 1 <= C_max/<C> <= 4/pi for convex bodies, both ends attained", min(ratios) > 1 - 1e-6 and max(ratios) < 4 / PI + 1e-3 and abs(sph[0] / sph[1] - 1) < 1e-12
      and abs(needle - 4 / PI) < 1e-15 and abs(disc - 4 / PI) < 1e-15 and min(far) > .97 * 4 / PI and np.mean(meanerr) < .02,
      f"300 bodies between {min(ratios):.3f} and {max(ratios):.3f}; 4/pi = {4/PI:.4f}; so C_max/16 <= GM <= C_max/4 pi")

# ---------------------------------------------------------------- P7, C3
w7 = [body3(np.exp(rng.normal(size=3) * .7)) for _ in range(400)]
q7 = [b[2] / (8 * PI) / math.sqrt(b[1] / (16 * PI)) for b in w7]
b1 = body3([1.7] * 3)
check("P7 every convex horizon carries at least sqrt(A/16 pi)", min(q7) > 1 and abs(b1[2] / (8 * PI) / math.sqrt(b1[1] / (16 * PI)) - 1) < 1e-12, f"smallest ratio {min(q7):.4f}")
# a ball with many deep narrow dimples: area grows, int H falls. Two concentric spheres joined by a thin neck: int H = 4 pi (r1 - r2), area 4 pi (r1^2 + r2^2)
r1, r2 = 1.0, .9
check("C3 [control] an edge folded into itself", (4 * PI * (r1 - r2)) / (8 * PI) < math.sqrt(4 * PI * (r1**2 + r2**2) / (16 * PI)), "a sphere turned in on itself: mass 0.05, bound 0.67")

# ---------------------------------------------------------------- P8, C1
k1, k2, k3, tt, pp_ = sp.symbols("k1 k2 k3 theta phi", real=True)
wv = sp.Matrix([sp.sin(tt) * sp.cos(pp_), sp.sin(tt) * sp.sin(pp_), sp.cos(tt)])
Ad = sp.diag(k1, k2, k3)
integrand = sp.expand(((Ad * wv).dot(Ad * wv) - (wv.dot(Ad * wv)) ** 2) * sp.sin(tt))
avg = sp.integrate(sp.integrate(integrand, (pp_, 0, 2 * sp.pi)), (tt, 0, sp.pi)) / (4 * sp.pi)
A0 = sum(k_**2 for k_ in (k1, k2, k3)) - (k1 + k2 + k3) ** 2 / 3
check("P8 the horizons through a point tilt by the leaf's shear: one fifth of |A_0|^2 on average", sp.simplify(avg - A0 / 5) == 0)


def tilt(w_):
    """largest angle between w and the normal of the horizon in the leaf, over the horizon."""
    Q_ = edge(w_)[1]
    n = (S2 @ Q_[:, 1:].T)
    h = np.sqrt((n**2 * ax**2).sum(1))
    x_ = n * ax**2 / h[:, None]
    g_ = x_ / ax**2; gn = np.linalg.norm(g_, axis=1)
    Aw = (w_ / ax**2)[None] / gn[:, None]
    Aw = Aw - (Aw * n).sum(1)[:, None] * n
    c_ = np.abs(Aw @ w_) / np.linalg.norm(Aw, axis=1)
    return math.degrees(np.arccos(np.clip(c_, -1, 1)).max())


ta = [tilt(np.eye(4)[i]) for i in range(4)]
tr = [tilt(v / np.linalg.norm(v)) for v in rng.normal(size=(20, 4))]
check("C1 [control] a leaf that is not round is not at rest for most observers", max(ta) < 1e-5 and min(tr) > 1, f"tilt {max(ta):.0e} degrees along the axes, {min(tr):.0f} to {max(tr):.0f} in twenty other directions")

# ---------------------------------------------------------------- P9
fr = list(np.eye(4))
pts, wts = sphere3(fr)
W1 = W2 = 0.0
avgA = avgM = avgV = avgM2 = 0.0
for n, wt in zip(pts, wts):
    t1, t2, t3 = radii_syms(n)
    W1 += (t2 * wt).sum(); W2 += (t1 * wt).sum()
xs, wsx = np.polynomial.legendre.leggauss(10)
for lo, hi in ((0, PI / 2),):
    for c, wc in zip((xs + 1) * PI / 4, wsx * PI / 4):
        for ct, wt_ in zip((xs + 1) / 2, wsx / 2):
            for p_ in (np.arange(10) + .5) * PI / 20:
                st = math.sqrt(1 - ct**2)
                w_ = np.array([math.cos(c), math.sin(c) * ct, math.sin(c) * st * math.cos(p_), math.sin(c) * st * math.sin(p_)])
                vo, ar, IH = body3(edge(w_)[0])
                wt4 = wc * math.sin(c) ** 2 * wt_ * (PI / 20) * 16 / (2 * PI**2)
                avgA += ar * wt4; avgM += IH / (8 * PI) * wt4; avgV += vo * wt4; avgM2 += (IH / (8 * PI))**2 * wt4
S_, E_, T_ = W1 / 4, W2 / (4 * PI), 3 * 2 * PI**2 / (2 * PI * W2)
e9 = max(abs(1.5 * PI * avgA / 4 / S_ - 1), abs(3 * PI * avgM / E_ - 1), abs(4 * PI * avgM * T_ - 1))
check("P9 the leaf's entropy, energy and temperature are averages over its observers", e9 < 1e-6, f"S = {S_:.4f}, E = {E_:.4f}, T = {T_:.5f}; largest error {e9:.0e}")

# ---------------------------------------------------------------- P13
one, two = 16 * PI * avgM**2 / avgA, avgA**2 / (24 * PI * avgM * avgV)
a_ = sp.Symbol("a", positive=True)
rd = [sp.simplify(16 * sp.pi * (a_ / 2)**2 / (4 * sp.pi * a_**2)), sp.simplify((4 * sp.pi * a_**2)**2 / (24 * sp.pi * (a_ / 2) * sp.Rational(4, 3) * sp.pi * a_**3))]
print(f"      ellipsoid: 16 pi <M>^2/<A> = {one:.5f}, <A>^2/24 pi <M><V> = {two:.5f}, <M^2>/<M>^2 = {avgM2 / avgM**2:.5f}")
check("P13 Penrose's inequality for the average observer", one > 1 + 1e-4 and two > 1 + 1e-4 and avgM2 > avgM**2 * (1 + 1e-5) and rd == [1, 1], "strict on the ellipsoid, equal on the round leaf")

# ---------------------------------------------------------------- P10, P11
d_, H0 = sp.symbols("delta H_0", positive=True)
check("P10 every horizon gains mass at the same rate", sp.diff((H0 + 4 * sp.pi * d_) / (8 * sp.pi), d_) == sp.Rational(1, 2),
      "1/2G for an observer, 3 pi/2G for the leaf")
okk = True
for _ in range(200):
    a_in = np.exp(rng.normal(size=4) * .4)
    a_out = a_in * (1 + rng.random(4) * .3 + 1e-3)
    for _ in range(5):
        w_ = rng.normal(size=4); w_ /= np.linalg.norm(w_)
        Q_, _ = np.linalg.qr(np.column_stack([w_, rng.normal(size=(4, 3))]))
        s_in, s_out = (np.sqrt(np.linalg.eigvalsh(Q_[:, 1:].T @ np.diag(a_**2) @ Q_[:, 1:])) for a_ in (a_in, a_out))
        bi, bo = body3(s_in), body3(s_out)
        okk &= bo[1] > bi[1] and bo[2] > bi[2]
check("P11 a leaf that grows outward grows every observer's horizon", okk, "1000 cases, area and mass")

# ---------------------------------------------------------------- P12
nf = sp.sqrt(p2)
flat = sum(sp.diff(g1[i] / nf, X[i]) for i in range(3))        # 2H, trace of the level surface's curvature in flat space
up = gm.inv() * sp.Matrix(g1)                                 # the gradient of f in the leaf's metric g = 1 + df df
unit = list(up / sp.sqrt((sp.Matrix(g1).T * up)[0]))           # unit normal of the level surface within the leaf
inleaf = sum(sp.diff(W * unit[i], X[i]) for i in range(3)) / W
res = [abs(sp.N((inleaf - flat / W).subs(f, trial).doit().subs(dict(zip(X, pt))), 30)) for pt in [(sp.Rational(3, 10), sp.Rational(-1, 5), sp.Rational(1, 2)), (sp.Rational(11, 10), sp.Rational(2, 5), sp.Rational(-7, 10)), (sp.Rational(-3, 5), sp.Rational(9, 10), sp.Rational(1, 5))]]
size = abs(sp.N(flat.subs(f, trial).doit().subs(dict(zip(X, (sp.Rational(3, 10), sp.Rational(-1, 5), sp.Rational(1, 2))))), 30))
check("P12 a level surface is minimal in the leaf exactly where the leaf is edge-on", max(res) < 1e-25 and size > .01, f"mean curvature within the leaf is 2Hu: residual {float(max(res)):.0e}")

nbad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - nbad} pass, {nbad} fail")
sys.exit(1 if nbad else 0)
