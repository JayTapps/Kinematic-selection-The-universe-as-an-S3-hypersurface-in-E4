#!/usr/bin/env python3
r"""test_721 -- filed from F6's f6_checks, whose result numbers it uses.


f6_checks -- ONE WALL AND GENERAL RELATIVITY'S FOUR SINGULARITIES

For draft F6. Checks written before the first run.

Setting. The wall: no wavenumber above Lambda on the leaf, ell = 1/Lambda. G Lambda^2 = 6 pi, sigma = Lambda^4/16 pi^2, m_P^2 = 1/G. The cap:
rho < sigma. A leaf at rest has R = 16 pi G rho. <C> is the mean circumference of a convex surface, int H dA = 2 <C>.

  P1 [exact] The cap is the wall's curvature: 6 Lambda^2/16 pi G = sigma, so R < 6 Lambda^2 on a leaf at rest is rho < sigma; a round leaf of radius ell has
     exactly the ceiling density.
  P2 [numeric] Bernstein: 300 random graphs with wavenumbers up to Lambda, scaled to a largest slope s, have no curvature above s Lambda at any of
     the points tried, in any direction; and R <= 6 s^2 Lambda^2 there.
  P3 [exact + numeric] The bound is sharp: w = (s/Lambda) cos(Lambda |x|) has all its wavenumbers equal to Lambda (it is the Lambda-derivative of
     sin(Lambda r)/r, the transform of a shell), slope s |sin Lambda r|, and at its centre three curvatures s Lambda and density s^2 sigma.
  P4 [exact] A horizon round matter: the hoop 4 pi G M = <C>, M <= sigma V and Urysohn V <= (4 pi/3)(<C>/2 pi)^3 give <C> >= 2 pi ell and
     M >= ell/2G = 2 M_end, where S = 1/6 and T = Lambda/4 pi for the round one.
  P5 [numeric] 500 convex bodies (ellipsoids and polytopes): Urysohn holds, and the horizon of that shape filled to the ceiling density has
     M >= ell/2G.
  P6 [exact] Matter at the ceiling density seen by an observer has V <= (2/3) ell^2 <C>: a ball has R <= ell, a long thread a radius <= ell/sqrt 3, a wide
     sheet of radius R a thickness <= (pi/3) ell^2/R.
  P7 [numeric] 200 closed leaves (ellipsoids with four axes) with R <= 6 Lambda^2 everywhere: energy >= 3 pi/2G ell, volume >= 2 pi^2 ell^3; the round leaf of
     radius ell attains both.
  P8 [exact] Friedmann: rho < sigma gives (1 + adot^2)/a^2 < Lambda^2, so a > ell however fast the leaf grows. In Planck lengths ell = 0.2303 and
     sqrt 8 ell = 0.6515. The leaf of radius ell: S = pi/4, E = Lambda/4, T = Lambda/2 pi; its observers' horizons have S = 1/6 and M = ell/2G.
  P9 [exact + numeric] Falling dust: on its flat leaves rho < sigma gives 2Gm/R < (Lambda R)^2, so a trapped sphere has R > ell and m > ell/2G.
  P10 [exact] The two ends: shape on S^3(a) needs Lambda a >= sqrt 8, on a horizon of radius r it needs Lambda r >= sqrt 6. The hole with r = sqrt 6 ell
     has S = 1; M_end has r = ell/2, S = 1/24, M/T = 1/12, T = Lambda/2 pi, the temperature of the leaf of radius ell. M = T at S = 1/2.
  P11 [exact] On the turn about a horizon, a circle of radius 1/kappa, the first mode that varies has wavenumber kappa: it fits iff M >= M_end.
  P12 [exact] The falling star's ladder: g(x) > 0 with g = 2x^2/5 + 3x^4/7 + ..., dE/dS = 1/2 pi a_in, and Delta S > 4 pi G M^2 at r = 2GM.

  C1 [control] A graph of wavenumber 2 Lambda with the same slope breaks P2's bound, and one of slope 2 breaks it too.
  C2 [control] Without the cap a horizon can be as small as one likes: a ball of density 100 sigma closes at ell/10.
  C3 [control] With any other G Lambda^2 the wall's curvature and the kernel's cap are two different densities.

Run: python3 -I f6_checks.py
"""
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


rng = np.random.default_rng(134)
PI = math.pi
Lam, r, s = sp.symbols("Lambda r s", positive=True)
G = 6 * sp.pi / Lam**2
sigma = Lam**4 / (16 * sp.pi**2)
ell = 1 / Lam

# ---------------------------------------------------------------- P1, C3
check("P1 the ceiling density is the wall's curvature", sp.simplify(6 * Lam**2 / (16 * sp.pi * G) - sigma) == 0 and sp.simplify(6 / ell**2 / (16 * sp.pi * G) - sigma) == 0
      and sp.simplify(8 * sp.pi * G * sigma / 3 - Lam**2) == 0, "R = 6 Lambda^2 is rho = sigma")
g_ = sp.Symbol("g", positive=True)
check("C3 [control] the two caps agree for one value of G Lambda^2 only", sp.solve(sp.Eq(6 * Lam**2 / (16 * sp.pi * g_ / Lam**2), sigma), g_) == [6 * sp.pi], "6 pi")


# ---------------------------------------------------------------- P2, C1 (Lambda = 1)
def graph(nw, kmax):
    k = rng.normal(size=(nw, 3)); k *= (kmax * rng.random(nw) ** (1 / 3) / np.linalg.norm(k, axis=1))[:, None]
    if rng.random() < .5:
        k *= (kmax / np.linalg.norm(k, axis=1))[:, None]
    return k, rng.normal(size=nw) / nw, rng.uniform(0, 2 * PI, nw)


def jets(k, c, ph, X):
    a = X @ k.T + ph
    g = -(np.sin(a) * c) @ k
    H = -np.einsum("pn,ni,nj->pij", np.cos(a) * c, k, k)
    return g, H


def curvatures(g, H):
    p2 = (g**2).sum(1); W = np.sqrt(1 + p2)
    gi = np.eye(3)[None] - g[:, :, None] * g[:, None, :] / (1 + p2)[:, None, None]
    A = gi @ H / W[:, None, None]
    tr = np.trace(A, axis1=1, axis2=2)
    return np.abs(np.linalg.eigvals(A).real).max(1), tr**2 - np.trace(A @ A, axis1=1, axis2=2)


def largest_slope(k, c, ph, n=4000, box=40.0):
    X = rng.uniform(-box, box, (n, 3))
    g, H = jets(k, c, ph, X)
    best = X[np.argsort(-(g**2).sum(1))[:30]]
    for _ in range(200):                                       # climb the slope from the best points
        g, H = jets(k, c, ph, best)
        best = best + 1.0 * np.einsum("pij,pj->pi", H, g) / np.maximum(np.linalg.norm(g, axis=1), 1e-12)[:, None] / np.abs(c).sum()
    g2, _ = jets(k, c, ph, best)
    return math.sqrt(max((g**2).sum(1).max(), (g2**2).sum(1).max()))


worst = worstR = 0
for _ in range(300):
    k, c, ph = graph(int(rng.integers(1, 7)), 1.0)
    S = largest_slope(k, c, ph, n=3000)
    c = c * rng.uniform(.2, .99) / S
    S = largest_slope(k, c, ph, n=3000)
    kk, R = curvatures(*jets(k, c, ph, rng.uniform(-40, 40, (3000, 3))))
    worst = max(worst, kk.max() / S); worstR = max(worstR, R.max() / (6 * S**2))
check("P2 a leaf under the wall is nowhere more curved than Lambda", worst <= 1 + 1e-6 and worstR <= 1 + 1e-6, f"300 random graphs: largest curvature {worst:.4f} of slope x Lambda, largest R {worstR:.4f} of 6 slope^2 Lambda^2")
X1 = np.linspace(-10, 10, 4001)[:, None] * np.array([[1.0, 0, 0]])
k2, R2 = curvatures(*jets(np.array([[2.0, 0, 0]]), np.array([.45]), np.array([0.0]), X1))
k3, R3 = curvatures(*jets(np.array([[1.0, 0, 0]]), np.array([2.0]), np.array([0.0]), X1))
check("C1 [control] above the wall, or steeper than the ceiling", k2.max() > 1.7 and k3.max() > 1.9, f"wavenumber 2 Lambda at slope 0.9: {k2.max():.2f} Lambda; slope 2: {k3.max():.2f} Lambda")

# ---------------------------------------------------------------- P3
w = s / Lam * sp.cos(Lam * r)
shell = sp.simplify(sp.diff(sp.sin(Lam * r) / r, Lam) - sp.cos(Lam * r)) == 0
lap = sp.diff(w, r, 2) + 2 * sp.diff(w, r) / r
helm = sp.simplify((sp.diff(sp.sin(Lam * r) / r, r, 2) + 2 * sp.diff(sp.sin(Lam * r) / r, r) / r) + Lam**2 * sp.sin(Lam * r) / r) == 0
k_rad = sp.limit(-sp.diff(w, r, 2), r, 0); k_tan = sp.limit(-sp.diff(w, r) / r, r, 0)
p = sp.diff(w, r)
rho = sp.diff(r * p**2 / (1 + p**2), r) * 2 / r**2 / (16 * sp.pi * G)
rho0 = sp.simplify(sp.limit(rho, r, 0))
check("P3 the bound is sharp: a leaf at rest can come as near to the ceiling density as one likes", shell and helm and sp.simplify(k_rad - s * Lam) == 0 and sp.simplify(k_tan - s * Lam) == 0
      and sp.simplify(rho0 - s**2 * sigma) == 0 and sp.simplify(sp.Abs(p) - s * sp.Abs(sp.sin(Lam * r))) == 0, "w = (s/Lambda) cos(Lambda r): centre density s^2 sigma")

# ---------------------------------------------------------------- P4, C2
C = sp.Symbol("C", positive=True)
V_max = 4 * sp.pi / 3 * (C / (2 * sp.pi)) ** 3
C_min = sp.solve(sp.Eq(C, 4 * sp.pi * G * sigma * V_max), C)
Mmin = sp.simplify(C_min[0] / (4 * sp.pi * G))
Mend = 1 / (4 * G * Lam)
S_of = lambda M: sp.simplify(4 * sp.pi * G * M**2)
T_of = lambda M: sp.simplify(1 / (8 * sp.pi * G * M))
check("P4 the lightest horizon matter can make", len(C_min) == 1 and sp.simplify(C_min[0] - 2 * sp.pi * ell) == 0 and sp.simplify(Mmin - ell / (2 * G)) == 0 and sp.simplify(Mmin - 2 * Mend) == 0
      and S_of(Mmin) == sp.Rational(1, 6) and sp.simplify(T_of(Mmin) - Lam / (4 * sp.pi)) == 0, "M = ell/2G = 2 M_end, hoop 2 pi ell, S = 1/6")
R_ = sp.Symbol("R", positive=True)
Rc = sp.solve(sp.Eq(2 * sp.pi * R_, 4 * sp.pi * G * 100 * sigma * 4 * sp.pi / 3 * R_**3), R_)
check("C2 [control] without the cap", sp.simplify(Rc[0] - ell / 10) == 0, "a ball of 100 sigma closes at ell/10")

# ---------------------------------------------------------------- P5
xq, wq = np.polynomial.legendre.leggauss(64)
pq = np.arange(128) * PI / 64
S2 = np.stack([np.sqrt(1 - xq**2)[:, None] * np.cos(pq), np.sqrt(1 - xq**2)[:, None] * np.sin(pq), xq[:, None] * np.ones_like(pq)], -1).reshape(-1, 3)
w2 = (wq[:, None] * np.ones_like(pq) * PI / 64).reshape(-1)
from scipy.spatial import ConvexHull
bodies = []
for i in range(500):
    if i % 2:
        a = np.exp(rng.normal(size=3) * .8)
        V, IH = 4 * PI / 3 * a.prod(), (np.sqrt((S2**2 * a**2).sum(1)) * w2).sum()
    else:
        P = rng.normal(size=(int(rng.integers(5, 60)), 3)) * np.exp(rng.normal(size=3) * .5)
        V, IH = ConvexHull(P).volume, (np.max(P @ S2.T, axis=0) * w2).sum()
    bodies.append((V, IH / 2))
ury = [V / (4 * PI / 3 * (c / 2 / PI) ** 3) for V, c in bodies]
# scale t of the shape at which it is a horizon filled to sigma: t c = 4 pi G sigma t^3 V, with Lambda = 1: 4 pi G sigma = 3/2; mass over ell/2G is t c/2 pi
mass = [math.sqrt(c / (1.5 * V)) * c / (2 * PI) for V, c in bodies]
check("P5 no shape does better than the ball", max(ury) < 1 and min(mass) > 1, f"500 bodies: largest volume {max(ury):.4f} of Urysohn's bound, lightest horizon {min(mass):.4f} ell/2G")

# ---------------------------------------------------------------- P6
L_, h_ = sp.symbols("L h", positive=True)
bound = lambda C_: sp.Rational(2, 3) * ell**2 * C_
ball = sp.solve(sp.Eq(4 * sp.pi / 3 * R_**3, bound(2 * sp.pi * R_)), R_)
thread = sp.solve(sp.Eq(sp.pi * R_**2 * L_, bound(sp.pi * L_ / 2)), R_)
sheet = sp.solve(sp.Eq(sp.pi * R_**2 * h_, bound(sp.pi**2 * R_ / 2)), h_)
check("P6 how large a visible piece at the ceiling density can be", sp.simplify(ball[0] - ell) == 0 and sp.simplify(thread[0] - ell / sp.sqrt(3)) == 0 and sp.simplify(sheet[0] - sp.pi * ell**2 / (3 * R_)) == 0
      and sp.simplify(4 * sp.pi * G * sigma - sp.Rational(3, 2) * Lam**2) == 0, "ball ell, thread ell/sqrt 3, sheet (pi/3) ell^2/R")

# ---------------------------------------------------------------- P7 (Lambda = 1)
c3, wc3 = np.polynomial.legendre.leggauss(24)
ch = (c3 + 1) * PI / 2; wch = wc3 * PI / 2 * np.sin(ch) ** 2
CH, TH, PH = np.meshgrid(ch, c3, np.arange(24) * PI / 12, indexing="ij")
WW = (wch[:, None, None] * wc3[None, :, None] * PI / 12 * np.ones_like(CH)).reshape(-1)
N3 = np.stack([np.cos(CH), np.sin(CH) * TH, np.sin(CH) * np.sqrt(1 - TH**2) * np.cos(PH), np.sin(CH) * np.sqrt(1 - TH**2) * np.sin(PH)], -1).reshape(-1, 4)


def leaf(a):
    """volume, int sigma_2 dV and the largest sigma_2 of the ellipsoid with semi-axes a."""
    h = np.sqrt((N3**2 * a**2).sum(1)); an = N3 * a**2
    M = np.diag(a**2)[None] / h[:, None, None] - an[:, :, None] * an[:, None, :] / h[:, None, None] ** 3
    t1 = np.trace(M, axis1=1, axis2=2); M2 = M @ M; t2 = np.trace(M2, axis1=1, axis2=2); t3 = np.trace(M2 @ M, axis1=1, axis2=2)
    e3 = (t1**3 - 3 * t1 * t2 + 2 * t3) / 6                    # product of the radii; sigma_2 = e1/e3
    sig2 = t1 / e3
    a_ = np.sort(a)                                            # the largest sigma_2 sits at the tip of the longest axis: k_i = a_4/a_i^2
    k = a_[3] / a_[:3] ** 2
    return 2 * (PI**2 / 2 * a.prod()) * 0 + (e3 * WW).sum(), (t1 * WW).sum(), max(sig2.max(), k[0] * k[1] + k[0] * k[2] + k[1] * k[2])


Es, Vs = [], []
for _ in range(200):
    a = np.exp(rng.normal(size=4) * .35)
    v, W2, m2 = leaf(a)
    t = math.sqrt(m2 / 3)                                      # scale so that the largest sigma_2 is 3 Lambda^2
    Es.append(t * W2 / (6 * PI**2)); Vs.append(t**3 * v / (2 * PI**2))
v, W2, m2 = leaf(np.ones(4))
check("P7 no closed leaf at rest is lighter or smaller than the round one of radius ell", min(Es) > 1 and min(Vs) > 1 and abs(W2 / (6 * PI**2) - 1) < 1e-10 and abs(v / (2 * PI**2) - 1) < 1e-10 and abs(m2 - 3) < 1e-10,
      f"200 leaves: least energy {min(Es):.3f}, least volume {min(Vs):.3f} of the round one")

# ---------------------------------------------------------------- P8
adot, a = sp.symbols("adot a", positive=True)
fried = sp.simplify(8 * sp.pi * G * sigma / 3)
lP = sp.sqrt(G)
W1_, W2_ = 6 * sp.pi**2 * ell**2, 6 * sp.pi**2 * ell
S0, E0 = sp.simplify(W1_ / (4 * G)), sp.simplify(W2_ / (4 * sp.pi * G))
check("P8 the smallest leaf", fried == Lam**2 and abs(float(ell / lP) - .230329) < 1e-6 and abs(float(sp.sqrt(8) * ell / lP) - .651470) < 1e-6 and S0 == sp.pi / 4 and sp.simplify(E0 - Lam / 4) == 0
      and sp.simplify(3 / (4 * G * E0) - Lam / (2 * sp.pi)) == 0 and sp.simplify(4 * sp.pi * ell**2 / (4 * G)) == sp.Rational(1, 6), f"ell = {float(ell/lP):.4f}, first shape at {float(sp.sqrt(8)*ell/lP):.4f} Planck lengths; S = pi/4, T = Lambda/2 pi")

# ---------------------------------------------------------------- P9
ok = True; closest = 9
for _ in range(400):
    x = np.linspace(0, 6, 6001)[1:]
    prof = np.clip(np.interp(x, np.sort(rng.uniform(0, 6, 12)), rng.random(12) ** rng.uniform(.2, 3)), 0, 1)      # rho/sigma
    m2R = np.cumsum(prof * x**2) * (x[1] - x[0]) * 3 / x       # 2Gm/R = (8 pi G sigma) int prof x^2/x, with 8 pi G sigma = 3
    ok &= bool(np.all(m2R <= x**2 * (1 + 2e-3) + 2e-3))
    tr_ = x[m2R >= 1]
    if len(tr_):
        closest = min(closest, tr_.min()); ok &= tr_.min() > 1 - 2e-3
check("P9 falling dust traps nothing smaller than ell", ok and sp.simplify(8 * sp.pi * G * sigma - 3 * Lam**2) == 0, f"400 profiles under the cap; smallest trapped sphere {closest:.3f} ell")

# ---------------------------------------------------------------- P10, P11
M6 = sp.sqrt(6) * ell / (2 * G)
MT = 1 / sp.sqrt(8 * sp.pi * G)
check("P10 the two ends", [l * (l + 2) for l in (0, 1, 2)] == [0, 3, 8] and [l * (l + 1) for l in (0, 1, 2)] == [0, 2, 6] and S_of(M6) == 1 and sp.simplify(M6 - 2 * sp.sqrt(6) * Mend) == 0
      and sp.simplify(2 * G * Mend - ell / 2) == 0 and S_of(Mend) == sp.Rational(1, 24) and sp.simplify(Mend / T_of(Mend)) == sp.Rational(1, 12) and sp.simplify(T_of(Mend) - Lam / (2 * sp.pi)) == 0
      and S_of(MT) == sp.Rational(1, 2) and sp.simplify(MT - T_of(MT)) == 0, f"M_end = {float(Mend/sp.sqrt(1/G)):.4f} m_P, lightest made {float(Mmin/sp.sqrt(1/G)):.4f}, one nat {float(M6/sp.sqrt(1/G)):.4f}")
M_ = sp.Symbol("M", positive=True)
kap = 1 / (4 * G * M_)
check("P11 the turn about the horizon has a mode under the wall down to M_end", sp.simplify(sp.solve(sp.Eq(kap, Lam), M_)[0] - Mend) == 0 and sp.simplify(kap / (2 * sp.pi) - T_of(M_)) == 0, "2 pi T <= Lambda")

# ---------------------------------------------------------------- P12
x = sp.Symbol("x", positive=True)
g = 2 / sp.sqrt(1 - x**2) - 3 * (sp.asin(x) - x * sp.sqrt(1 - x**2)) / x**3
ser = sp.series(g, x, 0, 6).removeO()
M0 = sp.Symbol("M_0", positive=True)                           # G M
C1_, C2_ = 48 * sp.pi * M0**2 / x**4, 12 * sp.pi * M0 / x
dEdS = sp.simplify((C2_ / (4 * sp.pi)) / (C1_ / 4)); ain = 2 * M0 / x**3
gn = sp.lambdify(x, g, "mpmath")
mp.mp.dps = 30
dS = mp.quad(lambda t: 48 * mp.pi / t**4 * gn(t) / 4, [mp.mpf(1) / 2, mp.mpf(3) / 4, 1])           # from r = 8GM (x = 1/2) to 2GM, in units G M^2
check("P12 the falling star's ladder", sp.simplify(ser - (sp.Rational(2, 5) * x**2 + sp.Rational(3, 7) * x**4)) == 0 and all(gn(mp.mpf(i) / 100) > 0 for i in range(1, 100)) and sp.simplify(dEdS - 1 / (2 * sp.pi * ain)) == 0
      and dS > 4 * mp.pi, f"entropy gained from r = 8GM to 2GM: {mp.nstr(dS, 5)} GM^2, against the hole's {mp.nstr(4*mp.pi, 5)}")

nbad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - nbad} pass, {nbad} fail")
sys.exit(1 if nbad else 0)
