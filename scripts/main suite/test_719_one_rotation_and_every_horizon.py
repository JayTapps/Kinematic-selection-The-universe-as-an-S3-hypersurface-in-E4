#!/usr/bin/env python3
r"""test_719 -- filed from F4's f4_checks, whose result numbers it uses.


f4_checks -- ONE ROTATION: TIME, HORIZONS AND HEAT (THE TEMPERATURE FROM THE SHAPE OF THE LEAF)

For draft F4. Checks written before the first run; the non-round horizon of P5 was tried once in a scratch calculation first.

Setting. The leaf Sigma is a hypersurface of E^4 with unit normal nu and shape operator A = d nu; w is the observer's direction of advance,
u = nu . w. A horizon S is a closed component of {u = 0}. H and K are the mean and Gauss curvature of S in flat three-space, rho the
matter density, R = 16 pi G rho = 2 sigma_2(A). G = 1 in the checks.

  P1 [symbolic] Stationary paths. The squared distance along the path is periodic in imaginary proper time for uniform acceleration in a
     line and for no other class: constant drift, rotation with and without a boost, and the null rotation all leave a remainder.
  P2 [exact] One law: hbar c/k_B = 2.29 mm K, and the circles of the paper's table.
  P3 [symbolic] On any leaf grad u = A w^T; along {u = 0} w is parallel (its derivative is u A T = 0). For the Flamm leaf N = u, Hess N = N Ric, and
     A w = -w/4M at the throat.
  P4 [exact] T = |1 - 2 G int rho dA| / int H dA returns f'(r_h)/4 pi for Schwarzschild, Reissner-Nordstrom, both horizons of
     Schwarzschild-de Sitter, and de Sitter; the sign inside tells a black hole's horizon from a cosmological one, and zero is extremal.
  P5 [numeric] A leaf whose horizon is an ellipsoid with three different axes, and one whose horizon has a bump: with curvature kappa along w
     the formula returns kappa/2 pi to 1e-10. Every number is computed from the embedding.
  P6 [exact] With clocks slowed by a constant F on the horizon the round case is Visser's formula exp(-phi)(1 - 8 pi G rho r^2)/4 pi r.
  P7 [exact] Empty space at the horizon: K = 2 kappa H is R_1 + R_2 = 1/kappa. In terms of the support function (Lap + 2)(h - 1/2kappa) = 0, whose
     solutions are l = 1 only, so S is a round sphere. Then 1/kappa = 2r = 4GM.
  P8 [numeric] With rho >= 0 the temperature is at most 1/sqrt(4 pi A) (400 random ellipsoids and curvatures).
  P9 [exact] A horizon with a handle: int K = 0, so the temperature would be negative for rho >= 0 (torus of revolution, int H = 2 pi^2 R > 0).
  P10 [exact] The horizon's ladder: with S = A/4G and M = int H/8 pi G, moving every point out by the same distance gives dM/dS = 1/int H for a
     general convex body; M - 2TS vanishes only for the round sphere; M T = 1/8 pi G. The leaf's own law of G1, T = 3 W_3/2 pi W_2, is the same
     ratio (last total over the one before, with Steiner's factor) one dimension up, and on S^3(l) the two agree: 1/2 pi l.
  P11 [exact] In d dimensions kappa sigma_1 = sigma_2 gives (d - 2)/2r on a sphere; only for d = 3 is int sigma_2 the same for every shape.
  P12 [numeric] Near every horizon T_local = 1/2 pi rho, rho the distance on the leaf; at rho = 1/Lambda it is Lambda/2 pi.
  P13 [exact+numeric] The ball: the inversion takes B(R) to the half {x > 0}, the centre line to the circle of radius R and the turn
      back to (R^2 - r^2)/2R along the advance on the leaf, so T(r) = R/pi(R^2 - r^2), 1/pi R at the centre and 1/2 pi d near the edge;
      and (12) with the wall sqrt(6 pi)/l_P gives 230 years of proper time at 1 g.

  C1 [control] A leaf that is not a mirror image about {w = const}: w is not normal to {u = 0} and the formula fails.
  C2 [control] Without the matter term the formula fails on Reissner-Nordstrom; the horizon's own great circle gives twice the temperature.
  C3 [control] A closed surface of constant H that is round satisfies P7; an ellipsoid does not (R_1 + R_2 varies).
  C4 [control] In four dimensions int sigma_2 over a two-parameter family of ellipsoids changes.

Run: python3 -I f4_checks.py   (about ten seconds)
"""
import math
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


rng = np.random.default_rng(179)
pi = sp.pi

# ---------------------------------------------------------------- P1
s, a, k, v, Om, r = sp.symbols("s a k v Omega r", positive=True)
I = sp.I
D = {                                                          # x(s) - x(0) squared, time part negative
    "line": -4 / a**2 * sp.sinh(a * s / 2) ** 2,
    "line with drift": -4 * r**2 * sp.sinh(k * s / 2) ** 2 + v**2 * s**2,
    "line with rotation": -4 * a**2 * sp.sinh(k * s / 2) ** 2 + 4 * r**2 * sp.sin(Om * s / 2) ** 2,
    "circle": -(1 + v**2) * s**2 + 4 * r**2 * sp.sin(Om * s / 2) ** 2,
    "null rotation": -(s**2) - a**2 * s**4 / 12,
    "rest": -(s**2),
}
shift = {"line": 2 * pi / a, "line with drift": 2 * pi / k, "line with rotation": 2 * pi / k}
rem = {}
for n_, d_ in D.items():
    b_ = shift.get(n_, sp.symbols("beta", positive=True))
    rem[n_] = sp.simplify(sp.expand((d_.subs(s, s + I * b_) - d_).rewrite(sp.exp)))
ok = rem["line"] == 0 and all(rem[n_] != 0 for n_ in D if n_ != "line")
# growth argument for the general period: polynomial or sin parts on the imaginary axis are not periodic
num = {n_: complex(rem[n_].subs({s: .7, a: 1.1, k: .9, v: .4, Om: .8, r: .6, sp.symbols("beta", positive=True): 2.3}).evalf()) for n_ in D}
check("P1 only the path in a line closes in imaginary time", ok and all(abs(num[n_]) > 1e-3 for n_ in D if n_ != "line"),
      "remainders " + ", ".join(f"{n_} {abs(z):.2g}" for n_, z in num.items()))

# ---------------------------------------------------------------- P2
hb, c, kB, G = 1.054571817e-34, 299792458.0, 1.380649e-23, 6.6743e-11
hck = hb * c / kB
Msun, ly = 1.98841e30, 9.4607e15
L_sun = 8 * math.pi * G * Msun / c**2
L_g = 2 * math.pi * c**2 / 9.80665
ell = 1.64e26
check("P2 one law, hbar c/k_B over the length", abs(hck - 2.2898e-3) < 1e-6 and abs(L_sun / 37.11e3 - 1) < 1e-3 and abs(hck / L_sun / 6.17e-8 - 1) < 1e-3
      and abs(L_g / ly - 6.09) < .02 and abs(hck / L_g / 3.98e-20 - 1) < 3e-3,
      f"{hck*1e3:.3f} mm K; Sun's mass {L_sun/1e3:.1f} km, {hck/L_sun*1e9:.1f} nK; 1 g: {L_g/ly:.2f} light years, {hck/L_g:.2e} K; "
      f"l = {ell/ly/1e9:.1f} Gly: {hck/(2*math.pi*ell):.1e} K")

# ---------------------------------------------------------------- P3
z, th, ph, M = sp.symbols("z theta phi M", positive=True)
R = 2 * M + z**2 / (8 * M)
X = sp.Matrix([R * sp.sin(th) * sp.cos(ph), R * sp.sin(th) * sp.sin(ph), R * sp.cos(th), z])
q = (z, th, ph)
J = X.jacobian(q)
g = sp.simplify(J.T * J)
Rp = sp.diff(R, z)
nu = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th), -Rp]) / sp.sqrt(1 + Rp**2)
II = sp.simplify(J.T * nu.jacobian(q))
A = sp.simplify(g.inv() * II)
u = -nu[3]                                                     # positive for z > 0
wT = g.inv() * J.T * sp.Matrix([0, 0, 0, -1])                  # tangential part of the direction with u = nu.w
gradu = g.inv() * sp.Matrix([sp.diff(u, y) for y in q])
ok1 = sp.simplify(gradu - A * wT) == sp.zeros(3, 1)
ginv = g.inv()
Gam = [[[sp.simplify(sum(ginv[i, l] * (sp.diff(g[l, j], q[m]) + sp.diff(g[l, m], q[j]) - sp.diff(g[j, m], q[l])) / 2 for l in range(3))) for m in range(3)]
        for j in range(3)] for i in range(3)]
Hess = sp.Matrix(3, 3, lambda i, j: sp.diff(u, q[i], q[j]) - sum(Gam[l][i][j] * sp.diff(u, q[l]) for l in range(3)))
Ric = sp.simplify(sp.trace(A) * II - II * ginv * II)           # Gauss's equation in flat space
ok2 = sp.simplify(Hess - u * Ric) == sp.zeros(3, 3) and sp.simplify(sp.trace(ginv * Ric)) == 0
ok3 = sp.simplify(A[0, 0].subs(z, 0) + 1 / (4 * M)) == 0
DwT = sp.Matrix(3, 3, lambda i, j: sp.diff(wT[i], q[j]) + sum(Gam[i][j][l] * wT[l] for l in range(3)))
ok4 = sp.simplify(DwT + u * A) == sp.zeros(3, 3)
check("P3 grad u = A w, w parallel where u = 0, and on the Flamm leaf Hess N = N Ric with N = u", ok1 and ok2 and ok3 and ok4, "A(w, w) = -1/4M at the throat")

# ---------------------------------------------------------------- P4
rh, Q, Lam, el = sp.symbols("r_h Q Lambda_c l", positive=True)
x = sp.symbols("x", positive=True)


def law(rho_, r_):
    return (1 - 2 * rho_ * 4 * pi * r_**2) / (4 * pi * r_)     # int H dA = 4 pi r


cases = {}
f = 1 - 2 * M / x + Q**2 / x**2
Mh = sp.solve(f.subs(x, rh), M)[0]
cases["RN"] = sp.simplify(sp.diff(f, x).subs(x, rh).subs(M, Mh) / (4 * pi) - law(Q**2 / (8 * pi * rh**4), rh))
cases["Schwarzschild"] = sp.simplify(sp.diff(f.subs(Q, 0), x).subs(x, 2 * M) / (4 * pi) - law(0, 2 * M))
fk = 1 - 2 * M / x - Lam * x**2 / 3
Mk = sp.solve(fk.subs(x, rh), M)[0]
kott = sp.diff(fk, x).subs(x, rh).subs(M, Mk) / (4 * pi)
cases["Kottler"] = sp.simplify(kott - law(Lam / (8 * pi), rh))
cases["de Sitter"] = sp.simplify(-law(3 / (8 * pi * el**2), el) - 1 / (2 * pi * el))
ext = sp.simplify(law(Q**2 / (8 * pi * rh**4), rh).subs(rh, Q)) == 0 and sp.simplify(law(Lam / (8 * pi), rh).subs(rh, 1 / sp.sqrt(Lam))) == 0
roots = np.roots([-0.02 / 3, 0, 1, -2 * 0.5])                  # Lambda = .02, M = .5
hor = sorted(z_.real for z_ in roots if z_.real > 0)
signs = [float(law(0.02 / (8 * math.pi), r_)) for r_ in hor]
check("P4 one formula for four holes and de Sitter", all(e_ == 0 for e_ in cases.values()) and ext and signs[0] > 0 > signs[1],
      f"zero at extremality and at Nariai; Kottler's two horizons at r = {hor[0]:.3f}, {hor[1]:.3f} have signs + and -")

# ---------------------------------------------------------------- P5, C1
wv = sp.symbols("w", real=True)


def surface(kind):
    if kind == "ellipsoid":
        return sp.Matrix([1.0 * sp.sin(th) * sp.cos(ph), 1.3 * sp.sin(th) * sp.sin(ph), 1.7 * sp.cos(th)])
    rad = 1 + sp.Rational(1, 12) * (3 * sp.cos(th) ** 2 - 1) + sp.Rational(1, 20) * sp.sin(th) ** 3 * sp.cos(3 * ph)
    return rad * sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])


def leaf_numbers(kind, kap, skew=0.0, N=48):
    """integrals over {w = 0} of a leaf bending with curvature kap along w; skew adds a term odd in w."""
    y = surface(kind)
    n = y.diff(th).cross(y.diff(ph))
    n = n / sp.sqrt(n.dot(n))
    prof = sp.Float(kap) * wv**2 / 2 + sp.Rational(1, 9) * wv**4 * sp.cos(th) ** 2
    Y = sp.Matrix([*(y + prof * n), wv + skew * wv * sp.cos(th)]) + skew * wv * sp.Matrix([*(y.diff(th)), 0])
    vs = (th, ph, wv)
    d1 = [Y.diff(p_).subs(wv, 0) for p_ in vs]
    d2 = [[Y.diff(p_).diff(p2).subs(wv, 0) for p2 in vs] for p_ in vs]
    F1 = sp.lambdify((th, ph), [list(e_) for e_ in d1], "numpy", cse=True)
    F2 = sp.lambdify((th, ph), [[list(e_) for e_ in row] for row in d2], "numpy", cse=True)
    xg, wg = np.polynomial.legendre.leggauss(N)
    IH = IK = IR = Ar = 0.0
    kk, off = [], 0.0
    for t_, wt in zip(np.arccos(xg), wg):
        for p_ in np.arange(2 * N) * math.pi / N:
            E = np.array(F1(t_, p_), float)
            _, _, Vt = np.linalg.svd(E)
            nn = Vt[3]                                         # unit normal of the leaf in E^4
            pos = np.array([math.sin(t_) * math.cos(p_), math.sin(t_) * math.sin(p_), math.cos(t_), 0])
            nn = nn * np.sign(nn @ pos)
            G_ = E @ E.T
            H_ = -np.einsum("ijk,k->ij", np.array(F2(t_, p_), float), nn)
            A_ = np.linalg.solve(G_, H_)
            s2 = (np.trace(A_) ** 2 - np.trace(A_ @ A_)) / 2
            dA = math.sqrt(np.linalg.det(G_[:2, :2])) / math.sin(t_) * wt * math.pi / N
            B = np.linalg.solve(G_[:2, :2], H_[:2, :2])
            IH += np.trace(B) / 2 * dA; IK += np.linalg.det(B) * dA; IR += s2 * dA; Ar += dA
            ew = E[2] / np.linalg.norm(E[2])
            kk.append(H_[2, 2] / G_[2, 2]); off = max(off, abs(nn[3]), np.abs(E[:2] @ np.array([0, 0, 0, 1.0])).max(), np.abs(G_[:2, 2]).max())
    return dict(H=IH, K=IK, rho=IR / (8 * math.pi), A=Ar, kap=(min(kk), max(kk)), off=off)


out = []
for kind, kap in (("ellipsoid", .21), ("bumpy", .3)):
    d_ = leaf_numbers(kind, kap)
    out.append((abs((1 - 2 * d_["rho"]) / d_["H"] / (kap / (2 * math.pi)) - 1), abs(d_["K"] / (4 * math.pi) - 1), d_["off"], d_["kap"][1] - d_["kap"][0]))
check("P5 horizons that are not round", all(o[0] < 1e-9 and o[1] < 1e-9 and o[2] < 1e-12 and o[3] < 1e-10 for o in out),
      "relative errors " + ", ".join(f"{o[0]:.0e}" for o in out))
d_ = leaf_numbers("ellipsoid", .21, skew=.3)
check("C1 [control] a leaf that is not a mirror image about the horizon", abs((1 - 2 * d_["rho"]) / d_["H"] / (.21 / (2 * math.pi)) - 1) > 1e-2 and d_["off"] > 1e-2,
      f"off by {abs((1 - 2*d_['rho'])/d_['H']/(.21/(2*math.pi)) - 1):.0%}")

# ---------------------------------------------------------------- P6
phi, m = sp.Function("phi"), sp.Function("m")
rho_s = sp.diff(m(x), x) / (4 * pi * x**2)
# metric -e^{-2 phi} b dt^2 + dx^2/b, b = 1 - 2m/x: kappa = sqrt(b) dN/dx at b = 0, N = e^{-phi} sqrt(b), which is e^{-phi} b'/2
kap = sp.exp(-phi(x)) * sp.diff(1 - 2 * m(x) / x, x) / 2
val = sp.simplify((kap / (2 * pi)).subs(sp.diff(m(x), x), sp.Symbol("mp")).subs(m(x), x / 2) - sp.exp(-phi(x)) * (1 - 8 * pi * (sp.Symbol("mp") / (4 * pi * x**2)) * x**2) / (4 * pi * x))
check("P6 slowed clocks: Visser's formula for a round horizon", val == 0)

# ---------------------------------------------------------------- P7, C3
k1, k2, kp = sp.symbols("k1 k2 kappa", positive=True)
eq = sp.simplify((k1 * k2 - kp * (k1 + k2)) / (k1 * k2 * kp) - (1 / kp - 1 / k1 - 1 / k2)) == 0
l_ = sp.symbols("l", integer=True, nonnegative=True)
kern = [n_ for n_ in range(60) if 2 - n_ * (n_ + 1) == 0]


def radii_sum(a_, b_, c_, n_=400):
    zz = rng.normal(size=(n_, 3)); zz /= np.linalg.norm(zz, axis=1)[:, None]
    P = zz * np.array([a_, b_, c_])
    q_ = P / np.array([a_, b_, c_]) ** 2
    nn_ = np.linalg.norm(q_, axis=1)
    K_ = 1 / (a_ * b_ * c_) ** 2 / nn_**4
    H2 = (a_**2 + b_**2 + c_**2 - (P**2).sum(1)) / ((a_ * b_ * c_) ** 2 * nn_**3)
    return H2 / K_                                             # (k1 + k2)/(k1 k2)


sph, elli = radii_sum(2, 2, 2), radii_sum(1, 1.3, 1.7)
check("P7 empty space makes the horizon a round sphere of radius 1/2 kappa", eq and kern == [1] and np.ptp(sph) < 1e-12 and abs(sph[0] - 4) < 1e-12,
      "R_1 + R_2 = 1/kappa = 2r = 4GM")
check("C3 [control] on an ellipsoid the sum of the radii varies", np.ptp(elli) > .5, f"{elli.min():.2f} to {elli.max():.2f}")

# ---------------------------------------------------------------- P8
xg, wg = np.polynomial.legendre.leggauss(60)
pp = np.arange(120) * math.pi / 60


def ell_int(a_, b_, c_):
    st = np.sqrt(1 - xg**2)[:, None]
    P = np.stack([a_ * st * np.cos(pp), b_ * st * np.sin(pp), c_ * xg[:, None] * np.ones_like(pp)])
    q_ = np.stack([P[0] / a_**2, P[1] / b_**2, P[2] / c_**2])
    n_ = np.sqrt((q_**2).sum(0))
    dA = a_ * b_ * c_ * n_ * wg[:, None] * math.pi / 60
    K_ = 1 / (a_ * b_ * c_) ** 2 / n_**4
    H_ = (a_**2 + b_**2 + c_**2 - (P**2).sum(0)) / (2 * (a_ * b_ * c_) ** 2 * n_**3)
    return dA.sum(), (H_ * dA).sum(), (K_ / (2 * H_)).min()


worst = 0
for _ in range(400):
    ax_ = np.exp(rng.normal(size=3) * .5)
    Ar, IH, kmax = ell_int(*ax_)
    kap_ = rng.uniform(0, 1) * kmax                             # rho >= 0 everywhere needs kappa <= min K/2H
    worst = max(worst, kap_ / (2 * math.pi) * math.sqrt(4 * math.pi * Ar), kmax / (2 * math.pi) * IH)
Ar, IH, kmax = ell_int(1.5, 1.5, 1.5)
check("P8 with matter of positive density no horizon is warmer than the round empty one of its area", worst <= 1 + 1e-9
      and abs(kmax / (2 * math.pi) * math.sqrt(4 * math.pi * Ar) - 1) < 1e-10, f"largest T sqrt(4 pi A) = {worst:.4f}; 1 for the sphere")

# ---------------------------------------------------------------- P9
Rt, rt = 3.0, 1.0
IHt = quad(lambda t_: 0.5 * (1 / rt + math.cos(t_) / (Rt + rt * math.cos(t_))) * rt * (Rt + rt * math.cos(t_)) * 2 * math.pi, 0, 2 * math.pi)[0]
IKt = quad(lambda t_: math.cos(t_) / (rt * (Rt + rt * math.cos(t_))) * rt * (Rt + rt * math.cos(t_)) * 2 * math.pi, 0, 2 * math.pi)[0]
check("P9 no horizon with a handle", abs(IKt) < 1e-10 and abs(IHt - 2 * math.pi**2 * Rt) < 1e-9, f"int K = 0, int H = {IHt:.2f} = 2 pi^2 R")

# ---------------------------------------------------------------- P10
A0, H0, dl = sp.symbols("A0 H0 delta", positive=True)
Ad = A0 + 2 * H0 * dl + 4 * pi * dl**2                         # Steiner in E^3: A' = 2 int H, (int H)' = int K = 4 pi
Hd = H0 + 4 * pi * dl
Md, Sd = Hd / (8 * pi), Ad / 4
T_l = sp.simplify(sp.diff(Md, dl) / sp.diff(Sd, dl) - 1 / Hd)
defect = sp.simplify(Md - 2 * Sd / Hd - (Hd**2 - 4 * pi * Ad) / (8 * pi * Hd))
Ar, IH, _ = ell_int(1, 1.3, 1.7)
w3, w2 = 2 * pi**2, 6 * pi**2 * el                              # the round leaf's last two totals
leafT = sp.simplify(3 * w3 / (2 * pi * w2) - 1 / (2 * pi * el))
horT = sp.simplify(-law(3 / (8 * pi * el**2), el) - 1 / (2 * pi * el))
check("P10 the horizon's ladder and the leaf's have one temperature law", T_l == 0 and defect == 0 and IH**2 - 4 * math.pi * Ar > .1
      and leafT == 0 and horT == 0, f"dM/dS = 1/int H; the defect of M = 2TS on an ellipsoid {(IH**2 - 4*math.pi*Ar)/(8*math.pi*IH):.4f}")

# ---------------------------------------------------------------- P11, C4
dd = sp.symbols("d", positive=True)
tang = sp.simplify(((dd - 1) * (dd - 2) / 2 / r**2) / ((dd - 1) / r) - (dd - 2) / (2 * r))


def int_sigma2_rev(a_, c_):
    """int sigma_2 over the ellipsoid of revolution in E^4 (three-dimensional surface): x in R^3 semi-axis a, z semi-axis c."""
    def fn(t_):
        s_, c0 = math.sin(t_), math.cos(t_)
        W = math.sqrt(a_**2 * c0**2 + c_**2 * s_**2)
        km, kr = a_ * c_ / W**3, c_ / (a_ * W)
        return (2 * km * kr + kr**2) * W * 4 * math.pi * (a_ * s_) ** 2
    return quad(fn, 0, math.pi, limit=200)[0]


vals = [int_sigma2_rev(1, c_) for c_ in (1, 1.5, 2)]
check("P11 (d - 2)/2r in d dimensions", tang == 0)
check("C4 [control] one dimension up int sigma_2 depends on the shape", abs(vals[0] - 6 * math.pi**2) < 1e-8 and vals[2] - vals[0] > 5, ", ".join(f"{v_:.2f}" for v_ in vals))

# ---------------------------------------------------------------- P12
def tloc(rp_, rm_, dist):
    """T_local 2 pi rho at distance rho = dist from the horizon r = rp of f = (r - rp)(r - rm)/r^2; r = rp + t^2 on the way."""
    dis = lambda y: quad(lambda t_: 2 * (rp_ + t_**2) / math.sqrt(rp_ - rm_ + t_**2), 0, y)[0]
    y = brentq(lambda y_: dis(y_) - dist, 1e-9, 5.0)
    N_ = y * math.sqrt(rp_ - rm_ + y**2) / (rp_ + y**2)
    return (rp_ - rm_) / (2 * rp_**2) / (2 * math.pi) / N_ * 2 * math.pi * dist


v1, v2 = tloc(400.0, 0.0, 1.0), tloc(300.0, 100.0, 1.0)
check("P12 near every horizon T_local = 1/2 pi rho", abs(v1 - 1) < 1e-4 and abs(v2 - 1) < 1e-4, f"ratios {v1:.6f} (Schwarzschild), {v2:.6f} (charged)")

# ---------------------------------------------------------------- P13
Rb, xb, yb, wb, db = sp.symbols("R x y w d", real=True)
Rb = sp.Symbol("R", positive=True)
den = (xb + Rb)**2 + yb**2 + wb**2
img = sp.Matrix([2 * Rb**2 * (xb + Rb) / den - Rb, 2 * Rb**2 * yb / den, 2 * Rb**2 * wb / den])
on_line = sp.simplify((img[0]**2 + img[2]**2).subs({xb: 0, yb: 0}) - Rb**2)
half = sp.simplify(img[0].subs(wb, 0) - Rb * (Rb**2 - xb**2 - yb**2) / ((xb + Rb)**2 + yb**2))
vel = sp.Matrix([wb * xb / Rb, wb * yb / Rb, (Rb**2 - xb**2 - yb**2 + wb**2) / (2 * Rb)])
push = img.jacobian([xb, yb, wb]) * vel - sp.Matrix([-img[2], 0, img[0]])
Tball = Rb / (sp.pi * (Rb**2 - xb**2))
edge = sp.limit(2 * sp.pi * db * Tball.subs(xb, Rb - db), db, 0)
ok = on_line == 0 and half == 0 and sp.simplify(push) == sp.zeros(3, 1) and sp.simplify(1 / (2 * sp.pi * vel[2].subs({wb: 0, yb: 0})) - Tball) == 0
lP, c_l, yr = 1.616255e-35, 2.99792458e8, 3.15576e7
Lam_a = math.sqrt(6 * math.pi) / lP * c_l**2
years = 2 * math.log(2 * Lam_a / 9.81) * c_l / 9.81 / yr
check("P13 the ball's temperature, and the detector's 230 years at 1 g", ok and edge == 1 and Tball.subs(xb, 0) == 1 / (sp.pi * Rb) and abs(years - 230) < 2,
      f"map, circle and flow exact; {years:.1f} years")

# ---------------------------------------------------------------- C2
rp, rm = 3.0, 1.0
true = (rp - rm) / (4 * math.pi * rp**2)
check("C2 [control] each term is needed", abs(1 / (4 * math.pi * rp) / true - 1) > .3 and abs((1 - rp * rm / rp**2) / (4 * math.pi * rp) / true - 1) < 1e-12
      and abs(1 / (2 * math.pi * 2.0) / (1 / (8 * math.pi)) - 2) < 1e-12,
      "no matter term: off by 50%; the horizon's own great circle in place of 1/kappa: off by two")

bad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - bad} pass, {bad} fail")
sys.exit(1 if bad else 0)
