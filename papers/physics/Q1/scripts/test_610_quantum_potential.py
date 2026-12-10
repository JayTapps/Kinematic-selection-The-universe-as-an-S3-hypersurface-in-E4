#!/usr/bin/env python3
"""
test_610 -- THE QUANTUM POTENTIAL ON AN EMBEDDED HYPERSURFACE: ONE JACOBIAN, THREE STANDARD CONSEQUENCES (QUANTUM PRESSURE,
            ENTROPY PRODUCTION, UNCERTAINTY), AND ITS GEOMETRY: EXACT GRAPHS, SHELLS WITH A DOPPLER DIPOLE, FOLDS THAT ARE
            NOT NODES, AND THE DENT CHANNEL

For Q1 (draft sections 2-5 and Appendix V).

Conventions. hbar = m = 1, so Q = -(1/2) Delta_g sqrt(rho)/sqrt(rho) and the Fisher information is
J = int |grad rho|^2_g/rho dV_g. Laplace-Beltrami Delta_g f = |g|^{-1/2} d_i(|g|^{1/2} g^{ij} d_j f). Densities are
taken with respect to the hypersurface's own volume dV_g.

PRE-REGISTERED:
  P1 [numeric] de Bruijn on the unit S^3: for the heat flow d_t rho = Delta rho with rho_0 = (1 + 0.5 U_1 + 0.3 U_2 +
     0.2 U_3)(cos chi)/(2 pi^2) (U_l Chebyshev, zonal), dH/dt = J at t = 0.05 and t = 0.2 (H = -int rho ln rho; central
     difference against direct quadrature of J, 1e-8 relative).
  P2 [numeric] Stam / Heisenberg in one dimension: with <p^2> = J/4 for real psi = sqrt(rho), Delta x Delta p >= 1/2,
     with equality for the Gaussian (1e-10) and strict inequality for a two-bump mixture and for sech^2 (margin > 1e-3).
  P3 [numeric] On the exact radial graph r = 1 + eps cos 2chi over S^3 (eps = 0.3), with its full induced metric
     (r^2 + r'^2) dchi^2 + r^2 sin^2 chi dOmega^2, int rho Q_g dV_g = (1/8) int |grad rho|_g^2/rho dV_g for
     rho propto 1 + 0.4 cos chi + 0.2 cos 3chi (1e-10): the identity at finite amplitude.
  P4 [exact] Shells: on the quasi-spherical Szekeres slice g = H^2 dr^2 + (Phi/E)^2 (dp^2 + dq^2) (k = 0), Phi = r,
     E = (S/2)((p^2 + q^2)/S^2 + 1), S = e^{w r}, H = Phi' - Phi E'/E, the Laplace-Beltrami operator computed from the
     metric acts on the shell-uniform amplitude A = r so that Q = -(1/2) Delta_g A/A = -1/r^2 + (3/2)(w/r) z + O(w^2),
     with z defined by E'/E = -w z + O(w^2): the angular part is the shells' Doppler dipole.
  P5 [exact] A fold y = x^2 pushes a smooth density forward to f(0)/sqrt(y) (y > 0); its flat quantum potential is
     -5/(32 y^2); with the branch metric dx^2 = dy^2/(4y) the same density is uniform with respect to dV_g and Q_g = 0.
  P6 [exact] The dent channel on the sphere of radius a: for rho = rho0 (1 + eps Y) with Y = U_{n-1}(cos chi) (degree
     n - 1), the first-order quantum potential is dQ = (n^2 - 1) eps Y/(4 a^2) = (n^2 - 1) d rho/(4 rho0 a^2), n = 2..6.

  P7 [exact + numeric] (added 12 November 2026 after P1-P6 had run; registered before its own run) Fisher information is
     the Einstein-Hilbert excess of a conformal 3-metric. For g = rho^2 gamma on the unit S^3 (rho = e^zeta, zonal,
     symbolic), rho^3 R(g) = rho (6 - 4 Delta zeta - 2 |grad zeta|^2) pointwise, so on integrating by parts
     W_2(rho^2 gamma) = (1/2) int R(g) dV_g = 3 int rho dV + int |grad rho|^2/rho dV, the weight rho^{n-2} being linear only
     for n = 3; the Euler-Lagrange derivative of the Fisher term is -4 Delta sqrt(rho)/sqrt(rho), Bohm's Q up to hbar^2/8m
     (pointwise identity, symbolic). Numerically, for rho = 2 pi^2 rho_0 of P1 (mean 1): the quadrature of (1/2) int R dV_g
     equals 3 int rho + int |grad rho|^2/rho to 1e-9 (relative), and the sharp logarithmic Sobolev inequality of the unit
     S^3, int rho ln rho dV <= (1/6) int |grad rho|^2/rho dV, holds for it and for the sharper rho = 2 pi^2 rho_t(chi, 0)^4/norm.

Re-posed checks (first run, 2 November 2026), for implementation; claims unchanged. P1 compared a central difference
of H with J and reached 3e-7, and its code tolerance (1e-7) did not match the registered 1e-8. dH/dt is now evaluated
directly as -int (ln rho + 1) d_t rho, at the registered 1e-8. P2's Gaussian gave 0/0 in the far tails (exp underflow);
J is now int rho (score)^2 with the score given analytically. P4 simplified the full 3 x 3 metric's determinant and
inverse symbolically and did not finish in 10 minutes; the metric is diagonal and A depends on r only, so the
determinant, inverse and Laplacian are now written out for that case. The two-bump and sech^2 values of P2 (0.952372,
0.523599 = pi/6) were already above 1/2 in the first run.

Edit (9 November 2026): the quadratures of P1 and P3 asked for tolerances (1e-15, 1e-14) that double precision
cannot certify, and SciPy reported roundoff; they now ask for 1e-13 absolute, 1e-12 relative, well inside the
registered 1e-8 (P1) and 1e-10 (P3). No check changed; rerun.
"""
import sys
import time
import numpy as np
import sympy as sp
from scipy import integrate, special

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [numeric] de Bruijn on S^3: dH/dt = J under the heat flow")
coef = {1: 0.5, 2: 0.3, 3: 0.2}


def rho_t(chi, t):
    c = np.cos(chi)
    s = 1.0 + sum(a * np.exp(-l * (l + 2) * t) * special.eval_chebyu(l, c) for l, a in coef.items())
    return s / (2 * np.pi ** 2)


def drho_dchi(chi, t):
    c, s_ = np.cos(chi), np.sin(chi)
    # d/dchi U_l(cos chi) = -sin chi U_l'(c); U_l'(c) via derivative of sin((l+1)chi)/sin chi
    tot = 0.0
    for l, a in coef.items():
        n = l + 1
        dU = (n * np.cos(n * chi) * s_ - np.sin(n * chi) * c) / s_ ** 2
        tot = tot + a * np.exp(-l * (l + 2) * t) * dU
    return tot / (2 * np.pi ** 2)


w_ = lambda chi: 4 * np.pi * np.sin(chi) ** 2
H = lambda t: -integrate.quad(lambda c: rho_t(c, t) * np.log(rho_t(c, t)) * w_(c), 0, np.pi, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
J = lambda t: integrate.quad(lambda c: drho_dchi(c, t) ** 2 / rho_t(c, t) * w_(c), 1e-12, np.pi - 1e-12, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
def drho_dt(chi, t):
    c = np.cos(chi)
    return sum(-l * (l + 2) * a * np.exp(-l * (l + 2) * t) * special.eval_chebyu(l, c) for l, a in coef.items()) / (2 * np.pi ** 2)


# dH/dt = -int (ln rho + 1) d_t rho dV, evaluated directly; J by its own quadrature
dHdt = lambda t: -integrate.quad(lambda c: (np.log(rho_t(c, t)) + 1) * drho_dt(c, t) * w_(c), 0, np.pi,
                                 epsabs=1e-13, epsrel=1e-12, limit=200)[0]
dev1 = 0.0
for t in (0.05, 0.2):
    dev1 = max(dev1, abs(dHdt(t) - J(t)) / J(t))
check("dH/dt = J at t = 0.05, 0.2", dev1 < 1e-8, f"max rel dev {dev1:.1e}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [numeric] Stam: Delta x Delta p >= 1/2, equality only for the Gaussian")


def dxdp(rho, score, lo=-30, hi=30):
    # J = int rho (d ln rho)^2, with the score d ln rho given analytically (no 0/0 in the tails)
    Z = integrate.quad(rho, lo, hi, limit=400)[0]
    m1 = integrate.quad(lambda x: x * rho(x), lo, hi, limit=400)[0] / Z
    var = integrate.quad(lambda x: (x - m1) ** 2 * rho(x), lo, hi, limit=400)[0] / Z
    Jf = integrate.quad(lambda x: score(x) ** 2 * rho(x), lo, hi, limit=400)[0] / Z
    return np.sqrt(var) * np.sqrt(Jf / 4)


gau = dxdp(lambda x: np.exp(-x * x / 2), lambda x: -x)
bump = dxdp(lambda x: np.exp(-(x - 2) ** 2 / 2) + np.exp(-(x + 2) ** 2 / 2),
            lambda x: -x + 2 * np.tanh(2 * x))
sech = dxdp(lambda x: 1 / np.cosh(x) ** 2, lambda x: -2 * np.tanh(x))
check("Gaussian = 1/2; two-bump and sech^2 > 1/2", abs(gau - 0.5) < 1e-10 and bump > 0.5 + 1e-3 and sech > 0.5 + 1e-3,
      f"Gaussian {gau:.12f}, two-bump {bump:.6f}, sech^2 {sech:.6f}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] the identity on the exact graph r = 1 + 0.3 cos 2chi")
chi = sp.symbols("chi", positive=True)
eps = sp.Rational(3, 10)
rg = 1 + eps * sp.cos(2 * chi)
gcc = rg ** 2 + sp.diff(rg, chi) ** 2
sqrtg = sp.sqrt(gcc) * rg ** 2 * sp.sin(chi) ** 2          # times the S^2 area element, integrated to 4 pi
lapg = lambda f: sp.diff(sqrtg / gcc * sp.diff(f, chi), chi) / sqrtg
rho = 1 + sp.Rational(2, 5) * sp.cos(chi) + sp.Rational(1, 5) * sp.cos(3 * chi)
sq = sp.sqrt(rho)
Qg = -sp.Rational(1, 2) * lapg(sq) / sq
fq = sp.lambdify(chi, rho * Qg * sqrtg * 4 * sp.pi, "numpy")
ff = sp.lambdify(chi, sp.diff(rho, chi) ** 2 / gcc / rho * sqrtg * 4 * sp.pi / 8, "numpy")
iq = integrate.quad(fq, 1e-9, np.pi - 1e-9, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
iF = integrate.quad(ff, 1e-9, np.pi - 1e-9, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
check("int rho Q_g dV_g = (1/8) int |grad rho|^2/rho dV_g at eps = 0.3", abs(iq - iF) < 1e-10 * max(1, abs(iF)),
      f"{iq:.12f} vs {iF:.12f}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] shells: a shell-uniform density has the angular quantum potential of the Doppler dipole")
r, p, q, w = sp.symbols("r p q w", real=True)
S = sp.exp(w * r)
E = S / 2 * ((p ** 2 + q ** 2) / S ** 2 + 1)
Phi = r
Hh = sp.diff(Phi, r) - Phi * sp.diff(E, r) / E
# the metric is diagonal: sqrt|g| = H (Phi/E)^2 (H > 0 near w = 0), g^rr = 1/H^2; A depends on r only, so only the
# rr term of the Laplace-Beltrami operator survives
sg = Hh * (Phi / E) ** 2
A = r
lapA = sp.diff(sg / Hh ** 2 * sp.diff(A, r), r) / sg
Qs = -sp.Rational(1, 2) * lapA / A
Q0 = sp.simplify(Qs.subs(w, 0))
Q1c = sp.simplify(sp.diff(Qs, w).subs(w, 0))
zdef = sp.simplify(-sp.diff(sp.diff(E, r) / E, w).subs(w, 0))       # E'/E = -w z + O(w^2)
ok4 = sp.simplify(Q0 + 1 / r ** 2) == 0 and sp.simplify(Q1c - sp.Rational(3, 2) * zdef / r) == 0
check("Q = -1/r^2 + (3/2)(w/r) z + O(w^2), z from E'/E = -w z", ok4, f"Q0 = {Q0}, dQ/dw = {sp.simplify(Q1c)}, z = {zdef}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact] a fold is not a node")
y, c0 = sp.symbols("y c0", positive=True)
rho_y = c0 / sp.sqrt(y)
Qflat = -sp.Rational(1, 2) * sp.diff(sp.sqrt(rho_y), y, 2) / sp.sqrt(rho_y)
gyy = 1 / (4 * y)
sgy = sp.sqrt(gyy)
rho_g = sp.simplify(rho_y / sgy)                      # density with respect to dV_g = sqrt(g_yy) dy
lap_y = lambda f: sp.diff(sgy * (1 / gyy) * sp.diff(f, y), y) / sgy
Qg5 = sp.simplify(-sp.Rational(1, 2) * lap_y(sp.sqrt(rho_g)) / sp.sqrt(rho_g))
check("flat Q = -5/(32 y^2); leaf density uniform (2 c0); Q_g = 0",
      sp.simplify(Qflat + sp.Rational(5, 32) / y ** 2) == 0 and sp.simplify(rho_g - 2 * c0) == 0 and Qg5 == 0,
      f"flat Q = {sp.simplify(Qflat)}, rho_g = {rho_g}, Q_g = {Qg5}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact] the dent channel: dQ = (n^2 - 1) d rho/(4 rho0 a^2)")
a_, rho0, e_ = sp.symbols("a rho0 e", positive=True)
lapa = lambda f: sp.diff(sp.sin(chi) ** 2 * sp.diff(f, chi), chi) / (sp.sin(chi) ** 2 * a_ ** 2)
ok6 = True
for n in range(2, 7):
    Y = sp.chebyshevu(n - 1, sp.cos(chi))
    rr_ = rho0 * (1 + e_ * Y)
    Qn = -sp.Rational(1, 2) * lapa(sp.sqrt(rr_)) / sp.sqrt(rr_)
    dQ = sp.diff(Qn, e_).subs(e_, 0)
    ok6 = ok6 and sp.simplify(dQ - (n * n - 1) * Y / (4 * a_ ** 2)) == 0
check("first-order Q of rho0(1 + e U_{n-1}) is (n^2 - 1) e U_{n-1}/(4a^2), n = 2..6", ok6)

# ------------------------------------------------------------------------------------------------- P7
print("P7  [exact + numeric] W_2(rho^2 gamma) = 3 int rho + Fisher; the log-Sobolev bound")
chi_, th_, ph_ = sp.symbols("chi theta phi", positive=True)
zf = sp.Function("zeta")(chi_)
X3 = [chi_, th_, ph_]
gm = sp.diag(sp.exp(2 * zf), sp.exp(2 * zf) * sp.sin(chi_) ** 2, sp.exp(2 * zf) * sp.sin(chi_) ** 2 * sp.sin(th_) ** 2)
gi = gm.inv()
Gam = [[[sum(gi[l, m_] * (sp.diff(gm[m_, i], X3[j]) + sp.diff(gm[m_, j], X3[i]) - sp.diff(gm[i, j], X3[m_])) for m_ in range(3)) / 2
         for j in range(3)] for i in range(3)] for l in range(3)]
def Ric(i, j):
    return sum(sp.diff(Gam[l][i][j], X3[l]) - sp.diff(Gam[l][i][l], X3[j])
               + sum(Gam[l][l][m_] * Gam[m_][i][j] - Gam[l][j][m_] * Gam[m_][i][l] for m_ in range(3)) for l in range(3))
Rg = sp.simplify(sum(gi[i, i] * Ric(i, i) for i in range(3)))
zp, zpp = sp.diff(zf, chi_), sp.diff(zf, chi_, 2)
lap = zpp + 2 * sp.cos(chi_) / sp.sin(chi_) * zp
rhoz = sp.exp(zf)
ok7a = sp.simplify(rhoz ** 3 * Rg - rhoz * (6 - 4 * lap - 2 * zp ** 2)) == 0
rf = sp.Function("r")(chi_)
lapr = lambda f: sp.diff(f, chi_, 2) + 2 * sp.cos(chi_) / sp.sin(chi_) * sp.diff(f, chi_)
ok7b = sp.simplify(-4 * lapr(sp.sqrt(rf)) / sp.sqrt(rf) - (-2 * lapr(rf) / rf + sp.diff(rf, chi_) ** 2 / rf ** 2)) == 0
# numeric
rho_n = lambda c: 2 * np.pi ** 2 * rho_t(c, 0.0)
drho_n = lambda c: 2 * np.pi ** 2 * drho_dchi(c, 0.0)
def d2rho_n(c, h=1e-5):
    return (drho_n(c + h) - drho_n(c - h)) / (2 * h)
def integrand_R(c):
    r_, r1, r2 = rho_n(c), drho_n(c), d2rho_n(c)
    z1 = r1 / r_; z2 = r2 / r_ - z1 ** 2
    lz = z2 + 2 * np.cos(c) / np.sin(c) * z1
    return 0.5 * r_ * (6 - 4 * lz - 2 * z1 ** 2) * w_(c)
W2q = integrate.quad(integrand_R, 1e-6, np.pi - 1e-6, epsabs=1e-12, epsrel=1e-12, limit=400)[0]
I_f = integrate.quad(lambda c: drho_n(c) ** 2 / rho_n(c) * w_(c), 1e-9, np.pi - 1e-9, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
M_f = integrate.quad(lambda c: rho_n(c) * w_(c), 0, np.pi, epsabs=1e-13, epsrel=1e-12)[0]
dev7 = abs(W2q - (3 * M_f + I_f)) / W2q
ent = integrate.quad(lambda c: rho_n(c) * np.log(rho_n(c)) * w_(c), 0, np.pi, epsabs=1e-13, epsrel=1e-12)[0]
# a sharper density
raw = lambda c: rho_t(c, 0.0) ** 4
nrm = integrate.quad(lambda c: raw(c) * w_(c), 0, np.pi, epsabs=1e-14, epsrel=1e-12)[0] / (2 * np.pi ** 2)
rho_s = lambda c: raw(c) / nrm
drho_s = lambda c: 4 * rho_t(c, 0.0) ** 3 * drho_dchi(c, 0.0) / nrm
I_s = integrate.quad(lambda c: drho_s(c) ** 2 / rho_s(c) * w_(c), 1e-9, np.pi - 1e-9, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
ent_s = integrate.quad(lambda c: rho_s(c) * np.log(rho_s(c)) * w_(c), 0, np.pi, epsabs=1e-13, epsrel=1e-12)[0]
ok7c = dev7 < 1e-9 and abs(M_f - 2 * np.pi ** 2) < 1e-9 and 0 < ent <= I_f / 6 and 0 < ent_s <= I_s / 6
check("rho^3 R = rho(6 - 4 Lap zeta - 2|grad zeta|^2); EL of Fisher = -4 Lap sqrt(rho)/sqrt(rho); "
      "W_2 = 3 int rho + I; int rho ln rho <= I/6", ok7a and ok7b and ok7c,
      f"W_2 rel dev {dev7:.1e}; entropies {ent:.4f} <= {I_f / 6:.4f}, {ent_s:.4f} <= {I_s / 6:.4f}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_610: FAILURES:", FAILURES)
    sys.exit(1)
print("test_610: ALL PASS")
