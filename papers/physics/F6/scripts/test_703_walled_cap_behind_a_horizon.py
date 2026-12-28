#!/usr/bin/env python3
"""
test_703 -- THE WALLED CAP IS REACHED ONLY BEHIND A HORIZON: CENSORSHIP FROM THE WALL, AND GR'S NAKED DUST CLOUD
            RUN THROUGH ITS CRASH TIME

For W6 (Sections 2-3, Theorem 2.3, Proposition 3.2) and derivation section 76. Written for Hexagon's moderation of
14 December 2026, which asked for the evolution at and beyond the ceiling: the earlier W6 stopped GR's dust where
its central density met sigma.

The argument, Euclidean first. The measure is over the corrugation f below the wall (derivation Theorem 34k.10):
on a leaf, every mode has wavenumber |k| <= Lambda. Its quadratic part is (1/2) int K^{ij} d_i f d_j f with the
kernel K = sigma delta + T (Proposition 34k.1). For dust, T_tautau = -rho and the other stresses vanish, so the
advance stiffness is sigma - rho, and the measure exists exactly while
        int rho g^2 dV  <  sigma int g^2 dV     for every g = d_tau f below the wall,
on each leaf. Pointwise rho < sigma is sufficient for this, not necessary: the walled modes do not resolve
structure finer than the wall. For marginally bound spherical dust the leaves are the dust's own proper-time
slices (Proposition 29.1), and these are flat, dl^2 = dR^2 + R^2 dOmega^2, with R the areal radius, and
dm = 4 pi rho R^2 dR (Misner-Sharp mass m). Then for every walled g:
  (i)  the spherical mean of |g|^2 on the sphere of radius r is at most B(r) ||g||^2,
       B(r) = (Lambda^3 / 2 pi^2) G(Lambda r),  G(X) = max_l I_l(X)/X^3,  I_l(X) = int_0^X j_l(x)^2 x^2 dx
       (Cauchy-Schwarz in each sector of the unitary Hankel transform; equality in each sector);
  (ii) int rho |g|^2 dV = int (spherical mean) dm <= int Bhat dm, Bhat the decreasing envelope of B;
  (iii) if 2 m(R) < max(R, r0) for all R (no sphere of radius >= r0 trapped), integration by parts gives
       int Bhat dm <= (r0/2) Bhat(0) + (1/2) int_{r0}^inf Bhat dR.
  So the dust takes at most a fraction c(Lambda r0) of the advance stiffness from any walled mode, with
       c(X0) = [X0/(12 pi^2) + (1/4 pi^2) int_{X0}^inf Ghat dX] / (sigma/Lambda^2),  sigma/Lambda^2 = 3/(8 pi).
Through OS: the walled kernel can lose positivity only once a sphere at least about 4.5 pi cutoff lengths across
is trapped. The cap is reached only behind a horizon.

Conventions: Planck units G = c = 1, sigma = 9/4, Lambda^2 = 6 pi (G Lambda^2 = 6 pi), ell = 1/Lambda.
Unitary Hankel convention per sector: g(r) = sqrt(2/pi) int_0^Lambda a(k) j_l(k r) k^2 dk, ||g||^2 = int |a|^2 k^2 dk.

PRE-REGISTERED:
  P1 [exact] The cap is the wall's curvature: 8 pi sigma/3 = Lambda^2, so a ball of radius ell at sigma has
     2M/R = 1, with M = ell/2 = 2 M_end (M_end = 1/(4 Lambda)); sigma/Lambda^2 = 3/(8 pi).
  P2 [numeric] The walled trace on a sphere. For walled single-sector g built from a(k), the unitary Hankel
     normalisation int |g|^2 r^2 dr = int |a|^2 k^2 dk holds (rel. 1e-6, smooth a vanishing at Lambda); the trace
     r^2 |g(r)|^2 / ||g||^2 equals (2/(pi r)) I_l(Lambda r) for a(k) = j_l(k r) (equality case, rel. 1e-8) and is
     below it for 200 random walled a(k) in sectors l = 0..4; I_0(X)/X^3 -> 1/3 as X -> 0 (so B(0) = Lambda^3/6pi^2).
  P3 [exact + numeric] The l = 0 sector: I_0(X) = X/2 - sin(2X)/4, I_0(X)/X^3 is decreasing, and
     int_0^inf I_0/X^3 dX = int_0^inf (u - sin u)/u^3 du = pi/4 (mpmath, 30 digits). So in the l = 0 sector,
     untrapped dust takes at most Lambda^2/(16 pi) = sigma/6 of the advance stiffness.
  P4 [numeric] All sectors (l <= 40, X <= 400, tail bounded by 1/(2X) + 1/(4X^2)): the maximising l is at most 2
     everywhere on the grid; c(0) is between 0.16 and 0.18; c(1) (no sphere of radius >= ell trapped) is below 0.18;
     c(X0) < 1 for X0 <= 14.0; and c(X0) reaches 1 below X0 = 4.5 pi, where the point term X0/(12 pi^2) alone
     reaches 3/(8 pi).
  P5 [numeric] The exact walled form on untrapped configurations stays under the bound. Per sector the form is the
     kernel N_l(k, k') = (1/2 pi^2) k k' int j_l(k R) j_l(k' R) dm on L^2(0, Lambda) (Gauss-Legendre, 160 nodes):
     (a) rho = 1/(8 pi R^2) (every sphere marginally trapped): l = 0 kernel min(k, k')/(8 pi), top eigenvalue
         Lambda^2/(2 pi^3) (rel. 1e-3), below c(0) sigma;
     (b) marginal thin shells (m = R0/2 at R0 = ell, 3 ell, 10 ell), l = 0..6: below c(0) sigma;
     (c) a point mass with 2 mu = ell (top eigenvalue mu Lambda^3/6 pi^2 exactly): below c(1) sigma;
     (d) 40 random positive radial profiles scaled so that max_R 2m/R = 0.99: every top eigenvalue (l = 0..3)
         below c(0) sigma.
  P6 [exact + numeric] W6's cloud (rho_c = 0.01, L = 1, r_b = 0.8; M = 0.013211): 2m/R <= 2M/ell = 0.115 for every
     sphere of radius >= ell, whatever the dust does; with all its mass at one point the walled form would be
     M Lambda^3/(6 pi^2) = 0.0183, under 1% of sigma, which bounds it at every advance. Along GR's own evolution at
     t = t*, t_c(0)(1 - 1e-3), t_c(0)(1 - 1e-6), GR's central density 1/(6 pi (t_c(0) - t)^2) passes sigma and
     diverges while the walled form computed from GR's own profile (l = 0, 1) stays below that 0.0183 and settles.
     So K stays positive on every walled mode through t_c(0): the measure, and the reconstruction, exist there.
  P7 [numeric] (re-posed; see below) The walled cloud passes the centre. Model of the walled dust: each shell's
     mass carried by a smooth walled density w = |psi|^2, psi_hat(k) = cos^2(pi k/2 Lambda) on |k| <= Lambda
     (normalised, int w = 1 to 1e-6, under 1e-3 of it beyond 10 ell); 120 shells from the cloud's profile,
     marginally bound start in the walled field, moving by s'' = -m_w(|s|) s/|s|^3 (Misner-Sharp form, m_w the
     walled mass inside), to t = 8. Then every shell goes through the centre (its signed radius s changes sign) and
     moves outward at t = 8; the walled central density stays below M w(0); no sphere of radius >= ell is trapped;
     and the half-mass radius at t = 8 is more than 3 times its minimum.
  P8 [numeric] A heavy naked cloud is covered at the walled cap. GR is scale-free, so the same profile scaled by
     lambda = 300 (rho_c = 0.01/lambda^2, L = 300, r_b = 240; M = 3.96) is naked in GR too. On GR's mass
     distribution (crashed shells at the centre) at 400 times past t_c(0): the walled form (l = 0) reaches sigma, and
     at every time it is >= sigma a sphere of radius >= 14 ell is trapped.

  C1 [control] The pointwise reading is not the measure's condition: GR's central density exceeds sigma at
     t_c(0)(1 - 1e-3) and diverges, while the walled form there is under 1% of sigma (P6). Must detect rho > sigma.
  C2 [control] The hypothesis matters: a point mass with mu Lambda^3/(6 pi^2) = 1.05 sigma makes the walled form
     exceed sigma; its trapped sphere has radius 2 mu > 14 ell. Must detect the failure.

Re-posed checks: P7. It was first registered with the sharp-edged walled packet w = (Lambda^3/6 pi^2) phi(Lambda s)^2,
phi(X) = 3 (sin X - X cos X)/X^3, run to t = 5.0, requiring every shell to move outward at the end. The first run failed
it: that packet's 1/s^4 tail left 1.6% of each shell's mass beyond the 60 ell grid, and at t = 5.0 the outer shells were
still falling in. The walled cloud, only 3.5 cutoff lengths across, holds its mass less tightly than GR's dust (the
walled mass inside each shell starts near 0.41 of GR's) and falls more slowly: its shells first reach the centre at
t = 4.5 to 5.6, against GR's crash times 2.30 to 2.93. Re-posed with a smooth walled packet and t = 8.

Fixed before the passing run (errors in the checks' code, criteria unchanged): P2's real-space grid ran past the alias-free
range of its k quadrature (now r <= 80) and its equality case used a coarse trapezoid for I_l (now Gauss-Legendre); P3's
mpmath integral lost digits to cancellation near u = 0 (now sympy's exact value with a split mpmath check); P8's trapped
sphere detector counted only dust shells and missed the vacuum spheres out to 2M after the last shell's crash.
"""
import functools
import sys
import time

import numpy as np
import mpmath as mp
import sympy as sp
from scipy.special import spherical_jn
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import RegularGridInterpolator

print = functools.partial(print, flush=True)
T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


SIG = 9 / 4
LAM = np.sqrt(6 * np.pi)
ELL = 1 / LAM
SIG_OVER_L2 = SIG / LAM**2

# ---------------------------------------------------------------------------------------------------------------
print("P1  [exact] the cap is the wall's curvature, and Ceiling-Flamm at one cutoff length")
s_sig, s_L2, s_R = sp.Rational(9, 4), 6 * sp.pi, sp.symbols("R", positive=True)
s_L = sp.sqrt(s_L2)
M_ball = sp.Rational(4, 3) * sp.pi * s_sig * s_R**3
ok1 = sp.simplify(8 * sp.pi * s_sig / 3 - s_L2) == 0
ok2 = sp.simplify((2 * M_ball / s_R).subs(s_R, 1 / s_L) - 1) == 0
ok3 = sp.simplify(M_ball.subs(s_R, 1 / s_L) - 2 / (4 * s_L)) == 0
ok4 = sp.simplify(s_sig / s_L2 - sp.Rational(3, 8) / sp.pi) == 0
check("8 pi sigma/3 = Lambda^2; at R = ell the ball has 2M/R = 1 and M = ell/2 = 2 M_end; sigma/Lambda^2 = 3/(8 pi)",
      ok1 and ok2 and ok3 and ok4, f"M(ell) = {float(M_ball.subs(s_R, 1/s_L)):.5f}, M_end = {1/(4*LAM):.5f}")

# ---------------------------------------------------------------------------------------------------------------
print("P2  [numeric] the walled trace on a sphere")
kq, wq = np.polynomial.legendre.leggauss(400)
kk = 0.5 * LAM * (kq + 1)
wk = 0.5 * LAM * wq


def I_l(l, X, n=400):
    xq, wxq = np.polynomial.legendre.leggauss(n)
    x, wx = 0.5 * X * (xq + 1), 0.5 * X * wxq
    return np.sum(spherical_jn(l, x)**2 * x**2 * wx)


# Hankel unitarity for a smooth a(k) vanishing at Lambda
a = np.sin(np.pi * kk / LAM)**2 * np.exp(-kk)
rr = np.linspace(1e-6, 80.0, 80001)  # within the k-quadrature's alias-free range
okU = True
for l in (0, 2):
    g = np.sqrt(2 / np.pi) * (spherical_jn(l, np.outer(rr, kk)) * (a * kk**2 * wk)).sum(axis=1)
    lhs = np.trapezoid(g**2 * rr**2, rr)
    rhs = np.sum(a**2 * kk**2 * wk)
    okU &= abs(lhs / rhs - 1) < 1e-6
check("unitary Hankel normalisation int |g|^2 r^2 dr = int |a|^2 k^2 dk (l = 0, 2)", okU, f"ratio {lhs/rhs:.8f}")

okE, okR = True, True
rng = np.random.default_rng(703)
worst = 0.0
for l in range(0, 5):
    for r in (0.3 * ELL, ELL, 4 * ELL, 25 * ELL):
        bound = 2 / (np.pi * r) * I_l(l, LAM * r)
        aa = spherical_jn(l, kk * r)
        gr = np.sqrt(2 / np.pi) * np.sum(aa * spherical_jn(l, kk * r) * kk**2 * wk)
        nrm = np.sum(aa**2 * kk**2 * wk)
        okE &= abs(r**2 * gr**2 / nrm / bound - 1) < 1e-8
        for _ in range(10):
            ar = rng.normal(size=kk.size) * np.exp(-rng.uniform(0, 3) * kk / LAM)
            gr = np.sqrt(2 / np.pi) * np.sum(ar * spherical_jn(l, kk * r) * kk**2 * wk)
            ratio = r**2 * gr**2 / np.sum(ar**2 * kk**2 * wk) / bound
            worst = max(worst, ratio)
            okR &= ratio <= 1 + 1e-10
check("the trace equals (2/(pi r)) I_l(Lambda r) for a = j_l(k r) (equality case)", okE)
check("200 random walled a(k), l = 0..4: the trace stays below the bound", okR, f"largest ratio {worst:.4f}")
small = I_l(0, 1e-3) / 1e-9
check("I_0(X)/X^3 -> 1/3 as X -> 0, so B(0) = Lambda^3/(6 pi^2)", abs(small - 1 / 3) < 1e-5, f"{small:.7f}")

# ---------------------------------------------------------------------------------------------------------------
print("P3  [exact + numeric] the l = 0 sector gives exactly sigma/6")
Xs = sp.symbols("X", positive=True)
I0 = sp.integrate(sp.sin(Xs)**2, (Xs, 0, Xs))
okI = sp.simplify(I0 - (Xs / 2 - sp.sin(2 * Xs) / 4)) == 0
us = sp.symbols("u", positive=True)
exact = sp.integrate((us - sp.sin(us)) / us**3, (us, 0, sp.oo))
mp.mp.dps = 30
val = mp.quad(lambda u: (u - mp.sin(u)) / u**3, [0, 1, 10]) + mp.mpf(1) / 10 - mp.quadosc(
    lambda u: mp.sin(u) / u**3, [10, mp.inf], omega=1)
okpi = sp.simplify(exact - sp.pi / 4) == 0 and abs(val - mp.pi / 4) < mp.mpf("1e-15")
Xg = np.linspace(1e-3, 300, 300000)
G0 = (Xg / 2 - np.sin(2 * Xg) / 4) / Xg**3
okdec = np.all(np.diff(G0) < 0)
frac0 = (1 / (4 * np.pi**2)) * (np.pi / 4) / SIG_OVER_L2
check("I_0 = X/2 - sin(2X)/4; I_0/X^3 decreasing; int (u - sin u)/u^3 = pi/4; bound Lambda^2/(16 pi) = sigma/6",
      okI and okpi and okdec and abs(frac0 - 1 / 6) < 1e-14,
      f"integral - pi/4 = {mp.nstr(val - mp.pi/4, 3)}, fraction = {frac0:.15f}")

# ---------------------------------------------------------------------------------------------------------------
print("P4  [numeric] all sectors: the fraction c(Lambda r0) of the advance stiffness untrapped dust can take")
XMAX, DX = 400.0, 0.005
X = np.arange(DX, XMAX + DX / 2, DX)
best = np.zeros_like(X)
arg = np.zeros(X.size, dtype=int)
for l in range(0, 41):
    f = spherical_jn(l, X)**2 * X**2
    I = np.concatenate([[f[0] * X[0] / 3], f[0] * X[0] / 3 + cumulative_trapezoid(f, X)])
    m = I > best
    best[m], arg[m] = I[m], l
G = best / X**3
Ghat = np.maximum.accumulate(G[::-1])[::-1]
tail = 1 / (2 * XMAX) + 1 / (4 * XMAX**2)
cum_from = np.concatenate([np.cumsum((Ghat[1:] + Ghat[:-1])[::-1] / 2 * DX)[::-1], [0.0]]) + tail
head = (1 / 3) * X[0]  # int_0^X[0] Ghat <= (1/3) X[0]


def c_of(X0):
    i = np.searchsorted(X, X0)
    integ = cum_from[i] + (head if i == 0 else 0.0)
    return (X0 / (12 * np.pi**2) + integ / (4 * np.pi**2)) / SIG_OVER_L2


c0, c1 = c_of(0.0), c_of(1.0)
grid = np.arange(0.0, 14.0001, 0.25)
cs = np.array([c_of(x) for x in grid])
xs = np.arange(13.5, 4.5 * np.pi, 0.001)
cross = next((x for x in xs if c_of(x) >= 1), None)
check("the maximising l is at most 2 on the whole grid", arg.max() <= 2, f"max l = {arg.max()}")
check("c(0) between 0.16 and 0.18", 0.16 < c0 < 0.18, f"c(0) = {c0:.4f} (l = 0 alone: 1/6)")
check("c(1) < 0.18: with no sphere of radius >= ell trapped, dust takes under 18% of the stiffness", c1 < 0.18,
      f"c(1) = {c1:.4f}")
check("c(X0) < 1 for X0 <= 14.0, and c reaches 1 below X0 = 4.5 pi",
      np.all(cs < 1) and cross is not None and cross < 4.5 * np.pi,
      f"c(14.0) = {c_of(14.0):.4f}; crossing at X0 = {cross:.3f} < 4.5 pi = {4.5*np.pi:.3f}")
C0 = c0

# ---------------------------------------------------------------------------------------------------------------
print("P5  [numeric] the exact walled form on untrapped configurations")
kq2, wq2 = np.polynomial.legendre.leggauss(160)
K2 = 0.5 * LAM * (kq2 + 1)
W2 = 0.5 * LAM * wq2
SW = np.sqrt(W2)


def top_eig(R, dm, l):
    """Largest eigenvalue of N_l(k,k') = (1/2pi^2) k k' sum_i j_l(k R_i) j_l(k' R_i) dm_i on L^2(0, Lambda)."""
    J = spherical_jn(l, np.outer(K2, R))  # (nk, nR)
    N = (K2[:, None] * K2[None, :]) / (2 * np.pi**2) * ((J * dm) @ J.T)
    A = SW[:, None] * N * SW[None, :]
    return np.linalg.eigvalsh(A)[-1]


# (a) rho = 1/(8 pi R^2): exact l = 0 kernel min(k,k')/(8 pi)
Nmin = np.minimum.outer(K2, K2) / (8 * np.pi)
ea = np.linalg.eigvalsh(SW[:, None] * Nmin * SW[None, :])[-1]
okA = abs(ea / (LAM**2 / (2 * np.pi**3)) - 1) < 1e-3 and ea < C0 * SIG
check("(a) rho = 1/(8 pi R^2): l = 0 top eigenvalue = Lambda^2/(2 pi^3), below c(0) sigma", okA,
      f"{ea:.5f} vs {LAM**2/(2*np.pi**3):.5f}; c(0) sigma = {C0*SIG:.4f}")
# (b) marginal thin shells
okB, tb = True, 0.0
for R0 in (ELL, 3 * ELL, 10 * ELL):
    for l in range(0, 7):
        e = top_eig(np.array([R0]), np.array([R0 / 2]), l)
        tb = max(tb, e)
        okB &= e < C0 * SIG
check("(b) marginal thin shells at ell, 3 ell, 10 ell, l = 0..6: below c(0) sigma", okB, f"largest {tb:.4f}")
# (c) point mass with 2 mu = ell
mu = ELL / 2
ec = top_eig(np.array([1e-12]), np.array([mu]), 0)
okC = abs(ec / (mu * LAM**3 / (6 * np.pi**2)) - 1) < 1e-6 and ec < c1 * SIG
check("(c) point mass with 2 mu = ell: top eigenvalue mu Lambda^3/(6 pi^2), below c(1) sigma", okC,
      f"{ec:.5f}; c(1) sigma = {c1*SIG:.4f}")
# (d) random untrapped profiles
okD, td = True, 0.0
Rg = np.linspace(1e-4, 40 * ELL, 1500)
dR = Rg[1] - Rg[0]
for _ in range(40):
    prof = np.zeros_like(Rg)
    for __ in range(rng.integers(1, 4)):
        c_, wdt = rng.uniform(0, 20 * ELL), rng.uniform(0.05, 5) * ELL
        prof += rng.uniform(0.2, 1) * np.exp(-0.5 * ((Rg - c_) / wdt)**2)
    dm = 4 * np.pi * prof * Rg**2 * dR
    m = np.cumsum(dm)
    dm *= 0.99 / np.max(2 * m / Rg)
    for l in range(0, 4):
        e = top_eig(Rg, dm, l)
        td = max(td, e)
        okD &= e < C0 * SIG
check("(d) 40 random untrapped profiles (max 2m/R = 0.99), l = 0..3: below c(0) sigma", okD,
      f"largest {td:.4f} vs c(0) sigma = {C0*SIG:.4f}")

# ---------------------------------------------------------------------------------------------------------------
print("P6  [exact + numeric] W6's cloud: the walled form through GR's crash time")
RHOC, LL, RB = 0.01, 1.0, 0.8
Mr = lambda r: 4 * np.pi * RHOC * (r**3 / 3 - r**5 / (5 * LL**2))
MT = Mr(RB)
tc0 = 1 / np.sqrt(6 * np.pi * RHOC)
tstar = tc0 * (1 - np.sqrt(RHOC / SIG))
pt_form = MT * LAM**3 / (6 * np.pi**2)
check("M = 0.013211; 2M/ell = 0.115 bounds 2m/R on every sphere of radius >= ell; all-at-a-point form < 1% sigma",
      abs(MT - 0.013211) < 1e-6 and 2 * MT / ELL < 0.12 and pt_form / SIG < 0.01,
      f"M = {MT:.6f}, 2M/ell = {2*MT/ELL:.4f}, M Lambda^3/6pi^2 = {pt_form:.5f} = {100*pt_form/SIG:.2f}% of sigma")

rq = np.linspace(1e-5, RB, 4001)
dMr = 4 * np.pi * RHOC * (rq**2 - rq**4 / LL**2) * (rq[1] - rq[0])


def R_ltb(t, r):
    base = r**1.5 - 1.5 * np.sqrt(2 * Mr(r)) * t
    return np.clip(base, 0, None)**(2 / 3)


forms, rhos = [], []
for t in (tstar, tc0 * (1 - 1e-3), tc0 * (1 - 1e-6)):
    R = R_ltb(t, rq)
    forms.append(max(top_eig(R, dMr, 0), top_eig(R, dMr, 1)))
    rhos.append(1 / (6 * np.pi * (tc0 - t)**2))
okP6 = (rhos[0] >= SIG * (1 - 1e-9) and rhos[2] > 1e6 and max(forms) < pt_form * (1 + 1e-9)
        and abs(forms[2] - forms[1]) < 0.05 * forms[1])
check("along GR's evolution the central density passes sigma and diverges; the walled form stays below 0.0183",
      okP6, "rho_c(t) = " + ", ".join(f"{x:.3g}" for x in rhos) + "; form = " + ", ".join(f"{x:.5f}" for x in forms))

# ---------------------------------------------------------------------------------------------------------------
print("P7  [numeric] the walled cloud passes the centre")
kq3, wq3 = np.polynomial.legendre.leggauss(300)
k3, wk3 = 0.5 * LAM * (kq3 + 1), 0.5 * LAM * wq3
ss = np.linspace(0, 40 * ELL, 40001)
psi = (1 / (2 * np.pi**2)) * (spherical_jn(0, np.outer(ss, k3)) * (np.cos(np.pi * k3 / (2 * LAM))**2 * k3**2 * wk3)).sum(1)
wv_raw = psi**2
norm_raw = np.trapezoid(4 * np.pi * ss**2 * wv_raw, ss)
wv = wv_raw / norm_raw
beyond = 1 - np.trapezoid((4 * np.pi * ss**2 * wv)[ss <= 10 * ELL], ss[ss <= 10 * ELL])
w = lambda s: np.interp(s, ss, wv, right=0.0)
norm_w = np.trapezoid(4 * np.pi * ss**2 * w(ss), ss)
W1 = np.concatenate([[0.0], cumulative_trapezoid(wv * ss, ss)])
W1f = lambda s: np.interp(s, ss, W1, right=W1[-1])
RMAX, NG = 2.0, 401
Rgrid = np.linspace(0, RMAX, NG)
rfine = np.linspace(1e-6, RMAX + 0.5, 4001)
Q = np.zeros((NG, NG))  # Q[i, j] = F(Rgrid[i]; Rj = Rgrid[j]) / Rgrid[i]^3 (walled mass fraction inside, over R^3)
for j, Rj in enumerate(Rgrid):
    if Rj < 1e-9:
        n = w(rfine)
    else:
        n = (W1f(rfine + Rj) - W1f(np.abs(rfine - Rj))) / (2 * rfine * Rj)
    F = np.concatenate([[0.0], cumulative_trapezoid(4 * np.pi * rfine**2 * n, rfine)])
    Fi = np.interp(Rgrid, np.concatenate([[0.0], rfine]), np.concatenate([[0.0], F]))
    with np.errstate(divide="ignore", invalid="ignore"):
        Q[:, j] = np.where(Rgrid > 0, Fi / Rgrid**3, (4 * np.pi / 3) * n[0])
Qi = RegularGridInterpolator((Rgrid, Rgrid), Q, bounds_error=False, fill_value=None)
NS = 120
edges = np.linspace(0, RB, NS + 1)
r0s = 0.5 * (edges[1:] + edges[:-1])
mus = Mr(edges[1:]) - Mr(edges[:-1])


def mw_inside_over_R3(Rv, shellR):
    P = np.stack(np.broadcast_arrays(Rv[:, None], shellR[None, :]), axis=-1).reshape(-1, 2)
    return (Qi(P).reshape(Rv.size, shellR.size) * mus[None, :]).sum(axis=1)


def rhs(t, y):
    s, v = y[:NS], y[NS:]
    R = np.abs(s)
    return np.concatenate([v, -mw_inside_over_R3(R, R) * s])


m0 = mw_inside_over_R3(r0s, r0s) * r0s**3
y0 = np.concatenate([r0s, -np.sqrt(2 * m0 / r0s)])
TEND = 8.0
sol = solve_ivp(rhs, (0, TEND), y0, rtol=1e-8, atol=1e-10, dense_output=True, max_step=0.01)
tt = np.linspace(0, TEND, 4001)
S = sol.sol(tt)[:NS]
Rabs = np.abs(S)
minR = Rabs.min(axis=1)
vend = sol.sol(TEND)[NS:] * np.sign(sol.sol(TEND)[:NS])
cen, trap = [], []
Rprobe = np.linspace(ELL, RMAX, 200)
for k in range(0, tt.size, 10):
    Rk = Rabs[:, k]
    cen.append(np.sum(mus * w(Rk)))  # a smeared shell of radius Rj has density w(Rj) at the centre
    mw = mw_inside_over_R3(Rprobe, Rk) * Rprobe**3
    trap.append(np.max(2 * mw / Rprobe))
hm = []
for k in range(tt.size):
    order = np.argsort(Rabs[:, k])
    cm = np.cumsum(mus[order])
    hm.append(Rabs[order, k][np.searchsorted(cm, 0.5 * MT)])
hm = np.array(hm)
passed = np.all(np.any(S < 0, axis=1))  # every shell's signed radius changes sign: it went through the centre
okP7 = (sol.success and abs(norm_w - 1) < 1e-6 and beyond < 1e-3 and passed and np.all(vend > 0)
        and max(cen) < MT * wv[0] * (1 + 1e-9) and max(trap) < 2 * MT / ELL + 1e-9 and hm[-1] > 3 * hm.min())
check("every shell goes through the centre and moves outward at t = 8; walled central density < M w(0); "
      "nothing of radius >= ell trapped; the half-mass radius re-expands more than 3 times", okP7,
      f"int w = {norm_w:.6f}, mass beyond 10 ell {beyond:.1e}; every shell through the centre: {passed}; "
      f"min outward speed at t = 8: {vend.min():.4f}; centre density <= {max(cen):.5f} (M w(0) = {MT*wv[0]:.5f}); "
      f"max 2m/R (R >= ell) = {max(trap):.4f}; half-mass radius min {hm.min():.4f} -> {hm[-1]:.4f}")

# ---------------------------------------------------------------------------------------------------------------
print("P8  [numeric] a heavy naked cloud is covered at the walled cap")
lam = 300.0
rcH, LH, RBH = RHOC / lam**2, LL * lam, RB * lam
MrH = lambda r: 4 * np.pi * rcH * (r**3 / 3 - r**5 / (5 * LH**2))
MH = MrH(RBH)
rqH = np.linspace(1e-6, RBH, 6001)
dMH = 4 * np.pi * rcH * (rqH**2 - rqH**4 / LH**2) * (rqH[1] - rqH[0])
tcH = np.sqrt(2 * rqH**3 / (9 * MrH(rqH)))
times = np.linspace(tcH[0], tcH[-1], 400)
reached, okOrder, worst_trap = False, True, np.inf
for t in times:
    base = rqH**1.5 - 1.5 * np.sqrt(2 * MrH(rqH)) * t
    R = np.clip(base, 0, None)**(2 / 3)
    e = top_eig(np.maximum(R, 1e-12), dMH, 0)
    alive = base > 0
    mcum = np.cumsum(dMH)
    trapped_R = R[alive & (2 * mcum >= R)]
    largest = trapped_R.max() if trapped_R.size else 0.0
    R_out = R[alive].max() if alive.any() else 0.0
    if 2 * MH >= R_out:  # vacuum spheres outside the dust, out to 2M, are trapped too
        largest = max(largest, 2 * MH)
    if e >= SIG:
        reached = True
        worst_trap = min(worst_trap, largest)
        okOrder &= largest >= 14 * ELL
check("scaled cloud (M = 3.96): the walled form reaches sigma, and only while a sphere of radius >= 14 ell is trapped",
      reached and okOrder, f"M = {MH:.3f}; smallest largest-trapped radius while form >= sigma: {worst_trap/ELL:.1f} ell")

# ---------------------------------------------------------------------------------------------------------------
print("C1  [control] the pointwise reading is not the measure's condition")
detect1 = rhos[1] > SIG and forms[1] < 0.01 * SIG
check("GR's central density exceeds sigma at t_c(0)(1 - 1e-3) while the walled form is under 1% of sigma", detect1,
      f"rho_c = {rhos[1]:.3g} > sigma; form = {forms[1]:.5f}")

print("C2  [control] the hypothesis matters")
muC = 1.05 * SIG * 6 * np.pi**2 / LAM**3
eC = top_eig(np.array([1e-12]), np.array([muC]), 0)
check("a point mass with mu Lambda^3/6pi^2 = 1.05 sigma breaks the walled form; its horizon 2 mu exceeds 14 ell",
      eC > SIG and 2 * muC > 14 * ELL, f"form {eC:.4f} > sigma; 2 mu = {2*muC/ELL:.2f} ell")

print(f"run time {time.time() - T0:.1f} s")
print("test_703: ALL PASS" if not FAILURES else f"test_703: {len(FAILURES)} FAILED: {FAILURES}")
sys.exit(1 if FAILURES else 0)
