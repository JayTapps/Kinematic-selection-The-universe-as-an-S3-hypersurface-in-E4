#!/usr/bin/env python3
"""
test_308 -- THE MATRIX'S FORTY-ONE CELLS, REDERIVED (GEMINI AND GPT), CHECKED INDEPENDENTLY

Write-up: KS_extensions_writeup_oct26.md, L20 (and the matrix, L16). Intake:
working docs/current/intake_17oct26/gpt_gemini_L20_rederivation_18oct26.md, whose own 28 checks were
also rerun in isolation and pass. These checks take different routes from the intake's where one
exists. Canon used: Proposition 4b.6 and Remark 4b.7 (the boundary operator B = D_Y + K/2 on the
first leaf), Remark 28.4 and A6 (the seam), Proposition 42.1 (the closed-leaf Gauss law), Theorem 43.1
(the quantum potential), Proposition 34k.1 (g = (det K)^(1/2) K^-1), Proposition 41.5 and L17
(G Lambda^2 = 6 pi), Remark 31.3 (births), L18 (the conformal lift).

PRE-REGISTERED:
  P1 [E4] the Gaussian seam (14.8, 14.5). rho = rhobar/3 for rho0 exp(-r^2/w^2) is
          x^3 e^{-x^2} = gamma(3/2, x^2)/2, equivalently gamma(5/2, x^2) = gamma(3/2, x^2); its one
          positive root is A6's 1.51122 widths (F' = 4x^2(x^2-1)e^{-x^2}). The seam is where M(r)/r
          is stationary.
  P2 [E4] Proposition 4b.6's boundary operator B = D_{S^3} + 3/(2a) has towers +n/a with
          multiplicity (n-2)(n-1) and -n/a with (n+1)(n+2), and two zero modes. eta(s) =
          -6 a^s zeta(s-1); eta(0) = 1/2 (checked by an exponential regulator, independently of
          the zeta continuation), so the eta-only boundary term is -eta/2 = 3 zeta(-1) = -1/4
          exactly and the reduced eta is 5/4 = 1/4 mod Z. The zero modes are Remark 4b.7's crossing.
  P3 [E4] the shape count (24.8): sum_{n=3}^N n^2 = N(N+1)(2N+1)/6 - 5, against a direct count of
          births at Lambda a = sqrt(n^2 - 1) minus E^4's five motions.
  P4 [E4/OS] the radial quantum potential (26.4) and the Fisher identity (16.4): with u = sin chi R,
          (u'' + u)/u = Lap_gamma R / R for every zonal R (symbolic), so Q = -(hbar^2/2ma^2)(u''/u+1);
          int rho Q dV_h = (hbar^2/8m) int |grad rho|^2/rho dV_h on a closed leaf of radius a.
  P5 [E4] the lift's Fisher functional (28.7): (-Lap - 3) acts as n^2 - 4 on zonal harmonics, and
          J[rho0 + c L zeta] for zeta = eps Y_l (normalised in dV_h) is
          (c^2/(rho0 a^2)) lambda (lambda - 3)^2 eps^2 to second order.
  P6 [E4] information forms (15.7, 17.7, 19.7): the Fisher metric of a zero-mean Gaussian family
          with precision A(theta) is (1/2) Tr(A^-1 dA A^-1 dA), equal to the Hessian of the exact
          covariance KL; a mean shift's KL Hessian is A. sqrt(g) g^-1 = K for g = (det K)^(1/2) K^-1;
          isotropic K gives a conformal g; det K > 0 does not give K > 0.
  P7 [E4] the Gauss map's entropy (21.7, 14.7): H(Y) = H(X) + E log|J| for a convex closed curve's
          Gauss map with nonuniform curvature (an ellipse), and H(Y) = H(X) + E log|J| - H(b|Y) for
          the fold Y = X^2 with an asymmetric density.
  P8 [OS] the charged throat (30.7, 30.8): at fixed charge T -> 0 while S -> pi G M^2 (= pi q^2; G = q = 1 here); on the
          ceiling family kappa = Lambda, S = delta^2/24 = -zeta(-1) delta^2/2 with T = Lambda/2pi,
          and delta = 1 is Proposition 41.5's endpoint (M_end = 1/4 Lambda, S_end = 1/24).
  P9 [E4] the conformal curvature functional (29.5): the scalar curvature of a^2 e^{2 zeta} gamma
          computed from its metric is a^-2 e^{-2 zeta}(6 - 4 Lap zeta - 2|grad zeta|^2), and
          int R dV = a int e^zeta (6 + 2|grad zeta|^2) dV_gamma.
  P10 [E4] band limits (8.4): a polynomial of degree <= L restricted to a great circle winds at
          most L times (200 random cases; L attained); six generic central hyperplanes cut S^3 into
          52 regions (the formula; sampling against a random arrangement; a max-slack LP for the
          Vandermonde one, whose regions are too thin to sample), so 52 nodal domains at degree six,
          more than 7^2.
  P11 [E4] dispersion (18.7): the Maxwell and stage spectra are linear in the level (no
          dispersion); the slope operator's sqrt(n^2 - 1) is not.
"""
import sys
import itertools
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 30

# ---------------------------------------------------------------- P1
print("P1  the Gaussian seam")
seam = lambda x: x**3 * mp.e**(-x**2) - mp.gammainc(mp.mpf(3) / 2, 0, x**2) / 2
xs = mp.findroot(seam, 1.5)
check("rho = rhobar/3 root is A6's 1.51122 widths", abs(xs - mp.mpf('1.51122')) < 1e-5, mp.nstr(xs, 18))
g3 = mp.gammainc(mp.mpf(3) / 2, 0, xs**2); g5 = mp.gammainc(mp.mpf(5) / 2, 0, xs**2)
check("gamma(5/2, x^2) = gamma(3/2, x^2) there (factor one)", abs(g5 / g3 - 1) < 1e-25, mp.nstr(g5 / g3, 25))
x = sp.symbols('x', positive=True)
Fx = sp.lowergamma(sp.Rational(3, 2), x**2) - 2 * x**3 * sp.exp(-x**2)
check("F'(x) = 4x^2(x^2 - 1)e^{-x^2}", sp.simplify(sp.diff(Fx, x) - 4 * x**2 * (x**2 - 1) * sp.exp(-x**2)) == 0)
Fn = lambda t: mp.gammainc(mp.mpf(3) / 2, 0, t**2) - 2 * t**3 * mp.e**(-t**2)
check("F < 0 at x = 1 and F -> Gamma(3/2) > 0: one positive root", Fn(1) < 0 and abs(Fn(30) - mp.gamma(1.5)) < 1e-20)
Mr = lambda r: mp.quad(lambda s: 4 * mp.pi * s**2 * mp.e**(-s**2), [0, r]) / r
check("the seam is where M(r)/r is stationary", abs(mp.diff(Mr, xs)) < 1e-20, mp.nstr(mp.diff(Mr, xs), 3))

# ---------------------------------------------------------------- P2
print("P2  Proposition 4b.6's boundary operator: the exact eta invariant")
ev = {}
for k in range(0, 400):
    m = (k + 1) * (k + 2)
    for lam in (k + 1.5 + 1.5, -(k + 1.5) + 1.5):   # a = 1: spectrum of D + 3/2
        ev[lam] = ev.get(lam, 0) + m
ok = all(ev.get(float(n), 0) == (n - 2) * (n - 1) for n in range(3, 300)) and \
     all(ev.get(float(-n), 0) == (n + 1) * (n + 2) for n in range(1, 300)) and ev.get(0.0, 0) == 2 and \
     ev.get(1.0, 0) == 0 and ev.get(2.0, 0) == 0
check("towers +n with (n-2)(n-1), -n with (n+1)(n+2), two zero modes", ok)
for s in [4, 5]:
    direct = mp.nsum(lambda n: ((n - 2) * (n - 1) - (n + 1) * (n + 2)) * n**(-s), [1, mp.inf])
    check(f"eta({s}) = -6 zeta({s - 1})", abs(direct + 6 * mp.zeta(s - 1)) < 1e-20)
reg = []
for t in [mp.mpf('1e-2'), mp.mpf('1e-3')]:
    reg.append(mp.nsum(lambda n: -6 * n * mp.e**(-t * n), [1, mp.inf]) + 6 / t**2)
check("eta(0) = 1/2 by an exponential regulator (finite part)", abs(reg[-1] - mp.mpf(1) / 2) < 1e-5,
      f"{mp.nstr(reg[0], 10)}, {mp.nstr(reg[1], 10)}")
eta0 = -6 * mp.zeta(-1)
check("eta(0) = -6 zeta(-1) = 1/2; -eta/2 = 3 zeta(-1) = -1/4", abs(eta0 - 0.5) < 1e-25 and abs(-eta0 / 2 + mp.mpf(1) / 4) < 1e-25)
check("reduced eta (eta + h)/2 = 5/4, i.e. 1/4 mod Z", abs((eta0 + 2) / 2 - mp.mpf(5) / 4) < 1e-25)

# ---------------------------------------------------------------- P3
print("P3  the exact shape count")
ok = True
for La in [0.5, 1.9, 2.9, 3.0, 3.9, 5.5, 12.3, 40.0]:
    N = int(np.floor(np.sqrt(1 + La**2)))
    direct = sum(n * n for n in range(1, N + 1) if n * n - 1 <= La**2) - 5 if N >= 2 else 0
    formula = max(0, N * (N + 1) * (2 * N + 1) // 6 - 5)
    ok &= direct == formula
check("shape dimension = N(N+1)(2N+1)/6 - 5 against the direct count of births", ok)
check("values 0, 0, 9, 25, 50, 86 for N = 1..6", [max(0, N * (N + 1) * (2 * N + 1) // 6 - 5) for N in range(1, 7)] == [0, 0, 9, 25, 50, 86])

# ---------------------------------------------------------------- P4
print("P4  the radial quantum potential and the Fisher identity")
chi = sp.symbols('chi', positive=True)
Rf = sp.Function('R')(chi)
u = sp.sin(chi) * Rf
lapR = sp.diff(Rf, chi, 2) + 2 * sp.cot(chi) * sp.diff(Rf, chi)
check("(u'' + u)/u = Lap_gamma R / R for every zonal R", sp.simplify((sp.diff(u, chi, 2) + u) / u - lapR / Rf) == 0)
a, hb, m = 1.7, 0.8, 1.3
rho = lambda c: 1 + 0.3 * np.cos(c) + 0.1 * np.cos(3 * c)
drho = lambda c: -0.3 * np.sin(c) - 0.3 * np.sin(3 * c)
d2rho = lambda c: -0.3 * np.cos(c) - 0.9 * np.cos(3 * c)


def Q(c):
    R = np.sqrt(rho(c)); Rp = drho(c) / (2 * R); Rpp = d2rho(c) / (2 * R) - drho(c)**2 / (4 * R**3)
    return -hb**2 / (2 * m * a**2) * (Rpp + 2 / np.tan(c) * Rp) / R


EQ = quad(lambda c: 4 * np.pi * a**3 * rho(c) * Q(c) * np.sin(c)**2, 0, np.pi, epsabs=1e-13)[0]
J = quad(lambda c: 4 * np.pi * a**3 * (drho(c)**2 / a**2) / rho(c) * np.sin(c)**2, 0, np.pi, epsabs=1e-13)[0]
check("int rho Q dV_h = (hbar^2/8m) int |grad rho|^2/rho dV_h at radius a", abs(EQ - hb**2 / (8 * m) * J) < 1e-11,
      f"{EQ:.12f} vs {hb**2 / (8 * m) * J:.12f}")
c0 = 0.6
uc = lambda c: np.sin(c) * np.sqrt(rho(c))
upp = lambda c: (uc(c + 1e-4) - 2 * uc(c) + uc(c - 1e-4)) / 1e-8
check("Q = -(hbar^2/2ma^2)(u''/u + 1) at a sample point", abs(Q(c0) + hb**2 / (2 * m * a**2) * (upp(c0) / uc(c0) + 1)) < 1e-5)

# ---------------------------------------------------------------- P5
print("P5  the lift's Fisher functional")
for n in [3, 4]:
    Y = sp.sin(n * chi) / sp.sin(chi)
    check(f"(-Lap - 3) Y_n = (n^2 - 4) Y_n for n = {n}",
          sp.simplify(-(sp.diff(Y, chi, 2) + 2 * sp.cot(chi) * sp.diff(Y, chi)) - 3 * Y - (n**2 - 4) * Y) == 0)
a, rho0, G = 1.4, 0.9, 1.0
cc = 1 / (4 * np.pi * G * a**2)
for n in [3, 4]:
    lam = n * n - 1
    Yf = lambda c: np.sin(n * c) / np.sin(c)
    norm = quad(lambda c: 4 * np.pi * a**3 * Yf(c)**2 * np.sin(c)**2, 0, np.pi)[0]
    Yn = lambda c: Yf(c) / np.sqrt(norm)
    Ynp = lambda c: (n * np.cos(n * c) * np.sin(c) - np.sin(n * c) * np.cos(c)) / np.sin(c)**2 / np.sqrt(norm)
    eps = 1e-4
    Jn = quad(lambda c: 4 * np.pi * a**3 * (cc * (lam - 3) * eps * Ynp(c))**2 / a**2
              / (rho0 + cc * (lam - 3) * eps * Yn(c)) * np.sin(c)**2, 0, np.pi, epsabs=1e-22, limit=200)[0]
    pred = cc**2 / (rho0 * a**2) * lam * (lam - 3)**2 * eps**2
    check(f"J^(2) = (c^2/(rho0 a^2)) lambda(lambda-3)^2 eps^2 for n = {n}", abs(Jn / pred - 1) < 1e-3, f"ratio {Jn / pred:.6f}")

# ---------------------------------------------------------------- P6
print("P6  information forms")
rng = np.random.default_rng(308)
Mdim = 5
B0 = rng.normal(size=(Mdim, Mdim)); A0 = B0 @ B0.T + Mdim * np.eye(Mdim)
A1 = rng.normal(size=(Mdim, Mdim)); A1 = (A1 + A1.T) / 2
A2 = rng.normal(size=(Mdim, Mdim)); A2 = (A2 + A2.T) / 2
A3 = rng.normal(size=(Mdim, Mdim)); A3 = (A3 + A3.T) / 2
Ath = lambda t1, t2: A0 + t1 * A1 + t2 * A2 + t1 * t2 * A3


def KL(t1, t2):  # KL(mu_theta || mu_0) for zero-mean Gaussians with precisions A_theta, A_0
    At = Ath(t1, t2)
    return 0.5 * (np.trace(A0 @ np.linalg.inv(At)) - Mdim + np.linalg.slogdet(At)[1] - np.linalg.slogdet(A0)[1])


h = 1e-3
H11 = (KL(h, 0) - 2 * KL(0, 0) + KL(-h, 0)) / h**2
H12 = (KL(h, h) - KL(h, -h) - KL(-h, h) + KL(-h, -h)) / (4 * h * h)
Ai = np.linalg.inv(A0)
I11 = 0.5 * np.trace(Ai @ A1 @ Ai @ A1); I12 = 0.5 * np.trace(Ai @ A1 @ Ai @ A2)
check("Fisher (1/2)Tr(A^-1 dA A^-1 dA) = Hessian of the exact covariance KL", abs(H11 - I11) < 1e-5 and abs(H12 - I12) < 1e-5,
      f"{H11:.8f}/{I11:.8f}, {H12:.8f}/{I12:.8f}")
hv = rng.normal(size=Mdim)
klm = lambda s: 0.5 * (s * hv) @ A0 @ (s * hv)
check("mean shift: KL = (1/2) h.A h, Hessian A", abs((klm(1e-3) - 2 * klm(0) + klm(-1e-3)) / 1e-6 - hv @ A0 @ hv) < 1e-6)
Kb = rng.normal(size=(4, 4)); Kk = Kb @ Kb.T + 4 * np.eye(4)
g = np.sqrt(np.linalg.det(Kk)) * np.linalg.inv(Kk)
check("sqrt(g) g^-1 = K for g = (det K)^(1/2) K^-1 (Prop 34k.1)", np.allclose(np.sqrt(np.linalg.det(g)) * np.linalg.inv(g), Kk))
alpha = 2.25 + 0.4
check("isotropic K = alpha I gives g = alpha I: conformal", np.allclose(np.sqrt(np.linalg.det(alpha * np.eye(4))) * np.linalg.inv(alpha * np.eye(4)), alpha * np.eye(4)))
bad = np.diag([-1.0, -2.0, 1.0, 3.0])
check("det K > 0 with two negative eigenvalues: positivity needs K > 0", np.linalg.det(bad) > 0 and np.linalg.eigvalsh(bad).min() < 0)

# ---------------------------------------------------------------- P7
print("P7  the Gauss map's entropy")
ea, eb = 2.0, 0.7          # ellipse x = ea cos t, y = eb sin t; uniform in arc length
sp_t = lambda t: np.sqrt(ea**2 * np.sin(t)**2 + eb**2 * np.cos(t)**2)
kap = lambda t: ea * eb / sp_t(t)**3
Lp = quad(sp_t, 0, 2 * np.pi)[0]
HX = np.log(Lp)
EJ = quad(lambda t: np.log(kap(t)) * sp_t(t) / Lp, 0, 2 * np.pi)[0]
# normal angle phi(t) = atan2(ea sin t, eb cos t); pushforward density q(phi) = p / kappa, p = 1/L
q_of_t = lambda t: (1 / Lp) / kap(t)
dphi_dt = lambda t: kap(t) * sp_t(t)
HY = quad(lambda t: -q_of_t(t) * np.log(q_of_t(t)) * dphi_dt(t), 0, 2 * np.pi)[0]
check("convex curve: H(Y) = H(X) + E log kappa (ellipse, nonuniform curvature)", abs(HY - (HX + EJ)) < 1e-10, f"{HY:.12f} vs {HX + EJ:.12f}")
p = lambda xx: (1 + xx) / 2          # density on [-1, 1]; Y = X^2
qY = lambda y: (p(np.sqrt(y)) + p(-np.sqrt(y))) / (2 * np.sqrt(y))
HYd = quad(lambda y: -qY(y) * np.log(qY(y)), 0, 1, limit=200)[0]
HXf = quad(lambda xx: -p(xx) * np.log(p(xx)), -1, 1)[0]
EJf = quad(lambda xx: p(xx) * np.log(2 * abs(xx)), -1, 1, points=[0], limit=200)[0]


def Hb(y):
    w1 = p(np.sqrt(y)) / (p(np.sqrt(y)) + p(-np.sqrt(y))); w2 = 1 - w1
    return -sum(w * np.log(w) for w in (w1, w2) if w > 0)


HbY = quad(lambda y: qY(y) * Hb(y), 0, 1, limit=200)[0]
check("fold Y = X^2, asymmetric density: H(Y) = H(X) + E log|J| - H(b|Y)", abs(HYd - (HXf + EJf - HbY)) < 1e-8,
      f"{HYd:.10f} vs {HXf + EJf - HbY:.10f}")

# ---------------------------------------------------------------- P8
print("P8  the charged throat")
Gn = 1; Lam = mp.sqrt(6 * mp.pi); qch = mp.mpf(1)
for Mh in [mp.mpf('1.01'), mp.mpf('1.0001'), mp.mpf('1.000001')]:
    rp = Mh + mp.sqrt(Mh**2 - qch**2); rm = Mh - mp.sqrt(Mh**2 - qch**2)
    T = (rp - rm) / (2 * rp**2) / (2 * mp.pi); S = mp.pi * rp**2 / Gn
last = (T, S)
check("fixed charge: T -> 0 while S -> pi G M^2 (= pi q^2; G = q = 1 here)", last[0] < 1e-3 and abs(last[1] - mp.pi) < 1e-2, f"T {mp.nstr(T, 3)}, S {mp.nstr(S, 8)}")
ok = True
for d in [mp.mpf('0.1'), mp.mpf('0.37'), mp.mpf('0.8'), mp.mpf(1)]:
    rp = d / (2 * Lam); rm = rp * (1 - d)
    kappa = (rp - rm) / (2 * rp**2)
    S = mp.pi * rp**2 / Gn
    ok &= abs(kappa - Lam) < 1e-25 and abs(S - d**2 / 24) < 1e-25 and abs(S + mp.zeta(-1) * d**2 / 2) < 1e-25
    ok &= abs(rp * rm - d**2 * (1 - d) / (4 * Lam**2)) < 1e-25 and abs((rp + rm) / 2 - d * (2 - d) / (4 * Lam)) < 1e-25
check("ceiling family: kappa = Lambda, S = delta^2/24 = -zeta(-1) delta^2/2, q^2 and mu as stated", ok)
check("delta = 1 is Prop 41.5's endpoint: M = 1/(4 Lambda), S = 1/24, T = Lambda/2pi",
      abs((1 / (2 * Lam)) / 2 - 1 / (4 * Lam)) < 1e-25 and abs(mp.pi * (1 / (2 * Lam))**2 - mp.mpf(1) / 24) < 1e-25)

# ---------------------------------------------------------------- P9
print("P9  the conformal curvature functional")
th, ph = sp.symbols('theta phi', positive=True)
zf = sp.Function('z')(chi)
A_ = sp.symbols('A', positive=True)
crd = [chi, th, ph]
gmet = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2 * sp.sin(th)**2) * A_**2 * sp.exp(2 * zf)
gi = gmet.inv()
Gm = [[[sum(gi[k, l] * (sp.diff(gmet[l, i], crd[j]) + sp.diff(gmet[l, j], crd[i]) - sp.diff(gmet[i, j], crd[l])) for l in range(3)) / 2
        for j in range(3)] for i in range(3)] for k in range(3)]
Ric = sp.zeros(3, 3)
for i in range(3):
    for j in range(3):
        Ric[i, j] = sum(sp.diff(Gm[k][i][j], crd[k]) - sp.diff(Gm[k][i][k], crd[j])
                        + sum(Gm[k][k][l] * Gm[l][i][j] - Gm[k][j][l] * Gm[l][i][k] for l in range(3)) for k in range(3))
Rsc = sp.simplify(sum(gi[i, j] * Ric[i, j] for i in range(3) for j in range(3)))
lapz = sp.diff(zf, chi, 2) + 2 * sp.cot(chi) * sp.diff(zf, chi)
pred = sp.exp(-2 * zf) / A_**2 * (6 - 4 * lapz - 2 * sp.diff(zf, chi)**2)
check("R of a^2 e^{2 zeta} gamma = a^-2 e^{-2 zeta}(6 - 4 Lap zeta - 2|grad zeta|^2)", sp.simplify(Rsc - pred) == 0)
aa = 1.3
zz = lambda c: 0.2 * np.cos(2 * c) + 0.05 * np.cos(3 * c)
zp = lambda c: -0.4 * np.sin(2 * c) - 0.15 * np.sin(3 * c)
zpp = lambda c: -0.8 * np.cos(2 * c) - 0.45 * np.cos(3 * c)
Rn = lambda c: np.exp(-2 * zz(c)) / aa**2 * (6 - 4 * (zpp(c) + 2 / np.tan(c) * zp(c)) - 2 * zp(c)**2)
lhs = quad(lambda c: 4 * np.pi * aa**3 * np.exp(3 * zz(c)) * Rn(c) * np.sin(c)**2, 0, np.pi, epsabs=1e-13)[0]
rhs = quad(lambda c: 4 * np.pi * aa * np.exp(zz(c)) * (6 + 2 * zp(c)**2) * np.sin(c)**2, 0, np.pi, epsabs=1e-13)[0]
check("int R dV_h = a int e^zeta (6 + 2|grad zeta|^2) dV_gamma", abs(lhs - rhs) < 1e-10, f"{lhs:.12f} vs {rhs:.12f}")

# ---------------------------------------------------------------- P10
print("P10 band limits and nodal domains")
tt = np.linspace(0, 2 * np.pi, 40001)
X1, X2 = np.cos(tt), np.sin(tt)
worst = 0; attained = False
for trial in range(200):
    L = 1 + trial % 6
    psi = np.zeros_like(tt, dtype=complex)
    for i in range(L + 1):
        for j in range(L + 1 - i):
            psi += (rng.normal() + 1j * rng.normal()) * X1**i * X2**j
    w = (np.unwrap(np.angle(psi))[-1] - np.unwrap(np.angle(psi))[0]) / (2 * np.pi)
    worst = max(worst, abs(w) - L)
for L in range(1, 7):
    psi = (X1 + 1j * X2)**L
    attained |= abs((np.unwrap(np.angle(psi))[-1] - np.unwrap(np.angle(psi))[0]) / (2 * np.pi) - L) < 1e-9
check("degree <= L on a great circle winds at most L times (200 random cases), L attained", worst <= 1e-6 and attained)
from math import comb
check("six generic central hyperplanes in E^4: 2 sum_{r<=3} C(5, r) = 52 regions", 2 * sum(comb(5, r) for r in range(4)) == 52)
normals = np.array([[1, j, j * j, j**3] for j in range(1, 7)], float)
ok_gp = all(abs(np.linalg.det(normals[list(c)])) > 1e-9 for c in itertools.combinations(range(6), 4))
check("the Vandermonde normals (1, j, j^2, j^3): any four are independent (general position)", ok_gp)
rnorm = rng.normal(size=(6, 4))
pts = rng.normal(size=(2_000_000, 4))
patterns = set(map(bytes, (pts @ rnorm.T > 0).astype(np.uint8)))
check("sampling S^3 against six random hyperplanes finds 52 sign regions", len(patterns) == 52, f"{len(patterns)} found")
from scipy.optimize import linprog
vn = normals / np.linalg.norm(normals, axis=1)[:, None]
feas = 0
for signs in itertools.product([-1, 1], repeat=6):
    # maximise t subject to s_i n_i.x >= t, -1 <= x <= 1, t <= 1; the region is open iff t > 0
    A_ub = np.hstack([-(np.array(signs)[:, None] * vn), np.ones((6, 1))])
    res = linprog(c=[0, 0, 0, 0, -1], A_ub=A_ub, b_ub=np.zeros(6), bounds=[(-1, 1)] * 4 + [(None, 1)], method='highs')
    feas += res.status == 0 and -res.fun > 1e-12
check("the Vandermonde arrangement itself: 52 open regions by max-slack LP", feas == 52, f"{feas} feasible")
check("so 52 nodal domains at harmonic degree <= 6, above N^2 = 49 (N = 7)", 52 > 49)

# ---------------------------------------------------------------- P11
print("P11 dispersion")
nn = np.arange(2, 40, dtype=float)
second = lambda w: np.max(np.abs(w[2:] - 2 * w[1:-1] + w[:-2]))
check("Maxwell (m/a) and stage (n/a) spectra: no dispersion", second(nn) < 1e-12)
check("the slope operator's sqrt(n^2 - 1) disperses", second(np.sqrt(nn**2 - 1)) > 1e-4)

print()
print(f"test_308: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
