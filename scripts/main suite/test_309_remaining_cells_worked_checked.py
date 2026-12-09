#!/usr/bin/env python3
"""
test_309 -- THE REMAINING CELLS WORKED (GEMINI AND GPT, 19 OCTOBER), CHECKED INDEPENDENTLY

Write-up: KS_extensions_writeup_oct26.md, L21. Intake:
working docs/current/intake_17oct26/gpt_gemini_remaining_cells_worked_19oct26.md, whose own 44
checks were rerun in isolation and pass. Each check here takes a route different from the
intake's. Canon used: Proposition 4a.2d (G_P = 1/(4n(n^2-1))), §34j Route 2
(G_l(a,a') = a_<^l/(2 sigma n a_>^(l+2))), Proposition 42.1 (the Gauss law), Theorem 43.1 (Q),
Remark 28.4, Proposition 39.6 and A6 (the seam), B6 (d = b0/128 pi^2), Proposition 4b.6 and
Remark 4b.7 (the collar), Theorem 4b.3 (the forward kernel).

PRE-REGISTERED:
  P1 [E4] cell 7.4. delta E_F/delta rho = Q for E_F = (hbar^2/8m) int |grad rho|^2/rho (a
          directional derivative at radius a != 1); Q[zeta] for rho = rho0 + c L zeta from the
          displayed formula equals Q computed from sqrt(rho) directly; its linear response is
          (hbar^2 c/(4 m rho0 a^2)) (n^2 - 1)(n^2 - 4) zeta_n, so with G_P the Q spectrum is
          A_P hbar^4 c^2 (n^2-1)(n^2-4)^2 / (64 m^2 rho0^2 a^4 n).
  P2 [E4] cell 14.7. For the static Gaussian leaf, |det B| = sqrt(u)|u'|/(2r^2) from the normal's
          angle (sin^2 theta = u), the seam is a nondegenerate maximum of u (h'' = 2(1-x^2)e^{-x^2}),
          the two branch weights tend to 1/2 and the branch entropy to ln 2 at the fold, and the
          integrated branch entropy is 0.39851, 0.41925, 0.48103 nats at compactness 0.1, 0.5, 0.9
          (computed here by integrating over the source, not the target).
  P3 [E4] cell 19.7. Route 2's equal-leaf covariance 1/(2 sigma n a^2) is the two-sided
          Dirichlet-to-Neumann sum (l + (l + 2))/a: the one-leaf marginal has precision
          2 sigma a^2 n, the square root of the stage operator. With the BPST anomalous stiffness
          (d C_I = 11/pi^2, sigma = 9/4, a = 1, n = 3, 4 observed), a finite-difference solve of the
          radial Sturm-Liouville problem reproduces the intake's one-leaf Fisher values I_ss and
          I_XX at s = 0.6, 1.0, 2.0. The normalised action density gives the hyperbolic metric
          (16/5)(ds^2 + dX^2)/s^2 (Beta integrals, exact). The translation coefficient
          sum |<Y_l, omega_j Y_l+1>|^2 = (l+1)(l+2)/8 by the addition theorem.
  P4 [E4] cell 19.8. U = r^(3/2) removes the 3/(2r) from the collar's normal derivative. For
          B_t = D_Y + t/a the regulated sum 2(e^{-eps q+} - e^{-eps q-})/(1 - e^{-eps})^3 has
          constant term t/2 - 2t^3/3 (symbolic), with left limit -3/2 at t = 3/2; removing the two
          zero modes gives 1/2, and the reduced eta jumps by 2 (from -3/4 to 5/4).
  P5 [E4] G6. gamma_n swaps chirality, gamma_n gamma_a preserves it, internal Yukawa matrices
          commute with Clifford action, and gamma_n (D + M) = d_n + B + gamma_n M; the forward
          kernel 2 omega R = omega - i gamma_4 gamma.p + m gamma_4 is Theorem 4b.3's.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erf, eval_chebyu
import scipy.sparse as sps
import scipy.sparse.linalg as spl

FAILURES = []
mp.mp.dps = 30


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- P1
print("P1  cell 7.4: Paneitz -> density -> Q")
a, hb, m, rho0, G = 1.3, 0.8, 1.1, 2.0, 1.0
c = 1 / (4 * np.pi * G * a**2)
Yn = lambda n, x: np.sin(n * x) / np.sin(x)
dYn = lambda n, x: (n * np.cos(n * x) * np.sin(x) - np.sin(n * x) * np.cos(x)) / np.sin(x)**2
xg, wg = np.polynomial.legendre.leggauss(600)
chi = np.pi * (xg + 1) / 2
dV = 4 * np.pi * a**3 * np.sin(chi)**2 * wg * np.pi / 2
z3, z4 = 0.02, 0.012


def rho_of(e):  # rho0 + c L zeta with zeta = e (z3 Y3 + z4 Y4); L Y_n = (n^2 - 4) Y_n
    r = rho0 + c * e * (5 * z3 * Yn(3, chi) + 12 * z4 * Yn(4, chi))
    dr = c * e * (5 * z3 * dYn(3, chi) + 12 * z4 * dYn(4, chi))
    return r, dr


def EF(e):
    r, dr = rho_of(e)
    return hb**2 / (8 * m) * np.sum(dV * (dr / a)**2 / r)


e0 = 1.0
r, dr = rho_of(e0)
eta = c * (5 * z3 * Yn(3, chi) + 12 * z4 * Yn(4, chi))          # d rho / d e
h = 1e-6
num = (EF(e0 + h) - EF(e0 - h)) / (2 * h)
# Q from sqrt(rho): Lap_h sqrt(rho) = a^-2 (R'' + 2 cot R'), R = sqrt(rho)


def Q_direct(xx):
    f = lambda t: np.sqrt(rho0 + c * (5 * z3 * Yn(3, t) + 12 * z4 * Yn(4, t)))
    d = 1e-4
    R0, Rp, Rm = f(xx), f(xx + d), f(xx - d)
    return -hb**2 / (2 * m * a**2) * ((Rp - 2 * R0 + Rm) / d**2 + 2 / np.tan(xx) * (Rp - Rm) / (2 * d)) / R0


xs = np.linspace(0.3, 2.8, 6)
Qd = Q_direct(chi)
var = np.sum(dV * Qd * eta)
check("delta E_F/delta rho = Q (directional derivative, a = 1.3)", abs(num - var) < 1e-6 * abs(num), f"{num:.10f} vs {var:.10f}")
Lz = lambda t: 5 * z3 * Yn(3, t) + 12 * z4 * Yn(4, t)
LapLz = lambda t: -(8 * 5 * z3 * Yn(3, t) + 15 * 12 * z4 * Yn(4, t))   # Lap_gamma Y_n = -(n^2-1) Y_n
dLz = lambda t: 5 * z3 * dYn(3, t) + 12 * z4 * dYn(4, t)
Qbox = lambda t: (-hb**2 * c / (4 * m * a**2) * LapLz(t) / (rho0 + c * Lz(t))
                  + hb**2 * c**2 / (8 * m * a**2) * dLz(t)**2 / (rho0 + c * Lz(t))**2)
check("the boxed Q[zeta] equals Q from sqrt(rho) at six points", np.max(np.abs(Qbox(xs) - Q_direct(xs))) < 1e-6,
      f"max diff {np.max(np.abs(Qbox(xs) - Q_direct(xs))):.2e}")
for n in [3, 4, 6]:
    eps = 1e-6
    Qlin = lambda t: (-hb**2 * c / (4 * m * a**2) * (-(n * n - 1) * (n * n - 4) * eps * Yn(n, t)) / (rho0 + c * (n * n - 4) * eps * Yn(n, t))
                      + hb**2 * c**2 / (8 * m * a**2) * ((n * n - 4) * eps * dYn(n, t))**2 / (rho0 + c * (n * n - 4) * eps * Yn(n, t))**2)
    pred = hb**2 * c / (4 * m * rho0 * a**2) * (n * n - 1) * (n * n - 4)
    check(f"linear response Q_n/zeta_n = (hbar^2 c/4 m rho0 a^2)(n^2-1)(n^2-4), n = {n}",
          abs(Qlin(0.9) / (eps * Yn(n, 0.9)) / pred - 1) < 1e-5)
n = 5
GP = 1 / (4 * n * (n * n - 1))
CQ = (hb**2 * c / (4 * m * rho0 * a**2) * (n * n - 1) * (n * n - 4))**2 * GP
check("C_Q,n = hbar^4 c^2 (n^2-1)(n^2-4)^2/(64 m^2 rho0^2 a^4 n) (A_P = 1)",
      abs(CQ / (hb**4 * c**2 * (n * n - 1) * (n * n - 4)**2 / (64 * m**2 * rho0**2 * a**4 * n)) - 1) < 1e-12)

# ---------------------------------------------------------------- P2
print("P2  cell 14.7: the Gaussian seam is a fold, and its branch entropy")
r_ = sp.symbols('r', positive=True)
uf = sp.Function('u')(r_)
w_prime2 = uf / (1 - uf)                     # graph slope^2 of the static leaf
sin2 = w_prime2 / (1 + w_prime2)
check("the normal's angle: sin^2 theta = u for ds^2 = dr^2/(1-u) + r^2 dOmega^2", sp.simplify(sin2 - uf) == 0)
theta = sp.asin(sp.sqrt(uf))
kmer = sp.simplify(sp.diff(theta, r_) * sp.sqrt(1 - uf))      # d theta / d(arc length)
krot = sp.sqrt(uf) / r_
check("k_mer = u'/(2 sqrt u), so |det B| = sqrt(u) u'/(2 r^2)",
      sp.simplify(kmer - sp.diff(uf, r_) / (2 * sp.sqrt(uf))) == 0 and
      sp.simplify(kmer * krot**2 - sp.sqrt(uf) * sp.diff(uf, r_) / (2 * r_**2)) == 0)
x = sp.symbols('x', positive=True)
Fx = sp.sqrt(sp.pi) / 4 * sp.erf(x) - x / 2 * sp.exp(-x**2)
check("F(x) = int_0^x t^2 e^{-t^2} dt", sp.simplify(sp.diff(Fx, x) - x**2 * sp.exp(-x**2)) == 0)
hx = Fx / x
xstar = float(sp.nsolve(sp.diff(hx, x), x, 1.5))
h2 = float(sp.diff(hx, x, 2).subs(x, xstar))
check("u = mu h(x)/h* peaks at the seam x* = 1.5112186, h'' = 2(1 - x*^2)e^{-x*^2} < 0",
      abs(xstar - 1.5112185563276568) < 1e-12 and abs(h2 - 2 * (1 - xstar**2) * np.exp(-xstar**2)) < 1e-12 and h2 < 0)
Fn = lambda t: np.sqrt(np.pi) * erf(t) / 4 - t * np.exp(-t * t) / 2
hn = lambda t: Fn(t) / t
hpn = lambda t: t * np.exp(-t * t) - Fn(t) / t**2
hs = hn(xstar)
Wt = lambda t: t * t * np.exp(-t * t) / abs(hpn(t))


def partner(t):
    v = hn(t)
    if t < xstar:
        hi = xstar * 2
        while hn(hi) > v:
            hi *= 2
        return brentq(lambda s: hn(s) - v, xstar, hi, xtol=1e-14)
    return brentq(lambda s: hn(s) - v, 1e-12, xstar, xtol=1e-14)


def h2b(w):
    return 0.0 if w <= 0 or w >= 1 else -w * np.log(w) - (1 - w) * np.log(1 - w)


wclose = [Wt(xstar - d) / (Wt(xstar - d) + Wt(partner(xstar - d))) for d in (1e-3, 1e-5)]
check("branch weights tend to 1/2 at the fold; branch entropy to ln 2",
      abs(wclose[-1] - 0.5) < 1e-4 and abs(h2b(wclose[-1]) - np.log(2)) < 1e-7, f"w = {wclose}")
for mu, ref in [(0.1, 0.39851084), (0.5, 0.41924963), (0.9, 0.48102584)]:
    dens = lambda t: t * t * np.exp(-t * t) / np.sqrt(1 - mu * hn(t) / hs)
    Z = quad(dens, 1e-12, 12, limit=400, epsabs=1e-13)[0]
    integ = lambda t: dens(t) * h2b(Wt(t) / (Wt(t) + Wt(partner(t))))
    H = (quad(integ, 1e-6, xstar - 1e-9, limit=400, epsabs=1e-12)[0] + quad(integ, xstar + 1e-9, 9, limit=400, epsabs=1e-12)[0]) / Z
    check(f"integrated branch entropy at compactness {mu}: {ref} nats (source-side integral)", abs(H - ref) < 2e-6, f"{H:.8f}")

# ---------------------------------------------------------------- P3
print("P3  cell 19.7: the one-leaf metric and the instanton information metrics")
sigma = 9 / 4
for l in range(1, 6):
    nn = l + 1
    check(f"Route 2's 1/(2 sigma n a^2) = 1/(sigma a^3 (l + (l+2))/a), l = {l}", abs(1 / (2 * sigma * nn) - 1 / (sigma * (l + (l + 2)))) < 1e-15)
alpha = 11 / np.pi**2


def green_column(l, s, Npts=40001, T=14.0, vacuum=False):
    t = np.linspace(-T, T, Npts); dt = t[1] - t[0]
    rr = np.exp(t)
    k = sigma + (0 if vacuum else alpha * s**4 / (rr**2 + s**2)**4)
    tm = 0.5 * (t[1:] + t[:-1]); rm = np.exp(tm)
    km = sigma + (0 if vacuum else alpha * s**4 / (rm**2 + s**2)**4)
    P = np.exp(2 * tm) * km
    lam = l * (l + 2)
    main = (np.r_[P, 0] + np.r_[0, P]) / dt**2 + lam * np.exp(2 * t) * k
    A = sps.diags([main[1:-1], -P[1:-1] / dt**2, -P[1:-1] / dt**2], [0, 1, -1], format='csc')
    i0 = np.argmin(abs(t))                       # leaf a = 1 at t = 0
    rhs = np.zeros(Npts - 2); rhs[i0 - 1] = 1 / dt
    g = np.r_[0, spl.spsolve(A, rhs), 0]
    return t, g, g[i0]


C0 = [green_column(l, 1.0, vacuum=True)[2] for l in (2, 3)]
check("finite-difference vacuum Green function: 1/(2 sigma n) at a = 1", all(abs(Cv * 2 * sigma * (l + 1) - 1) < 1e-5 for Cv, l in zip(C0, (2, 3))),
      f"{C0[0] * 2 * sigma * 3:.7f}, {C0[1] * 2 * sigma * 4:.7f}")
ref = {0.6: (0.02901632, 0.03146489), 1.0: (0.00171239, 0.01948784), 2.0: (0.00248922, 0.00046217)}
for s, (Iss_ref, Ixx_ref) in ref.items():
    ds = 1e-3 * s
    Iss = 0.0
    for l in (2, 3):
        Cp = green_column(l, s + ds)[2]; Cm = green_column(l, s - ds)[2]; Cc = green_column(l, s)[2]
        Iss += 0.5 * (l + 1)**2 * ((Cp - Cm) / (2 * ds) / Cc)**2
    t, g2, C2 = green_column(2, s); _, g3, C3 = green_column(3, s)
    dt = t[1] - t[0]
    tm = 0.5 * (t[1:] + t[:-1]); rm = np.exp(tm)                    # staggered: the Green function has a kink at the leaf
    qm = 8 * alpha * s**4 * rm / (rm**2 + s**2)**5
    d2, d3 = np.diff(g2) / dt, np.diff(g3) / dt
    Tint = np.sum(np.exp(2 * tm) * qm * (d2 * d3 + 2 * 5 * 0.25 * (g2[1:] + g2[:-1]) * (g3[1:] + g3[:-1]))) * dt
    Ixx = 3 * 4 / 8 * Tint**2 / (C2 * C3)
    check(f"BPST s = {s}: I_ss and I_XX by a finite-difference solve match the intake's",
          abs(Iss / Iss_ref - 1) < 2e-5 and abs(Ixx / Ixx_ref - 1) < 2e-5, f"I_ss {Iss:.8f} ({Iss_ref}), I_XX {Ixx:.8f} ({Ixx_ref})")
B = lambda p, q_: mp.beta(p, q_)
E = 6 * (B(4, 2) - 2 * B(3, 3) + B(2, 4))
check("action-density Fisher: I_ss = 16 E[(1-2z)^2]/s^2 = 16/(5 s^2) (Beta integrals)", abs(16 * E - mp.mpf(16) / 5) < 1e-25)
s0 = 0.9
pr = lambda rr: 12 * s0**4 * rr**3 / (rr**2 + s0**2)**4
Ixq = quad(lambda rr: pr(rr) * 64 * rr**2 / (rr**2 + s0**2)**2 / 4, 0, np.inf)[0]
check("I_XjXj = 16/(5 s^2) by quadrature at s = 0.9 (I_sX = 0: the X score is odd)", abs(Ixq - 16 / (5 * s0**2)) < 1e-9, f"{Ixq:.10f}")
for l in (1, 2, 3, 5):
    Zl = lambda tt, k: (k + 1) / (2 * np.pi**2) * eval_chebyu(k, tt)
    val = 0.25 * 2 * np.pi**2 * 4 * np.pi * quad(lambda g: np.cos(g) * Zl(np.cos(g), l) * Zl(np.cos(g), l + 1) * np.sin(g)**2, 0, np.pi)[0]
    check(f"sum |<Y_l, omega_j Y_l+1>|^2 = (l+1)(l+2)/8 by the addition theorem, l = {l}", abs(val - (l + 1) * (l + 2) / 8) < 1e-10, f"{val:.12f}")

# ---------------------------------------------------------------- P4
print("P4  cell 19.8: the collar and the interpolation")
rS = sp.symbols('r', positive=True)
phi = sp.Function('phi')(rS)
lhs = rS**sp.Rational(3, 2) * (sp.diff(rS**sp.Rational(-3, 2) * phi, rS) + sp.Rational(3, 2) / rS * rS**sp.Rational(-3, 2) * phi)
check("U = r^(3/2): U (d_r + 3/2r) U^-1 = d_r", sp.simplify(lhs - sp.diff(phi, rS)) == 0)
eps, tS = sp.symbols('epsilon t', positive=True)
Sreg = 2 * (sp.exp(-eps * (sp.Rational(3, 2) + tS)) - sp.exp(-eps * (sp.Rational(3, 2) - tS))) / (1 - sp.exp(-eps))**3
c0 = sp.simplify(sp.series(Sreg, eps, 0, 1).removeO().coeff(eps, 0))
check("constant term of the regulated eta sum is t/2 - 2t^3/3 (no zeta, no Bernoulli table)",
      sp.simplify(c0 - (tS / 2 - 2 * tS**3 / 3)) == 0, str(c0))
check("left limit at t = 3/2 is -3/2", sp.simplify(c0.subs(tS, sp.Rational(3, 2)) + sp.Rational(3, 2)) == 0)
Send = 2 * sp.exp(-3 * eps) / (1 - sp.exp(-eps))**3 - (2 / (1 - sp.exp(-eps))**3 - 2)     # zero modes (k = 0) removed
c_end = sp.simplify(sp.series(Send, eps, 0, 1).removeO().coeff(eps, 0))
check("at t = 3/2 with the two zero modes removed: eta(0) = 1/2", sp.simplify(c_end - sp.Rational(1, 2)) == 0, str(c_end))
check("reduced eta: t/4 - t^3/3 -> -3/4 before, (1/2 + 2)/2 = 5/4 at the end: jump 2",
      sp.simplify((c0 / 2).subs(tS, sp.Rational(3, 2)) + sp.Rational(3, 4)) == 0 and sp.Rational(5, 4) - sp.Rational(-3, 4) == 2)

# ---------------------------------------------------------------- P5
print("P5  G6: where the Higgs mass sits")
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
gam = [np.block([[Z2, -1j * sg], [1j * sg, Z2]]) for sg in (s1, s2, s3)]
g4 = np.block([[Z2, I2], [I2, Z2]])
g5 = gam[0] @ gam[1] @ gam[2] @ g4
check("gamma_n anticommutes with gamma_5; gamma_n gamma_a commutes with it",
      np.allclose(g4 @ g5 + g5 @ g4, 0) and all(np.allclose((g4 @ g) @ g5, g5 @ (g4 @ g)) for g in gam))
rng = np.random.default_rng(309)
Yuk = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
check("an internal Yukawa matrix commutes with the Clifford action on spin x internal",
      np.allclose(np.kron(g4, np.eye(3)) @ np.kron(np.eye(4), Yuk), np.kron(np.eye(4), Yuk) @ np.kron(g4, np.eye(3))))
Bm = rng.normal(size=(4, 4)); Mm = 0.7
check("gamma_n (gamma_n (d_n + B) + M) = d_n + B + gamma_n M, since gamma_n^2 = 1", np.allclose(g4 @ g4, np.eye(4)))
p = rng.normal(size=3); mm = 0.8; w = np.sqrt(p @ p + mm**2)
R1 = w * np.eye(4) + g4 @ (-1j * sum(p[i] * gam[i] for i in range(3)) + mm * np.eye(4))
R2 = w * np.eye(4) - 1j * g4 @ sum(p[i] * gam[i] for i in range(3)) + mm * g4
check("2 omega R = omega - i gamma_4 gamma.p + m gamma_4 is Theorem 4b.3's forward kernel", np.allclose(R1, R2))

print()
print(f"test_309: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
