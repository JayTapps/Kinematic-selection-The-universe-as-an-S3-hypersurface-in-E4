#!/usr/bin/env python3
"""test_652 -- reflection positivity for massive fields: the turn and the Liouville wall.

Canon: derivation v4 §4a.1-§4a.2d, §77.6(b) (theta = i * Delta sigma); ledger rows 77, 84, 85; matrix row 1
(the plane of the advance), row 5 (Liouville), row 22 (reflection positivity). Gemini's test_3021 P5
(Bisognano-Wichmann via Kontorovich-Lebedev; cross-check X13) is re-derived here independently and carried
through to the 4D measure, the expanding leaf and de Sitter's weight.

The statement. Fix the plane of the advance (the observer's normal n and one leaf direction), polar
coordinates (rho, theta) in it, u = ln rho, and transverse momentum k in the other two directions,
mu^2 = m^2 + k^2. For the free scalar of mass m on E^4,
    rho^2 (-Lap + m^2) = -d_theta^2 + L_mu,      L_mu = -d_u^2 + mu^2 e^{2u}   (Liouville's wall).
L_mu does not depend on theta. The mass sits in the wall on the leaf, not in the clock, so Proposition 4a.1's
chain runs with the advance-independent generator sqrt(L_mu) for every m >= 0. The dilation (the expanding
leaf, sigma = ln r) carries the same wall in its advance instead, which is Proposition 4a.2b's obstruction;
the quarter turn theta = i * Delta sigma (§77.6(b)) takes the turn's modes to the expanding leaf's.

  P1  [numeric] K_{i Om}(mu e^u) is an eigenfunction of L_mu with eigenvalue Om^2 (Kontorovich-Lebedev):
      the wall's spectrum is [0, inf), real and positive.
  P2  [numeric] the full turn: (1/pi^2) int_0^inf cosh(Om (pi - dth)) K_{iOm}(mu r1) K_{iOm}(mu r2) dOm
      = (1/2pi) K_0(mu |X1 - X2|), the massive kernel, for dth in (0, 2pi) including pi (test_3021 P5).
  P3  [symbolic + numeric] reflection through the leaf theta = 0 (the hyperplane orthogonal to n):
      cosh(Om(pi - th1 - th2)) = (e^{pi Om}/2) e^{-Om th1} e^{-Om th2} + (e^{-pi Om}/2) e^{Om th1} e^{Om th2},
      a positive sum of products, so the reflected form is a positive integral of squares; the reflected
      Gram matrix of the massive kernel is positive semi-definite for every mass checked.
  P4  [numeric] the turn is the 4D measure: int_0^inf k J0(k s) K0(d2 sqrt(k^2 + m^2)) dk / 4pi^2
      = m K1(m R) / (4 pi^2 R), R^2 = d2^2 + s^2; and the 4D massive Gram matrix reflected through the
      leaf is positive semi-definite for m = 0.3, 1, 4.
  P5  [numeric] the expanding leaf's own reflection: on S^3 level nu the dilation Green function is
      I_nu(m e^{u<}) K_nu(m e^{u>}), and summed over levels it is the same 4D kernel (one measure, two
      foliations). Reflected through a leaf by inversion u -> -u, the form is rank one and positive at
      m = 0 (Proposition 4a.2) and indefinite for m > 0 (Proposition 4a.2b, now from the measure itself).
  P6  [numeric] the quarter turn: K_{iOm}(i m tau) = -(i pi/2) e^{pi Om/2} H2_{iOm}(m tau), which solves
      the massive mode equation on the expanding (Milne) leaf, tau^2 f'' + tau f' + (m^2 tau^2 + Om^2) f = 0,
      and is positive-frequency (phase velocity -> -m). The turn's modes are the expanding leaf's massive
      modes in the vacuum the reconstruction returns.
  P7  [symbolic + numeric] de Sitter's weight (Proposition 4a.2d) with a mass:
      (D + m^2)(cosh s h) = cosh^3 s (-h'' + n^2 h - (2 - m^2) sech^2 s h). The well is even in s for every m,
      its depth falls from 2 to 2 - m^2, the n = 1 floor is 1 - lambda^2 > 0 for m > 0 (lambda(lambda+1) =
      2 - m^2), and the reflected Gram matrix through the reflection leaf is positive semi-definite.
  C1  [control] cosh(Om dth) in place of cosh(Om(pi - dth)) breaks P2.
  C2  [control] the same well moved off the reflection leaf (sech^2(s - 0.7)) breaks P7's positivity: the
      evenness about the reflection leaf is what is used.
Exit 0 only if all PASS.
"""
import sys
import random
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 30
ok = True


def check(name, cond, detail=""):
    global ok
    ok = ok and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + (f"   ({detail})" if detail else ""), flush=True)


def KiOm(Om, x):
    return mp.re(mp.besselk(1j * Om, x))


# ---------------------------------------------------------------- P1: the Liouville wall's eigenfunctions
worst = mp.mpf(0)
for mu in (mp.mpf("0.7"), mp.mpf(2)):
    for Om in (mp.mpf("0.4"), mp.mpf("1.3"), mp.mpf(3)):
        for u in (mp.mpf("-1.2"), mp.mpf("0.1"), mp.mpf("0.6")):
            f = lambda t: KiOm(Om, mu * mp.e ** t)
            lhs = -mp.diff(f, u, 2) + mu ** 2 * mp.e ** (2 * u) * f(u)
            rhs = Om ** 2 * f(u)
            worst = max(worst, abs(lhs - rhs) / max(abs(rhs), mp.mpf("1e-30")))
check("P1 K_{iOm}(mu e^u) is an eigenfunction of -d_u^2 + mu^2 e^{2u} with eigenvalue Om^2", worst < mp.mpf("1e-15"),
      f"max rel err {mp.nstr(worst, 3)}")


# ---------------------------------------------------------------- P2: the full turn is the massive kernel
def turn_kernel(mu, r1, r2, dth, kern=lambda Om, d: mp.cosh(Om * (mp.pi - d))):
    g = mp.quad(lambda Om: kern(Om, dth) * KiOm(Om, mu * r1) * KiOm(Om, mu * r2), [0, 2, 6, 15, mp.inf])
    return g / mp.pi ** 2


def massive2d(mu, r1, r2, dth):
    d = mp.sqrt(r1 ** 2 + r2 ** 2 - 2 * r1 * r2 * mp.cos(dth))
    return mp.besselk(0, mu * d) / (2 * mp.pi)


cfgs = [(mp.mpf(1), mp.mpf("0.8"), mp.mpf("1.5"), mp.mpf("0.9")),
        (mp.mpf("2.5"), mp.mpf("0.6"), mp.mpf("0.6"), mp.pi),
        (mp.mpf("0.5"), mp.mpf("1.7"), mp.mpf("0.4"), mp.mpf("2.2")),
        (mp.mpf(1), mp.mpf("1.1"), mp.mpf("0.9"), mp.mpf("4.4"))]
worst = mp.mpf(0)
for mu, r1, r2, dth in cfgs:
    a, b = turn_kernel(mu, r1, r2, dth), massive2d(mu, r1, r2, dth)
    worst = max(worst, abs(a - b) / abs(b))
check("P2 the full turn: (1/pi^2) int cosh(Om(pi-dth)) K K dOm = K0(mu d)/2pi (incl. dth = pi)", worst < mp.mpf("1e-12"),
      f"max rel err {mp.nstr(worst, 3)}")

# C1: the wrong angular factor
mu, r1, r2, dth = cfgs[0]
bad = turn_kernel(mu, r1, r2, dth, kern=lambda Om, d: mp.cosh(Om * d) * mp.e ** (-mp.pi * Om) * 2)
rel = abs(bad - massive2d(mu, r1, r2, dth)) / massive2d(mu, r1, r2, dth)
check("C1 [control] cosh(Om dth) in place of cosh(Om(pi - dth)) breaks the identity", rel > 0.1, f"rel err {mp.nstr(rel, 3)}")

# ---------------------------------------------------------------- P3: reflection through the leaf theta = 0
O, t1, t2 = sp.symbols("Omega theta1 theta2", positive=True)
lhs = sp.cosh(O * (sp.pi - t1 - t2))
rhs = sp.exp(sp.pi * O) / 2 * sp.exp(-O * t1) * sp.exp(-O * t2) + sp.exp(-sp.pi * O) / 2 * sp.exp(O * t1) * sp.exp(O * t2)
check("P3a cosh(Om(pi - th1 - th2)) is a positive sum of products f(th1) f(th2)",
      sp.simplify((lhs.rewrite(sp.exp) - rhs).expand()) == 0)

random.seed(652)
mins = []
for mu in (mp.mpf("0.3"), mp.mpf(1), mp.mpf(4)):
    pts = [(mp.mpf(random.uniform(0.2, 2.0)), mp.mpf(random.uniform(0.05, 3.09))) for _ in range(9)]
    M = np.array([[float(massive2d(mu, ri, rj, ti + tj)) for (rj, tj) in pts] for (ri, ti) in pts])
    ev = np.linalg.eigvalsh((M + M.T) / 2)
    mins.append(ev.min() / ev.max())
check("P3b the massive kernel reflected through theta = 0 is positive semi-definite (mu = 0.3, 1, 4)",
      min(mins) > -1e-12, f"min eig / max eig = {min(mins):.2e}")


# ---------------------------------------------------------------- P4: the turn is the 4D measure
def G4(m, R):
    return m * mp.besselk(1, m * R) / (4 * mp.pi ** 2 * R)


worst = mp.mpf(0)
for m, d2, s in ((mp.mpf(1), mp.mpf("0.7"), mp.mpf("0.5")), (mp.mpf("0.3"), mp.mpf("1.2"), mp.mpf("2.0")),
                 (mp.mpf(3), mp.mpf("0.4"), mp.mpf("0.3"))):
    integral = mp.quad(lambda k: k * mp.besselj(0, k * s) * mp.besselk(0, d2 * mp.sqrt(k ** 2 + m ** 2)),
                       [0, 2, 8, 30, mp.inf]) / (4 * mp.pi ** 2)
    worst = max(worst, abs(integral - G4(m, mp.sqrt(d2 ** 2 + s ** 2))) / G4(m, mp.sqrt(d2 ** 2 + s ** 2)))
check("P4a the turn's 2D kernel, summed over transverse momentum, is the 4D massive kernel m K1(mR)/4pi^2 R",
      worst < mp.mpf("1e-15"), f"max rel err {mp.nstr(worst, 3)}")

mins = []
for m in (0.3, 1.0, 4.0):
    pts = [np.array([random.uniform(0.05, 1.5)] + [random.uniform(-1, 1) for _ in range(3)]) for _ in range(10)]
    M = np.zeros((10, 10))
    for i, X in enumerate(pts):
        TX = X * np.array([-1, 1, 1, 1])
        for j, Y in enumerate(pts):
            M[i, j] = float(G4(mp.mpf(m), mp.mpf(np.linalg.norm(TX - Y))))
    ev = np.linalg.eigvalsh((M + M.T) / 2)
    mins.append(ev.min() / ev.max())
check("P4b the 4D massive measure reflected through the leaf is positive semi-definite (m = 0.3, 1, 4)",
      min(mins) > -1e-12, f"min eig / max eig = {min(mins):.2e}")


# ---------------------------------------------------------------- P5: the expanding leaf's own reflection
def Gdil(nu, m, u1, u2):
    lo, hi = min(u1, u2), max(u1, u2)
    return mp.besseli(nu, m * mp.e ** lo) * mp.besselk(nu, m * mp.e ** hi)


m = mp.mpf(1)
r1, r2, gam = mp.mpf("0.6"), mp.mpf("1.4"), mp.mpf("0.8")
series = mp.nsum(lambda l: Gdil(l + 1, m, mp.log(r1), mp.log(r2)) * (l + 1) * mp.sin((l + 1) * gam)
                 / (2 * mp.pi ** 2 * mp.sin(gam)), [0, mp.inf]) / (r1 * r2)
direct = G4(m, mp.sqrt(r1 ** 2 + r2 ** 2 - 2 * r1 * r2 * mp.cos(gam)))
check("P5a the dilation's level-by-level Green function I_nu K_nu sums to the same 4D kernel",
      abs(series - direct) / direct < mp.mpf("1e-20"), f"rel err {mp.nstr(abs(series - direct) / direct, 3)}")

us = [mp.mpf(x) for x in ("0.15", "0.4", "0.75", "1.1", "1.6")]
res = {}
for mval in (mp.mpf("1e-12"), mp.mpf("0.5"), mp.mpf(1), mp.mpf(2)):
    Q = np.array([[float(Gdil(1, mval, -ui, uj)) for uj in us] for ui in us])
    if mval < 1e-6:  # rescale the massless limit: G -> e^{-(ui+uj)}/2
        Q = np.array([[float(mp.e ** (-(ui + uj)) / 2) for uj in us] for ui in us])
    ev = np.linalg.eigvalsh((Q + Q.T) / 2)
    res[float(mval)] = (ev.min() / abs(ev).max(), np.abs(Q - Q.T).max() / np.abs(Q).max())
check("P5b inversion through a leaf: positive at m = 0 (Prop 4a.2) ...", res[1e-12][0] > -1e-14,
      f"min/max eig {res[1e-12][0]:.1e}")
check("P5c ... and indefinite for m > 0 (Prop 4a.2b from the measure: the dilation cannot carry a mass)",
      all(res[k][0] < -1e-3 for k in (0.5, 1.0, 2.0)),
      "min/max eig " + ", ".join(f"m={k}: {res[k][0]:.2f}" for k in (0.5, 1.0, 2.0)))

# ---------------------------------------------------------------- P6: the quarter turn to the expanding leaf
worst_id = mp.mpf(0)
worst_ode = mp.mpf(0)
for Om in (mp.mpf("0.5"), mp.mpf(2)):
    for m, tau in ((mp.mpf(1), mp.mpf("0.7")), (mp.mpf("0.4"), mp.mpf(3))):
        a = mp.besselk(1j * Om, 1j * m * tau)
        b = -(1j * mp.pi / 2) * mp.e ** (mp.pi * Om / 2) * mp.hankel2(1j * Om, m * tau)
        worst_id = max(worst_id, abs(a - b) / abs(b))
        f = lambda t: mp.hankel2(1j * Om, m * t)
        res_ode = t2 = None
        res_ode = tau ** 2 * mp.diff(f, tau, 2) + tau * mp.diff(f, tau) + (m ** 2 * tau ** 2 + Om ** 2) * f(tau)
        worst_ode = max(worst_ode, abs(res_ode) / abs(f(tau)))
tauL, mm, Om = mp.mpf(60), mp.mpf(1), mp.mpf(1)
phase_rate = mp.diff(lambda t: mp.arg(mp.hankel2(1j * Om, mm * t)), tauL)
check("P6a the turn's eigenfunction quarter-turned: K_{iOm}(i m tau) = -(i pi/2) e^{pi Om/2} H2_{iOm}(m tau)",
      worst_id < mp.mpf("1e-20"), f"max rel err {mp.nstr(worst_id, 3)}")
check("P6b it solves the massive mode equation on the expanding (Milne) leaf", worst_ode < mp.mpf("1e-15"),
      f"max rel residual {mp.nstr(worst_ode, 3)}")
check("P6c and is positive-frequency: d(phase)/d tau -> -m", abs(phase_rate + mm) < mp.mpf("1e-3"),
      f"rate {mp.nstr(phase_rate, 6)}")

# ---------------------------------------------------------------- P7: de Sitter's weight with a mass
s, n, msym = sp.symbols("sigma n m", positive=True)
h = sp.Function("h")(s)


def D(F):
    return sp.cosh(s) ** 2 * (-sp.diff(F, s, 2) + 2 * sp.tanh(s) * sp.diff(F, s) + (n ** 2 - 1) * F)


lhs = D(sp.cosh(s) * h) + msym ** 2 * sp.cosh(s) * h
rhs = sp.cosh(s) ** 3 * (-sp.diff(h, s, 2) + n ** 2 * h - (2 - msym ** 2) * h / sp.cosh(s) ** 2)
check("P7a (D + m^2)(cosh s h) = cosh^3 s (-h'' + n^2 h - (2 - m^2) sech^2 s h): the mass lowers the well",
      sp.simplify((lhs - rhs).rewrite(sp.exp)) == 0)


def fd_op(n_level, msq, L=14.0, N=1401, shift=0.0):
    x = np.linspace(-L, L, N)
    dx = x[1] - x[0]
    V = n_level ** 2 - (2 - msq) / np.cosh(x - shift) ** 2
    A = (np.diag(2 / dx ** 2 + V) - np.diag(np.ones(N - 1) / dx ** 2, 1) - np.diag(np.ones(N - 1) / dx ** 2, -1))
    return x, A


floors = []
for msq in (0.1, 0.5, 1.0):  # a bound state of the well: the floor is 1 - lambda^2
    x, A = fd_op(1, msq)
    lowest = np.linalg.eigvalsh(A)[0]
    lam = (-1 + np.sqrt(9 - 4 * msq)) / 2
    floors.append((msq, lowest, 1 - lam ** 2))
x, A = fd_op(1, 2.5)  # m^2 > 2: the well is a barrier and the floor is n^2 = 1 (the box only raises it)
barrier_floor = np.linalg.eigvalsh(A)[0]
check("P7b the n = 1 floor is 1 - lambda^2 > 0 for every m > 0 and n^2 once m^2 > 2 (zero only at m = 0: row 77)",
      all(lo > 0 and abs(lo - pred) < 2e-3 for _, lo, pred in floors) and barrier_floor >= 1.0,
      ", ".join(f"m^2={a}: {b:.4f} vs {c:.4f}" for a, b, c in floors) + f", m^2=2.5: {barrier_floor:.4f} >= 1")


def reflected_min(n_level, msq, shift=0.0):
    x, A = fd_op(n_level, msq, shift=shift)
    G = np.linalg.inv(A) / (x[1] - x[0])
    N = len(x)
    mid = N // 2
    idx = list(range(mid + 40, N - 200, 60))
    M = np.array([[G[N - 1 - i, j] for j in idx] for i in idx])
    ev = np.linalg.eigvalsh((M + M.T) / 2)
    return ev.min() / ev.max()


vals = [reflected_min(nl, msq) for nl in (1, 2, 3) for msq in (0.2, 1.0, 3.0)]
check("P7c reflection through de Sitter's reflection leaf is positive for every m > 0 (n = 1, 2, 3)",
      min(vals) > -1e-9, f"min eig / max eig = {min(vals):.1e}")
bad = reflected_min(1, 0.2, shift=0.7)
check("C2 [control] the same well off the reflection leaf breaks positivity", bad < -1e-3, f"min/max eig {bad:.3f}")

print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
