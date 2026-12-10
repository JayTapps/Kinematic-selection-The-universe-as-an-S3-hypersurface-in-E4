#!/usr/bin/env python3
"""
test_310 -- CLOSING THE MATRIX: THE LAST OPEN CELL, THE LEADS, AND THE REMAINING SPECIFICATIONS,
EACH FROM PARTS KS ALREADY HAS

Write-up: KS_extensions_writeup_oct26.md, L22. Canon used: Proposition 34k.1 (K = sqrt(g) g^-1),
Corollary 34k.2, Proposition 44.2 (integer levels, degeneracy n^2), §34j Route 2 and L21.3 (the
one-leaf precision 2 sigma a^2 sqrt(D0)), Theorem 38.1 (A+- = Gamma +- K, flat), §34f (W3 = 2 pi^2
deg nu), Proposition 42.1 and Remark 40.2a (the closed-leaf Gauss law; no net charge), Remark 31.3
and L18 (the lift is R; the flat Paneitz spectrum), Remark 28.4 (the static radius), A6 and L21.2
(the seam's fold).

PRE-REGISTERED:
  P1 [E4] cell 17.8, closed. On the unit leaf, sum_mu d_aY d_bY over a level is
          (lambda n^2/6 pi^2) h_ab at every point (explicit harmonic bases, n = 2, 3, 4). Hence for
          D = -div((sigma h + dT) grad), Tr(P_n dD P_n) = lambda_n n^2 <tr dT>/3, and to first order
          dzeta_D(s) = -s (<tr dT>/3 sigma) zeta_D(s): only the leaf-mean trace of the stress (3 p)
          moves the spectral zeta; every inhomogeneous or anisotropic part only splits levels. For
          the stage operator the response is -s eps sigma^-s [zeta(2s-2) - zeta(2s)], eps = <p>/sigma,
          and the log-determinant moves by exactly eps/2.
  P2 [E4] cell 26.7. The native one-leaf precision 2 sigma a^2 n (multiplicity n^2) has spectral
          zeta (2 sigma a^2)^-s zeta(s-2), which vanishes at s = 0. So the zeta-regularised Gaussian
          entropy 1/2[zeta_P(0) ln 2 pi e + zeta_P'(0)] is 1/2 zeta'(-2) = -zeta(3)/(8 pi^2) for every
          leaf, every sigma and every normalisation; it is also the constant term of the walled sum
          (Glaisher's A_2).
  P3 [E4] cell 21.3. With the adapted frame F = (p, q) in SO(4) = SU(2)xSU(2)/Z2, nu = p qbar and
          A+ = p^-1 dp, A- = q^-1 dq; CS(g^-1 dg) = deg g (checked for deg 1, 2, 3), so
          deg nu = CS(A+) - CS(A-) and W3 = 2 pi^2 [CS(A+) - CS(A-)], independent of the frame.
  P4 [E4] cell 7.6. The leaf is the Hopf bundle over S^2: |u_i v_j - u_j v_i|^2 = (1 - n_i.n_j)/2,
          holomorphic monomials u^a v^(N-1-a) are harmonic of level n = N on the leaf, and their
          Slater determinant is prod_{i<j}(u_j v_i - u_i v_j): the filled lowest Landau level is the
          beta = 2 plasma on the base. The Hopf form has alpha ^ d alpha = 2 vol (curl xi = 2 xi).
  P5 [E4] cell 7.7. On a great circle the Paneitz energy is minus Voiculescu's free entropy of a
          unitary, int int ln|e^is - e^it|; it is 0 for the uniform measure and negative otherwise.
  P6 [E4] cell 28.5. On the closed leaf the zonal Green function (pi - chi) cot(chi)/4 pi^2 has
          Lap G = 1/2 pi^2 away from the pole: the uniform background is forced (the plasma's jellium,
          Remark 40.2a's neutrality).
  P7 [E4/OS] 7.4's amplitude. sum_mu Y^2 = n^2/2 pi^2, so the flat Paneitz lift
          C_n = A_P/(4n(n^2-1)) has Delta^2 -> A_P/8 pi^2, and the primordial amplitude fixes
          A_P = 8 pi^2 A_s = 1.66e-7.
  P8 [E4] 14.7's whole-leaf entropy. On the closed leaf, u = mu h(x)/h* + x^2/A^2 (A = a/w): a
          second fold appears at the static radius, and the material branch entropy converges to the
          isolated value 0.39851 (mu = 0.1) as A grows, with the difference falling like A^-2.
  P9 [E4] cell 3.4. Near a simple node v = (hbar/m)/r for any smooth psi: no pointwise cap.
"""
import sys
import itertools
import numpy as np
import sympy as sp
import mpmath as mp
from math import gamma as G_
from scipy.linalg import null_space
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erf

FAILURES = []
mp.mp.dps = 30


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- harmonic bases on S^3
def exponents(d):
    return [(i, j, k, d - i - j - k) for i in range(d + 1) for j in range(d - i + 1) for k in range(d - i - j + 1)]


def moment(e):  # average of x^e over S^3 (probability measure)
    if any(a % 2 for a in e):
        return 0.0
    return G_(2) / G_(2 + sum(e) / 2) * np.prod([G_((a + 1) / 2) / G_(0.5) for a in e])


def harmonic_basis(d):
    es = exponents(d)
    if d < 2:
        Hm = np.eye(len(es))
    else:
        lower = exponents(d - 2)
        lap = np.zeros((len(lower), len(es)))
        for col, e in enumerate(es):
            for j in range(4):
                if e[j] >= 2:
                    f = list(e); f[j] -= 2
                    lap[lower.index(tuple(f)), col] += e[j] * (e[j] - 1)
        Hm = null_space(lap)
    Gram = np.array([[moment(tuple(a + b for a, b in zip(e, f))) for f in es] for e in es]) * 2 * np.pi**2
    vals, vec = np.linalg.eigh(Hm.T @ Gram @ Hm)
    return es, Hm @ vec @ np.diag(vals**-0.5)          # orthonormal in dV on the unit S^3


def grad_tangential(es, C, x):
    """rows: tangential gradients of each basis harmonic at unit x (4-vectors)."""
    d = sum(es[0])
    vals = np.array([np.prod(x**np.array(e)) for e in es])
    grads = np.zeros((len(es), 4))
    for k, e in enumerate(es):
        for j in range(4):
            if e[j] > 0:
                f = np.array(e); f[j] -= 1
                grads[k, j] = e[j] * np.prod(x**f)
    P = C.T @ vals
    Gd = C.T @ grads
    return Gd - d * np.outer(P, x), P


# ---------------------------------------------------------------- P1
print("P1  cell 17.8: matter moves the spectral zeta only through the leaf-mean pressure")
rng = np.random.default_rng(310)
ok_tensor = True; ok_sum = True
for n in (2, 3, 4):
    es, C = harmonic_basis(n - 1)
    lam = n * n - 1
    for _ in range(3):
        x = rng.normal(size=4); x /= np.linalg.norm(x)
        Gd, P = grad_tangential(es, C, x)
        T = Gd.T @ Gd
        target = lam * n * n / (6 * np.pi**2) * (np.eye(4) - np.outer(x, x))
        ok_tensor &= np.allclose(T, target, atol=1e-10)
        ok_sum &= abs(np.sum(P**2) - n * n / (2 * np.pi**2)) < 1e-10
    ok_tensor &= C.shape[1] == n * n
check("sum_mu dY dY over level n = (lambda n^2/6 pi^2) h, at random points, n = 2, 3, 4", ok_tensor)
check("sum_mu Y^2 = n^2/2 pi^2 (the addition theorem at coincident points)", ok_sum)
epsv = mp.mpf('0.013'); sigv = mp.mpf(9) / 4
Fz = lambda t: -t * epsv * sigv**(-t) * (mp.zeta(2 * t - 2) - mp.zeta(2 * t))
dzp0 = mp.diff(Fz, 0)
check("stage operator: d zeta'(0) = -eps [zeta(-2) - zeta(0)] = -eps/2, so log det moves by exactly eps/2",
      abs(dzp0 + epsv / 2) < 1e-20, mp.nstr(dzp0 / epsv, 15))
nlev = mp.mpf(3)
check("stage level trace: sum n^2 lambda_n (sigma n^2)^(-s-1) = sigma^(-s-1)[zeta(2s-2) - zeta(2s)] at s = 3",
      abs(mp.nsum(lambda n: n**2 * (n**2 - 1) * (mp.mpf(9) / 4 * n**2)**(-4), [1, mp.inf])
          - (mp.mpf(9) / 4)**(-4) * (mp.zeta(4) - mp.zeta(6))) < 1e-25)

# ---------------------------------------------------------------- P2
print("P2  cell 26.7: the native measure's one-leaf entropy is -zeta(3)/8 pi^2")
check("zeta_P(0) = zeta(-2) = 0 for zeta_P(s) = (2 sigma a^2)^-s zeta(s - 2)", abs(mp.zeta(-2)) < 1e-30)
for c0 in [mp.mpf('4.5'), mp.mpf('0.37'), mp.mpf('12.0')]:
    zP = lambda t: c0**(-t) * mp.zeta(t - 2)
    H = (zP(0) * mp.log(2 * mp.pi * mp.e) + mp.diff(zP, 0)) / 2
    check(f"H = 1/2 zeta_P'(0) = -zeta(3)/(8 pi^2) with prefactor {float(c0)}", abs(H + mp.zeta(3) / (8 * mp.pi**2)) < 1e-25, mp.nstr(H, 15))
N = 4000
Sn = mp.fsum(k * k * mp.log(k) for k in range(1, N + 1))
poly = (mp.mpf(N)**3 / 3 + mp.mpf(N)**2 / 2 + mp.mpf(N) / 6) * mp.log(N) - mp.mpf(N)**3 / 9 + mp.mpf(N) / 12 - 1 / (360 * mp.mpf(N))
check("walled sum: sum_{n<=N} n^2 ln n has constant term ln A_2 = -zeta'(-2) = zeta(3)/4 pi^2",
      abs((Sn - poly) - mp.zeta(3) / (4 * mp.pi**2)) < 1e-8, mp.nstr(Sn - poly, 12))

# ---------------------------------------------------------------- P3
print("P3  cell 21.3: the Gauss map's degree is the difference of the chiral Chern-Simons levels")


def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return np.array([a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                     a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0])


def qconj(a):
    return a * np.array([1, -1, -1, -1])


def hyper(chi, th, ph):
    return np.array([np.cos(chi), np.sin(chi) * np.cos(th), np.sin(chi) * np.sin(th) * np.cos(ph), np.sin(chi) * np.sin(th) * np.sin(ph)])


def degree(fmap, M=48):
    """deg of a map S^3 -> S^3 by integrating the pulled-back volume form, / 2 pi^2."""
    xg, wg = np.polynomial.legendre.leggauss(M)
    chis = np.pi * (xg + 1) / 2; ths = np.pi * (xg + 1) / 2
    phs = np.linspace(0, 2 * np.pi, 2 * M, endpoint=False)
    h = 1e-6; total = 0.0
    for i, c in enumerate(chis):
        for j, t in enumerate(ths):
            for p in phs:
                x0 = hyper(c, t, p); f0 = fmap(x0)
                J = [(fmap(hyper(c + h, t, p)) - fmap(hyper(c - h, t, p))) / (2 * h),
                     (fmap(hyper(c, t + h, p)) - fmap(hyper(c, t - h, p))) / (2 * h),
                     (fmap(hyper(c, t, p + h)) - fmap(hyper(c, t, p - h))) / (2 * h)]
                vol = np.linalg.det(np.array([f0] + J))     # oriented volume element of the image
                total += vol * wg[i] * (np.pi / 2) * wg[j] * (np.pi / 2) * (2 * np.pi / (2 * M))
    return total / (2 * np.pi**2)


p1 = lambda x: x
p2 = lambda x: qmul(x, x)
p3 = lambda x: qmul(x, qmul(x, x))
d1, d2, d3 = degree(p1, 20), degree(p2, 20), degree(p3, 20)
sgn = np.sign(d1); d1, d2, d3 = sgn * d1, sgn * d2, sgn * d3
check("deg(x) = 1, deg(x^2) = 2, deg(x^3) = 3 by the Jacobian integral (one orientation)", abs(d1 - 1) < 1e-3 and abs(d2 - 2) < 1e-3 and abs(d3 - 3) < 1e-3,
      f"{d1:.5f}, {d2:.5f}, {d3:.5f}")
# frame twisted by h = x^2: p = x h, q = h; nu = p qbar = x for the round leaf
nu = lambda x: qmul(qmul(x, p2(x)), qconj(p2(x)))
ok = all(np.allclose(nu(v / np.linalg.norm(v)), v / np.linalg.norm(v)) for v in rng.normal(size=(5, 4)))
check("twisted adapted frame: nu = p qbar = x (the round leaf's normal) with p = x x^2, q = x^2", ok)
check("so deg nu = deg p - deg q = 3 - 2 = 1 = CS(A+) - CS(A-), frame independent", abs((d3 - d2) - d1) < 2e-3)


def cs_pure_gauge(gq, M=20):
    """(1/24 pi^2) int tr(g^-1 dg)^3 for g: S^3 -> SU(2) given as a unit quaternion map."""
    def su2(qv):
        a, b, c, d = qv
        return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])
    xg, wg = np.polynomial.legendre.leggauss(M)
    chis = np.pi * (xg + 1) / 2; ths = np.pi * (xg + 1) / 2; phs = np.linspace(0, 2 * np.pi, 2 * M, endpoint=False)
    h = 1e-6; tot = 0.0
    for i, c in enumerate(chis):
        for j, t in enumerate(ths):
            for p in phs:
                g0 = su2(gq(hyper(c, t, p))); gi = np.linalg.inv(g0)
                Ls = [gi @ (su2(gq(hyper(*np.add((c, t, p), dv)))) - su2(gq(hyper(*np.subtract((c, t, p), dv))))) / (2 * h)
                      for dv in [(h, 0, 0), (0, h, 0), (0, 0, h)]]
                # tr(L^3) = sum over permutations sgn * tr(L_a L_b L_c) = 3 tr(L1[L2, L3])
                val = 3 * np.trace(Ls[0] @ (Ls[1] @ Ls[2] - Ls[2] @ Ls[1]))
                tot += val * wg[i] * (np.pi / 2) * wg[j] * (np.pi / 2) * (2 * np.pi / (2 * M))
    return (tot / (24 * np.pi**2)).real


cs1, cs2 = cs_pure_gauge(p1), cs_pure_gauge(p2)
check("CS(g^-1 dg) = +-deg g: |CS| = 1 for g = x and 2 for g = x^2, one sign", abs(abs(cs1) - 1) < 1e-3 and abs(abs(cs2) - 2) < 1e-3 and np.sign(cs1) == np.sign(cs2),
      f"{cs1:.5f}, {cs2:.5f}")

# ---------------------------------------------------------------- P4
print("P4  cell 7.6: the leaf's Hopf fibration carries the Landau levels")
pts = rng.normal(size=(6, 4)); pts /= np.linalg.norm(pts, axis=1)[:, None]
uv = pts[:, 0] + 1j * pts[:, 1], pts[:, 2] + 1j * pts[:, 3]
hopf = lambda u, v: np.array([2 * (u * np.conj(v)).real, 2 * (u * np.conj(v)).imag, abs(u)**2 - abs(v)**2])
ok = True
for i, j in itertools.combinations(range(6), 2):
    ni, nj = hopf(uv[0][i], uv[1][i]), hopf(uv[0][j], uv[1][j])
    ok &= abs(abs(uv[0][i] * uv[1][j] - uv[0][j] * uv[1][i])**2 - (1 - ni @ nj) / 2) < 1e-12
check("|u_i v_j - u_j v_i|^2 = (1 - n_i.n_j)/2 with n the Hopf image", ok)
uS, vS, uB, vB = sp.symbols('u v ubar vbar')
x1, y1, x2, y2 = sp.symbols('x1 y1 x2 y2', real=True)
ok = True
for Nphi in (2, 3):
    for aexp in range(Nphi + 1):
        f = sp.expand((x1 + sp.I * y1)**aexp * (x2 + sp.I * y2)**(Nphi - aexp))
        ok &= sp.simplify(sum(sp.diff(f, v_, 2) for v_ in (x1, y1, x2, y2))) == 0
check("holomorphic monomials u^a v^(Nphi-a) are harmonic in E^4: level n = Nphi + 1, n of them", ok)
Np = 5
u, v = uv[0][:Np], uv[1][:Np]
Mslater = np.array([[u[i]**a * v[i]**(Np - 1 - a) for a in range(Np)] for i in range(Np)])
prod = np.prod([u[j] * v[i] - u[i] * v[j] for i, j in itertools.combinations(range(Np), 2)])
check("the filled LLL's Slater determinant is prod_{i<j}(u_j v_i - u_i v_j): the beta = 2 plasma", abs(np.linalg.det(Mslater) - prod) < 1e-12)
ok = True
for _ in range(5):
    p = rng.normal(size=4); p /= np.linalg.norm(p)
    Jp = np.array([-p[1], p[0], -p[3], p[2]])                       # i * p
    E = null_space(p[None, :]).T                                       # tangent basis
    if np.linalg.det(np.vstack([p, E])) < 0:
        E[0] = -E[0]
    alpha = lambda X: Jp @ X
    omega = lambda X, Y: 2 * (np.array([-X[1], X[0], -X[3], X[2]]) @ Y)   # d alpha
    val = alpha(E[0]) * omega(E[1], E[2]) - alpha(E[1]) * omega(E[0], E[2]) + alpha(E[2]) * omega(E[0], E[1])
    ok &= abs(abs(val) - 2) < 1e-12
check("alpha ^ d alpha = +-2 vol on the unit leaf: the Hopf field has curl xi = 2 xi", ok)

# ---------------------------------------------------------------- P5
print("P5  cell 7.7: Voiculescu's free entropy on a great circle")
fe = lambda dens: quad(lambda a: quad(lambda b: np.log(abs(2 * np.sin((a - b) / 2))) * dens(a) * dens(b), 0, 2 * np.pi, points=[a], limit=200)[0], 0, 2 * np.pi, limit=200)[0]
fu = fe(lambda a: 1 / (2 * np.pi))
fn = fe(lambda a: (1 + 0.6 * np.cos(a)) / (2 * np.pi))
check("int int ln|e^is - e^it| = 0 for the uniform measure, < 0 otherwise", abs(fu) < 1e-6 and fn < -1e-3, f"{fu:.2e}, {fn:.5f}")

# ---------------------------------------------------------------- P6
print("P6  cell 28.5: the closed leaf forces the jellium")
c_ = sp.symbols('chi', positive=True)
Gz = (sp.pi - c_) * sp.cot(c_) / (4 * sp.pi**2)
lapG = sp.simplify(sp.diff(Gz, c_, 2) + 2 * sp.cot(c_) * sp.diff(Gz, c_))
check("Lap[(pi - chi) cot chi / 4 pi^2] = 1/(2 pi^2) away from the pole", sp.simplify(lapG - 1 / (2 * sp.pi**2)) == 0, str(lapG))
flux = sp.limit(-4 * sp.pi * sp.sin(c_)**2 * sp.diff(Gz, c_), c_, 0)
check("and a unit point source at the pole: -Lap G = delta - 1/2 pi^2", sp.simplify(flux - 1) == 0, str(flux))

# ---------------------------------------------------------------- P7
print("P7  7.4's amplitude is the primordial one")
As = mp.mpf('2.1e-9')
Delta2 = lambda n, AP: n**3 * (AP / (4 * n * (n * n - 1))) / (2 * mp.pi**2)
AP = 8 * mp.pi**2 * As
check("Delta^2(n) = A_P n^2/(8 pi^2 (n^2 - 1)) -> A_s at large n with A_P = 8 pi^2 A_s = 1.66e-7",
      abs(Delta2(mp.mpf(10)**6, AP) / As - 1) < 1e-10 and abs(AP / mp.mpf('1.658e-7') - 1) < 2e-3, mp.nstr(AP, 4))

# ---------------------------------------------------------------- P8
print("P8  14.7's whole-leaf entropy on the closed leaf")
Fn = lambda t: np.sqrt(np.pi) * erf(t) / 4 - t * np.exp(-t * t) / 2
hn = lambda t: Fn(t) / t
hpn = lambda t: t * np.exp(-t * t) - Fn(t) / t**2
xstar = brentq(hpn, 1.2, 2.0, xtol=1e-15); hs = hn(xstar)
mu = 0.1


def branch_entropy(A):
    u = lambda t: mu * hn(t) / hs + (t / A)**2
    up = lambda t: mu * hpn(t) / hs + 2 * t / A**2
    x1c = brentq(up, 1.0, 3.0, xtol=1e-14)                      # the lump's own seam (local max of u)
    x2c = brentq(up, 3.0, A, xtol=1e-12)                        # the static-radius seam (local min)
    xeq = brentq(lambda t: u(t) - 1, x2c, 2 * A)
    W = lambda t: t * t * np.exp(-t * t) / abs(up(t))
    def roots(y):
        out = []
        for lo, hi in ((1e-12, x1c), (x1c, x2c), (x2c, xeq)):
            if (u(lo) - y) * (u(hi) - y) < 0:
                out.append(brentq(lambda t: u(t) - y, lo, hi, xtol=1e-14))
        return out
    def Hb(t):
        ws = np.array([W(r) for r in roots(u(t))])
        ws = ws[ws > 0]; ws = ws / ws.sum()
        return float(-np.sum(ws * np.log(ws)))
    dens = lambda t: t * t * np.exp(-t * t) / np.sqrt(1 - u(t))
    Z = quad(dens, 1e-9, 9, limit=300)[0]
    H = (quad(lambda t: dens(t) * Hb(t), 1e-6, x1c - 1e-9, limit=300, epsabs=1e-12)[0]
         + quad(lambda t: dens(t) * Hb(t), x1c + 1e-9, 9, limit=300, epsabs=1e-12)[0]) / Z
    return H, x1c, x2c, up


res = {A: branch_entropy(A) for A in (100.0, 300.0, 1000.0)}
Hiso = 0.39851084
diffs = [abs(res[A][0] - Hiso) for A in (100.0, 300.0, 1000.0)]
check("closed leaf: a second fold at the static radius, x_R^3 ~ mu sqrt(pi) A^2/(8 h*)",
      all(abs(res[A][2] / (mu * np.sqrt(np.pi) * A**2 / (8 * hs))**(1 / 3) - 1) < 0.05 for A in res),
      ", ".join(f"A={int(A)}: x_R={res[A][2]:.2f}" for A in res))
scaled = [dlt * A**2 for dlt, A in zip(diffs, (100.0, 300.0, 1000.0))]
check("whole-leaf material branch entropy -> 0.39851 nats, the difference falling exactly as A^-2",
      diffs[0] > diffs[1] > diffs[2] and max(scaled) / min(scaled) < 1.05,
      ", ".join(f"{res[A][0]:.8f}" for A in res) + "; diff x A^2 = " + ", ".join(f"{v:.2f}" for v in scaled))

# ---------------------------------------------------------------- P9
print("P9  cell 3.4: no pointwise cap on guidance")
xx, yy = sp.symbols('x y', real=True)
S_ = sp.atan2(yy, xx)
vmag = sp.sqrt(sp.diff(S_, xx)**2 + sp.diff(S_, yy)**2)
check("psi = x + i y near its node: |grad S| = 1/r, so |v| = hbar/(m r) is unbounded", sp.simplify(vmag - 1 / sp.sqrt(xx**2 + yy**2)) == 0)

print()
print(f"test_310: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
