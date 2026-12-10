#!/usr/bin/env python3
"""
test_355 -- J IS STATIONARY AT EVERY REALIZABLE METRIC; THE CONFORMAL QUARTIC COEFFICIENT IS NEVER POSITIVE; AN
            ISOLATED FIRST LOSS OF CONVEXITY; AND THE SCOPE EXAMPLES OF MB

For MB, Proposition 5.10, Corollary 5.11, Proposition 6.6, and Remarks 3.4, 3.9, Example 5.3, Proposition 7.4, Remark 8.2
and Section 9. Conventions as in MA and MB. T_i = -(i/2) sigma_i (Pauli); a matrix-valued p-form on R^3 is held as its
components; cs(A) = tr(A dA + (2/3) A A A).

PRE-REGISTERED:
  P1 (the Chern-Simons algebra of Proposition 5.10) (i) tr(T_i T_j T_k) = -eps_ijk/4. (ii) For b = Kt^i_a theta^a T_i,
     tr(b^3) = -(3/2) det Kt dV, for a general 3x3 Kt (symbolic). (iii) For su(2)-valued 1-forms Gamma and b with
     general linear coefficients on R^3: cs(Gamma + b) - cs(Gamma - b) = 4 tr(b R_Gamma) + (4/3) tr(b^3) - 2 d tr(Gamma b),
     R_Gamma = d Gamma + Gamma Gamma (symbolic). (iv) d/dtau cs(A + tau a) at tau = 0 equals 2 tr(a F_A) + d tr(a A)
     (symbolic). With R_Gamma = -b b, (ii) and (iii) give J = (1/4) int [cs(A_+) - cs(A_-)].
  P2 (Corollary 5.11 on the curvature engine of test_348) The t^2 coefficient Q(df (x) df) of J(gamma + t df (x) df),
     divided by 2 pi^2, equals the conformal quartic coefficient of Proposition 5.7(3): -1/24 for f = x0 x1 and 0 for the
     zonal f = x0^2 (exact).
  P3 (Proposition 6.6) int_{|y|<1} (1 - |y|^2) dy = 8 pi/15, and for diagonal B > 0,
     int_{a delta - x^T B x/2 > 0} (a delta - x^T B x/2) dx = (8 pi/15) a delta (2 a delta)^{3/2}/sqrt(det B), so the
     coefficient of delta^{5/2} in J - 2 pi^2 is (32 sqrt2 pi/15) kappa_2 kappa_3 a^{5/2}/sqrt(det B) (symbolic).
  P4 (scope examples) (a) At eps = 1/5 the radial graph of Example 6.2 has N = (12/25) z (6 - z) >= 0 on [0, 1], zero only at
     z = 0: convex, and degenerate on the equator. (b) The tube about a circle, ((R + r cos th) cos al, (R + r cos th) sin al,
     r sin th cos ph, r sin th sin ph), has metric r^2 (dth^2 + sin^2 th dph^2) + (R + r cos th)^2 dal^2 and principal
     curvatures 1/r, 1/r, cos th/(R + r cos th): a closed realizable S^2 x S^1, degenerate where cos th = 0 (symbolic).
     (c) |y|^4 + z^2 = 1 is the smooth graph z = sqrt(1 - |y|^4) near its poles, while u = rho^2 = sqrt(1 - z^2) has
     du/dz unbounded as z -> 1. (d) k = 2, A = -3/10: 2kA <= 1 but psi' changes sign, and J/2pi^2 = 1.04942... > 1
     (30-digit quadrature split at the zeros of psi'). (e) k = 2, A = 3: rho(pi/2) = int_0^{pi/2} cos(s + 3 sin 4s) ds < 0.
"""
import sys
import itertools
import time
import sympy as sp
import mpmath as mp
from sympy import gamma as Gam_

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------------------------------------- the engine of test_348
R3 = range(3)
x = sp.symbols("x0:4", real=True)
t = sp.Symbol("t")


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


UNITS = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
VF = [qmul(x, u) for u in UNITS]


def eps(i, j, k):
    return ((i - j) * (j - k) * (k - i)) // 2


def make_D(extra=None):
    def D(e, a):
        r = sum(sp.diff(e, x[i]) * VF[a][i] for i in range(4))
        for s, f in (extra or []):
            r += sp.diff(e, s) * f(a)
        return r
    return D


D = make_D()


def trunc(e, n):
    e = sp.expand(e)
    if n is None or not e.has(t):
        return e
    p = sp.Poly(e, t)
    return sum(c * t**m[0] for m, c in zip(p.monoms(), p.coeffs()) if m[0] <= n)


def curvature(g, Dd, n, ginv):
    T = lambda e: trunc(e, n)
    C = [[[sum(2 * eps(a, b, m) * g[m, c] for m in R3) for c in R3] for b in R3] for a in R3]
    Gl = [[[T(sp.Rational(1, 2) * (Dd(g[b, c], a) + Dd(g[a, c], b) - Dd(g[a, b], c)
                                   + C[a][b][c] - C[b][c][a] + C[c][a][b])) for c in R3] for b in R3] for a in R3]
    Gu = [[[T(sum(ginv[c, d] * Gl[a][b][d] for d in R3)) for c in R3] for b in R3] for a in R3]

    def Rv(a, b, c):
        return [Dd(Gu[b][c][e], a) - Dd(Gu[a][c][e], b)
                + sum(Gu[b][c][d] * Gu[a][d][e] - Gu[a][c][d] * Gu[b][d][e] for d in R3)
                - sum(2 * eps(a, b, m) * Gu[m][c][e] for m in R3) for e in R3]
    Ric = sp.Matrix(3, 3, lambda a, b: T(sum(Rv(c, b, a)[c] for c in R3)))
    Rmix = sp.Matrix(3, 3, lambda a, b: T(sum(ginv[a, c] * Ric[c, b] for c in R3)))
    Rs = T(Rmix.trace())
    return (Rs / 2 * sp.eye(3) - Rmix).applyfunc(T), Rs


def series_inv(g, n):
    A = (g - sp.eye(3)).applyfunc(sp.expand)
    inv, P = sp.eye(3), sp.eye(3)
    for _ in range(n):
        P = (-P * A).applyfunc(lambda e: trunc(e, n))
        inv = inv + P
    return inv.applyfunc(lambda e: trunc(e, n))


def sqrt_series(e, n):
    e = trunc(e, n)
    out, term = 0, 1
    for k in range(n + 1):
        out += sp.binomial(sp.Rational(1, 2), k) * term
        term = trunc(term * e, n)
    return trunc(out, n)


def sphere_int(expr):
    p = sp.Poly(sp.expand(expr), *x)
    tot = 0
    for m, c in zip(p.monoms(), p.coeffs()):
        if any(k % 2 for k in m):
            continue
        tot += c * 2 * sp.prod([Gam_(sp.Rational(k + 1, 2)) for k in m]) / Gam_(sp.Rational(sum(m) + 4, 2))
    return sp.simplify(tot)


def J_coeffs(g, N):
    """[int of the t^k coefficient of sqrt(det M) dV_g / dV_gamma, k = 0..N], and the scalar-curvature series."""
    M, Rs = curvature(g, D, N, series_inv(g, N))
    integ = trunc(sqrt_series(trunc(M.det(), N) - 1, N) * sqrt_series(trunc(g.det() - 1, N), N), N)
    P = sp.Poly(integ, t)
    return [sphere_int(P.coeff_monomial(t**k)) for k in range(N + 1)], M, Rs



# ------------------------------------------------------------------------------------------------------------- P1
print("P1  the Chern-Simons algebra")
Iu = sp.I
pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -Iu], [Iu, 0]]), sp.diag(1, -1)]
Tg = [-Iu * p / 2 for p in pauli]
ok_i = all(sp.simplify((Tg[i] * Tg[j] * Tg[k]).trace() + sp.LeviCivita(i, j, k) / 4) == 0
           for i in range(3) for j in range(3) for k in range(3))
Kt = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"k{i}{j}"))
trb3 = sum(sp.LeviCivita(a_, b_, c_) * Kt[i, a_] * Kt[j, b_] * Kt[k, c_] * (Tg[i] * Tg[j] * Tg[k]).trace()
           for a_ in range(3) for b_ in range(3) for c_ in range(3) for i in range(3) for j in range(3) for k in range(3))
ok_ii = sp.expand(trb3 + sp.Rational(3, 2) * Kt.det()) == 0
y = sp.symbols("y0:3")


def one_form(name):
    """su(2)-valued 1-form with general linear coefficients: components A_m = sum_i (c + c_l y_l) T_i"""
    comps = []
    for m in range(3):
        M = sp.zeros(2)
        for i in range(3):
            cs_ = sp.symbols(f"{name}{m}{i}_0:4")
            M += (cs_[0] + cs_[1] * y[0] + cs_[2] * y[1] + cs_[3] * y[2]) * Tg[i]
        comps.append(M)
    return comps


def d1(A):          # 2-form components F_mn (m<n) of dA
    return {(m, n): A[n].diff(y[m]) - A[m].diff(y[n]) for m in range(3) for n in range(3) if m < n}


def w11(A, B):      # (A ^ B)_mn = A_m B_n - A_n B_m
    return {(m, n): A[m] * B[n] - A[n] * B[m] for m in range(3) for n in range(3) if m < n}


def w12(A, F):      # coefficient of dy0 dy1 dy2 in A ^ F
    return A[0] * F[(1, 2)] - A[1] * F[(0, 2)] + A[2] * F[(0, 1)]


def add2(F, G, c=1):
    return {k: F[k] + c * G[k] for k in F}


def cs(A):
    F0 = d1(A)
    AA = w11(A, A)
    return sp.expand((w12(A, F0) + sp.Rational(2, 3) * w12(A, AA)).trace())


def d2(F):          # d of a 2-form -> coefficient of dy0 dy1 dy2
    return F[(1, 2)].diff(y[0]) - F[(0, 2)].diff(y[1]) + F[(0, 1)].diff(y[2])


G = one_form("g")
b = one_form("b")
Gp = [G[m] + b[m] for m in range(3)]
Gm = [G[m] - b[m] for m in range(3)]
RG = add2(d1(G), w11(G, G))
lhs = cs(Gp) - cs(Gm)
trGb = {k: v.trace() for k, v in w11(G, b).items()}
rhs = 4 * w12(b, RG).trace() + sp.Rational(4, 3) * w12(b, w11(b, b)).trace() - 2 * d2(trGb)
ok_iii = sp.expand(lhs - rhs) == 0
Aform = one_form("A")
aform = one_form("a")
tau = sp.Symbol("tau")
csA = cs([Aform[m] + tau * aform[m] for m in range(3)])
FA = add2(d1(Aform), w11(Aform, Aform))
var = sp.expand(csA.diff(tau).subs(tau, 0))
trAa = {k: v.trace() for k, v in w11(aform, Aform).items()}
ok_iv = sp.expand(var - 2 * w12(aform, FA).trace() - d2(trAa)) == 0
check("tr TTT = -eps/4; tr b^3 = -(3/2) det Kt; the transgression identity; the variation formula",
      ok_i and ok_ii and ok_iii and ok_iv, f"(i) {ok_i} (ii) {ok_ii} (iii) {ok_iii} (iv) {ok_iv}")

# ------------------------------------------------------------------------------------------------------------- P2
print("P2  Q(df (x) df) against the conformal quartic coefficient")
ok2, det2 = True, []
for label, f, want in [("x0 x1", x[0] * x[1], -sp.Rational(1, 24)), ("x0^2", x[0]**2, 0)]:
    t0 = time.time()
    p = sp.Matrix([D(f, a_) for a_ in R3])
    c, _, _ = J_coeffs(sp.eye(3) + t * p * p.T, 2)
    v = sp.simplify(c[2] / (2 * sp.pi**2))
    ok2 &= sp.simplify(v - want) == 0 and c[1] == 0
    det2.append(f"{label}: {v} [{time.time() - t0:.0f}s]")
check("Q(df (x) df)/2pi^2 = -1/24 for x0 x1 and 0 for x0^2, as in Proposition 5.7(3)", ok2, "; ".join(det2))

# ------------------------------------------------------------------------------------------------------------- P3
print("P3  the isolated first loss of convexity")
u_ = sp.Symbol("u", nonnegative=True)
ball = sp.integrate(4 * sp.pi * (1 - u_**2) * u_**2, (u_, 0, 1))
a_, dl, b1, b2, b3 = sp.symbols("a delta b1 b2 b3", positive=True)
# x_i = sqrt(2 a delta / b_i) y_i maps the region to |y| < 1 and the integrand to a delta (1 - |y|^2)
jac = sp.sqrt(2 * a_ * dl / b1) * sp.sqrt(2 * a_ * dl / b2) * sp.sqrt(2 * a_ * dl / b3)
integral = a_ * dl * ball * jac
ok3 = ball == 8 * sp.pi / 15
ok3 &= sp.simplify(integral - sp.Rational(8, 15) * sp.pi * a_ * dl * (2 * a_ * dl)**sp.Rational(3, 2) / sp.sqrt(b1 * b2 * b3)) == 0
coef = sp.simplify(2 * integral / dl**sp.Rational(5, 2) * sp.sqrt(b1 * b2 * b3) / a_**sp.Rational(5, 2))
ok3 &= sp.simplify(coef - 32 * sp.sqrt(2) * sp.pi / 15) == 0
check("unit-ball integral 8 pi/15; ellipsoid integral; coefficient 32 sqrt2 pi/15", ok3, f"coefficient {coef}")

# ------------------------------------------------------------------------------------------------------------- P4
print("P4  scope examples")
z = sp.Symbol("z", real=True)
e5 = sp.Rational(1, 5)
N = 1 - 6 * e5 + 5 * e5**2 + 12 * e5 * (1 + e5) * z - 12 * e5**2 * z**2
oka = sp.factor(N - sp.Rational(12, 25) * z * (6 - z)) == 0
Rr, rr, th, ph, al = sp.symbols("R r theta phi alpha", positive=True)
Xt = sp.Matrix([(Rr + rr * sp.cos(th)) * sp.cos(al), (Rr + rr * sp.cos(th)) * sp.sin(al), rr * sp.sin(th) * sp.cos(ph),
                rr * sp.sin(th) * sp.sin(ph)])
Nv = sp.Matrix([sp.cos(th) * sp.cos(al), sp.cos(th) * sp.sin(al), sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph)])
qs = [th, ph, al]
gt = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(Xt.diff(qs[i]).dot(Xt.diff(qs[j]))))
II = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(-Nv.dot(Xt.diff(qs[i], qs[j]))))
okb = sp.simplify(gt - sp.diag(rr**2, rr**2 * sp.sin(th)**2, (Rr + rr * sp.cos(th))**2)) == sp.zeros(3)
okb &= sp.simplify(gt.inv() * II - sp.diag(1 / rr, 1 / rr, sp.cos(th) / (Rr + rr * sp.cos(th)))) == sp.zeros(3)
okb &= sp.simplify(Nv.dot(Xt.diff(th))) == 0 and sp.simplify(Nv.dot(Nv) - 1) == 0
w = sp.Symbol("w", positive=True)
okc = sp.limit(sp.diff(sp.sqrt(1 - z**2), z).subs(z, 1 - w), w, 0, dir="+") == -sp.oo
yy = sp.Symbol("Y", nonnegative=True)       # Y = |y|^2
okc &= sp.series(sp.sqrt(1 - yy**2), yy, 0, 4).removeO() == 1 - yy**2 / 2
mp.mp.dps = 30
A3 = -mp.mpf(3) / 10
k = 2
psi = lambda q: q + A3 * mp.sin(2 * k * q)
dpsi = lambda q: 1 + 2 * k * A3 * mp.cos(2 * k * q)
qz = mp.acos(-1 / (2 * k * A3))
brk = sorted([mp.mpf(0), mp.pi] + [v for n in range(-2 * k, 2 * k + 1) for sg in (-1, 1)
                                   for v in [(sg * qz + 2 * mp.pi * n) / (2 * k)] if 0 < v < mp.pi])
Jn = 4 * mp.pi * mp.quad(lambda v: mp.sin(psi(v))**2 * abs(dpsi(v)), brk)
okd = 2 * k * A3 <= 1 and dpsi(mp.mpf(0)) < 0 < dpsi(mp.pi / 4) and Jn > 2 * mp.pi**2 * (1 + mp.mpf("0.04"))
rho = mp.quad(lambda q: mp.cos(q + 3 * mp.sin(4 * q)), mp.linspace(0, mp.pi / 2, 9))
oke = rho < 0
check("(a) convex and degenerate at eps = 1/5; (b) the tube S^2 x S^1; (c) a flattened pole; (d) 2k|A| is needed; "
      "(e) the axis is hit at A = 3", oka and okb and okc and okd and oke,
      f"(d) J/2pi^2 = {mp.nstr(Jn / (2 * mp.pi**2), 12)}, (e) rho(pi/2) = {mp.nstr(rho, 12)}")

if FAILURES:
    print("test_355: FAILURES:", FAILURES)
    sys.exit(1)
print("test_355: ALL PASS")
