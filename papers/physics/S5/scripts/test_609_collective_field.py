#!/usr/bin/env python3
"""
test_609 -- THE CLOSED-SPHERE GAUSS LAW AS A COLLECTIVE FIELD: NODES, DENSITY AND POTENTIAL AS THREE DESCRIPTIONS OF ONE
            CONFIGURATION ON THE ROUND S^3, JOINED BY TWO CHANGES OF VARIABLES

For S5 (draft sections 2-5 and Appendix V).

Conventions. Unit S^3 (radius a = 1 unless stated), zonal functions of the polar angle chi, Laplacian on zonal
functions Delta f = sin^-2 (sin^2 f')'. Degree-l harmonics: -Delta = l(l+2); n = l + 1. The closed-sphere Gauss
(Poisson) operator L = -Delta - 3 has multiplier (l - 1)(l + 3) = n^2 - 4. Units hbar = m = 1 where stated.

PRE-REGISTERED:
  P1 [exact] The Green function G(chi) = (pi - chi) cos 2chi/(4 pi^2 sin chi) + 1/(6 pi^2) - cos chi/(8 pi^2):
     (a) L G = -1/(2 pi^2) - 2 cos chi/pi^2 for 0 < chi < pi (a unit source minus its l = 0 and l = 1 projections);
     (b) G ~ 1/(4 pi chi) as chi -> 0 and G is finite at chi = pi;
     (c) int G d nu = 0 and int G cos chi d nu = 0 (orthogonal to l = 0 and l = 1).
  P2 [exact] Newton near each node: with zeta = (4 pi G/a) m G(chi) and r = a chi, zeta - G m/r -> a finite limit as r -> 0
     (the singular part is exactly G m / r).
  P3 [exact] Radial reduction: for zonal f = g/sin chi, L f = -(g'' + 4 g)/sin chi; on g = sin(n chi) the multiplier is
     n^2 - 4.
  P4 [numeric] The density-to-potential Jacobian is a constant: ln det_zeta L restricted to l >= 2,
     -zeta_L'(0) with zeta_L(s) = sum_{n>=3} n^2 (n^2 - 4)^{-s}, equals 0.76862... computed two ways (binomial
     continuation in Riemann zeta values; and Hurwitz-zeta partial fractions of ln(n^2 - 4) = ln(n-2) + ln(n+2)), agreeing
     to 1e-25, with value 0.76862 to 5 digits.
  P5 [exact] The nodes-to-density Jacobian's content: for psi = sqrt(rho) e^{iS}, |grad psi|^2 = rho |grad S|^2 +
     |grad rho|^2/(4 rho) pointwise (symbolic, three coordinates), and on a closed manifold int rho Q = (1/8) int
     |grad rho|^2/rho with Q = -(1/2) Delta sqrt(rho)/sqrt(rho) (checked on the unit S^3 for rho = (1 + 0.6 cos chi
     + 0.3 cos 2chi)/(2 pi^2) by quadrature, 1e-10).
  P6 [exact + numeric] Fermions: (a) N free fermions on a circle of length L (periodic, N odd) have ground energy
     pi^2 (N^3 - N)/(6 L^2) exactly; the collective term int (pi^2/6) rho^3 with rho = N/L gives pi^2 N^3/(6 L^2), the
     leading term (Das-Jevicki's cubic); (b) on the unit S^3, filling levels n = 1..K of -Delta (multiplicity n^2) gives
     energy E_K = sum n^2 (n^2 - 1)/2 and number N_K = sum n^2; the Thomas-Fermi term (3/10)(6 pi^2)^{2/3} rho^{5/3} V,
     rho = N/V, V = 2 pi^2, matches E_K with relative error below 3e-3 at K = 500 and falling at least as fast as 1/K
     between K = 500 and K = 4000.
  P7 [exact] The shared sum: 1/(4 sinh^2(t/2)) = sum_{n>=1} n e^{-nt} (as series in e^{-t}), and its Laurent expansion
     is 1/t^2 - 1/12 + t^2/240 + O(t^4): the t^2 coefficient is (1/2) zeta(-3) = 1/240 = -B_4/8, the c = 1 genus-two
     coefficient and the round sphere's conformal Casimir sum.

  P8 [exact + numeric] (added 12 November 2026 after P1-P7 had run; registered before its own run) The shell sum of
     P6(b) exactly: N_K = sum n^2 and E_K = sum (n^4 - n^2)/2 in closed form, and E_TF/E_K - 1 = 25/(12 K^2) - 25/(12 K^3)
     + O(K^-4), with no 1/K term (the closed sphere has no boundary term); equivalently
     E_K = E_TF - (5/48) int R rho dV + O(K), with int R rho dV = 6 N_K on the unit sphere, the remainder being -K/1440 + O(1).
     The numbers of P6(b) satisfy |K^2 (E_TF/E_K - 1) - (25/12)(1 - 1/K)| < 1e-4 at K = 500, 1000, 2000, 4000.
     Re-posed: P8's first run compared K^2 (E_TF/E_K - 1) with 25/12 to 3e-3, which ignores the -25/(12 K^3) term the
     check itself states (4.2e-3 at K = 500), and failed there; its exact parts passed. The numeric comparison now
     includes that term; the claim is unchanged.

Re-posed checks (first run, 2 November 2026), all for implementation, claims and tolerances unchanged:
P4's second route took the derivative of the Hurwitz-type sums by mpmath's numerical differentiation, good to about
1e-16; the routes agreed to 1e-16 (0.76861544660649641 against ...631), not 1e-25. The derivative is now analytic
(zeta'(s) plus the finite sums of ln k k^{-s}). The second run still disagreed at 1e-16, and the fault was route 1:
zeta(2j-2) - 1 - 4^{1-j} cancels catastrophically at large j and is multiplied by 4^j. It is now the Hurwitz value
zeta(2j-2, 3), the same quantity without cancellation. P5's symbolic identity failed because sympy did not simplify the
conjugate of an undeclared complex function; psi is now written as A + iB with A, B real. Its numerical part passed
(0.055703861774 both sides). P7's identity check used sympy's infinite summation, which returned a convergence
Piecewise; the identity is now checked coefficient by coefficient in q (to q^24) and by an exact rewrite at q = e^{-t}.
Its Laurent coefficient 1/240 passed in both runs. All other checks passed in both runs.
"""
import sys
import time
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


chi = sp.symbols("chi", positive=True)
lapz = lambda f: sp.diff(sp.sin(chi) ** 2 * sp.diff(f, chi), chi) / sp.sin(chi) ** 2
L = lambda f: -lapz(f) - 3 * f

# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the closed-sphere Green function with l = 0, 1 removed")
Gf = (sp.pi - chi) * sp.cos(2 * chi) / (4 * sp.pi ** 2 * sp.sin(chi)) + 1 / (6 * sp.pi ** 2) - sp.cos(chi) / (8 * sp.pi ** 2)
ok_a = sp.simplify(L(Gf) - (-1 / (2 * sp.pi ** 2) - 2 * sp.cos(chi) / sp.pi ** 2)) == 0
ok_b = sp.limit(Gf * 4 * sp.pi * chi, chi, 0) == 1 and sp.limit(Gf, chi, sp.pi).is_finite
dnu = 4 * sp.pi * sp.sin(chi) ** 2                 # d nu = 4 pi sin^2 chi d chi for zonal functions
i0 = sp.simplify(sp.integrate(sp.expand(Gf * dnu), (chi, 0, sp.pi)))
i1 = sp.simplify(sp.integrate(sp.expand(Gf * sp.cos(chi) * dnu), (chi, 0, sp.pi)))
check("(a) L G = -1/2pi^2 - 2cos chi/pi^2", ok_a)
check("(b) G ~ 1/(4 pi chi) at 0; finite at pi", ok_b, f"G(pi) = {sp.limit(Gf, chi, sp.pi)}")
check("(c) int G = 0, int G cos chi = 0", i0 == 0 and i1 == 0, f"{i0}, {i1}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] Newton near each node")
a, Gn, m, rr = sp.symbols("a G_N m r", positive=True)
zeta = 4 * sp.pi * Gn / a * m * Gf.subs(chi, rr / a)
lim = sp.limit(zeta - Gn * m / rr, rr, 0)
check("zeta - G m/r has a finite limit as r -> 0", lim.is_finite, f"limit = {sp.simplify(lim)}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] conjugation by sin chi: -(d^2/dchi^2 + 4), multiplier n^2 - 4")
g = sp.Function("g")(chi)
ok3a = sp.simplify(L(g / sp.sin(chi)) * sp.sin(chi) + sp.diff(g, chi, 2) + 4 * g) == 0
nn = sp.symbols("n", positive=True, integer=True)
ok3b = sp.simplify(-(sp.diff(sp.sin(nn * chi), chi, 2) + 4 * sp.sin(nn * chi)) - (nn ** 2 - 4) * sp.sin(nn * chi)) == 0
check("L(g/sin) = -(g'' + 4g)/sin; multiplier n^2 - 4", ok3a and ok3b)

# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] ln det_zeta L on l >= 2 = -zeta_L'(0) = 0.76862...")
mp.mp.dps = 40


def route1():
    # zeta_L(s) = sum_j (s)_j 4^j / j! [zeta(2s+2j-2) - 1 - 2^{2-2s-2j}]; derivative at s = 0
    tot = 2 * mp.zeta(-2, derivative=1) + 4 * mp.log(4)        # j = 0: d/ds [zeta(2s-2) - 1 - 4^{1-s}]
    tot += 4 * (mp.zeta(0) - 1 - 1)                               # j = 1: (s)_1 = s
    j = 2
    while True:
        # zeta(2j-2) - 1 - 2^{2-2j} = sum_{n>=3} n^{-(2j-2)} = Hurwitz zeta(2j-2, 3), with no cancellation
        term = mp.mpf(4) ** j / j * mp.zeta(2 * j - 2, 3)
        tot += term
        if abs(term) < mp.mpf(10) ** (-45):
            break
        j += 1
    return -tot


def route2():
    # ln det = sum_{n>=3} n^2 [ln(n-2) + ln(n+2)], zeta-regularised: with k = n - 2 >= 1 and k = n + 2 >= 5,
    # sum_k (k+2)^2 ln k  and  sum_k (k-2)^2 ln k (k >= 5), each -d/ds of Hurwitz-type sums at s = 0
    def reg(shift, kmin):
        # -d/ds sum_{k>=kmin} (k + shift)^2 k^{-s} at s = 0 = -d/ds [Z(s-2) + 2 shift Z(s-1) + shift^2 Z(s)],
        # Z(s) = sum_{k>=kmin} k^{-s} = zeta(s) - sum_{k<kmin} k^{-s}
        # analytic derivative: Z'(s) = zeta'(s) + sum_{k<kmin} ln(k) k^{-s}
        dZ = lambda s: mp.zeta(s, derivative=1) + sum(mp.log(k) * mp.mpf(k) ** (-s) for k in range(1, kmin))
        return -(dZ(-2) + 2 * shift * dZ(-1) + shift ** 2 * dZ(0))
    return reg(2, 1) + reg(-2, 5)


r1, r2 = route1(), route2()
check("two routes agree to 1e-25; value 0.76862", abs(r1 - r2) < mp.mpf("1e-25") and abs(r1 - mp.mpf("0.76862")) < 5e-6,
      f"route 1 {mp.nstr(r1, 20)}, route 2 {mp.nstr(r2, 20)}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact + numeric] the Jacobian's content: current plus Fisher; int rho Q = Fisher/8")
x, y, z = sp.symbols("x y z", real=True)
rho = sp.Function("rho", positive=True)(x, y, z)
S = sp.Function("S", real=True)(x, y, z)
grad = lambda f: [sp.diff(f, v) for v in (x, y, z)]
# psi = sqrt(rho) e^{iS} = A + iB with A, B real
A_ = sp.sqrt(rho) * sp.cos(S)
B_ = sp.sqrt(rho) * sp.sin(S)
lhs = sum(ga ** 2 + gb ** 2 for ga, gb in zip(grad(A_), grad(B_)))
rhs = rho * sum(gi ** 2 for gi in grad(S)) + sum(gi ** 2 for gi in grad(rho)) / (4 * rho)
ok5a = sp.simplify(lhs - rhs) == 0
rz = (1 + 0.6 * sp.cos(chi) + 0.3 * sp.cos(2 * chi)) / (2 * sp.pi ** 2)
sq = sp.sqrt(rz)
Q = -sp.Rational(1, 2) * lapz(sq) / sq
f_q = sp.lambdify(chi, rz * Q * dnu, "numpy")
f_f = sp.lambdify(chi, sp.diff(rz, chi) ** 2 / rz * dnu / 8, "numpy")
iq = integrate.quad(f_q, 0, np.pi, epsabs=1e-14, epsrel=1e-13)[0]
iff = integrate.quad(f_f, 0, np.pi, epsabs=1e-14, epsrel=1e-13)[0]
check("|grad psi|^2 = rho|grad S|^2 + |grad rho|^2/4rho; int rho Q = (1/8) int |grad rho|^2/rho on S^3",
      ok5a and abs(iq - iff) < 1e-10, f"int rho Q = {iq:.12f}, Fisher/8 = {iff:.12f}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact + numeric] fermions: Das-Jevicki's cubic in 1D; Thomas-Fermi on the 3-sphere")
Nf, Lf = sp.symbols("N L", positive=True)
mm = sp.symbols("mm", integer=True)
E1 = sp.simplify(sp.summation((2 * sp.pi * mm / Lf) ** 2 / 2, (mm, -(Nf - 1) / 2, (Nf - 1) / 2)))
ok6a = sp.simplify(E1 - sp.pi ** 2 * (Nf ** 3 - Nf) / (6 * Lf ** 2)) == 0
tf1 = sp.pi ** 2 / 6 * (Nf / Lf) ** 3 * Lf
ok6a = ok6a and sp.simplify(sp.limit(E1 / tf1, Nf, sp.oo) - 1) == 0
check("(a) 1D: E = pi^2 (N^3 - N)/(6L^2); (pi^2/6) int rho^3 is its leading term", ok6a, f"E = {sp.factor(E1)}")
V = 2 * np.pi ** 2
errs = {}
for K in (500, 1000, 2000, 4000):
    n_ = np.arange(1, K + 1, dtype=np.float64)
    EK = float(np.sum(n_ ** 2 * (n_ ** 2 - 1) / 2))
    NK = float(np.sum(n_ ** 2))
    TF = 0.3 * (6 * np.pi ** 2) ** (2 / 3) * (NK / V) ** (5 / 3) * V
    errs[K] = abs(EK / TF - 1)
ok6b = errs[500] < 3e-3 and errs[4000] <= errs[500] * (500 / 4000) * 1.05
check("(b) S^3 shell sum vs Thomas-Fermi: rel. error < 3e-3 at K = 500, falling ~ 1/K", ok6b,
      "; ".join(f"K={k}: {v:.2e}" for k, v in errs.items()))

# ------------------------------------------------------------------------------------------------- P8
print("P8  [exact + numeric] the Thomas-Fermi error is 25/(12 K^2): the leaf's curvature, (5/48) int R rho")
Ks, uu = sp.symbols("K u", positive=True)
nn = sp.symbols("nn", integer=True, positive=True)
NKs = sp.summation(nn ** 2, (nn, 1, Ks)); EKs = sp.summation((nn ** 4 - nn ** 2) / 2, (nn, 1, Ks))
ETFs = (3 * NKs) ** sp.Rational(5, 3) / 10
rel = sp.expand(sp.series((ETFs / EKs - 1).subs(Ks, 1 / uu), uu, 0, 4).removeO())
rem = sp.series((ETFs - EKs - sp.Rational(5, 48) * 6 * NKs).subs(Ks, 1 / uu), uu, 0, 1).removeO()
ok8 = rel.coeff(uu, 1) == 0 and rel.coeff(uu, 2) == sp.Rational(25, 12) and rel.coeff(uu, 3) == -sp.Rational(25, 12)
ok8 = ok8 and sp.simplify(rem - (-1 / (1440 * uu) - sp.Rational(1, 2880))) == 0
ok8 = ok8 and all(abs(K ** 2 * errs[K] - 25 / 12 * (1 - 1 / K)) < 1e-4 for K in errs)
check("E_TF/E - 1 = 25/(12K^2) - 25/(12K^3) + ...; E = E_TF - (5/48) int R rho + O(K); numbers of P6(b)", ok8,
      "; ".join(f"K={k}: K^2 err = {k ** 2 * v:.5f}" for k, v in errs.items()))

# ------------------------------------------------------------------------------------------------- P7
print("P7  [exact] 1/(4 sinh^2(t/2)) = sum n e^{-nt}; t^2 coefficient 1/240 = zeta(-3)/2 = -B_4/8")
t_, q = sp.symbols("t q", positive=True)
serq = sp.series(q / (1 - q) ** 2, q, 0, 25).removeO()
ok7a = all(serq.coeff(q, k) == k for k in range(1, 25)) and \
    sp.simplify((q / (1 - q) ** 2).subs(q, sp.exp(-t_)).rewrite(sp.exp) - (1 / (4 * sp.sinh(t_ / 2) ** 2)).rewrite(sp.exp)) == 0
ser = sp.series(1 / (4 * sp.sinh(t_ / 2) ** 2), t_, 0, 4).removeO()
c2 = ser.coeff(t_, 2)
ok7b = sp.simplify(ser - (1 / t_ ** 2 - sp.Rational(1, 12) + c2 * t_ ** 2)) == 0 and c2 == sp.Rational(1, 240) \
    and sp.zeta(-3) / 2 == sp.Rational(1, 240) and -sp.bernoulli(4) / 8 == sp.Rational(1, 240)
check("identity; Laurent 1/t^2 - 1/12 + t^2/240; = zeta(-3)/2 = -B_4/8", ok7a and ok7b, f"t^2 coeff = {c2}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_609: FAILURES:", FAILURES)
    sys.exit(1)
print("test_609: ALL PASS")
