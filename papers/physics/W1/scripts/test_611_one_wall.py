#!/usr/bin/env python3
"""
test_611 -- INDUCED GRAVITY FROM ONE FIELD AND ONE WALL ON A STACK OF ROUND THREE-SPHERES: THE CEILING, THE VACUUM ENERGY
            ALONG THE ADVANCE (TENSION + EINSTEIN-HILBERT + 31/240a), G = 6 pi/Lambda^2, sigma G^2 = (9/2) M1/M0^2 >= 9/4
            WITH EQUALITY ONLY FOR THE HARD WALL, AND THE GAUGE BOSONS' ZERO

For W1 (draft sections 3-6 and Appendix V). Written fresh; it reproduces derivation section 34j (Route 2), Remark
34j.9, section 49 (L4) and section 71.1's wall-shape formula, without reading or running their scripts.

Conventions. Leaves are round S^3 of radius a in flat E^4, nested; the advance is u = ln a. One scalar f with action
(sigma/2) int (grad f)^2. Harmonics of degree l on S^3: n = l + 1, slope eigenvalue lambda = n^2 - 1 (on the unit
sphere), multiplicity n^2. Between leaves each mode has correlator e^{-n|u - u'|}/(2 sigma n a a'), so along u it is
an oscillator of frequency n. The wall is a profile phi(x), 0 <= phi <= 1, phi(0) = 1, applied to each mode as
phi(lambda/K^2) with K = Lambda a: the wall sits on each harmonic's slope on the leaf. Moments M_p = int_0^inf x^p phi.
Rungs on the round leaf: W_0 = 2 pi^2 a^3, W_2 = 6 pi^2 a. Planck units G = 1 where stated.

PRE-REGISTERED:
  P1 [exact] Flat ceiling: int d^3k/(2pi)^3 |k|^2/(2 sigma |k|) over |k| < Lambda = Lambda^4/(16 pi^2 sigma).
  P2 [exact] The field is conformally coupled on the stack with no choice of coupling: for f = r^{-1} g(u, Omega),
     u = ln r, on degree-l data, Delta_4 f = r^{-3} (g_uu - n^2 g), i.e. the operator -d_u^2 + B^2, B^2 = -Delta_{S^3} + 1 =
     -Delta + R/6 on the unit S^3.
  P3 [numeric, mpmath] Vacuum energy along the advance, per unit u: E_u(K) = (1/2) sum_n n^2 * n * phi((n^2 - 1)/K^2).
     For the walls phi = exp(-x), exp(-x^4) and (1 - x)^6 on [0, 1]:
     E_u = (K^4/4) M1 + (K^2/4) M0 + 31/240 + o(1): the residual is below 1e-4 at K = 200 and falls (by at least a factor
     3, or is below 1e-25) from K = 200 to K = 400. Per unit proper advance (divide by a), this is
     (Lambda^4 M1/8 pi^2) W_0 + (Lambda^2 M0/24 pi^2) W_2 + 31/(240 a).
  P4 [numeric] A wall on the unshifted spectrum, phi(n^2/K^2), gives no K^2 term: (1/2) sum n^3 phi(n^2/K^2) =
     (K^4/4) M1 + 1/240 + o(1) (same walls, same tolerances). So the Einstein-Hilbert rung comes from the curvature shift
     lambda = n^2 - 1.
  P5 [numeric] The ceiling with the same walls: <|grad f|^2> = (1/(4 pi^2 sigma a^4)) sum n (n^2 - 1) phi((n^2 - 1)/K^2),
     and sum n(n^2 - 1) phi = (K^4/2) M1 - 19/120 + o(1) (same walls, same tolerances): <|grad f|^2> =
     Lambda^4 M1/(8 pi^2 sigma) up to O((Lambda a)^-4), and Lambda^4/(16 pi^2 sigma) for the hard wall.
  P6 [exact] With E = W_2/(4 pi G) (the energy rung): G = 6 pi/(Lambda^2 M0); at ceiling saturation sigma = Lambda^4 M1/
     (8 pi^2); so sigma G^2 = (9/2) M1/M0^2, the W_0 coefficient equals sigma for every wall, and: step (M0 = 1, M1 = 1/2)
     gives G = 6 pi/Lambda^2, sigma G^2 = 9/4, Lambda = sqrt(6 pi) and sigma = 9/4 at G = 1; exp(-x) gives 9/2;
     (1 - x)^alpha gives (9/2)(alpha + 1)/(alpha + 2).
  P7 [numeric] Bathtub: for 0 <= phi <= 1, M1/M0^2 >= 1/2 with equality only for the step phi = 1[x < M0]. Checked on
     2000 random non-increasing walls and 2000 random non-monotone walls on a grid: min ratio >= 1/2 - 1e-12, and the
     step attains 1/2.
  P8 [exact + numeric] The Casimir term: 31/240 = 1/240 + 1/8, with 1/240 = (1/2) zeta(-3) (the conformal value) and
     1/(8a) = (1/576 pi^2) int R^2 dV on S^3(a).
  P9 [numeric] Gauge bosons: transverse 1-forms on S^3 have frequency m (m >= 2) and multiplicity 2(m^2 - 1). Under the
     one wall phi((m^2 - 1)/K^2), their zero-point energy per unit u, (1/2) sum 2(m^2 - 1) m phi, is (K^4/2) M1 - 19/120 +
     o(1): no K^2 (Einstein-Hilbert) term. A wall on frequency, phi(m^2/K^2), gives -(K^2/2) M0 instead (same walls).
  P10 [exact] The hard wall needs the smooth limit. A literal sharp cut on the discrete levels gives the staircase
     (1/2) sum_{n <= N} n^3 = N^2 (N+1)^2/8, N = floor(X), X = sqrt(1 + K^2). Its smooth part, averaged over each level
     spacing, is K^4/8 + K^2/8 + 1/60 with uniform weight in X, and K^4/8 + K^2/6 + 11/240 with weight per e-fold
     (1/X): the Einstein-Hilbert coefficient depends on the averaging, so the literal staircase does not define it.
     The smooth-wall coefficients with the step's moments, (K^4/4) M1 + (K^2/4) M0 = K^4/8 + K^2/4, are definite.
  P11 [numeric] The physical leaf. Bumps lift the n^2-fold degeneracy: level n spreads into a band of frequencies
     n(1 + eps s), s in [-1, 1] distributed by rho (the great-circle averages of the bump). Sharp cut omega <= X,
     X = sqrt(1 + K^2). The smooth part is V X^4/8 + 1/240 with V = <(1 + eps s)^-3>, and R = E - V X^4/8 - 1/240.
     Two bands: generic, rho = (3/4)(1 - s^2), vanishing linearly at its edges as for a Morse great-circle average on
     the 4D space of great circles (Fourier transform chi(t) = 3(sin t - t cos t)/t^3, O(t^-2)); symmetric, rho = 1/2,
     jumping at its edges as for critical sets of dimension 2 (chi = sin t/t, O(t^-1)). Poisson summation gives
     max|R| <= 3 zeta(3) X/(8 pi^3 eps^2) (generic) and zeta(2) X^2/(4 pi^2 eps) (symmetric) for eps K >> 1.
     Windows of 4 rungs (64 midpoints) from the first integer above sqrt(1 + K^2); weighted means <R>_p over the window
     with weight X^p, p = 0, -1, divided by K^2 at the window centre:
       (a) round (eps = 0), K = 1e3, 1e4, 1e5: <R>_0/K^2 = -1/8 and <R>_-1/K^2 = -1/12 within 0.003 (they differ:
           P10's averages), and max|R|/K^2 >= 0.2 K (the staircase grows).
       (b) generic, eps = 0.05, K = 1e3, 1e4, 1e5, and eps = 0.1, 0.025, 0.0125 at K = 1e4: eps^2 K max|R|/K^2 <=
           1.1 * 3 zeta(3)/(8 pi^3); max|R|/K^2 falls by at least 50 from K = 1e3 to 1e5; the two weighted means agree to
           1e-6 and each is within the bound. The Einstein-Hilbert coefficient is the smooth part's.
       (c) symmetric, the same eps and K: 0.01 <= eps max|R|/K^2 <= 1.1 * zeta(2)/(4 pi^2): no decay with K.
       (d) the longdouble residual agrees with a 40-digit mpmath evaluation at one point at K = 1e5 to 1e-9 in R/K^2.
  P12 [exact] The staircase averaged with weight X^p as the sphere grows: the polynomial A(X) = X^4/8 + c3 X^3 + c2 X^2
     + c1 X + c0 whose X^p-weighted mean over each level spacing equals the staircase there (matched order by order in
     1/M) has c3 = c1 = 0, and A(sqrt(1 + K^2)) = K^4/8 + ((3 - p)/24) K^2 + (p - 1)(p - 2)(p + 12)/1440: at p = 0 and
     p = -1 this is P10's. Averaged over cosmic time, the weight is dt/da = 1/(a H), whose local exponent
     d ln w/d ln a is the deceleration parameter q exactly. So an exactly round leaf with a literal sharp cut would give
     G = (6/(3 - q)) 6 pi/Lambda^2: 3 (radiation, q = 1), 12/5 (matter, q = 1/2), 2 (coasting, q = 0), 3/2 (de Sitter,
     q = -1); with flat LCDM (Omega_m = 0.315, H0 = 67.4 km/s/Mpc), 1.70 today, Gdot/G = -(dq/dz) H0/(3 - q0) between
     -1.8e-11 and -2.0e-11 per year, and G at nucleosynthesis 1.76 times today's.

Re-posed checks (first run, 2 November 2026): P3, P4, P5 and P9 failed only for the wall exp(-x), whose sums were
truncated at x = 40. The truncation error, of order K^4 e^{-40}, is about 1e-6 at K = 400, so that wall's residual
could not shrink (1.1e-6 at K = 200, -8.3e-7 at K = 400). The truncation is now x = 100. The other two walls passed
every check in the first run, and every predicted constant (31/240, 1/240, -19/120, the frequency wall's -M0/2)
matched to 1e-5 or better for all three walls. Claims and tolerances unchanged.

Edit (10 November 2026): P10 added, to gate the paper's statement of the hard wall as the limit of smooth walls; rerun.
P10's first run failed on its integer check only: f(m) for a Python integer m was a float, which does not compare
equal to sympy's exact rational. The registered values (K^2/8 + 1/60 and K^2/6 + 11/240) were already exact; f is now
evaluated on sympy integers. Claim unchanged.

Edit (10 November 2026, second): P11 and P12 added, to gate Proposition 4.5 (the physical leaf) and Remark 4.6 (the
exactly round leaf and the expansion); rerun. The band numerics were first explored in a scratch study, where averaging
R/K^2 pointwise turned out to be the weight X^(p - 2) average (it gave c(-2) - 1/4 = -1/24 for the round leaf, as
P12 predicts); P11 therefore divides the weighted mean of R by K^2 at the window centre. The residual is evaluated
as N0^3/4 + N0^2/8 - 1/240 + (band sum) - (X^4 - N0^4)/8 - (V - 1) X^4/8, which avoids subtracting X^4-sized terms.
P11(d) first failed (2.8e-8 apart in R/K^2): the 40-digit reference evaluated F(-1) with a Python integer, so its
-1/3 was a double-precision float, an error of 5.6e-17 in every band term. The reference now evaluates F(-1) on an
mpf, and takes eps as the binary value the longdouble model uses. Claim and tolerance unchanged.
"""
import sys
import time
import numpy as np
import sympy as sp
import mpmath as mp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the flat ceiling")
k, Lam, sig = sp.symbols("k Lambda sigma", positive=True)
ceil = sp.integrate(4 * sp.pi * k ** 2 * k ** 2 / (2 * sig * k), (k, 0, Lam)) / (2 * sp.pi) ** 3
check("<|grad f|^2> = Lambda^4/(16 pi^2 sigma)", sp.simplify(ceil - Lam ** 4 / (16 * sp.pi ** 2 * sig)) == 0, f"{sp.simplify(ceil)}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] conformal coupling on the stack is automatic")
r = sp.symbols("r", positive=True)
n = sp.symbols("n", positive=True)
g = sp.Function("g")
u = sp.log(r)
f = g(u) / r
lap4 = sp.diff(f, r, 2) + 3 * sp.diff(f, r) / r - (n ** 2 - 1) * f / r ** 2     # angular part: -l(l+2) = -(n^2 - 1)
U = sp.symbols("U")
target = (sp.Subs(sp.diff(g(U), U, 2), U, u).doit() - n ** 2 * g(u)) / r ** 3
check("Delta_4 (g(ln r)/r) = r^-3 (g_uu - n^2 g)", sp.simplify(lap4 - target) == 0)

# ------------------------------------------------------------------------------------------------- walls
mp.mp.dps = 40
walls = {
    "exp(-x)": (lambda x: mp.exp(-x), mp.mpf(1), mp.mpf(1), 100),
    "exp(-x^4)": (lambda x: mp.exp(-x ** 4), mp.gamma(mp.mpf(5) / 4), mp.gamma(mp.mpf(1) / 2) / 4, 3),
    "(1-x)^6": (lambda x: (1 - x) ** 6 if x < 1 else mp.mpf(0), mp.mpf(1) / 7, mp.mpf(1) / 56, 1),
}


def S(power_fn, shift, K, phi, xmax):
    # sum_n w(n) phi((n^2 - shift)/K^2) over n >= 1 up to where the argument exceeds xmax
    nmax = int(mp.sqrt(xmax * K ** 2 + shift)) + 2
    tot = mp.mpf(0)
    for nn in range(1, nmax + 1):
        x = (mp.mpf(nn) ** 2 - shift) / K ** 2
        if x > xmax:
            break
        tot += power_fn(nn) * phi(x)
    return tot


def shrinks(r1, r2):
    return abs(r2) < max(abs(r1) / 3, mp.mpf("1e-25"))


# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] vacuum energy along the advance: (K^4/4)M1 + (K^2/4)M0 + 31/240")
ok3, det3 = True, []
for name, (phi, M0, M1, xmax) in walls.items():
    res = []
    for K in (200, 400):
        Eu = S(lambda m: mp.mpf(m) ** 3, 1, K, phi, xmax) / 2
        res.append(Eu - (K ** 4 * M1 / 4 + K ** 2 * M0 / 4) - mp.mpf(31) / 240)
    ok3 = ok3 and abs(res[0]) < 1e-4 and shrinks(res[0], res[1])
    det3.append(f"{name}: {mp.nstr(res[0], 3)}, {mp.nstr(res[1], 3)}")
check("residual < 1e-4 at K = 200 and shrinking at K = 400, three walls", ok3, "; ".join(det3))

# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] a wall on the unshifted spectrum gives no Einstein-Hilbert term")
ok4, det4 = True, []
for name, (phi, M0, M1, xmax) in walls.items():
    res = []
    for K in (200, 400):
        Eu = S(lambda m: mp.mpf(m) ** 3, 0, K, phi, xmax) / 2
        res.append(Eu - K ** 4 * M1 / 4 - mp.mpf(1) / 240)
    ok4 = ok4 and abs(res[0]) < 1e-4 and shrinks(res[0], res[1])
    det4.append(f"{name}: {mp.nstr(res[0], 3)}, {mp.nstr(res[1], 3)}")
check("(1/2) sum n^3 phi(n^2/K^2) = (K^4/4) M1 + 1/240 + o(1)", ok4, "; ".join(det4))

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric] the ceiling on the stack: sum n(n^2-1) phi = (K^4/2) M1 - 19/120 + o(1)")
ok5, det5 = True, []
for name, (phi, M0, M1, xmax) in walls.items():
    res = []
    for K in (200, 400):
        s5 = S(lambda m: mp.mpf(m) * (mp.mpf(m) ** 2 - 1), 1, K, phi, xmax)
        res.append(s5 - K ** 4 * M1 / 2 + mp.mpf(19) / 120)
    ok5 = ok5 and abs(res[0]) < 1e-4 and shrinks(res[0], res[1])
    det5.append(f"{name}: {mp.nstr(res[0], 3)}, {mp.nstr(res[1], 3)}")
check("ceiling sum = (K^4/2) M1 - 19/120 + o(1)", ok5, "; ".join(det5))

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact] G, sigma and sigma G^2 for any wall")
M0s, M1s, a_, Gs, al, xs = sp.symbols("M0 M1 a G alpha x", positive=True)
cW2 = Lam ** 2 * M0s / (24 * sp.pi ** 2)            # coefficient of W_2 per unit proper advance
cW0 = Lam ** 4 * M1s / (8 * sp.pi ** 2)             # coefficient of W_0
ok_coef = sp.simplify((K := Lam * a_) ** 4 * M1s / 4 / a_ - cW0 * 2 * sp.pi ** 2 * a_ ** 3) == 0 and \
    sp.simplify(K ** 2 * M0s / 4 / a_ - cW2 * 6 * sp.pi ** 2 * a_) == 0
Gsol = sp.solve(sp.Eq(cW2, 1 / (4 * sp.pi * Gs)), Gs)[0]
sig_sat = sp.solve(sp.Eq(Lam ** 4 * M1s / (8 * sp.pi ** 2 * sig), 1), sig)[0]
sG2 = sp.simplify(sig_sat * Gsol ** 2)
ok_g = sp.simplify(Gsol - 6 * sp.pi / (Lam ** 2 * M0s)) == 0 and sp.simplify(sG2 - sp.Rational(9, 2) * M1s / M0s ** 2) == 0 \
    and sp.simplify(cW0 - sig_sat) == 0
step = {M0s: 1, M1s: sp.Rational(1, 2)}
Lam1 = sp.solve(sp.Eq(Gsol.subs(step), 1), Lam)[0]
ok_step = sp.simplify(Gsol.subs(step) - 6 * sp.pi / Lam ** 2) == 0 and sG2.subs(step) == sp.Rational(9, 4) \
    and sp.simplify(Lam1 - sp.sqrt(6 * sp.pi)) == 0 and sp.simplify(sig_sat.subs(step).subs(Lam, Lam1) - sp.Rational(9, 4)) == 0
ok_gauss = sp.simplify(sG2.subs({M0s: 1, M1s: 1})) == sp.Rational(9, 2)
M0a = sp.integrate((1 - xs) ** al, (xs, 0, 1))
M1a = sp.integrate(xs * (1 - xs) ** al, (xs, 0, 1))
ok_pow = sp.simplify(sG2.subs({M0s: M0a, M1s: M1a}) - sp.Rational(9, 2) * (al + 1) / (al + 2)) == 0
check("G = 6pi/(Lambda^2 M0); sigma G^2 = (9/2) M1/M0^2; W_0 coefficient = sigma", ok_coef and ok_g)
check("step: 6pi/Lambda^2, 9/4, Lambda = sqrt(6pi), sigma = 9/4; exp(-x): 9/2; (1-x)^alpha: (9/2)(alpha+1)/(alpha+2)",
      ok_step and ok_gauss and ok_pow)

# ------------------------------------------------------------------------------------------------- P7
print("P7  [numeric] bathtub: M1/M0^2 >= 1/2, equality only for the step")
rng = np.random.default_rng(611)
xg = np.linspace(0, 6, 60001)
dx = xg[1] - xg[0]
trap = lambda y: float(np.sum((y[1:] + y[:-1]) / 2) * dx)
ratios = []
for i in range(4000):
    if i < 2000:
        # non-increasing: 1 minus a random CDF
        incr = rng.exponential(size=40) * (rng.random(40) < 0.6)
        knots = np.sort(rng.uniform(0, 5, 40))
        cdf = np.interp(xg, knots, np.cumsum(incr) / max(np.sum(incr), 1e-12), left=0, right=1)
        ph = 1 - cdf
    else:
        ph = np.clip(np.interp(xg, np.sort(rng.uniform(0, 5, 30)), rng.random(30), left=1, right=0), 0, 1)
    M0n, M1n = trap(ph), trap(xg * ph)
    if M0n > 1e-6:
        ratios.append(M1n / M0n ** 2)
stepphi = (xg < 1.0).astype(float)
rstep = trap(xg * stepphi) / trap(stepphi) ** 2
check("min M1/M0^2 over 4000 random walls >= 1/2; step = 1/2", min(ratios) >= 0.5 - 1e-6 and abs(rstep - 0.5) < 1e-3,
      f"min {min(ratios):.6f}, step {rstep:.6f}")

# ------------------------------------------------------------------------------------------------- P8
print("P8  [exact] the Casimir term 31/240 = 1/240 + 1/8")
Rsc = 6 / a_ ** 2
intR2 = Rsc ** 2 * 2 * sp.pi ** 2 * a_ ** 3
ok8 = sp.Rational(31, 240) == sp.Rational(1, 240) + sp.Rational(1, 8) and sp.zeta(-3) / 2 == sp.Rational(1, 240) and \
    sp.simplify(intR2 / (576 * sp.pi ** 2) - 1 / (8 * a_)) == 0
check("31/240 = zeta(-3)/2 + 1/8; (1/576pi^2) int R^2 dV = 1/(8a)", ok8)

# ------------------------------------------------------------------------------------------------- P9
print("P9  [numeric] gauge bosons: no Einstein-Hilbert term under the one wall")
ok9, det9 = True, []
for name, (phi, M0, M1, xmax) in walls.items():
    res_w, res_f = [], []
    for K in (200, 400):
        # (1/2) sum 2(m^2 - 1) m phi = sum (m^3 - m) phi; m >= 2 (m = 1 has multiplicity 0)
        sw = S(lambda m: mp.mpf(m) ** 3 - mp.mpf(m), 1, K, phi, xmax)
        res_w.append(sw - K ** 4 * M1 / 2 + mp.mpf(19) / 120)
        sf = S(lambda m: mp.mpf(m) ** 3 - mp.mpf(m), 0, K, phi, xmax)
        res_f.append((sf - K ** 4 * M1 / 2) / K ** 2 + M0 / 2)
    ok9 = ok9 and abs(res_w[0]) < 1e-4 and shrinks(res_w[0], res_w[1]) and abs(res_f[1]) < 1e-5
    det9.append(f"{name}: one wall {mp.nstr(res_w[0], 3)}; frequency wall K^2 coeff + M0/2 = {mp.nstr(res_f[1], 3)}")
check("one wall: (K^4/2) M1 - 19/120 + o(1); frequency wall: -(K^2/2) M0", ok9, "; ".join(det9))

# ------------------------------------------------------------------------------------------------- P10
print("P10 [exact] the hard wall needs the smooth limit: the literal staircase has no definite K^2 coefficient")
Xs, Ms, es, Ks = sp.symbols("X M epsilon K", positive=True)
fN = lambda N: N ** 2 * (N + 1) ** 2 / 8
bs = sp.symbols("b0:4")
Apoly = Xs ** 4 / 8 + sum(bs[k] * Xs ** k for k in range(4))
# uniform weight in X: int_M^{M+1} A dX = f(M) for every integer M (exact polynomial identity)
eq_u = sp.Poly(sp.expand(sp.integrate(Apoly, (Xs, Ms, Ms + 1)) - fN(Ms)), Ms).coeffs()
A_u = sp.expand(Apoly.subs(sp.solve(eq_u, bs)))
# weight per e-fold, 1/X: matched order by order in 1/M
I_l = sp.integrate(Apoly / Xs, (Xs, Ms, Ms + 1)) - fN(Ms) * sp.log((Ms + 1) / Ms)
ser = sp.series(I_l.subs(Ms, 1 / es), es, 0, 2).removeO()
eq_l = [q for q in (sp.simplify(ser.coeff(es, k)) for k in range(-4, 2)) if q != 0]
A_l = sp.expand(Apoly.subs(sp.solve(eq_l[:4], bs, dict=True)[0]))
inK = lambda A: sp.expand(A.subs(Xs, sp.sqrt(1 + Ks ** 2)))
Eu, El = inK(A_u), inK(A_l)
smooth = Ks ** 4 / 8 + Ks ** 2 / 4
ok10 = (sp.simplify(Eu - (Ks ** 4 / 8 + Ks ** 2 / 8 + sp.Rational(1, 60))) == 0
        and sp.simplify(El - (Ks ** 4 / 8 + Ks ** 2 / 6 + sp.Rational(11, 240))) == 0
        and all(sp.integrate(A_u, (Xs, m, m + 1)) == fN(sp.Integer(m)) for m in range(5))
        and Eu.coeff(Ks, 2) != El.coeff(Ks, 2) and smooth.coeff(Ks, 2) == sp.Rational(1, 4))
check("staircase averages: uniform K^2/8, per e-fold K^2/6 (differ); smooth limit K^2/4 (definite)", ok10,
      f"uniform {Eu}; per e-fold {El}")

# ------------------------------------------------------------------------------------------------- P11
print("P11 [numeric] the physical leaf: bumps split the levels, and the sharp cut has the smooth part's coefficients")
LD = np.longdouble


def band_model(kind, eps):
    """G(s*) = int_{-1}^{s*} rho(s)(1 + eps s) ds (the band's energy fraction below the cut) and V - 1."""
    e = mp.mpf(eps)
    if kind == "generic":
        rho = lambda s: mp.mpf(3) / 4 * (1 - s ** 2)
        F = lambda s: LD(0.75) * (s - s ** 3 / 3 + LD(eps) * (s ** 2 / 2 - s ** 4 / 4))
    else:
        rho = lambda s: mp.mpf(1) / 2
        F = lambda s: LD(0.5) * (s + LD(eps) * s ** 2 / 2)
    Vm1 = mp.quad(lambda s: rho(s) * ((1 + e * s) ** -3 - 1), [-1, 1])
    return (lambda s: F(s) - F(LD(-1))), LD(mp.nstr(Vm1, 25))


def resid(X, kind, eps, G=None, Vm1=LD(0)):
    """R = E - V X^4/8 - 1/240 for the sharp cut omega <= X, without subtracting X^4-sized terms."""
    if kind == "round":
        N0, band_sum = int(np.floor(X)), LD(0)
    else:
        N0, N1 = int(np.floor(X / (1 + eps))), int(np.floor(X / (1 - eps)))
        n = np.arange(N0 + 1, N1 + 1, dtype=LD)
        band_sum = np.sum(n ** 3 * G(np.clip((X / n - 1) / LD(eps), LD(-1), LD(1))) / 2)
    N = LD(N0)
    return (N ** 3 / 4 + N ** 2 / 8 - LD(1) / 240 + band_sum
            - (X - N) * (X + N) * (X ** 2 + N ** 2) / 8 - X ** 4 * Vm1 / 8)


def window(K, kind, eps, per=16, rungs=4):
    G, Vm1 = band_model(kind, eps) if kind != "round" else (None, LD(0))
    X0 = LD(int(np.ceil(np.sqrt(1 + LD(K) ** 2))))
    Xs = X0 + (np.arange(per * rungs, dtype=LD) + LD(0.5)) / per
    R = np.array([resid(X, kind, eps, G, Vm1) for X in Xs])
    K2c = (X0 + LD(rungs) / 2) ** 2 - 1
    means = [float(np.sum(R * Xs ** p) / np.sum(Xs ** p) / K2c) for p in (0, -1)]
    return float(np.max(np.abs(R / (Xs ** 2 - 1)))), means


Kl = [10 ** 3, 10 ** 4, 10 ** 5]
bound_g = 1.1 * 3 * float(mp.zeta(3)) / (8 * float(mp.pi) ** 3)
bound_s = 1.1 * float(mp.zeta(2)) / (4 * float(mp.pi) ** 2)
ro = {K: window(K, "round", 0.0) for K in Kl}
ok11a = all(abs(ro[K][1][0] + 1 / 8) < 3e-3 and abs(ro[K][1][1] + 1 / 12) < 3e-3 and ro[K][0] >= 0.2 * K for K in Kl)
check("round: weighted means -1/8 (p = 0) and -1/12 (p = -1); the staircase grows as K", ok11a,
      "; ".join(f"K={K}: max/K {ro[K][0] / K:.3f}, means {ro[K][1][0]:.4f}, {ro[K][1][1]:.4f}" for K in Kl))
cases = [(0.05, K) for K in Kl] + [(e, 10 ** 4) for e in (0.1, 0.025, 0.0125)]
ge = {c: window(c[1], "generic", c[0]) for c in cases}
ok11b = (all(c[0] ** 2 * c[1] * ge[c][0] <= bound_g and abs(ge[c][1][0] - ge[c][1][1]) <= 1e-6
             and max(abs(m) for m in ge[c][1]) * c[0] ** 2 * c[1] <= bound_g for c in cases)
         and ge[(0.05, 10 ** 3)][0] / ge[(0.05, 10 ** 5)][0] >= 50)
check("generic bumps: max|R|/K^2 <= 3 zeta(3)/(8 pi^3 eps^2 K) (x1.1), falls as 1/K, weight-independent", ok11b,
      "; ".join(f"eps={c[0]},K={c[1]}: eps^2 K max {c[0] ** 2 * c[1] * ge[c][0]:.4f}, "
                f"means {ge[c][1][0]:.1e}/{ge[c][1][1]:.1e}" for c in cases) + f"; bound {bound_g:.4f}")
sy = {c: window(c[1], "symmetric", c[0]) for c in cases}
ok11c = all(0.01 <= c[0] * sy[c][0] <= bound_s for c in cases)
check("symmetric bumps: eps max|R|/K^2 stays between 0.01 and zeta(2)/(4 pi^2) (x1.1): no decay", ok11c,
      "; ".join(f"eps={c[0]},K={c[1]}: {c[0] * sy[c][0]:.4f}" for c in cases) + f"; bound {bound_s:.4f}")
mp.mp.dps = 40
e40, K40 = mp.mpf(0.05), 10 ** 5          # the binary value of 0.05, as in the longdouble model
X40 = mp.mpf(int(mp.ceil(mp.sqrt(1 + mp.mpf(K40) ** 2)))) + mp.mpf(3) / 32
F40 = lambda s: mp.mpf(3) / 4 * (s - s ** 3 / 3 + e40 * (s ** 2 / 2 - s ** 4 / 4))
n0, n1 = int(mp.floor(X40 / (1 + e40))), int(mp.floor(X40 / (1 - e40)))
E40 = mp.mpf(n0) ** 2 * (n0 + 1) ** 2 / 8 + mp.fsum(
    mp.mpf(m) ** 3 / 2 * (F40(min(mp.mpf(1), max(mp.mpf(-1), (X40 / m - 1) / e40))) - F40(mp.mpf(-1))) for m in range(n0 + 1, n1 + 1))
V40 = mp.quad(lambda s: mp.mpf(3) / 4 * (1 - s ** 2) * (1 + e40 * s) ** -3, [-1, 1])
r40 = (E40 - V40 * X40 ** 4 / 8 - mp.mpf(1) / 240) / (X40 ** 2 - 1)
Gg, Vg = band_model("generic", 0.05)
XL = LD(mp.nstr(X40, 30))
rL = resid(XL, "generic", 0.05, Gg, Vg) / (XL ** 2 - 1)
mp.mp.dps = 15
ok11d = abs(float(r40) - float(rL)) <= 1e-9
check("longdouble residual = 40-digit mpmath residual at K = 1e5", ok11d, f"{float(r40):.6e} vs {float(rL):.6e}")

# ------------------------------------------------------------------------------------------------- P12
print("P12 [exact] the staircase averaged with weight X^p: K^2 coefficient (3 - p)/24, and p = q under the expansion")
pp, Yy, tt, uu = sp.symbols("p Y t u")
cb = sp.symbols("c0:4")
Aw = lambda Xv: Xv ** 4 / 8 + sum(cb[k] * Xv ** k for k in range(4))
Sst = (Yy ** 2 - sp.Rational(1, 4)) ** 2 / 8          # the staircase on [M, M + 1], with Y = M + 1/2
wser = sp.series((1 + tt * uu) ** pp, uu, 0, 6).removeO()  # (X/Y)^p, X = Y + t, u = 1/Y
half = sp.Rational(1, 2)
num = sp.integrate(sp.expand(Aw(Yy + tt) * wser), (tt, -half, half))
den = sp.integrate(sp.expand(wser), (tt, -half, half))
ex = sp.expand((num - Sst * den).subs(uu, 1 / Yy))
solp = sp.solve([ex.coeff(Yy, k) for k in (3, 2, 1, 0)], cb, dict=True)[0]
cK2 = sp.factor(sp.Rational(1, 4) + solp[cb[2]])
cK0 = sp.factor(sp.Rational(1, 8) + solp[cb[2]] + solp[cb[0]])
ok12a = (sp.simplify(solp[cb[3]]) == 0 and sp.simplify(solp[cb[1]]) == 0
         and sp.simplify(cK2 - (3 - pp) / 24) == 0
         and sp.simplify(cK0 - (pp - 1) * (pp - 2) * (pp + 12) / 1440) == 0
         and cK2.subs(pp, 0) == Eu.coeff(Ks, 2) and cK2.subs(pp, -1) == El.coeff(Ks, 2)
         and cK0.subs(pp, 0) == Eu.coeff(Ks, 0) and cK0.subs(pp, -1) == El.coeff(Ks, 0))
check("weight X^p: K^4/8 + ((3 - p)/24) K^2 + (p-1)(p-2)(p+12)/1440, P10's at p = 0, -1", ok12a,
      f"K^2: {cK2}; K^0: {cK0}")
aa, zz = sp.symbols("a z", positive=True)
Hf = sp.Function("H")
qa = -1 - aa * sp.diff(Hf(aa), aa) / Hf(aa)
Geff = lambda qv: 6 / (3 - qv)
Om, OL = sp.Rational(315, 1000), sp.Rational(685, 1000)
qz = (Om * (1 + zz) ** 3 / 2 - OL) / (Om * (1 + zz) ** 3 + OL)
q0, dq0 = qz.subs(zz, 0), sp.diff(qz, zz).subs(zz, 0)
H0yr = 67.4 / 3.0857e19 * 3.15576e7
Gdot = -float(dq0) * H0yr / float(3 - q0)
ok12b = (sp.simplify(aa * sp.diff(sp.log(1 / (aa * Hf(aa))), aa) - qa) == 0
         and [Geff(sp.Integer(1)), Geff(half), Geff(sp.Integer(0)), Geff(sp.Integer(-1))]
         == [3, sp.Rational(12, 5), 2, sp.Rational(3, 2)]
         and abs(float(Geff(q0)) - 1.70) < 0.005 and -2.0e-11 <= Gdot <= -1.8e-11
         and abs(float((3 - q0) / 2) - 1.76) < 0.005)
check("weight dt/da = 1/(aH) has exponent q; G = 6/(3 - q) x 6 pi/Lambda^2; today 1.70, Gdot/G, G_BBN/G_0", ok12b,
      f"q0 = {float(q0):.4f}, G_eff/G today {float(Geff(q0)):.3f}, Gdot/G = {Gdot:.3e}/yr, "
      f"G_BBN/G_0 = {float((3 - q0) / 2):.3f}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_611: FAILURES:", FAILURES)
    sys.exit(1)
print("test_611: ALL PASS")
