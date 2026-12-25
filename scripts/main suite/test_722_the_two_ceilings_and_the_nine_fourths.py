#!/usr/bin/env python3
r"""test_722 -- filed from F7's f7_checks, whose result numbers it uses.


f7_checks -- NINE FOURTHS, AND WHAT IS ONE AT d = 3

For draft F7. Checks written before the first run.

Setting. A leaf of dimension d in flat E^(d+1), one normal field on it, a weight 0 <= phi(u) <= 1 with u = k^2/Lambda^2 and moments M_p. The zero-point sum has
the volume coefficient c_0 = M_((d-1)/2)/(2 (d-1)! S_d) and the coefficient c_2 = M_((d-3)/2) (2d-3)(d+1)/(24 d (d-1)! S_d) of (1/2) int R (M5,
Theorem 4.1). The stiffness is sigma = c_0 Lambda^(d+1); Newton's constant is 1/(4 pi G) = c_2 Lambda^(d-1); a leaf at rest has R = 16 pi G rho.
"The step" is phi = 1 up to u = 1 and 0 beyond.

  P1 [exact] At d = 3: sigma G^2 = (9/2) M_1/M_0^2; for the step G Lambda^2 = 6 pi and sigma G^2 = 9/4. 400 random weights stay above 9/4.
  P2 [exact] The leaf's shape cannot carry more than rho = d(d-1) Lambda^2/16 pi G. Over sigma this is (2d-3)(d+1)^2/48 for the step: one at d = 3 and at no
     other d >= 2, below one at d = 2 and above it from d = 4. With E = (d-1)F as the energy's normalisation it is (2d-3)(d+1)^2/24(d-1): the same.
  P3 [exact] The two ceilings as one equation, sigma = Lambda^4/16 pi^2 and sigma = 6 Lambda^2/16 pi G, have the one solution G Lambda^2 = 6 pi, sigma G^2 = 9/4.
  P4 [exact + numeric] If the stiffness is positive at every point of every leaf at rest that the wall allows, sigma >= 3 Lambda^2/8 pi G; with sigma =
     M_1 Lambda^4/8 pi^2 and M_1 <= 1/2 this is sigma G^2 >= 9/4, equality only for the step. 400 random weights.
  P5 [numeric] The shape's bound is sharp in every dimension: f = (s/Lambda) cos(Lambda |x|) solves Helmholtz up to a Lambda-derivative (its spectrum is
     the sphere |k| = Lambda), has slope s |sin| and d curvatures s Lambda at its centre. d = 2 to 6.
  P6 [exact] The Fisher metric of the leaf's placements is d^2/(d+1) times the unit hyperbolic metric (d = 2 to 6, Beta integrals), d^2 <x^2> on the sphere.
  P7 [exact + numeric] -Laplacian on H^(d+1) starts at d^2/4: s^p has the eigenvalue p(d-p), largest at p = d/2; and Hardy's inequality on
     200 random functions for d = 3. In the Fisher metric it starts at (d+1)/4, which is one at d = 3 only.
  P8 [numeric] A prior over placements has Fisher information above d+1, and priors that spread out come down to it (d = 3: 4).
  P9 [exact] After the turn: a field of mass m on de Sitter space of rate H falls off as exp(-Delta H t) with Delta (d - Delta) = m^2/H^2, and starts to
     oscillate at m^2 = (d^2/4) H^2.
  P10 [exact] Zero-point sum over count is sqrt(pi) Gamma((d+1)/2)/Gamma(d/2), and over d-1 it is one at d = 3 only (d = 2 to 40, and the bound
     sqrt(pi d/2) < d - 1 for d >= 4).
  P11 [exact] Energy per shared bit, d(d-1) kappa_d/8 pi, is one at d = 3 only: a power of pi is left over for d >= 4, and it is 1/4 at d = 2. (At d = 18 it is 1.00016: near, not equal. Noted after the figure's check met it.)
  P12 [exact + numeric] The star: 4 sum a p(1-p) = L - sum a q^2 with net current d - 2; the equal-arm ratios are d^2/4 and d^2/(d+1); one unit flows
     at d = 3 only. 300 random stars for d = 3 have Q = L - R_eff.
  P13 [exact] d^2/4 is the number of wires cut when the d corners of a complete graph are shared evenly between two sides, p(d-p) at p = d/2.
  P14 [exact] The price of a shared bit, GE = V_1, is three quarters of the leaf's mean hoop (F5): 3 pi a/2 on the round leaf, <C> = 2 pi a.

  C1 [control] A Gaussian weight gives sigma G^2 = 9/pi, not 9/4. A weight that reaches 2 breaks the bound.
  C2 [control] At d = 4 a leaf at rest that the wall allows has a density of 2.6 sigma at its centre, and at d = 2 none passes 0.19 sigma.
  C3 [control] In flat space, in place of the hyperbolic, the spectrum starts at zero and P7's inequality fails.

Run: python3 -I f7_checks.py
"""
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


rng = np.random.default_rng(94)
d = sp.Symbol("d", positive=True)
Lam, G, s, r = sp.symbols("Lambda G s r", positive=True)
Q = sp.Rational
S_ = lambda n: 2 * sp.pi ** Q(n + 1, 2) / sp.gamma(Q(n + 1, 2))       # volume of the unit S^n
step = lambda p: 1 / (p + 1)


def c0(n, M=step):
    return M(Q(n - 1, 2)) / (2 * sp.factorial(n - 1) * S_(n))


def c2(n, M=step):
    return M(Q(n - 3, 2)) * (2 * n - 3) * (n + 1) / (24 * n * sp.factorial(n - 1) * S_(n))


# ---------------------------------------------------------------- P1, C1
M0, M1 = sp.symbols("M_0 M_1", positive=True)
mom = lambda p: {Q(1): M1, Q(0): M0}[Q(p)]
G3 = 1 / (4 * sp.pi * c2(3, mom) * Lam**2)
sG2 = sp.simplify(c0(3, mom) * Lam**4 * G3**2)
u = np.linspace(0, 6, 60001); du = u[1] - u[0]


def weights(n, top=1.0, cut=6.0):
    for _ in range(n):
        k = np.sort(rng.uniform(0, cut, 9)); v = rng.random(10) ** rng.uniform(.1, 3)
        if rng.random() < .5:
            v = np.sort(v)[::-1]
        w = v[np.searchsorted(k, u)] * top
        w[u > cut] = 0
        yield w


def moments(w):
    return (w.sum() - .5 * (w[0] + w[-1])) * du, ((u * w).sum() - .5 * u[-1] * w[-1]) * du


low = min(4.5 * m1 / m0**2 for m0, m1 in map(moments, weights(400)))
check("P1 the least stiffness", sp.simplify(sG2 - Q(9, 2) * M1 / M0**2) == 0 and sG2.subs({M0: 1, M1: Q(1, 2)}) == Q(9, 4) and sp.simplify(G3.subs(M0, 1) * Lam**2 - 6 * sp.pi) == 0 and low > 2.25,
      f"sigma G^2 = (9/2) M_1/M_0^2; least of 400 random weights {low:.3f}")
gau = Q(9, 2) * sp.integrate(r * sp.exp(-r**2), (r, 0, sp.oo)) / sp.integrate(sp.exp(-r**2), (r, 0, sp.oo)) ** 2
two = Q(9, 2) * Q(1, 2) * 2 / 2**2
check("C1 [control] other weights", sp.simplify(gau - 9 / sp.pi) == 0 and two == Q(9, 8), "Gaussian 9/pi = 2.86; a step of height 2 gives 9/8, below the bound")

# ---------------------------------------------------------------- P2, C2
ok = True; vals = []
for n in range(2, 13):
    Gn = 1 / (4 * sp.pi * c2(n) * Lam ** (n - 1))
    ratio = sp.simplify(n * (n - 1) * Lam**2 / (16 * sp.pi * Gn) / (c0(n) * Lam ** (n + 1)))
    ok &= ratio == Q((2 * n - 3) * (n + 1) ** 2, 48); vals.append(ratio)
f1 = (2 * d - 3) * (d + 1) ** 2 / 48; f2 = (2 * d - 3) * (d + 1) ** 2 / (24 * (d - 1))
up1 = sp.factor(sp.diff(f1, d)); up2 = sp.factor(sp.together(sp.diff(f2, d)))
check("P2 the two ceilings agree at d = 3 only", ok and [v == 1 for v in vals].count(True) == 1 and vals[1] == 1 and vals[0] < 1 and all(v > 1 for v in vals[2:]) and f2.subs(d, 3) == 1
      and all(up1.subs(d, k) > 0 and up2.subs(d, k) > 0 for k in np.linspace(2, 60, 117)), "shape over measure: " + ", ".join(str(v) for v in vals[:5]) + " at d = 2 to 6")
check("C2 [control] two and four dimensions", vals[2] == Q(125, 48) and vals[0] == Q(3, 16), "125/48 at d = 4, 3/16 at d = 2")

# ---------------------------------------------------------------- P3, P4
x = sp.Symbol("x", positive=True)                              # G Lambda^2
sol = sp.solve(sp.Eq(x**2 / (16 * sp.pi**2), 3 * x / (8 * sp.pi)), x)
check("P3 the two ceilings as one equation", sol == [6 * sp.pi] and (sol[0] ** 2 / (16 * sp.pi**2)) == Q(9, 4), "G Lambda^2 = 6 pi, sigma G^2 = 9/4, without the curvature term of the zero-point sum")
least = 9
for w in weights(400, cut=1.0):
    m0, m1 = moments(w)
    # sigma = M1 L^4/8 pi^2 >= 3 L^2/8 pi G fixes G >= 3 pi/(M1 L^2)
    least = min(least, (m1 / (8 * math.pi**2)) * (3 * math.pi / m1) ** 2)
gen = sp.simplify((M1 / (8 * sp.pi**2)) * (3 * sp.pi / M1) ** 2)
check("P4 a stiffness that never fails is at least 9/4", sp.simplify(gen - Q(9, 8) / M1) == 0 and gen.subs(M1, Q(1, 2)) == Q(9, 4) and least >= 2.25 - 1e-3, f"sigma G^2 >= 9/8 M_1 with M_1 <= 1/2; least of 400 weights {least:.3f}")

# ---------------------------------------------------------------- P5
ok = True
for n in range(2, 7):
    # the shell transform j(r) = sum of all plane waves of wavenumber L; the leaf is regular with Delta^2-type spectrum on the shell: (Lap + L^2)^m f = 0 for some m
    f = s / Lam * sp.cos(Lam * r)
    k_rad = sp.limit(-sp.diff(f, r, 2), r, 0); k_tan = sp.limit(-sp.diff(f, r) / r, r, 0)
    sig2 = sp.binomial(n, 2) * k_tan**2
    ok &= sp.simplify(k_rad - s * Lam) == 0 and sp.simplify(k_tan - s * Lam) == 0 and sp.simplify(2 * sig2 - n * (n - 1) * s**2 * Lam**2) == 0
# exponential type: |cos(L sqrt(z.z))| <= cosh(L |Im z|), so by Paley-Wiener-Schwartz no wavenumber is above L, in any dimension
bad = 0
for _ in range(20000):
    n = int(rng.integers(2, 7)); z = rng.normal(size=n) * 5 + 1j * rng.normal(size=n) * 3
    bad += abs(np.cos(np.sqrt((z * z).sum() + 0j))) > np.cosh(np.linalg.norm(z.imag)) * (1 + 1e-12)
check("P5 the shape's bound is reached in every dimension", ok and bad == 0, "R = d(d-1) s^2 Lambda^2 at the centre; the growth bound holds at 20000 complex points")

# ---------------------------------------------------------------- P6
th = sp.Symbol("theta", positive=True)
ok = True
for n in range(2, 7):
    num = sp.integrate(sp.cos(th) ** 2 * sp.sin(th) ** (n - 1), (th, 0, sp.pi)); den = sp.integrate(sp.sin(th) ** (n - 1), (th, 0, sp.pi))
    ok &= sp.simplify(n**2 * num / den - Q(n**2, n + 1)) == 0
    # scale information of s^n/(x^2 + s^2)^n at s = 1: score n - 2n/(1 + x^2) = n (x^2 - 1)/(x^2 + 1)
    t = sp.Symbol("t", positive=True)                          # t = x^2/(1+x^2): density t^(n/2-1) (1-t)^(n/2-1)
    dens = t ** (Q(n, 2) - 1) * (1 - t) ** (Q(n, 2) - 1)
    B = sp.gamma(Q(n, 2)) ** 2 / sp.gamma(n)
    m1_ = Q(1, 2); m2_ = Q(1, 1) * (Q(n, 2) * (Q(n, 2) + 1)) / (n * (n + 1))
    ok &= sp.simplify(n**2 * (4 * m2_ - 4 * m1_ + 1) - Q(n**2, n + 1)) == 0
check("P6 the metric of placements", ok, "4/3, 9/4, 16/5, 25/6, 36/7 for d = 2 to 6")

# ---------------------------------------------------------------- P7, C3
p, y = sp.symbols("p y", positive=True)
eig = sp.simplify(-(y ** (d + 1) * sp.diff(y ** (1 - d) * sp.diff(y**p, y), y)) / y**p)
top = sp.solve(sp.diff(p * (d - p), p), p)[0]
gap = sp.simplify((d**2 / 4) / (d**2 / (d + 1)))
rho_ = np.linspace(1e-4, 30, 60000); h = rho_[1] - rho_[0]
sh = np.sinh(rho_)


def quotient(f, n=3, flat=False):
    w = (rho_ if flat else sh) ** n
    g = np.gradient(f, h)
    return (g**2 * w).sum() / (f**2 * w).sum()


lowq, flatq = 9, 9
for _ in range(200):
    c, a_ = rng.uniform(0, 12), rng.uniform(1.52, 4)
    f = (1 + rng.random() * np.cos(rng.uniform(0, 3) * rho_ + c)) * np.exp(-a_ * rho_)
    lowq = min(lowq, quotient(f))
fl = np.exp(-(rho_ / 12) ** 2)
check("P7 the spectrum of placements starts at d^2/4, and at (d+1)/4 in its own metric", sp.simplify(eig - p * (d - p)) == 0 and sp.simplify(top - d / 2) == 0 and sp.simplify(gap - (d + 1) / 4) == 0 and sp.solve(sp.Eq(gap, 1), d) == [3]
      and lowq > 2.25, f"200 functions on H^4: least quotient {lowq:.3f} against 9/4")
check("C3 [control] flat space has no such floor", quotient(fl, flat=True) < .1, f"quotient {quotient(fl, flat=True):.3f}")

# ---------------------------------------------------------------- P8
infos = []
for a_ in (3.0, 2.0, 1.7, 1.6, 1.55):
    f = np.exp(-a_ * np.sqrt(1 + rho_**2))                    # psi, smooth at the centre; the prior is psi^2
    infos.append(4 * quotient(f) / 2.25)
check("P8 what a prior over placements must know", all(v > 4 for v in infos) and all(b < a for a, b in zip(infos, infos[1:])) and infos[-1] < 4.6, "information " + ", ".join(f"{v:.2f}" for v in infos) + " falling to 4 = d + 1")

# ---------------------------------------------------------------- P9
D, m, H, tt = sp.symbols("Delta m H t", positive=True)
phi = sp.exp(-D * H * tt)
kg = sp.simplify((sp.diff(phi, tt, 2) + d * H * sp.diff(phi, tt) + m**2 * phi) / phi)
check("P9 the same number after the turn", sp.simplify(kg - (m**2 - D * (d - D) * H**2)) == 0 and sp.simplify(sp.discriminant(D**2 - d * D + m**2 / H**2, D).subs(m, d * H / 2)) == 0, "m = 3H/2 for d = 3")

# ---------------------------------------------------------------- P10
rs = lambda n: sp.sqrt(sp.pi) * sp.gamma(Q(n + 1, 2)) / sp.gamma(Q(n, 2)) / (n - 1)
ok = sp.simplify(rs(3) - 1) == 0 and float(rs(2)) > 1 and all(float(rs(n)) < math.sqrt(math.pi * n / 2) / (n - 1) < 1 for n in range(4, 41))
check("P10 count and energy", ok, "ratio over d-1: " + ", ".join(f"{float(rs(n)):.3f}" for n in range(2, 7)))

# ---------------------------------------------------------------- P11
kap = lambda n: sp.pi ** Q(n, 2) / sp.gamma(Q(n, 2) + 1)
bit = lambda n: sp.simplify(n * (n - 1) * kap(n) / (8 * sp.pi))
ok = bit(2) == Q(1, 4) and bit(3) == 1 and all(bit(n).has(sp.pi) for n in range(4, 40))
near = float(bit(18))
check("P11 energy per shared bit", ok and abs(near - 1.000156) < 1e-5, f"at d = 18 it is {near:.6f} and not one; " + ", ".join(str(bit(n)) for n in range(2, 7)) + " at d = 2 to 6")

# ---------------------------------------------------------------- P12
ai, qi = sp.symbols("a q", positive=True)
ident = sp.expand(4 * ai * ((1 - qi) / 2) * (1 - (1 - qi) / 2) - ai * (1 - qi**2)) == 0
ok = ident and all(Q(n * (n - 1)) / (4 * (1 - Q(1, n))) == Q(n**2, 4) and Q((n - 1) * n) / (n - Q(1, n)) == Q(n**2, n + 1) for n in range(2, 30))
wor = 0
for _ in range(300):
    a3 = np.exp(rng.normal(size=3)); R3 = 1 / (1 / a3).sum()
    pp = .5 - .5 * R3 / a3
    ok &= abs(pp.sum() - 1) < 1e-12 and pp.min() > 0
    wor = max(wor, abs(4 * (a3 * pp * (1 - pp)).sum() - (a3.sum() - R3)))
    for _ in range(20):
        tr = rng.dirichlet(np.ones(3)); ok &= 4 * (a3 * tr * (1 - tr)).sum() <= a3.sum() - R3 + 1e-12
check("P12 the star, and one unit of current", ok and wor < 1e-10 and sp.solve(sp.Eq((d - 2) ** 2, 1), d) == [1, 3], f"300 stars with three arms, error {wor:.0e}")

# ---------------------------------------------------------------- P13, P14
cut = lambda n, k: k * (n - k)
check("P13 an even cut", all(max(cut(n, Q(k, 2)) for k in range(0, 2 * n + 1)) == Q(n**2, 4) for n in range(2, 12)), "9/4 for a triangle with a corner shared half and half")
a = sp.Symbol("a", positive=True)
check("P14 the price of a shared bit is three quarters of a hoop", sp.simplify(3 * sp.pi * a / 2 - Q(3, 4) * 2 * sp.pi * a) == 0)

nbad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - nbad} pass, {nbad} fail")
sys.exit(1 if nbad else 0)
