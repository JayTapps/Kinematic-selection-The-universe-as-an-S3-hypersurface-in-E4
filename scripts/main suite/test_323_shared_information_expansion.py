#!/usr/bin/env python3
"""
test_323 -- THE INFORMATION TWO LEAVES SHARE, EXACTLY: STEFAN-BOLTZMANN, THE ONE-LEAF ENTROPY'S FINITE
            PART AND THE ADVANCE'S CASIMIR ENERGY ARE ITS THREE TERMS

Write-up: KS_extensions_writeup_oct26.md, L39 (derivation §86); found through the matrix graph
(scripts/graph/), as the proposal for blank cell 35.8. Canon used: L33 (the full field's shared
information I(u) = -1/2 sum n^2 ln(1 - e^{-2nu}), u the separation in the space of leaves), cell 8.6
(Stefan-Boltzmann's pi^4/720u^3 at small separation, L31.3), cell 26.7 (the native measure's one-leaf
entropy has finite part 1/2 zeta'(-2) = -zeta(3)/8pi^2, L22), cells 8.3 and 27.3 (the advance's
oscillators' conformal zero-point energy 1/2 zeta(-3) = 1/240, L6, L31.3).

PRE-REGISTERED:
  P1 [M] Mellin: int_0^inf u^{s-1} I(u) du = 1/2 Gamma(s) 2^{-s} zeta(s+1) zeta(s-2) for Re s > 3.
  P2 [M] Its poles give the whole small-separation expansion, and it stops:
         I(u) = pi^4/720u^3 - zeta(3)/8pi^2 + u/240 + R(u), with R(u) of order e^{-2 pi^2/u};
         every pole at s = -2, -3, ... has zero residue (zeta(s-2) or zeta(s+1) vanishes there).
  P3 [M] The three terms are three cells: pi^4/720 is 8.6's Stefan-Boltzmann coefficient
         (1/2 Gamma(3) 2^{-3} zeta(4)); the constant is 26.7's one-leaf finite part 1/2 zeta'(-2); the
         linear coefficient is the oscillators' zero-point energy 1/2 zeta(-3) = 1/240 (8.3, 27.3), so
         the zero-point-dressed 1/2 ln Z(2u) = I(u) - u/240 has no linear term at all.
  P4 [M] Scope: on the shape band (n >= 3) the expansion does not stop: the missing n = 1, 2 modes
         add 1/2 ln(1 - e^{-2u}) + 2 ln(1 - e^{-4u}), logarithmic at small u (cell 24.8's one logarithm
         per mode). The exact three-term form is a property of the full, Moebius-invariant field (L33).
         (First run: the check compared the gap's change per decade with -(5/2) ln 0.1 = +5.76, the wrong
         sign, and with no room for the O(u) terms; the gap is +(5/2) ln u + O(u), -5.68 per decade, as
         registered in words. Re-posed to compare the gap with the missing modes' exact terms.)

ADDED 25 OCTOBER 2026, from GPT's review of the Atlas (working docs/current/intake_25oct26/), registered
before running:
  P5 [M] The near-far duality: I'(u) = (1 - E_4(iu/pi))/240, and E_4's weight-four transformation gives
         I'(u) - 1/240 = (pi/u)^4 [I'(pi^2/u) - 1/240] exactly; integrating, R(u) = int_0^u (pi/t)^4
         I'(pi^2/t) dt, so the remainder at small separation is the far side's slope, carried back.
  P6 [M] P2's remainder carries a polynomial prefactor: R(u) = -(pi^2/2u^2 + 1/2u + 1/4pi^2) e^{-2pi^2/u}
         times (1 + O(e^{-2pi^2/u})), so the strict bound is O(u^{-2} e^{-2pi^2/u}), not O(e^{-2pi^2/u}).
         (P2's own numbers already showed it: R e^{2pi^2/u} u^2 = 5.19, 5.46, 5.74 at u = 0.5, 1, 1.5 are
         pi^2/2 + u/2 + u^2/4pi^2.)
  P7 [M] Every order of the remainder, from P5 term by term (25 October, registered before running): with
         I'(v) = -sum_m sigma_3(m) e^{-2mv}, each term integrates in closed form, so
         R(u) = -sum_m sigma_3(m) (pi^2/2mu^2 + 1/2m^2u + 1/4m^3pi^2) e^{-2m pi^2/u}; P6's prefactor is m = 1.
  P8 [M] Integrated twice more, the same transformation is Ramanujan's formula for zeta(3) (Notebooks,
         Part II, Entry 21(i), n = 1; registered before running): with S(a) = sum_k k^{-3}/(e^{2ak} - 1)
         and ab = pi^2, (1/2 zeta(3) + S(a))/a + (1/2 zeta(3) + S(b))/b = a^2/180 + pi^2/36 + b^2/180.
         Since I = S''/8, differentiating it twice in a gives P2's three terms exactly, with
         R(u) = -(1/8) d^2/du^2 [(u^2/pi^2) S(pi^2/u)]; at the self-dual separation u = pi it is the
         classical zeta(3) = 7 pi^3/180 - 2 S(pi). So 26.7's constant is the zeta(3) of Ramanujan's formula.
  P9 [M] Cell 26.6 read against P6 (registered before running): Jacobi's inversion gives the heat trace
         exactly, sum_{n>=1} n^2 e^{-n^2 t} = (sqrt(pi)/4) t^{-3/2} [1 + 2 sum_{k>=1} (1 - 2pi^2k^2/t) e^{-pi^2k^2/t}],
         so its remainder after the Weyl term is -pi^{5/2} t^{-5/2} e^{-pi^2/t} (1 - t/2pi^2)(1 + O(e^{-3pi^2/t})):
         26.6's "up to e^{-pi^2/t}" carries the same kind of prefactor, strictly O(t^{-5/2} e^{-pi^2/t}).
         (First run, at 40 digits: the exact form held to 5e-41 and the ratios at t = 1 and 2.5 were 4.0 and
         4.4 times e^{-3pi^2/t}, as the k = 2 term predicts; at t = 0.3 the ratio's 2.3e-29 was the working
         precision's floor, the trace's 1e-40 over a remainder of 2e-12, against a bound of 1.4e-42. Re-posed
         at 90 digits; the claim and the bound are unchanged.)
"""
import sys
import numpy as np
import mpmath as mp

mp.mp.dps = 40
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def I(u):
    """-1/2 sum n^2 ln(1 - e^{-2nu}), summed until the terms drop below 10^-60."""
    u = mp.mpf(u)
    N = int(mp.ceil(75 / u)) + 10
    return -sum(mp.mpf(n) ** 2 * mp.log1p(-mp.e ** (-2 * n * u)) for n in range(1, N)) / 2


def three_terms(u):
    u = mp.mpf(u)
    return mp.pi ** 4 / (720 * u ** 3) - mp.zeta(3) / (8 * mp.pi ** 2) + u / 240


# ---------------------------------------------------------------- P1
print("P1  the Mellin transform of the shared information")
# I(u) = 1/2 sum_m c_m e^{-2mu} with c_m = sigma_3(m)/m (expand the logarithm), so its Mellin transform is
# 1/2 Gamma(s) 2^{-s} sum_m sigma_3(m) m^{-1-s}; the Dirichlet series is zeta(s+1) zeta(s-2).
M = 200000
sig3 = np.zeros(M + 1)
for d in range(1, M + 1):
    sig3[d::d] += float(d) ** 3
m = np.arange(1, M + 1, dtype=float)
dev = []
for s in (5.0, 6.0, 7.5):
    lhs = float(np.sum(sig3[1:] * m ** (-1 - s)))
    rhs = float(mp.zeta(s + 1) * mp.zeta(s - 2))
    dev.append(abs(lhs / rhs - 1))
lam = mp.mpf(sum(float(sig3[k]) / k * np.exp(-1.4 * k) for k in range(1, 200))) / 2
dev.append(abs(float(lam / I("0.7")) - 1))
ok = max(dev) < 1e-9
check("sum sigma_3(m) m^{-1-s} = zeta(s+1) zeta(s-2) (s = 5, 6, 7.5) and I(u) is that Lambert series, so its Mellin "
      "transform is 1/2 Gamma(s) 2^{-s} zeta(s+1) zeta(s-2)", ok, f"max rel. dev. {max(dev):.1e}")

# ---------------------------------------------------------------- P2
print("P2  the small-separation expansion stops after three terms")
r01 = abs(I("0.1") - three_terms("0.1"))
r03 = abs(I("0.3") - three_terms("0.3"))
ok = r01 < mp.mpf("1e-35") and r03 < mp.mpf("1e-20")
# the remainder is of order e^{-2 pi^2/u}: R(u) e^{2 pi^2/u} u^2 stays of order one over u in [0.5, 1.5]
scaled = [abs(I(u) - three_terms(u)) * mp.e ** (2 * mp.pi ** 2 / u) * u ** 2 for u in (mp.mpf("0.5"), 1, mp.mpf("1.5"))]
ok &= all(mp.mpf(1) < x < mp.mpf(30) for x in scaled)
# residues at s = -2, -3, ..., -8 vanish: zeta(s - 2) or zeta(s + 1) is a trivial zero there
ok &= all(abs(mp.zeta(s - 2) * mp.zeta(s + 1)) < mp.mpf("1e-30") for s in range(-2, -9, -1))
check("I(u) = pi^4/720u^3 - zeta(3)/8pi^2 + u/240 + O(e^{-2pi^2/u}); no further poles contribute", ok,
      f"|R(0.1)| = {mp.nstr(r01, 3)}, |R(0.3)| = {mp.nstr(r03, 3)}; R e^(2pi^2/u) u^2 = {[mp.nstr(x, 4) for x in scaled]}")

# ---------------------------------------------------------------- P3
print("P3  the three terms are cells 8.6, 26.7 and 8.3/27.3")
lead = mp.gamma(3) * mp.mpf(2) ** -3 * mp.zeta(4) / 2
const = mp.zeta(-2, derivative=1) / 2
lin = mp.zeta(-3) / 2
ok = abs(lead - mp.pi ** 4 / 720) < mp.mpf("1e-35")
ok &= abs(const + mp.zeta(3) / (8 * mp.pi ** 2)) < mp.mpf("1e-35")
ok &= abs(lin - mp.mpf(1) / 240) < mp.mpf("1e-35")
dressed = [I(u) - u / 240 - (mp.pi ** 4 / (720 * u ** 3) - mp.zeta(3) / (8 * mp.pi ** 2)) for u in (mp.mpf("0.2"), mp.mpf("0.3"))]
ok &= all(abs(x) < mp.mpf("1e-20") for x in dressed)
check("pi^4/720 = 1/2 Gamma(3) 2^-3 zeta(4); constant = 1/2 zeta'(-2) = -zeta(3)/8pi^2; slope = 1/2 zeta(-3) = 1/240", ok,
      f"constant = {mp.nstr(const, 15)}")

# ---------------------------------------------------------------- P4
print("P4  scope: the shape band alone does not stop")
def band_np(u, nmax=2_000_000):
    n = np.arange(3, nmax, dtype=float)
    return float(-0.5 * np.sum(n ** 2 * np.log1p(-np.exp(-2 * n * u))))


missing = lambda u: 0.5 * np.log1p(-np.exp(-2 * u)) + 2 * np.log1p(-np.exp(-4 * u))
d = [band_np(u) - float(three_terms(u)) for u in (0.02, 0.002)]
# the n = 1, 2 modes are missing: the gap is exactly 1/2 ln(1 - e^{-2u}) + 2 ln(1 - e^{-4u}) (R is ~e^{-2pi^2/u}),
# which goes like +(5/2) ln u: it falls without bound as u -> 0
ok = all(abs(di - missing(u)) < 1e-6 for di, u in zip(d, (0.02, 0.002)))
step = d[1] - d[0]
ok &= step < -5.5
check("on n >= 3 the gap is exactly the missing modes' 1/2 ln(1 - e^{-2u}) + 2 ln(1 - e^{-4u}), ~ (5/2) ln u", ok, f"gap {d[0]:.6f}, {d[1]:.6f}; per decade {step:.4f}")

# ---------------------------------------------------------------- P5
print("P5  the near-far duality (GPT's review, 25 October)")


def Ip(u):
    """I'(u) = -sum n^3/(e^{2nu} - 1)."""
    u = mp.mpf(u)
    N = int(mp.ceil(75 / u)) + 10
    return -sum(mp.mpf(n) ** 3 / mp.expm1(2 * n * u) for n in range(1, N))


ok = True
devs = []
for u in (mp.mpf("0.7"), mp.mpf("1.3"), mp.mpf("2.1")):
    lhs = Ip(u) - mp.mpf(1) / 240
    rhs = (mp.pi / u) ** 4 * (Ip(mp.pi ** 2 / u) - mp.mpf(1) / 240)
    devs.append(abs(lhs / rhs - 1))
    # E_4 itself: 1 + 240 sum sigma_3(m) q^m with q = e^{-2u}
    E4 = 1 + 240 * sum(mp.mpf(sum(d ** 3 for d in range(1, m + 1) if m % d == 0)) * mp.e ** (-2 * m * u) for m in range(1, 400))
    devs.append(abs(Ip(u) - (1 - E4) / 240))
    Rint = mp.quad(lambda s: (mp.pi / s) ** 4 * Ip(mp.pi ** 2 / s), [0, u])
    devs.append(abs((I(u) - three_terms(u)) - Rint))
ok = max(devs) < mp.mpf("1e-30")
check("I'(u) = (1 - E_4)/240; I'(u) - 1/240 = (pi/u)^4 [I'(pi^2/u) - 1/240]; R(u) = int_0^u (pi/t)^4 I'(pi^2/t) dt", ok,
      f"max dev {mp.nstr(max(devs), 3)}")

# ---------------------------------------------------------------- P6
print("P6  the remainder's prefactor")
ratios = []
for u in (mp.mpf("0.4"), mp.mpf("0.7"), mp.mpf("1.0")):
    lead = -(mp.pi ** 2 / (2 * u ** 2) + 1 / (2 * u) + 1 / (4 * mp.pi ** 2)) * mp.e ** (-2 * mp.pi ** 2 / u)
    ratios.append((I(u) - three_terms(u)) / lead)
ok = all(abs(r - 1) < 10 * mp.e ** (-2 * mp.pi ** 2 / u) for r, u in zip(ratios, (mp.mpf("0.4"), mp.mpf("0.7"), mp.mpf("1.0"))))
check("R(u) / [-(pi^2/2u^2 + 1/2u + 1/4pi^2) e^{-2pi^2/u}] = 1 + O(e^{-2pi^2/u})", ok,
      f"ratios - 1: {[mp.nstr(r - 1, 3) for r in ratios]}")

# ---------------------------------------------------------------- P7
print("P7  every order of the remainder")


def sigma3(m):
    return sum(d ** 3 for d in range(1, m + 1) if m % d == 0)


SIG3 = [0] + [sigma3(m) for m in range(1, 80)]


def R_series(u, M=79):
    u = mp.mpf(u)
    return -sum(SIG3[m] * (mp.pi ** 2 / (2 * m * u ** 2) + 1 / (2 * mp.mpf(m) ** 2 * u) + 1 / (4 * mp.mpf(m) ** 3 * mp.pi ** 2))
                * mp.e ** (-2 * m * mp.pi ** 2 / u) for m in range(1, M + 1))


devs = [abs((I(u) - three_terms(u)) - R_series(u)) for u in (mp.mpf("0.7"), mp.mpf("1.3"), mp.mpf("2.1"))]
check("R(u) = -sum sigma_3(m) (pi^2/2mu^2 + 1/2m^2u + 1/4m^3pi^2) e^{-2m pi^2/u}", max(devs) < mp.mpf("1e-30"),
      f"max dev {mp.nstr(max(devs), 3)}")

# ---------------------------------------------------------------- P8
print("P8  Ramanujan's formula for zeta(3)")
import sympy as sp


def S(a):
    a = mp.mpf(a)
    N = int(mp.ceil(75 / a)) + 10
    return sum(mp.mpf(k) ** -3 / mp.expm1(2 * k * a) for k in range(1, N))


devs = []
for a in (mp.mpf("0.7"), mp.mpf("1.3"), mp.pi):
    b = mp.pi ** 2 / a
    devs.append(abs((mp.zeta(3) / 2 + S(a)) / a + (mp.zeta(3) / 2 + S(b)) / b - (a ** 2 / 180 + mp.pi ** 2 / 36 + b ** 2 / 180)))
devs.append(abs(mp.zeta(3) - (7 * mp.pi ** 3 / 180 - 2 * S(mp.pi))))
ok = max(devs) < mp.mpf("1e-30")
# the polynomial part of S(a), from the formula solved for S(a), differentiated twice and divided by 8
a_, z3 = sp.symbols("a zeta3", positive=True)
poly = a_ ** 3 / 180 + sp.pi ** 2 * a_ / 36 + sp.pi ** 4 / (180 * a_) - a_ ** 2 * z3 / (2 * sp.pi ** 2) - z3 / 2
ok &= sp.simplify(sp.diff(poly, a_, 2) / 8 - (sp.pi ** 4 / (720 * a_ ** 3) - z3 / (8 * sp.pi ** 2) + a_ / 240)) == 0
# and the remainder is the far side's part, differentiated: R(u) = -(1/8) d^2/du^2 [(u^2/pi^2) S(pi^2/u)]
with mp.workdps(60):
    for u in (mp.mpf("0.7"), mp.mpf("1.3")):
        f2 = mp.diff(lambda x: x ** 2 / mp.pi ** 2 * S(mp.pi ** 2 / x), u, 2)
        devs.append(abs((I(u) - three_terms(u)) + f2 / 8))
ok &= max(devs) < mp.mpf("1e-30")
check("Ramanujan's zeta(3) formula holds; twice differentiated it is P2's three terms, with R = -(1/8)[(u^2/pi^2) S(pi^2/u)]''",
      ok, f"max dev {mp.nstr(max(devs), 3)}; zeta(3) = 7pi^3/180 - 2S(pi) to {mp.nstr(devs[3], 3)}")

# ---------------------------------------------------------------- P9
print("P9  the heat trace's remainder (cell 26.6) carries a prefactor too")
devs, ratios = [], []
mp.mp.dps = 90  # re-posed after the first run (see the docstring)
for t in (mp.mpf("0.3"), mp.mpf("1"), mp.mpf("2.5")):
    N = int(mp.ceil(mp.sqrt(230 / t))) + 10
    trace = sum(mp.mpf(n) ** 2 * mp.e ** (-n ** 2 * t) for n in range(1, N))
    weyl = mp.sqrt(mp.pi) / 4 * t ** mp.mpf(-1.5)
    K = int(mp.ceil(mp.sqrt(230 * t))) // 3 + 10
    jac = weyl * (1 + 2 * sum((1 - 2 * mp.pi ** 2 * k ** 2 / t) * mp.e ** (-mp.pi ** 2 * k ** 2 / t) for k in range(1, K)))
    devs.append(abs(trace - jac))
    lead = -mp.pi ** mp.mpf(2.5) * t ** mp.mpf(-2.5) * mp.e ** (-mp.pi ** 2 / t) * (1 - t / (2 * mp.pi ** 2))
    ratios.append(((trace - weyl) / lead - 1, mp.e ** (-3 * mp.pi ** 2 / t)))
ok = max(devs) < mp.mpf("1e-70") and all(abs(r) < 10 * b for r, b in ratios)
mp.mp.dps = 40
check("sum n^2 e^{-n^2 t} = (sqrt pi/4) t^{-3/2}[1 + 2 sum (1 - 2pi^2k^2/t) e^{-pi^2k^2/t}]; remainder "
      "-pi^{5/2} t^{-5/2} e^{-pi^2/t}(1 - t/2pi^2)(1 + O(e^{-3pi^2/t}))", ok,
      f"max dev {mp.nstr(max(devs), 3)}; ratios - 1: {[mp.nstr(r, 3) for r, b in ratios]}")

print()
print(f"test_323: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
