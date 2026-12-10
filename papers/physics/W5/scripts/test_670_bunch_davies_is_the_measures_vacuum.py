#!/usr/bin/env python3
"""test_670 -- Bunch-Davies is the measure's vacuum, and the only one.

With de Sitter's weight the reconstruction's state is the Euclidean vacuum of the round S^4 of radius l
(Proposition 4a.2g). The measure is Gaussian with covariance (-Lap + M^2)^(-1), M^2 l^2 = m^2 l^2 + 12 xi > 0.
On the compact S^4 that operator has no zero mode (eigenvalues n(n+3)/l^2 + M^2 > 0), so its inverse is unique.
This script shows the inverse is the Bunch-Davies two-point function and excludes every other de Sitter
invariant state (the alpha-vacua of Mottola and Allen, 1985).

Z = X.Y / l^2 is the embedding inner product of two points of S^4 (Z = 1 coincident, Z = -1 antipodal).
h+- = 3/2 +- sqrt(9/4 - M^2 l^2). Bunch-Davies:
    G_E(Z) = Gamma(h+) Gamma(h-) / (16 pi^2 l^2) * 2F1(h+, h-; 2; (1+Z)/2).

Pre-registered checks:
  P1 [numeric, 1e-20] G_E solves (1-Z^2) G'' - 4 Z G' - M^2 l^2 G = 0 off the diagonal, for masses in the
     complementary series (M^2 l^2 < 9/4), at the conformal point (2) and in the principal series (> 9/4).
  P2 [numeric, 1e-6] at short distance G_E -> 1/(4 pi^2 s^2), s the geodesic distance: unit Hadamard strength.
  P3 [numeric] G_E is finite at the antipode Z = -1 for every mass checked.
  P4 [numeric, 1e-7] G_E is the spectral inverse: G_E(M1) - G_E(M2) equals the mode sum (absolutely convergent off the antipode, alternating at it)
     sum_n d_n C_n(Z)/C_n(1) [1/(lam_n + M1^2) - 1/(lam_n + M2^2)] / Vol(S^4), lam_n = n(n+3)/l^2,
     d_n = (n+1)(n+2)(2n+3)/6, C_n the Gegenbauer polynomial C_n^(3/2), at Z = 0.3, -0.6 and -1.
  P5 [exact] uniqueness: near Z = -1 the equation's exponents are 0 and -1, so the solutions regular at the
     antipode form a line, and the unit strength at Z = 1 fixes the point on it: G_E. The second solution
     G_E(-Z) diverges at the antipode like 1/(8 pi^2 l^2 (1+Z)).
  P6 [numeric+control] the alpha-vacuum's Euclidean function cosh^2(a) G_E(Z) + sinh^2(a) G_E(-Z) solves the
     same equation off the diagonal but diverges at the antipode for every a != 0: it is the response to a second
     source at the antipode, not the inverse of -Lap + M^2, so no measure on S^4 has it as covariance.
  P7 [exact] the conformal point M^2 l^2 = 2 gives G_E = 1/(8 pi^2 l^2 (1-Z)), the conformal vacuum
     (test_222 P4).
Exit 0 only if every check passes.

Re-posed after the first run (7 December 2026), claims unchanged: P4 failed at 4e-4 with a 1e-8 tolerance, because at
the antipode the mode sum alternates like (-1)^n/n and 4000 terms leave a 1/N tail; the last two partial sums are now
averaged and the tolerance is 1e-7 (it reaches 5e-8). P5 failed at 4e-5 with eps = 1e-6, the next order being
O(eps ln eps); eps is now 1e-14 and the tolerance 1e-10.
"""
import sys
import mpmath as mp

mp.mp.dps = 40
FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


L = mp.mpf(1)                     # radius of S^4; every quantity below is in units of l
VOL = 8 * mp.pi**2 * L**4 / 3     # Vol(S^4)


def hpm(M2):
    r = mp.sqrt(mp.mpf(9) / 4 - M2 * L**2)
    return mp.mpf(3) / 2 + r, mp.mpf(3) / 2 - r


def GE(Z, M2):
    hp, hm = hpm(M2)
    val = mp.gamma(hp) * mp.gamma(hm) / (16 * mp.pi**2 * L**2) * mp.hyp2f1(hp, hm, 2, (1 + Z) / 2)
    return mp.re(val) if abs(mp.im(val)) < mp.mpf(10)**-25 else val


MASSES = [mp.mpf("0.1"), mp.mpf("1.3"), mp.mpf(2), mp.mpf("4.7"), mp.mpf(12)]

# P1: the equation off the diagonal
worst = mp.mpf(0)
for M2 in MASSES:
    for Z in [mp.mpf("-0.9"), mp.mpf("-0.3"), mp.mpf("0.2"), mp.mpf("0.8")]:
        f = lambda z: GE(z, M2)
        res = (1 - Z**2) * mp.diff(f, Z, 2) - 4 * Z * mp.diff(f, Z) - M2 * L**2 * f(Z)
        worst = max(worst, abs(res) / max(abs(f(Z)), 1))
check("P1 G_E solves the S^4 equation off the diagonal (5 masses, 4 points each)", worst < mp.mpf(10)**-20,
      f"max residual {mp.nstr(worst, 3)}")

# P2: unit Hadamard strength
worst = mp.mpf(0)
for M2 in MASSES:
    s = mp.mpf(10)**-5
    Z = mp.cos(s / L)
    ratio = GE(Z, M2) * 4 * mp.pi**2 * s**2
    worst = max(worst, abs(ratio - 1))
check("P2 G_E -> 1/(4 pi^2 s^2) at short distance", worst < mp.mpf(10)**-6, f"max |ratio - 1| {mp.nstr(worst, 3)}")

# P3: finite at the antipode
vals = [GE(mp.mpf(-1), M2) for M2 in MASSES]
check("P3 G_E finite at the antipode Z = -1", all(mp.isfinite(v) for v in vals),
      ", ".join(mp.nstr(v, 6) for v in vals))

# P4: the spectral inverse, through the absolutely convergent difference of two masses
def modesum_diff(Z, M1, M2, N=4000):
    # at Z = -1 the terms alternate like (-1)^n / n, so the last two partial sums are averaged (error ~ 1/N^2)
    tot = mp.mpf(0)
    prev = mp.mpf(0)
    for n in range(N):
        prev = tot
        lam = mp.mpf(n * (n + 3)) / L**2
        dn = mp.mpf((n + 1) * (n + 2) * (2 * n + 3)) / 6
        Cn1 = mp.mpf((n + 1) * (n + 2)) / 2
        Cn = mp.gegenbauer(n, mp.mpf(3) / 2, Z)
        tot += dn * Cn / Cn1 * (1 / (lam + M1) - 1 / (lam + M2))
    return (tot + prev) / 2 / VOL


mp.mp.dps = 25
worst = mp.mpf(0)
for Z in [mp.mpf("0.3"), mp.mpf("-0.6"), mp.mpf(-1)]:
    lhs = GE(Z, mp.mpf("1.3")) - GE(Z, mp.mpf("4.7"))
    rhs = modesum_diff(Z, mp.mpf("1.3"), mp.mpf("4.7"))
    worst = max(worst, abs(lhs - rhs) / abs(lhs))
check("P4 G_E(M1) - G_E(M2) equals the spectral sum of (-Lap + M^2)^-1", worst < mp.mpf(10)**-7,
      f"max rel. diff {mp.nstr(worst, 3)} (4000 modes)")
mp.mp.dps = 40

# P5: exponents at the antipode and the second solution's divergence
# indicial equation of the hypergeometric equation at x = (1+Z)/2 = 0 with c = 2: rho (rho - 1 + c) = 0
rho = mp.findroot(lambda r: r * (r + 1), -0.9), mp.findroot(lambda r: r * (r + 1), 0.1)
second = []
for M2 in MASSES:
    eps = mp.mpf(10)**-14
    second.append(GE(-(-1 + eps), M2) * 8 * mp.pi**2 * L**2 * eps)   # G_E(-Z) at Z = -1 + eps, times (1+Z)
check("P5 exponents at the antipode are 0 and -1; G_E(-Z) ~ 1/(8 pi^2 l^2 (1+Z)) there",
      abs(rho[0] + 1) < 1e-30 and abs(rho[1]) < 1e-30 and all(abs(v - 1) < 1e-10 for v in second),
      "residues " + ", ".join(mp.nstr(v, 8) for v in second))

# P6: alpha-vacua diverge at the antipode
alphas = [mp.mpf("0.05"), mp.mpf("0.5"), mp.mpf(2)]
ok6 = True
worst = mp.mpf(0)
for M2 in MASSES[:4]:
    for a in alphas:
        Ga = lambda z: mp.cosh(a)**2 * GE(z, M2) + mp.sinh(a)**2 * GE(-z, M2)
        Z = mp.mpf("0.37")
        res = (1 - Z**2) * mp.diff(Ga, Z, 2) - 4 * Z * mp.diff(Ga, Z) - M2 * L**2 * Ga(Z)
        worst = max(worst, abs(res) / abs(Ga(Z)))
        eps = mp.mpf(10)**-8
        ok6 &= abs(Ga(-1 + eps)) * eps * 8 * mp.pi**2 * L**2 > mp.sinh(a)**2 * (1 - 1e-4)
ctrl = abs(GE(mp.mpf(-1) + mp.mpf(10)**-8, MASSES[0]) * mp.mpf(10)**-8) < 1e-6
check("P6 alpha-vacua solve the equation off the diagonal but diverge at the antipode (a != 0); BD does not",
      ok6 and worst < mp.mpf(10)**-20 and ctrl, f"max residual {mp.nstr(worst, 3)}")

# P7: the conformal vacuum
worst = max(abs(GE(Z, mp.mpf(2)) * 8 * mp.pi**2 * L**2 * (1 - Z) - 1)
            for Z in [mp.mpf("-1"), mp.mpf("-0.4"), mp.mpf("0.5"), mp.mpf("0.99")])
check("P7 M^2 l^2 = 2 (m = 0, xi = 1/6): G_E = 1/(8 pi^2 l^2 (1 - Z)), the conformal vacuum", worst < 1e-30,
      f"max dev {mp.nstr(worst, 3)}")

print("ALL PASS" if not FAIL else f"FAILED: {FAIL}")
sys.exit(1 if FAIL else 0)
