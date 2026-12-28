#!/usr/bin/env python3
"""test_743: M4 Theorem 4.2's determinants evaluated from the operators' own zeta functions, with no shifts, and the
comparison with Dowker (2015) asked for by Hexagon's note of 28 December 2026 on 2612.01111v3.

On TT(S^3), shell m >= 3 with multiplicity d(m) = 2(m^2 - 4): P_1 has eigenvalue m, P_3 has (m - 1) m (m + 1), and the
unscaled product P_1 P_3 has m^2 (m^2 - 1), which is Dowker's spin-2, d = 3 product (L^2)(L^2 - 1) on the same spectrum.
With Z(w) = sum_{m>=3} d(m) m^-w = 2 zeta(w - 2) - 8 zeta(w) + 6, the operators' zeta functions are
    zeta_{P_3}(s)    = sum_{k>=0} binom(s + k - 1, k) Z(3s + 2k),
    zeta_{P_1P_3}(s) = sum_{k>=0} binom(s + k - 1, k) Z(4s + 2k),
since (m^3 - m)^-s = m^-3s (1 - m^-2)^-s; no Z(3s + 2k) or Z(4s + 2k) has a pole at s = 0 for k >= 1.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  ln det P_1 = zeta(3)/2 pi^2 - 4 ln 2 pi, ln det P_3 = 3 zeta(3)/2 pi^2 - 4 ln 2 - 10 ln pi and
      ln det P_1 P_3 = 2 zeta(3)/pi^2 - 8 ln 2 - 14 ln pi from the zeta functions directly (to 1e-25): M4 Theorem 4.2,
      with no multiplicative anomaly.
  P2  factor by factor, L, L, L - 1 and L + 1, each missing low term j of a shifted factor weighted by its own
      multiplicity P(j) = d(j - a + 3): zeta'(0) = 8 zeta'(-2) - 28 zeta'(0) - 6 ln 2, which equals P1's direct value.
  C1  weighting every missing term of a factor by its first multiplicity, P(1) ln (a - 1)!, gives Dowker's example,
      -8 ln 6 - 12 ln 2 - 28 zeta'(0) + 8 zeta'(-2), which differs from the direct value by 8 ln 6 + 6 ln 2: the only
      difference between the two is that weighting.
"""
from mpmath import mp, zeta, diff, nsum, inf, log, pi, factorial, mpf

mp.dps = 40
ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


Z = lambda w: 2 * zeta(w - 2) - 8 * zeta(w) + 6
Zp0 = diff(Z, 0)
lnP1 = -Zp0
lnP3 = -(3 * Zp0 + Z(2) + nsum(lambda k: Z(2 * k) / k, [2, inf]))
lnP13 = -(4 * Zp0 + Z(2) + nsum(lambda k: Z(2 * k) / k, [2, inf]))
c1 = zeta(3) / (2 * pi ** 2) - 4 * log(2 * pi)
c3 = 3 * zeta(3) / (2 * pi ** 2) - 4 * log(2) - 10 * log(pi)
c13 = 2 * zeta(3) / pi ** 2 - 8 * log(2) - 14 * log(pi)
err = max(abs(lnP1 - c1), abs(lnP3 - c3), abs(lnP13 - c13), abs(lnP13 - lnP1 - lnP3))
check("P1 the determinants of P_1, P_3 and P_1 P_3 from their own zeta functions are M4's, with no anomaly", err < 1e-25,
      "ln det P_1 P_3 = %s; largest difference %.1e" % (mp.nstr(lnP13, 15), float(err)))

# factor by factor: x = m + c for the factor L + c (c = 0, 0, -1, +1); shifted variable runs from a = 3 + c
d = lambda m: 2 * (m * m - 4)
z0, z2 = diff(zeta, 0), diff(zeta, -2)
# zeta'(0) of one factor: sum over x >= a of d(x - c) x^-s; = full polynomial Hurwitz sum minus the missing x = 1..a-1
def factor_prime(c, weight):
    # d(x - c) = 2((x - c)^2 - 4) = 2x^2 - 4cx + 2(c^2 - 4); the full sums give 2 zeta'(-2) - 4c zeta'(-1) + 2(c^2 - 4) zeta'(0)
    full = 2 * z2 - 4 * c * diff(zeta, -1) + 2 * (c * c - 4) * z0
    a = 3 + c
    missing = weight(c, a)
    return full + missing   # subtracting sum_{x<a} d(x - c) x^-s adds + sum d(x - c) ln x to the derivative


exact_w = lambda c, a: sum(d(x - c) * log(x) for x in range(1, a))
first_w = lambda c, a: d(1 - c) * log(factorial(a - 1))
tot_exact = sum(factor_prime(c, exact_w) for c in (0, 0, -1, 1))
tot_first = sum(factor_prime(c, first_w) for c in (0, 0, -1, 1))
target = 8 * z2 - 28 * z0 - 6 * log(2)
check("P2 factor by factor, each missing term weighted by its own multiplicity, the log term is -6 ln 2 and the total is P1's",
      abs(tot_exact - target) < 1e-30 and abs(-tot_exact - lnP13) < 1e-25, "zeta'(0) = %s" % mp.nstr(tot_exact, 15))

dowker = -8 * log(6) - 12 * log(2) - 28 * z0 + 8 * z2
check("C1 weighting each factor's missing terms by its first multiplicity gives Dowker's example, 8 ln 6 + 6 ln 2 from the direct value",
      abs(tot_first - dowker) < 1e-30 and abs((tot_exact - tot_first) - (8 * log(6) + 6 * log(2))) < 1e-30,
      "first-multiplicity value %s; direct %s" % (mp.nstr(tot_first, 12), mp.nstr(tot_exact, 12)))

print("%d/%d" % (sum(ok), len(ok)))
raise SystemExit(0 if all(ok) else 1)
