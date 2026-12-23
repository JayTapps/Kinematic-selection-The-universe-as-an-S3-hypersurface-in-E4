#!/usr/bin/env python3
"""
test_691 -- THE EXACT RULE FOR zeta_TT(0) ON S^3: 10 + (8 c_1 - 2 c_3)/p

For M4 Theorem 3.1(2), after aiXiv's check of 22 December 2026. Theorem 3.1(1) gives zeta_TT(0) = 10 for every
multiplier whose relative expansion has only even inverse powers; Theorem 3.1(2) gave two odd-power families. The
check pointed out the general rule, which this test confirms: write

    lambda_n = c n^p exp(L(n)),   L(n) = ln(lambda_n / (c n^p)) = sum_j c_j n^-j,

    zeta_TT(s) = sum_{n>=3} 2(n^2 - 4) lambda_n^{-s} = c^{-s} sum_k e_k(s) 2[zeta_H(ps + k - 2, 3) - 4 zeta_H(ps + k, 3)]
                 + (remainder, holomorphic at s = 0 and vanishing there),

where exp(-s L) = sum_k e_k(s) n^-k with e_0 = 1 and e_k(s) = -s c_k + O(s^2). Hurwitz zeta has one simple pole, at
argument 1, so only k = 3 (first bracket) and k = 1 (second) survive at s = 0, each through its O(s) part:
zeta_TT(0) = 10 - 2 c_3/p + 8 c_1/p. Odd powers n^-5, n^-7, ... alone leave 10, and so does any multiplier with
4 c_1 = c_3. Theorem 3.1(2)'s families are the cases c_1 = a, c_3 = a^3/3 (lambda = n^3 + a n^2) and c_3 = a
(lambda = n^3 + a).

PRE-REGISTERED:
  P1 The continuation agrees with the direct sum at s = 2 for every multiplier below (to 1e-25).
  P2 Odd powers beyond n^-3 alone leave 10: lambda = n^3 (1 + n^-5) and lambda = n^3 + 2 n^-4 = n^3 (1 + 2 n^-7).
  P3 A multiplier with odd powers and 4 c_1 = c_3 gives 10: lambda = n^3 exp(1/(4n) + 1/n^3).
  P4 A mixed multiplier follows the rule: lambda = n^4 (1 + 1/(2n) + 1/(3n^3)), with c_1 = 1/2, c_3 = 1/3 + 1/24 = 3/8,
     gives 10 + (4 - 3/4)/4 = 173/16.
  P5 The rule reproduces Theorem 3.1(2)'s values: 112/9 (lambda = n^3 + n^2) and 26/3 (lambda = n^3 + 2).
CONTROL:
  C1 Dropping the k = 1 pole term in P4 changes the value (the n^-1 coefficient is what moves it): the result is not
     173/16.
"""
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 80
FAILURES = []
J = 10                      # order of the 1/n expansion kept in the Hurwitz part


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


x, s = sp.symbols("x s")


def coeffs(Lx):
    """e_k(s), k = 0..J, for exp(-s L(x)), x = 1/n, as mpmath callables."""
    ser = sp.series(sp.exp(-s * Lx), x, 0, J + 1).removeO()
    poly = sp.Poly(sp.expand(ser), x)
    out = []
    for k in range(J + 1):
        ck = poly.coeff_monomial(x**k)
        out.append(sp.lambdify(s, ck, "mpmath"))
    return out


def make(c, p, Lx):
    e = coeffs(Lx)
    Lf = sp.lambdify(x, Lx, "mpmath")
    lam = lambda n: c * mp.power(n, p) * mp.exp(Lf(mp.mpf(1) / n))

    def Z(sv, drop_k1=False):
        hz = lambda z: mp.zeta(z, 3)
        tot = mp.mpf(0)
        for k in range(J + 1):
            ek = mp.mpf(e[k](sv))
            if ek == 0:
                continue
            first = hz(p * sv + k - 2)
            second = 0 if (drop_k1 and k == 1) else hz(p * sv + k)
            tot += ek * 2 * (first - 4 * second)
        # remainder: exp(-s L) minus its expansion to order J, summed directly
        rem = mp.nsum(lambda n: 2 * (n * n - 4) * mp.power(n, -p * sv)
                      * (mp.exp(-sv * Lf(1 / n)) - sum(mp.mpf(e[k](sv)) * mp.power(n, -k) for k in range(J + 1))),
                      [3, mp.inf])
        return mp.power(c, -sv) * (tot + rem)

    direct = lambda sv: mp.nsum(lambda n: 2 * (n * n - 4) * lam(n) ** (-sv), [3, mp.inf])
    return Z, direct


R = sp.Rational
CASES = {
    "n^3 (1 + n^-5)":                (1, 3, sp.log(1 + x**5), 10),
    "n^3 + 2 n^-4":                  (1, 3, sp.log(1 + 2 * x**7), 10),
    "n^3 exp(1/(4n) + 1/n^3)":       (1, 3, x / 4 + x**3, 10),
    "n^4 (1 + 1/(2n) + 1/(3n^3))":   (1, 4, sp.log(1 + x / 2 + x**3 / 3), R(173, 16)),
    "n^3 + n^2":                     (1, 3, sp.log(1 + x), R(112, 9)),
    "n^3 + 2":                       (1, 3, sp.log(1 + 2 * x**3), R(26, 3)),
}

s0 = mp.mpf(10) ** -32
vals, ok1, worst = {}, True, mp.mpf(0)
built = {}
for nm, (c, p, Lx, target) in CASES.items():
    Z, direct = make(c, p, Lx)
    built[nm] = Z
    d = abs(Z(mp.mpf(2)) - direct(mp.mpf(2)))
    worst = max(worst, d)
    ok1 &= d < mp.mpf(10) ** -25
    vals[nm] = Z(s0)
    # the rule, from the expansion of L itself
    Lser = sp.Poly(sp.expand(sp.series(Lx, x, 0, 4).removeO()), x)
    c1, c3 = Lser.coeff_monomial(x), Lser.coeff_monomial(x**3)
    rule = 10 + (8 * c1 - 2 * c3) / p
    assert sp.nsimplify(rule) == target, (nm, rule, target)

print("P1  continuation against the direct sum at s = 2")
check("all six multipliers", ok1, f"worst difference {mp.nstr(worst, 3)}")

print("P2  odd powers beyond n^-3 alone leave 10")
check("n^3 (1 + n^-5) and n^3 + 2 n^-4 give 10",
      abs(vals["n^3 (1 + n^-5)"] - 10) < 1e-25 and abs(vals["n^3 + 2 n^-4"] - 10) < 1e-25,
      f"{mp.nstr(vals['n^3 (1 + n^-5)'], 20)}, {mp.nstr(vals['n^3 + 2 n^-4'], 20)}")

print("P3  odd powers with 4 c_1 = c_3 give 10")
check("n^3 exp(1/(4n) + 1/n^3) gives 10", abs(vals["n^3 exp(1/(4n) + 1/n^3)"] - 10) < 1e-25,
      mp.nstr(vals["n^3 exp(1/(4n) + 1/n^3)"], 20))

print("P4  a mixed multiplier follows 10 + (8 c_1 - 2 c_3)/p")
v4 = vals["n^4 (1 + 1/(2n) + 1/(3n^3))"]
check("n^4 (1 + 1/(2n) + 1/(3n^3)) gives 173/16", abs(v4 - mp.mpf(173) / 16) < 1e-25, mp.nstr(v4, 20))

print("P5  Theorem 3.1(2)'s families are cases of the rule")
check("112/9 and 26/3", abs(vals["n^3 + n^2"] - mp.mpf(112) / 9) < 1e-25 and abs(vals["n^3 + 2"] - mp.mpf(26) / 3) < 1e-25,
      f"{mp.nstr(vals['n^3 + n^2'], 20)}, {mp.nstr(vals['n^3 + 2'], 20)}")

print("C1  control: without the k = 1 pole term P4 misses")
vc = built["n^4 (1 + 1/(2n) + 1/(3n^3))"](s0, drop_k1=True)
check("value moves away from 173/16", abs(vc - mp.mpf(173) / 16) > mp.mpf("0.1"), mp.nstr(vc, 20))

print(f"test_691: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
