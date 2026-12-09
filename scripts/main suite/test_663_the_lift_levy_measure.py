"""test_663 -- the lift's second variation: pairs plus ignitions minus the continuum; the trivial zeros are the
curvature shift.

Derivation §54.10; ledger row 170. From Fable's x24 V1-V4, x23 H1-H2 and x22 A1 (rh/fable_nov26, 15 November),
rewritten. None of it uses the location of the zeros.

Setting (§54.6-§54.7): xi is a sum over leaves weighted by a^s, ln xi is that tilt family's free energy, and s is the
field conjugate to the lift. So the measure's second variation under a lift is (ln xi)'', the variance of the
advance. Write xi(s) = (s - 1) pi^(-s/2) Gamma(s/2 + 1) zeta(s) and, on v > 0,
        mu(dv) = dv/(e^(2v) - 1) + sum_n Lambda(n) delta(v - ln n)        (pairs + ignitions).

Claims registered before the run:
 P1. (ln xi)''(s) = -1/(s - 1)^2 + int_0^oo v e^(-sv) mu(dv)
                  = -1/(s - 1)^2 + sum_{m>=1} 1/(2m + s)^2 + sum_n Lambda(n) ln n n^(-s),
     at s = 5.5 and 20.5, to 1e-12 against direct differentiation.
 P2. The first variation with the pair kernel integrated numerically (no series for psi):
     [(1/2) psi(s/2 + 1) + zeta'/zeta(s)] at s = 3 minus at s = 6
        = - int (e^(-3v) - e^(-6v)) dv/(e^(2v) - 1) - sum_n Lambda(n)(n^(-3) - n^(-6)).
     So mu(dv)/v is the lift's Levy measure for Re s > 1: positive, pairs plus ignitions.
 P3. The pair kernel is §86's two-leaf formula at level one: 1/(e^(2v) - 1) = -I_1'(v), I_1(v) = -(1/2) ln(1 - e^(-2v)),
     the Bose energy of the uniform mode (the lift) at inverse temperature 2v. (v = 0.7, to 1e-20.)
 P4. Integrated, the pair term is Proposition 44.3's offset and the trivial zeros' term:
        -I_1(ln x) = (1/2) ln(1 - x^(-2)) = ln sqrt(x^2 - 1) - ln x = -sum_{k>=1} x^(-2k)/(2k),
     at x = 3.7, 2, 5 to 1e-20; at x = n the middle form is the slope's step minus the conformal step.
 P5. The explicit formula for the prime count, psi(x) = x - sum_rho x^rho/rho - ln 2 pi - (1/2) ln(1 - x^(-2)): its
     last term is minus P4's function, i.e. the trivial zeros rho = -2k contribute sum_k x^(-2k)/(2k) to
     -sum_rho x^rho/rho. Checked termwise: -x^(-2k)/(-2k) summed over k equals -(1/2) ln(1 - x^(-2)) at x = 3.7.
 P6. Gauss's formula: with K(v) = e^(-v/2)/(1 - e^(-2v)), for an even Gaussian profile g with transform h,
        -(1/2 pi) int h(r) Re psi(1/4 + i r/2) dr = 2 int_0^oo [g(v) K(v) - g(0) e^(-2v)/(2v)] dv,
     at separations 0 and 0.375, to 1e-25; and K(v) = e^(-v/2) sum_l e^(-2lv): the half-density times the trace of the
     squared angular transfer e^(-u(B-1)) (row 22), equal to the transfer's trace over the modes even under the half
     turn (v = 0.7, to 1e-25).
 P7. Abel-Plana, the quarter turn of "discrete sum minus continuum":
        sum_{n>=0} f(n) - int_0^oo f - f(0)/2 = i int_0^oo [f(it) - f(-it)]/(e^(2 pi t) - 1) dt,
     for f = e^(-x) (to 1e-25) and f = (x + 1)^(-s), s = 1.5 + 2i (to 1e-20).

Exits 0 if every check passes, 1 otherwise.
"""
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 30
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


NP = 200000
sieve = np.ones(NP + 1, dtype=bool)
sieve[:2] = False
for p in range(2, int(NP**0.5) + 1):
    if sieve[p]:
        sieve[p*p::p] = False
lam = []
for p in np.nonzero(sieve)[0]:
    p = int(p)
    pk = p
    while pk <= NP:
        lam.append((pk, mp.log(p)))
        pk *= p


def xi(z):
    return z*(z - 1)/2*mp.power(mp.pi, -z/2)*mp.gamma(z/2)*mp.zeta(z)


# P1
okP1 = True
for s in (mp.mpf('5.5'), mp.mpf('20.5')):
    direct = mp.diff(lambda z: mp.log(xi(z)), s, 2)
    pairs = mp.polygamma(1, s/2 + 1)/4
    comb = sum(L*mp.log(n)*mp.power(n, -s) for n, L in lam)
    total = -1/(s - 1)**2 + pairs + comb
    print(f"      s = {mp.nstr(s, 4)}: (ln xi)'' = {mp.nstr(direct, 14)};  continuum {mp.nstr(-1/(s-1)**2, 8)}"
          f" + pairs {mp.nstr(pairs, 8)} + ignitions {mp.nstr(comb, 8)}", flush=True)
    okP1 &= abs(direct - total) < mp.mpf(10)**-12
gate("P1 (ln xi)'' = transform of v x (pairs + ignitions), minus the continuum", okP1)

# P2
F1 = lambda s: mp.digamma(s/2 + 1)/2 + mp.diff(lambda z: mp.log(mp.zeta(z)), s)
lhs = F1(mp.mpf(3)) - F1(mp.mpf(6))
integ = mp.quad(lambda v: (mp.exp(-3*v) - mp.exp(-6*v))/mp.expm1(2*v), [0, 0.5, 1, 2, 4, 8, 20, 40])
combd = sum(L*(mp.power(n, -3) - mp.power(n, -6)) for n, L in lam)
tail = mp.mpf(NP)**-2/2
gate("P2 the first variation: mu(dv)/v is the lift's Levy measure, pairs plus ignitions", abs(lhs + integ + combd) < 3*tail)

# P3
v0 = mp.mpf('0.7')
I1 = lambda v: -mp.log(1 - mp.exp(-2*v))/2
gate("P3 the pair kernel is the two-leaf formula at level one: -I_1'(v) = 1/(e^(2v) - 1)",
     abs(-mp.diff(I1, v0) - 1/mp.expm1(2*v0)) < mp.mpf(10)**-20)

# P4
okP4 = True
for x in (mp.mpf('3.7'), mp.mpf(2), mp.mpf(5)):
    a1 = -I1(mp.log(x))
    b1 = mp.log(1 - x**-2)/2
    c1 = mp.log(mp.sqrt(x*x - 1)) - mp.log(x)
    d1 = -mp.nsum(lambda k: x**(-2*k)/(2*k), [1, mp.inf])
    okP4 &= max(abs(a1 - b1), abs(b1 - c1), abs(c1 - d1)) < mp.mpf(10)**-20
gate("P4 -I_1(ln x) = (1/2) ln(1 - x^-2) = slope step minus conformal step = -sum x^(-2k)/2k", okP4)

# P5
x = mp.mpf('3.7')
triv = -mp.nsum(lambda k: x**(-2*k)/(-2*k), [1, mp.inf])        # -sum over rho = -2k of x^rho/rho
gate("P5 the trivial zeros' part of -sum x^rho/rho is -(1/2) ln(1 - x^-2), minus P4's function",
     abs(triv - (-mp.log(1 - x**-2)/2)) < mp.mpf(10)**-20 and abs(triv + (-I1(mp.log(x)))) < mp.mpf(10)**-20)

# P6
mp.mp.dps = 40
sig = mp.mpf('0.15')
K = lambda v: mp.exp(-v/2)/(-mp.expm1(-2*v))
okH = True
for d in (mp.mpf(0), mp.mpf('0.375')):
    g = lambda u: sig*mp.sqrt(mp.pi)/2*(mp.exp(-(u - d)**2/(4*sig**2)) + mp.exp(-(u + d)**2/(4*sig**2)))
    lhs6 = -sig**2*2*mp.quad(lambda r: mp.exp(-sig**2*r*r)*mp.cos(r*d)*mp.re(mp.digamma(mp.mpf(1)/4 + 1j*r/2)),
                             mp.linspace(0, 60, 61))
    rhs6 = 2*mp.quad(lambda v: g(v)*K(v) - g(0)*mp.exp(-2*v)/(2*v), [0, 0.1, 0.3, 0.6, 1, 2, 4, 8, 20, 60])
    okH &= abs(lhs6 - rhs6) < mp.mpf(10)**-25
sq = mp.exp(-v0/2)*sum(mp.exp(-l*v0)**2 for l in range(400))
ev = mp.exp(-v0/2)*sum((1 + (-1)**l)*mp.exp(-l*v0)/2 for l in range(400))
gate("P6 the Gamma part's kernel K(v): half-density x trace of the squared transfer = trace over half-turn-even modes",
     okH and abs(sq - K(v0)) < mp.mpf(10)**-25 and abs(ev - K(v0)) < mp.mpf(10)**-25)

# P7
mp.mp.dps = 30
lhs1 = 1/(1 - mp.exp(-1)) - 1 - mp.mpf(1)/2
rhs1 = 2*mp.quad(lambda t: mp.sin(t)/mp.expm1(2*mp.pi*t), mp.linspace(0, 30, 31))
s = mp.mpf('1.5') + 2j
lhs2 = mp.zeta(s) - 1/(s - 1) - mp.mpf(1)/2
rhs2 = 1j*mp.quad(lambda t: ((1 + 1j*t)**(-s) - (1 - 1j*t)**(-s))/mp.expm1(2*mp.pi*t), mp.linspace(0, 30, 61))
gate("P7 discrete sum minus continuum = Planck-weighted difference on the two quarter-turned axes (Abel-Plana)",
     abs(lhs1 - rhs1) < mp.mpf(10)**-25 and abs(lhs2 - rhs2) < mp.mpf(10)**-20)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
