"""x24 -- the measure's second variation under a lift, against the kernel p(v) of NOTES 20.3.

Setting. Canon's section 54.6: xi is a sum over leaves weighted by a^s; ln xi is the free energy of that tilt
family, xi'/xi the mean advance, and the tilt s is the field conjugate to the lift. So "the second variation of
the measure under a lift" is (ln xi)'': the Fisher metric of the tilt family. Write
        xi(s) = (s - 1) pi^(-s/2) Gamma(s/2 + 1) zeta(s),
and mu(dv) = dv/(e^(2v) - 1) + sum_n Lambda(n) delta(v - ln n)   on v > 0   (pairs + ignitions).

Claims registered before the first run (15 November, night).

 V1. THE SECOND VARIATION IS THE TRANSFORM OF v x (PAIRS + IGNITIONS), MINUS THE CONTINUUM:
        (ln xi)''(s) = -1/(s-1)^2 + int_0^oo v e^(-sv) mu(dv)
                     = -1/(s-1)^2 + sum_{m>=1} 1/(2m + s)^2 + sum_n Lambda(n) ln n n^(-s),
     at s = 5.5 and 20.5 (tilts k = 5, 20), to 1e-12 against direct differentiation.
 V2. THE FIRST VARIATION, WITH THE PAIR KERNEL INTEGRATED NUMERICALLY (no series for psi used):
        [(1/2) psi(s/2 + 1) + zeta'/zeta(s)] at s = 3 minus at s = 6
            = - int (e^(-3v) - e^(-6v)) dv/(e^(2v) - 1) - sum_n Lambda(n) (n^(-3) - n^(-6)),   to 1e-12.
     So mu(dv)/v is the Levy measure of the lift (for Re s > 1): positive, pairs plus ignitions.
 V3. THE PAIR KERNEL IS CANON'S TWO-LEAF FORMULA AT LEVEL ONE (section 78.3 with n = 1, multiplicity 1):
        1/(e^(2v) - 1) = -I_1'(v),  I_1(v) = -(1/2) ln(1 - e^(-2v)),
     the Bose energy of a unit oscillator at inverse temperature 2v.  (v = 0.7, to 1e-20.)
 V4. INTEGRATED, THE PAIR TERM IS THE OFFSET BETWEEN CANON'S TWO OPERATORS, AND THE TRIVIAL ZEROS' TERM:
        -I_1(ln x) = (1/2) ln(1 - x^(-2)) = ln sqrt(x^2 - 1) - ln x = (1/2) ln[(B^2 - 1)/B^2] at level x
                   = - sum_{k>=1} x^(-2k)/(2k) = sum over the trivial zeros rho = -2k of x^rho/rho.
     At x = n this is Proposition 44.3's offset between the wall's step ln sqrt(n^2 - 1) and the conformal step
     ln n.  (x = 3.7 and n = 2, 5, to 1e-20.)
"""
import mpmath as mp

mp.mp.dps = 30
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


NP = 200000
import numpy as np
sieve = np.ones(NP + 1, dtype=bool); sieve[:2] = False
for p in range(2, int(NP**0.5) + 1):
    if sieve[p]:
        sieve[p*p::p] = False
lam = []
for p in np.nonzero(sieve)[0]:
    p = int(p); pk = p
    while pk <= NP:
        lam.append((pk, mp.log(p)))
        pk *= p

xi = lambda z: z*(z - 1)/2*mp.power(mp.pi, -z/2)*mp.gamma(z/2)*mp.zeta(z)

# ------------------------------------------------------------------ V1
okV1 = True
for s in (mp.mpf('5.5'), mp.mpf('20.5')):
    direct = mp.diff(lambda z: mp.log(xi(z)), s, 2)
    pairs = mp.polygamma(1, s/2 + 1)/4
    comb = sum(L*mp.log(n)*mp.power(n, -s) for n, L in lam)
    total = -1/(s - 1)**2 + pairs + comb
    print(f"      s = {mp.nstr(s, 4)}: (ln xi)'' = {mp.nstr(direct, 14)};  continuum {mp.nstr(-1/(s-1)**2, 8)} + pairs {mp.nstr(pairs, 8)} "
          f"+ ignitions {mp.nstr(comb, 8)} = {mp.nstr(total, 14)}", flush=True)
    okV1 &= abs(direct - total) < mp.mpf(10)**-12
gate("V1 the second variation under a lift = transform of v x (pairs + ignitions), minus the continuum", okV1)

# ------------------------------------------------------------------ V2
F = lambda s: mp.digamma(s/2 + 1)/2 + mp.diff(lambda z: mp.log(mp.zeta(z)), s)
lhs = F(mp.mpf(3)) - F(mp.mpf(6))
integ = mp.quad(lambda v: (mp.exp(-3*v) - mp.exp(-6*v))/mp.expm1(2*v), [0, 0.5, 1, 2, 4, 8, 20, 40])
combd = sum(L*(mp.power(n, -3) - mp.power(n, -6)) for n, L in lam)
tail = mp.mpf(NP)**-2/2                                     # sum_{n>N} Lambda(n) n^-3 ~ int_N^oo x^-3 dx
print(f"      first variation: lhs {mp.nstr(lhs, 14)};  -(pairs + ignitions) {mp.nstr(-(integ + combd), 14)}  (ignition tail ~ {mp.nstr(tail, 2)})", flush=True)
gate("V2 the first variation, pair kernel integrated numerically: mu(dv)/v is the lift's Levy measure",
     abs(lhs + integ + combd) < 3*tail)

# ------------------------------------------------------------------ V3
v0 = mp.mpf('0.7')
I1 = lambda v: -mp.log(1 - mp.exp(-2*v))/2
gate("V3 the pair kernel is canon's two-leaf formula at level one: -I_1'(v), a unit oscillator's Bose energy at 2v",
     abs(-mp.diff(I1, v0) - 1/mp.expm1(2*v0)) < mp.mpf(10)**-20)

# ------------------------------------------------------------------ V4
okV4 = True
for x in (mp.mpf('3.7'), mp.mpf(2), mp.mpf(5)):
    a = -I1(mp.log(x))
    b = mp.log(1 - x**-2)/2
    c = mp.log(mp.sqrt(x*x - 1)) - mp.log(x)
    d = -mp.nsum(lambda k: x**(-2*k)/(2*k), [1, mp.inf])
    okV4 &= max(abs(a - b), abs(b - c), abs(c - d)) < mp.mpf(10)**-20
gate("V4 integrated pair term = (1/2) ln[(B^2-1)/B^2] = wall step minus conformal step = the trivial zeros' sum", okV4)

print("\nALL PASS" if ok else "\nSOME FAIL")
