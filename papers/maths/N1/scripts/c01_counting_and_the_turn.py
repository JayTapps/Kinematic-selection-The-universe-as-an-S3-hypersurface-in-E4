"""c01 -- COUNTING AND THE TURN (rh/claude_dec26, 2 December 2026; apart from canon).

Checks the established mathematics behind NOTE_counting_and_the_turn_02dec26.md. Each claim is registered before
it is checked; the script prints PASS or FAIL per check and exits 1 on any failure.

P1  The exponential's period: every solution of e^z = 1 is 2 pi i k with k an integer. Along the real axis exp is
    one-to-one (no period).
P2  Matsubara sum = continuum + Planck term: (1/beta) sum_n 1/(w_n^2 + w^2), w_n = 2 pi n/beta, equals
    (1/2w)(1 + 2/(e^{beta w} - 1)). At beta = 2 pi this is the leaf's response split (Fable NOTES 14.3).
P3  Riemann's functional equation as the turn of the spectral variable: zeta(s) = 2 sin(pi s/2) *
    int_0^inf w^{-s}/(e^{2 pi w} - 1) dw for Re s < 0 (the sum over levels against a Planck integral at T = 1/2pi).
P4  Abel-Plana (Hermite's formula): zeta(s) = 1/(s-1) + 1/2 + 2 int_0^inf sin(s arctan t)/((1+t^2)^{s/2}
    (e^{2 pi t} - 1)) dt: continuum + half a level at the wall + a Planck-weighted integral along the turned axis.
P5  The primon gas: Fock states of one boson per prime (energy ln p) with total energy <= ln N are the integers
    1..N (unique factorisation; N = 2000); the Euler product over the oscillators gives zeta(beta).
P6  With (-1)^F, the fermionic primon gas gives 1/zeta(beta) (Moebius); without it, zeta(beta)/zeta(2 beta).
P7  Analytic means the derivative commutes with the quarter turn (Cauchy-Riemann): f(z + i h) - f(z) = i (f(z + h)
    - f(z)) to first order, for zeta; a non-analytic control (conj z) fails.
P8  Monodromy of log: continuing log along a loop that winds n times round 0 adds 2 pi i n.
Controls: C1 the functional equation with cos in place of sin fails P3's equality.

First run (2 December): P3 and C1 re-posed. P3's tolerance was 1e-25; the Planck integral has an integrable
endpoint singularity w^{-s-1} at w = 0, and tanh-sinh quadrature reached 1.2e-21, so the tolerance is 1e-18. C1
used s = -1.5, where sin(pi s/2) = cos(pi s/2), so the control could not fail there; its points are now -1.2,
-0.5 + 3i and -2.7 + 0.4i.
"""
import sys
import mpmath as mp

mp.mp.dps = 40
fails = 0


def check(name, ok, detail=""):
    global fails
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))
    if not ok:
        fails += 1


# P1
roots = []
for z0 in [mp.mpc(0.3, 5.9), mp.mpc(-0.2, 13.0), mp.mpc(0.1, -18.5), mp.mpc(0.4, 0.7), mp.mpc(-0.1, 31.0)]:
    r = mp.findroot(lambda z: mp.exp(z) - 1, z0)
    k = r.imag / (2 * mp.pi)
    roots.append((abs(r.real), abs(k - mp.nint(k))))
check("P1 e^z = 1 only at 2 pi i k", all(a < 1e-30 and b < 1e-30 for a, b in roots),
      f"max off-lattice {float(max(max(a, b) for a, b in roots)):.1e}")
xs = [mp.mpf(x) / 7 for x in range(-50, 51)]
check("P1 exp one-to-one on the real axis", all(mp.exp(xs[i + 1]) > mp.exp(xs[i]) for i in range(len(xs) - 1)))

# P2
ok = True
worst = 0
for beta, w in [(2 * mp.pi, mp.mpf("0.7")), (mp.mpf(3), mp.mpf("1.9")), (mp.mpf("0.5"), mp.mpf("4.2"))]:
    lhs = mp.nsum(lambda n: 1 / ((2 * mp.pi * n / beta) ** 2 + w ** 2), [-mp.inf, mp.inf]) / beta
    rhs = (1 + 2 / (mp.exp(beta * w) - 1)) / (2 * w)
    worst = max(worst, abs(lhs - rhs) / abs(rhs))
check("P2 Matsubara sum = 1/2w + Planck term", worst < 1e-30, f"rel err {float(worst):.1e}")


# P3 and C1
def planck_form(s, trig=mp.sin):
    I = mp.quad(lambda w: w ** (-s) / (mp.exp(2 * mp.pi * w) - 1), [0, 1, mp.inf])
    return 2 * trig(mp.pi * s / 2) * I


pts = [mp.mpf("-1.5"), mp.mpc(-0.5, 3), mp.mpc(-2.7, 0.4)]
err = max(abs(planck_form(s) - mp.zeta(s)) / abs(mp.zeta(s)) for s in pts)
check("P3 zeta(s) = 2 sin(pi s/2) * Planck integral", err < 1e-18, f"rel err {float(err):.1e}")
cpts = [mp.mpf("-1.2"), mp.mpc(-0.5, 3), mp.mpc(-2.7, 0.4)]
errc = min(abs(planck_form(s, mp.cos) - mp.zeta(s)) / abs(mp.zeta(s)) for s in cpts)
check("C1 control: cos in place of sin fails", errc > 1e-2, f"smallest rel err {float(errc):.2e}")


# P4
def hermite(s):
    I = mp.quad(lambda t: mp.sin(s * mp.atan(t)) / ((1 + t * t) ** (s / 2) * (mp.exp(2 * mp.pi * t) - 1)),
                [0, 1, mp.inf])
    return 1 / (s - 1) + mp.mpf(1) / 2 + 2 * I


err = max(abs(hermite(s) - mp.zeta(s)) for s in [mp.mpf(2), mp.mpc(3, 5), mp.mpc(0.5, 7)])
rho1 = mp.zetazero(1)
check("P4 Abel-Plana (Hermite) reproduces zeta", err < 1e-25, f"abs err {float(err):.1e}")
check("P4 the three terms cancel at the first zero", abs(hermite(rho1)) < 1e-25, f"|value| {float(abs(hermite(rho1))):.1e}")

# P5
N = 2000
primes = [p for p in range(2, N + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
products = set()


def build(i, prod):
    products.add(prod)
    for j in range(i, len(primes)):
        if prod * primes[j] > N:
            break
        build(j, prod * primes[j])


build(0, 1)
check("P5 Fock states of energy <= ln N are exactly 1..N", products == set(range(1, N + 1)),
      f"{len(products)} states")
import math
lim = 200000
sieve = bytearray([1]) * (lim + 1)
sieve[0] = sieve[1] = 0
for i in range(2, int(lim ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
plist = [i for i in range(lim + 1) if sieve[i]]
for beta in (2.0, 3.0):
    Z = 1.0
    for p in plist:
        Z /= (1 - p ** (-beta))
    rel = abs(Z - float(mp.zeta(beta))) / float(mp.zeta(beta))
    check(f"P5 Euler product over the oscillators = zeta({beta:g})", rel < 1e-5, f"rel err {rel:.1e}")

# P6
M = 200000
mu = [1] * (M + 1)
isq = [True] * (M + 1)
for p in plist:
    if p > M:
        break
    for k in range(p, M + 1, p):
        mu[k] = -mu[k]
    for k in range(p * p, M + 1, p * p):
        mu[k] = 0
        isq[k] = False
witten = sum(mu[n] / n ** 2 for n in range(1, M + 1))
pauli = sum(1 / n ** 2 for n in range(1, M + 1) if isq[n])
check("P6 Tr (-1)^F e^{-2H} = 1/zeta(2)", abs(witten - 6 / math.pi ** 2) < 1e-4, f"{witten:.6f} vs {6 / math.pi ** 2:.6f}")
check("P6 fermionic Z(2) = zeta(2)/zeta(4)", abs(pauli - 15 / math.pi ** 2) < 1e-4, f"{pauli:.6f} vs {15 / math.pi ** 2:.6f}")

# P7
h = mp.mpf("1e-15")
z = mp.mpc(0.3, 9)
f = mp.zeta
cr = abs((f(z + 1j * h) - f(z)) - 1j * (f(z + h) - f(z))) / abs(f(z + h) - f(z))
check("P7 zeta: sideways step = i * forward step", cr < 1e-12, f"rel mismatch {float(cr):.1e}")
g = mp.conj
crg = abs((g(z + 1j * h) - g(z)) - 1j * (g(z + h) - g(z))) / abs(g(z + h) - g(z))
check("P7 control: conj z is not analytic", crg > 0.5, f"rel mismatch {float(crg):.2f}")

# P8
ok = True
for n in (1, 2, 3, -1):
    gain = mp.quad(lambda t: 1j * n * mp.exp(1j * n * t) / mp.exp(1j * n * t), [0, 2 * mp.pi])
    ok &= abs(gain - 2j * mp.pi * n) < 1e-30
check("P8 log gains 2 pi i n after n turns", ok)

print(f"\n{'ALL PASS' if fails == 0 else str(fails) + ' FAIL'}")
sys.exit(1 if fails else 0)
