"""x11 -- the spectral action with the Dirac operator, and what the count has to do with Riemann's zeros.

Claims registered before the first run.

PART 1. THE DIRAC COUNT ON THE STACK  [E4]
Round Dirac spectrum +-j/a, j = 3/2, 5/2, ..., degeneracy j^2 - 1/4 per sign per two-component spinor
(cell 37.8, read not re-derived). Y = Lambda a. Step cutoff on D^2 jointly with the frequency along the
advance (Chamseddine-Connes's count).
  A1. The heat trace of D^2 on the unit S^3, sum_j 2 (j^2 - 1/4) e^{-t j^2}, is two terms exactly:
      (sqrt(pi)/2) t^(-3/2) - (sqrt(pi)/4) t^(-1/2), remainder below 1e-30 at t = 0.05.
  A2. Count per unit advance for a four-component spinor: Y^4/(4a) - Y^2/(4a)
      = (Lambda^4/8 pi^2) W_0 - (Lambda^2/24 pi^2) W_2, with no further local term.
  A3. Read as an Einstein-Hilbert term of magnitude (1/16 pi G) int R: G = 3 pi/Lambda^2 for four
      components and G = 6 pi/Lambda^2 for two (one chirality). The sign is opposite to the scalar's.
      (Known arithmetic: a spinor component carries R/12 against a minimal scalar's R/6.)
  A4. With a mass M in the chirality-swapping direction (levels j^2 + (Ma)^2), the count is the same
      polynomial in Y^2 - (Ma)^2: [(Y^2 - nu^2)^2 - (Y^2 - nu^2)]/(4a).
  A5. Bookkeeping: the first harmonic of x05 for a mass M is a circle along the advance of proper
      circumference a * 2u = 2 pi / M, the Compton wavelength (hbar = c = 1); the mirror sits at pi/M.

PART 2. THE COUNT AND THE ZEROS  [M]
Leaf levels n with degeneracy n^2. X = Lambda a. Wall weight f(x) = exp(-x^2), Mellin transform Gamma(s/2)/2.
  B1. The count, sum n^2 f(n/X), is (sqrt(pi)/4) X^3 exactly: remainder below 1e-30 at X = 5.
      Reason: sum = (1/2 pi i) int Gamma(s/2)/2 * zeta(s-2) X^s ds, and every pole of Gamma(s/2)
      (s = 0, -2, -4, ...) sits on a trivial zero of zeta(s-2). Gate: Gamma(s/2) zeta(s-2) is finite there.
  B2. The same count with the exclusion sign mu(n) (Moebius: (-1)^(number of primes in n), zero if a prime
      repeats) is sum mu(n) n^2 f(n/X) = (1/2 pi i) int Gamma(s/2)/2 * X^s / zeta(s-2) ds. It has NO X^3
      term, and equals a sum over Riemann's nontrivial zeros rho of
          Gamma(1 + rho/2)/2 * X^(2 + rho) / zeta'(rho)
      plus the terms from the (now double) poles at s = 0, -2, -4, ...
      Gate: direct sum against 30 zeros + five double poles, at X = 30, 60, 120, to 1e-8 relative to X^(5/2).
  B3. Sharp wall: |sum_{n<=X} mu(n) n^2| / X^(5/2) stays below 1 for all X <= 2e6 (reported; the Riemann
      hypothesis is the statement that it grows slower than any power).
  B4. What two leaves share: for 0 < Re s < 3,
          int_0^inf [I(u) - pi^4/(720 u^3)] u^(s-1) du = Gamma(s) 2^(-s-1) zeta(s+1) zeta(s-2),
      the two zeta factors being the gap's windings and the leaf's levels. Gates: the identity at
      s = 1.3 + 0.7i, and the integral vanishing at s = 5/2 + i gamma_1 (the first zero).
"""
import math
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# =============================================================== PART 1
t = mp.mpf('0.05')
ht = mp.nsum(lambda k: 2*((k + mp.mpf(3)/2)**2 - mp.mpf(1)/4)*mp.exp(-t*(k + mp.mpf(3)/2)**2), [0, mp.inf])
two = mp.sqrt(mp.pi)/2*t**(-mp.mpf(3)/2) - mp.sqrt(mp.pi)/4*t**(-mp.mpf(1)/2)
print("      Dirac heat trace - two terms =", mp.nstr(ht - two, 5))
gate("A1 the heat trace of D^2 on S^3 is two terms exactly", abs(ht - two) < mp.mpf(10)**-30)

th, Y, a, L, G, nu, M = sp.symbols('th Y a Lambda G nu M', positive=True)
# (4/pi a) int_0^Z (j^2 - 1/4) sqrt(Z^2 - j^2) dj with j = Z sin th
def dirac_count(Z2):
    Z = sp.sqrt(Z2)
    i4 = sp.integrate(sp.sin(th)**2*sp.cos(th)**2, (th, 0, sp.pi/2))      # pi/16
    i2 = sp.integrate(sp.cos(th)**2, (th, 0, sp.pi/2))                    # pi/4
    return sp.simplify(4/(sp.pi*a)*(Z**4*i4 - Z**2*i2/4))
cD = dirac_count(Y**2)
gate("A2 Dirac count = Y^4/(4a) - Y^2/(4a)", sp.simplify(cD - (Y**4 - Y**2)/(4*a)) == 0)
W0, W2 = 2*sp.pi**2*a**3, 6*sp.pi**2*a
gate("A2 = (Lambda^4/8 pi^2) W_0 - (Lambda^2/24 pi^2) W_2",
     sp.simplify(cD.subs(Y, L*a) - (L**4/(8*sp.pi**2)*W0 - L**2/(24*sp.pi**2)*W2)) == 0)
EH = 1/(16*sp.pi*G)*(6/a**2)*W0
gate("A3 four components: G = 3 pi/Lambda^2", sp.simplify(sp.solve(sp.Eq(EH, L**2*a/4), G)[0] - 3*sp.pi/L**2) == 0)
gate("A3 two components (one chirality): G = 6 pi/Lambda^2",
     sp.simplify(sp.solve(sp.Eq(EH, L**2*a/8), G)[0] - 6*sp.pi/L**2) == 0)
cM = dirac_count(Y**2 - nu**2)
gate("A4 with a mass the count is the same polynomial in Y^2 - nu^2",
     sp.simplify(cM - ((Y**2 - nu**2)**2 - (Y**2 - nu**2))/(4*a)) == 0)
u1 = sp.pi/(M*a)                      # nu u = pi, nu = M a
gate("A5 first harmonic: there-and-back distance a*2u = 2 pi/M; mirror at pi/M",
     sp.simplify(a*2*u1 - 2*sp.pi/M) == 0 and sp.simplify(a*u1 - sp.pi/M) == 0)

# =============================================================== PART 2
f = lambda x: mp.exp(-x*x)
X = mp.mpf(5)
bos = mp.nsum(lambda n: n*n*f(n/X), [1, mp.inf])
print("      bosonic count - (sqrt(pi)/4) X^3 at X = 5:", mp.nstr(bos - mp.sqrt(mp.pi)/4*X**3, 5))
gate("B1 the count is one term exactly", abs(bos - mp.sqrt(mp.pi)/4*X**3) < mp.mpf(10)**-30)
finite = [abs(mp.gamma((s0 + mp.mpf('1e-12'))/2)*mp.zeta(s0 + mp.mpf('1e-12') - 2)) < 100 for s0 in (0, -2, -4, -6)]
gate("B1 each pole of Gamma(s/2) sits on a trivial zero of zeta(s-2)", all(finite))

NMAX = 2_000_000
mu = np.ones(NMAX + 1, dtype=np.int8)
mu[0] = 0
sieve = np.ones(NMAX + 1, dtype=bool)
for p in range(2, NMAX + 1):
    if sieve[p]:
        sieve[2*p::p] = False
        mu[p::p] *= -1
        if p*p <= NMAX:
            mu[p*p::p*p] = 0
gate("B2 sieve sanity: mu(1..10) = 1,-1,-1,0,-1,1,-1,0,0,1",
     list(mu[1:11]) == [1, -1, -1, 0, -1, 1, -1, 0, 0, 1])

zeros = [mp.zetazero(k) for k in range(1, 31)]
dz = [mp.zeta(r, derivative=1) for r in zeros]
g = lambda s, Xv: mp.gamma(s/2)/2*Xv**s/mp.zeta(s - 2)

def residue(s0, Xv, r=mp.mpf('0.4')):
    return mp.quad(lambda phi: g(s0 + r*mp.exp(1j*phi), Xv)*r*mp.exp(1j*phi), [0, mp.pi, 2*mp.pi])/(2*mp.pi)

for Xv in (mp.mpf(30), mp.mpf(60), mp.mpf(120)):
    nmax = int(9*Xv)
    direct = mp.fsum(int(mu[n])*n*n*f(n/Xv) for n in range(1, nmax + 1))
    tones = 2*mp.re(mp.fsum(mp.gamma(1 + r/2)/2*Xv**(2 + r)/d for r, d in zip(zeros, dz)))
    logs = mp.re(mp.fsum(residue(mp.mpf(-2*k), Xv) for k in range(0, 5)))
    rel = abs(direct - tones - logs)/Xv**mp.mpf('2.5')
    print(f"      X = {Xv}: direct {mp.nstr(direct, 12)}  zeros {mp.nstr(tones, 12)}  double poles {mp.nstr(logs, 12)}"
          f"  |diff|/X^2.5 = {mp.nstr(rel, 3)}", flush=True)
    gate(f"B2 the signed count = sum over Riemann's zeros + double-pole terms, X = {Xv}", rel < mp.mpf(10)**-8)
amp = abs(mp.gamma(1 + zeros[0]/2)/dz[0])
print("      first tone: amplitude", mp.nstr(amp, 4), "x X^(5/2), frequency in ln X =", mp.nstr(mp.im(zeros[0]), 8))

nn = np.arange(NMAX + 1, dtype=np.float64)
M2 = np.cumsum(mu.astype(np.float64)*nn*nn)
ratio = np.abs(M2[10:])/nn[10:]**2.5
print(f"      sharp wall: max |sum mu(n) n^2| / X^(5/2) for 10 <= X <= 2e6 = {ratio.max():.4f} (at X = {10 + int(ratio.argmax())})")
gate("B3 the sharp signed count stays below X^(5/2) up to 2e6", ratio.max() < 1)

z3 = mp.zeta(3)/(8*mp.pi**2)
def sigma3(m):
    return sum(d**3 for d in range(1, m + 1) if m % d == 0)
def I_minus_SB(u):
    if u < mp.mpf('0.6'):      # dual form (derivation 86.1/86.4; checked in x05)
        R = -mp.fsum(sigma3(m)*(mp.pi**2/(2*m*u*u) + 1/(2*m*m*u) + 1/(4*mp.pi**2*m**3))*mp.exp(-2*m*mp.pi**2/u)
                     for m in range(1, 8))
        return -z3 + u/240 + R
    return -mp.nsum(lambda n: n*n*mp.log1p(-mp.exp(-2*n*u)), [1, mp.inf])/2 - mp.pi**4/(720*u**3)
def I_full(u):
    return -mp.nsum(lambda n: n*n*mp.log1p(-mp.exp(-2*n*u)), [1, mp.inf])/2
def mellin(s):
    # FIRST RUN (kept in x11_dirac_count_and_riemann.firstrun.log): both B4 gates failed. The quadrature was cut at
    # u = 30, but the subtracted term pi^4/(720 u^3) decays only as a power, so the tail left out was
    # (pi^4/720) 30^(s-3)/(3-s), about 2.4e-4 at s = 1.3+0.7i: the size of the miss. The claim was not changed.
    # Repaired quadrature: [0, 0.3] analytically from the dual form (its remainder there is below e^-65),
    # [0.3, 1] numerically, [1, inf) numerically for I alone, and the subtracted term's tail analytically.
    u0 = mp.mpf('0.3')
    head = -z3*u0**s/s + u0**(s + 1)/(240*(s + 1))
    mid = mp.quad(lambda u: I_minus_SB(u)*u**(s - 1), [u0, 0.45, 0.6, 0.8, 1])
    tail = mp.quad(lambda u: I_full(u)*u**(s - 1), [1, 2, 4, 8, 16, 32, mp.inf])
    return head + mid + tail + (mp.pi**4/720)/(s - 3)
rhs = lambda s: mp.gamma(s)*mp.mpf(2)**(-s - 1)*mp.zeta(s + 1)*mp.zeta(s - 2)
s_test = mp.mpc('1.3', '0.7')
lhs, r_ = mellin(s_test), rhs(s_test)
print("      Mellin of shared information at s = 1.3+0.7i:", mp.nstr(lhs, 12), " closed form:", mp.nstr(r_, 12), flush=True)
gate("B4 Mellin transform of what two leaves share = Gamma(s) 2^(-s-1) zeta(s+1) zeta(s-2)", abs(lhs - r_) < mp.mpf(10)**-10)
s_zero = mp.mpf(5)/2 + 1j*mp.im(zeros[0])
s_off = mp.mpf(5)/2 + 1j*(mp.im(zeros[0]) + 1)
v0, v1 = mellin(s_zero), mellin(s_off)
print("      at s = 5/2 + i*gamma_1:", mp.nstr(abs(v0), 3), "  one unit off the zero:", mp.nstr(abs(v1), 3))
gate("B4 it vanishes at s = 5/2 + i gamma_1 (and not one unit away)", abs(v0) < mp.mpf(10)**-10 and abs(v1) > 1e4*abs(v0))

print("\nALL PASS" if ok else "\nSOME FAIL")
