"""x20 -- one pass through the matrix's eight fields for the Riemann layer.

Canon (derivation v4, sections 44, 54, 58, 62, 69; matrix column 8 and the four cells marked "target, RH") already
has: the reflection, zeta in the leaf's spectrum, primes as ignition steps, the Gamma factor as the heat trace,
xi'/xi as the mean advance, the hypothesis as a Lee-Yang statement, Weil's criterion, and Alexandrov-Fenchel as
the candidate positivity. This script gates the NEW links of this pass, one or two per field, so that each
"if X then RH" from the literature can be stated with canon's objects. Nothing here proves anything about zeta.

Claims registered before the first run (15 November, evening).

F6/F7 (thermodynamics; Shannon, Fisher): the Nyman-Beurling-Baez-Duarte criterion in stack language.
 N1. The sawtooth is "ignitions minus the continuum": with x = Lambda a, {x} = x - floor(x). Its Mellin transform
     is int_0^oo {t} t^(-s-1) dt = -zeta(s)/s for 0 < s < 1 (checked at s = 0.6).
 N2. The criterion's constant is canon's mean advance at tilt 1: sum_rho 1/|rho|^2 = 2 + gamma - ln 4 pi
     = 2 xi'/xi(1) = the Schwinger function sum 2/(k^2 + gamma^2) at k = 1/2 (300 zeros plus the tail).
 N3. The autocorrelation formula for the sawtooth (Baez-Duarte, Balazard, Landreau, Saias; quoted from memory):
        A(p/q) = int_0^oo {t}{(p/q) t} dt/t^2
               = ((p-q)/2q) ln(q/p) + ((p+q)/2q)(ln 2 pi - gamma) - (pi/2q)[V(p,q) + V(q,p)],
        V(p,q) = sum_{a=1}^{q-1} {a p/q} cot(pi a/q),
     agrees with direct piecewise integration at p/q = 2/3, 3/5, 1/4 to 1e-4.
 N4. With it, d_N^2 = dist^2(indicator of the first leaf interval, span of the first N wound sawtooths) decreases
     with N, and d_N^2 ln N lies between 0.03 and 0.15 at N = 60 and 120. Reported against 2 + gamma - ln 4 pi.

F1 (E^4 geometry): the Alexandrov-Fenchel form under the turn.
 G1. On level n the form is 3 - (n^2 - 1) = 4 - n^2: one positive level, n = 2 null, the rest negative.
     On the turned leaf (n -> i p, the hyperboloid's spectrum 1 + p^2) it is 4 + p^2 > 0 for every p.

F3 (QFT): canon's total two-leaf correlator along the advance.
 Q1. sum_n n^2 e^(-n tau)/(2n) = 1/(8 sinh^2(tau/2)): the two-point function of a dimension-one field on the
     cylinder. Its spectral measure sits on the levels, the real zeros of 1/Gamma (the trivial side).

F2 (GR, horizons): a zero's mode around the full turn.
 H1. z^rho with rho = 1/2 + i gamma, taken once around the plane of the advance, is multiplied by
     e^(2 pi i rho) = -e^(-2 pi gamma): a sign and the Boltzmann factor of energy gamma at beta = 2 pi.
     A level's mode z^n returns to itself.

F5 (Liouville): Polya's theorem is a Hilbert-Polya theorem for the Liouville wall.
 L1. The zeros in w of K_{iw}(x) are the square roots of the Dirichlet eigenvalues of -d^2/du^2 + e^(2u) on
     [ln x, oo): checked for the first three at x = 0.2, to 2e-3. (A self-adjoint operator in the advance
     variable, a Liouville wall on one side and a hard wall on the other, has those real zeros as its spectrum.)
"""
import math
from fractions import Fraction

import mpmath as mp
import numpy as np
from scipy.linalg import eigh_tridiagonal

mp.mp.dps = 20
ok = True
EG = float(mp.euler)


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ------------------------------------------------------------------ N1
s = mp.mpf('0.6')
piece = lambda n: ((n + 1)**(1 - s) - n**(1 - s))/(1 - s) + n*((n + 1)**(-s) - n**(-s))/s
# (first run: mp.nsum's extrapolation of this slowly converging series was off by 4e-3 and the gate failed.
#  My numerics again, not the identity. Now: 2e5 exact pieces plus the tail N^(-s)/(2s). Claim unchanged.)
NN = 200000
nn = np.arange(1, NN, dtype=float)
sf = float(s)
pieces = ((nn + 1)**(1 - sf) - nn**(1 - sf))/(1 - sf) + nn*((nn + 1)**(-sf) - nn**(-sf))/sf
val = mp.mpf(1/(1 - sf) + float(np.sum(pieces)) + NN**(-sf)/(2*sf))
print(f"      Mellin transform of the sawtooth at s = 0.6: {mp.nstr(val, 12)};  -zeta(s)/s = {mp.nstr(-mp.zeta(s)/s, 12)}", flush=True)
gate("N1 the sawtooth's Mellin transform is -zeta(s)/s", abs(val + mp.zeta(s)/s) < mp.mpf(10)**-6)

# ------------------------------------------------------------------ N2
const = 2 + mp.euler - mp.log(4*mp.pi)
xi = lambda z: z*(z - 1)/2*mp.power(mp.pi, -z/2)*mp.gamma(z/2)*mp.zeta(z)
xl = mp.diff(lambda z: mp.log(xi(z)), 1)
gams = [mp.zetazero(j).imag for j in range(1, 301)]
T = gams[-1]
partial = sum(2/(mp.mpf(1)/4 + g*g) for g in gams)
tail = (mp.log(T/(2*mp.pi)) + 1)/(mp.pi*T)
print(f"      2 + gamma - ln 4 pi = {mp.nstr(const, 10)};  2 xi'/xi(1) = {mp.nstr(2*xl, 10)};  "
      f"300 zeros + tail = {mp.nstr(partial + tail, 8)}", flush=True)
gate("N2 the criterion's constant = 2 xi'/xi(1) = the zeros' Schwinger function at k = 1/2",
     abs(const - 2*xl) < mp.mpf(10)**-12 and abs(partial + tail - const) < 3e-4)

# ------------------------------------------------------------------ N3
LC = math.log(2*math.pi) - EG


def V(p, q):
    a = np.arange(1, q)
    return float(np.sum(((a*p) % q)/q/np.tan(np.pi*a/q))) if q > 1 else 0.0


def A_formula(p, q):
    return (p - q)/(2*q)*math.log(q/p) + (p + q)/(2*q)*LC - math.pi/(2*q)*(V(p, q) + V(q, p))


def A_direct(p, q, Tmax=4000):
    lam = p/q
    pts = sorted(set([Fraction(n) for n in range(0, Tmax + 1)] + [Fraction(n*q, p) for n in range(0, int(Tmax*p/q) + 1)]))
    pts = [x for x in pts if x <= Tmax]
    tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        mid = (a + b)/2
        m = math.floor(mid)
        r = math.floor(mid*p/q)
        af, bf = float(a), float(b)
        if a == 0:
            tot += lam*bf
        else:
            tot += lam*(bf - af) - (r + lam*m)*math.log(bf/af) + m*r*(1/af - 1/bf)
    return tot + (0.25 + 1/(12*p*q))/Tmax


okN3 = True
for p, q in ((2, 3), (3, 5), (1, 4)):
    f, d = A_formula(p, q), A_direct(p, q)
    print(f"      A({p}/{q}): formula {f:.6f}, direct {d:.6f}", flush=True)
    okN3 &= abs(f - d) < 1e-4
gate("N3 the sawtooth's autocorrelation formula against direct integration", okN3)

# ------------------------------------------------------------------ N4
def dN2(N):
    A = mp.matrix(N, N)
    for j in range(1, N + 1):
        for k in range(j, N + 1):
            g = math.gcd(j, k)
            v = A_formula(j//g, k//g)/j          # int {t/j}{t/k} dt/t^2 = A(j/k)/j
            A[j - 1, k - 1] = v
            A[k - 1, j - 1] = v
    b = mp.matrix([(math.log(k) + 1 - EG)/k for k in range(1, N + 1)])
    x = mp.lu_solve(A, b)
    return float(1 - (b.T*x)[0])


res = {}
if okN3:
    for N in (10, 30, 60, 120):
        res[N] = dN2(N)
        print(f"      N = {N}: d_N^2 = {res[N]:.6f};  d_N^2 ln N = {res[N]*math.log(N):.5f}   (2 + gamma - ln 4 pi = {float(const):.5f})", flush=True)
    gate("N4 d_N^2 decreases, and d_N^2 ln N is between 0.03 and 0.15 at N = 60, 120",
         res[10] > res[30] > res[60] > res[120] > 0 and all(0.03 < res[N]*math.log(N) < 0.15 for N in (60, 120)))
else:
    gate("N4 (not run: the formula failed N3)", False)

# ------------------------------------------------------------------ G1
gate("G1 the Alexandrov-Fenchel form: 4 - n^2 on the sphere (one positive level, one null); 4 + p^2 > 0 turned",
     [4 - n*n for n in (1, 2, 3)] == [3, 0, -5] and all(3 + (1 + p*p) > 0 for p in np.linspace(0, 50, 200)))

# ------------------------------------------------------------------ Q1
tau = mp.mpf('0.7')
gate("Q1 the total two-leaf correlator is 1/(8 sinh^2(tau/2))",
     abs(mp.nsum(lambda n: n*mp.exp(-n*tau)/2, [1, mp.inf]) - 1/(8*mp.sinh(tau/2)**2)) < mp.mpf(10)**-15)

# ------------------------------------------------------------------ H1
g1 = mp.zetazero(1).imag
mon = mp.exp(2j*mp.pi*(mp.mpf(1)/2 + 1j*g1))
gate("H1 around the full turn a zero's mode picks up -e^(-2 pi gamma); a level's mode returns",
     abs(mon + mp.exp(-2*mp.pi*g1)) < mp.mpf(10)**-30 and abs(mp.exp(2j*mp.pi*3) - 1) < mp.mpf(10)**-15)

# ------------------------------------------------------------------ L1
x0 = 0.2
fK = lambda w: mp.re(mp.besselk(1j*w, x0))
ws = np.linspace(0.3, 9.0, 600)
vals = [float(fK(w)*mp.exp(mp.pi*w/2)) for w in ws]       # rescaled: K_{iw} is tiny for large w
zeros = []
for i in range(len(ws) - 1):
    if vals[i]*vals[i + 1] < 0:
        zeros.append(float(mp.findroot(fK, (ws[i], ws[i + 1]), solver='anderson')))
    if len(zeros) == 3:
        break
U0, U1, M = math.log(x0), math.log(40.0), 60000
u = np.linspace(U0, U1, M + 2)[1:-1]
h = u[1] - u[0]
ev = eigh_tridiagonal(2/h**2 + np.exp(2*u), -np.ones(M - 1)/h**2, select='i', select_range=(0, 2))[0]
print(f"      zeros of K_iw(0.2) in w: {np.round(zeros, 4)};  sqrt of Dirichlet eigenvalues: {np.round(np.sqrt(ev), 4)}", flush=True)
gate("L1 the zeros of K_iw(x) are the spectrum of the Liouville wall with a hard wall at ln x",
     len(zeros) == 3 and np.allclose(zeros, np.sqrt(ev), atol=2e-3))

print("\nALL PASS" if ok else "\nSOME FAIL")
