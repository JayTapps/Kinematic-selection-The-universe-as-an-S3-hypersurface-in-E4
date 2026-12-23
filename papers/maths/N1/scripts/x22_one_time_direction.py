"""x22 -- Gemini's bridge note checked, and the positivity put where canon's section 44 says it belongs.

Jay: mass on the advance gives a lift; the lift goes through OS to the leaf, and there the Euclidean side's
additivity becomes the Lorentzian side's multiplicativity. Gemini's note proposes to take the OS/Wightman inner
product of the wall-deficit states instead of the Euclidean L^2 one, and to check its positivity.

Claims registered before the first run (15 November, late night).

A. WHAT IS RIGHT IN GEMINI'S NOTE: the quarter turn of "ignitions minus continuum" is exact (Abel-Plana).
 A1. sum_{n>=0} f(n) - int_0^oo f - f(0)/2 = i int_0^oo [f(it) - f(-it)]/(e^(2 pi t) - 1) dt
     for f = e^(-x) (closed form, to 1e-25) and f = (x+1)^(-s), s = 1.5 + 2i (to 1e-20).
     The sawtooth side is on the radius; the Planck side is on the two quarter-turned axes.

B. WHAT GEMINI'S PROPOSED TEST GIVES: positive automatically, and blind to zeta.
 B1. The OS inner product evaluates a function of the advance at the LEVELS: for the wall deficit {x/k} on x >= 1,
        F_k(n) = int_1^oo {x/k} x^(-n-1) dx = 1/(k(n-1)) - zeta(n) k^(-n)/n   (n >= 2),   (ln k + 1 - gamma)/k  (n = 1).
     Checked at k = 3, n = 1, 2, 5 to 1e-8. (Winding by k acts on level n as k^(-n): a contraction, not a phase.)
 B2. The Gram matrix sum_n F_j(n) F_k(n)/(2n), j, k <= 8, is positive semidefinite; and it stays so when zeta(n)
     is replaced by 1 or by -3. Its positivity says nothing about zeta.

L. THE POSITIVITY AS A SIGNATURE: ONE TIME DIRECTION.
 Setting. Lift profiles f_j(v) = exp(-(v - c_j)^2/(2 sigma^2)), sigma = 0.15, c_j = 0, 0.375, ..., 3. From the
 explicit formula (derived in NOTES 19; constants checked by E0), the "geometric" form built from the ignitions and
 the heat-trace term ALONE is
     P_jk = G(0) ln pi - sigma^2 int e^(-sigma^2 r^2) cos(r d) Re psi(1/4 + i r/2) dr
            + 2 sum_n Lambda(n) n^(-1/2) G(ln n),     d = c_j - c_k,
     G(u) = (sigma sqrt(pi)/2) [e^(-(u-d)^2/(4 sigma^2)) + e^(-(u+d)^2/(4 sigma^2))],
 the pole's form is Pole_jk = d1_j d2_k + d2_j d1_k with d1 = A e^(c/2), d2 = A e^(-c/2), A^2 = 2 pi sigma^2 e^(sigma^2/4),
 and Weil's form is W = Pole - P.
 E0. P computed from ignitions and heat trace equals Pole - 4 pi sigma^2 sum_{gamma>0} e^(-sigma^2 gamma^2) cos(gamma d)
     (30 zeros) to 1e-40, at all nine separations.
 L1. The 11 x 11 form on (two null rays) + (nine lift profiles),
         I = [[0, 1, d1^T], [1, 0, d2^T], [d1, d2, P]],
     built from the geometric side only, has EXACTLY ONE positive eigenvalue. (Hodge-index signature. Equivalent to
     W >= 0 on these profiles. Same signature as the leaf's own Alexandrov-Fenchel form 4 - n^2, x20 G1, whose one
     positive direction is the uniform lift.)   Reported: W's eigenvalues, i.e. the margin.
 L2. Counterfactual inside canon (Proposition 44.3's condition): move the ignitions from Lambda a = n to the wall's
     spectrum, Lambda a = sqrt(n^2 - 1), same weights. Prediction: the form then has at least two positive directions.
"""
import math

import mpmath as mp
import numpy as np

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ------------------------------------------------------------------ A1
mp.mp.dps = 30
lhs1 = 1/(1 - mp.exp(-1)) - 1 - mp.mpf(1)/2
rhs1 = 2*mp.quad(lambda t: mp.sin(t)/mp.expm1(2*mp.pi*t), mp.linspace(0, 30, 31))
s = mp.mpf('1.5') + 2j
lhs2 = mp.zeta(s) - 1/(s - 1) - mp.mpf(1)/2
rhs2 = 1j*mp.quad(lambda t: ((1 + 1j*t)**(-s) - (1 - 1j*t)**(-s))/mp.expm1(2*mp.pi*t), mp.linspace(0, 30, 61))
print(f"      Abel-Plana, f = e^-x: {mp.nstr(lhs1, 15)} = {mp.nstr(rhs1, 15)};  f = (x+1)^-s: {mp.nstr(lhs2, 12)} = {mp.nstr(rhs2, 12)}", flush=True)
gate("A1 ignitions minus continuum = the Planck-weighted difference of the two quarter-turned axes (Abel-Plana)",
     abs(lhs1 - rhs1) < mp.mpf(10)**-25 and abs(lhs2 - rhs2) < mp.mpf(10)**-20)

# ------------------------------------------------------------------ B
EG = float(mp.euler)
def F_formula(k, n, z=None):
    if n == 1:
        return (math.log(k) + 1 - EG)/k
    zz = float(mp.zeta(n)) if z is None else z
    return 1/(k*(n - 1)) - zz*k**(-n)/n
def F_direct(k, n, M=10**6):
    # k^(-n) [ int_{1/k}^1 y^(-n) dy + sum_{m=1}^{M-1} int_m^{m+1} (y - m) y^(-n-1) dy + tail ]
    first = math.log(k) if n == 1 else (k**(n - 1) - 1)/(n - 1)
    m = np.arange(1, M, dtype=float)
    if n == 1:
        body = np.sum(np.log1p(1/m) - 1/(m + 1))
    else:
        body = np.sum((m**(1 - n) - (m + 1)**(1 - n))/(n - 1) - m*(m**(-n) - (m + 1)**(-n))/n)
    return k**(-n)*(first + body + 0.5*M**(-n)/n)
okB = True
for n in (1, 2, 5):
    fa, fd = F_formula(3, n), F_direct(3, n)
    print(f"      F_3({n}): formula {fa:.10f}, direct {fd:.10f}", flush=True)
    okB &= abs(fa - fd) < 1e-8
gate("B1 the OS inner product evaluates the wall deficit at the levels: zeta(n) at integer n", okB)
def gram(z):
    F = np.array([[F_formula(k, n, None if z is None else z) for n in range(1, 401)] for k in range(1, 9)])
    return (F/(2*np.arange(1, 401))) @ F.T
mins = [np.linalg.eigvalsh(gram(z)).min() for z in (None, 1.0, -3.0)]
print(f"      smallest eigenvalue of the OS Gram matrix: with zeta(n) {mins[0]:.2e}; with 1 {mins[1]:.2e}; with -3 {mins[2]:.2e}", flush=True)
gate("B2 that Gram matrix is positive whatever stands in zeta's place", all(v > -1e-14 for v in mins))

# ------------------------------------------------------------------ L
mp.mp.dps = 80
sig = mp.mpf('0.15')
cs = [mp.mpf('0.375')*j for j in range(9)]
ds = [mp.mpf('0.375')*j for j in range(9)]
NP = 2000
lam = {}
for p in range(2, NP + 1):
    if all(p % q for q in range(2, int(p**0.5) + 1)):
        pk = p
        while pk <= NP:
            lam[pk] = mp.log(p)
            pk *= p
def G(u, d):
    return sig*mp.sqrt(mp.pi)/2*(mp.exp(-(u - d)**2/(4*sig**2)) + mp.exp(-(u + d)**2/(4*sig**2)))
def arch(d):
    f = lambda r: mp.exp(-sig**2*r*r)*mp.cos(r*d)*mp.re(mp.digamma(mp.mpf(1)/4 + 1j*r/2))
    return G(0, d)*mp.log(mp.pi) - sig**2*2*mp.quad(f, mp.linspace(0, 80, 81))
def primes(d, pos=lambda n: mp.log(n)):
    return 2*sum(L/mp.sqrt(n)*G(pos(n), d) for n, L in lam.items())
A2 = 2*mp.pi*sig**2*mp.exp(sig**2/4)
gam = [mp.zetazero(j).imag for j in range(1, 31)]
Parch = [arch(d) for d in ds]
Ppr = [primes(d) for d in ds]
P = [a + b for a, b in zip(Parch, Ppr)]
Pole = [2*A2*mp.cosh(d/2) for d in ds]
Wz = [4*mp.pi*sig**2*sum(mp.exp(-sig**2*g*g)*mp.cos(g*d) for g in gam) for d in ds]
err = max(abs(P[i] - (Pole[i] - Wz[i])) for i in range(9))
print(f"      explicit formula, geometric side against the zeros' side: largest difference {mp.nstr(err, 3)}", flush=True)
gate("E0 the form built from ignitions and heat trace alone equals pole minus zeros", err < mp.mpf(10)**-40)

def big_form(Pd):
    n = 9
    I = mp.matrix(n + 2, n + 2)
    I[0, 1] = I[1, 0] = 1
    for j in range(n):
        I[0, j + 2] = I[j + 2, 0] = mp.sqrt(A2)*mp.exp(cs[j]/2)
        I[1, j + 2] = I[j + 2, 1] = mp.sqrt(A2)*mp.exp(-cs[j]/2)
        for k in range(n):
            I[j + 2, k + 2] = Pd[abs(j - k)]
    return I
def weil(Pd):
    Wm = mp.matrix(9, 9)
    for j in range(9):
        for k in range(9):
            Wm[j, k] = Pole[abs(j - k)] - Pd[abs(j - k)]
    return Wm
evI = mp.eigsy(big_form(P), eigvals_only=True)
evW = mp.eigsy(weil(P), eigvals_only=True)
npos = sum(1 for v in evI if v > mp.mpf(10)**-45)
print(f"      eigenvalues of the 11 x 11 form: {[mp.nstr(v, 3) for v in evI]}", flush=True)
print(f"      eigenvalues of Weil's form on the nine profiles: {[mp.nstr(v, 3) for v in evW]}", flush=True)
gate("L1 (two null rays) + (lift profiles), from ignitions and heat trace alone: exactly one positive direction",
     npos == 1 and min(evW) > 0)

Ppr2 = [primes(d, pos=lambda n: mp.log(n*n - 1)/2) for d in ds]
P2 = [a + b for a, b in zip(Parch, Ppr2)]
evI2 = mp.eigsy(big_form(P2), eigvals_only=True)
evW2 = mp.eigsy(weil(P2), eigvals_only=True)
npos2 = sum(1 for v in evI2 if v > mp.mpf(10)**-45)
print(f"      ignitions moved to the wall's spectrum: positive directions {npos2}; Weil-type form's eigenvalues {[mp.nstr(v, 3) for v in evW2]}", flush=True)
gate("L2 with the wall's spectrum sqrt(n^2 - 1) in place of n, a second positive direction appears", npos2 >= 2)

print("\nALL PASS" if ok else "\nSOME FAIL")
